"""Human Phenotype Ontology layer: parse hp.obo + genes_to_phenotype.txt + phenotype.hpoa.

Files live in data/hpo/ (download via `python fetch_data.py`). A pickle cache is built on first load.
"""
from __future__ import annotations

import math
import pickle
import re
from collections import defaultdict
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "hpo"
NEG = re.compile(r"\b(no|not|without|denies|denied|absent|negative for|nil|ruled out)\b[^.;\n]{0,40}$", re.I)
PHENO_ROOT = "HP:0000118"
INHERITANCE_ROOT = "HP:0000005"
TOKEN = re.compile(r"[a-z0-9]+")


def _stem(w: str) -> str:
    if len(w) > 4 and w.endswith("ies"):
        return w[:-3] + "y"
    if len(w) > 3 and w.endswith("s") and not w.endswith("ss"):
        return w[:-1]
    return w


def _tokens(text: str):
    return [(_stem(m.group()), m.start()) for m in TOKEN.finditer(text.lower())]


class HPO:
    def __init__(self):
        self.names: dict[str, str] = {}
        self.parents: dict[str, set] = {}
        self.anc: dict[str, frozenset] = {}          # id -> ancestors incl. self
        self.index: dict[tuple, str] = {}             # stemmed label tokens -> id
        self.max_len = 1
        self.gene_terms: dict[str, set] = {}          # gene -> direct HPO ids
        self.gene_diseases: dict[str, dict] = {}      # gene -> {disease_id: name}
        self.gene_closure: dict[str, frozenset] = {}
        self.ic: dict[str, float] = {}
        self.version = ""

    # ------------------------------------------------------------ loading
    @classmethod
    def load(cls) -> "HPO":
        obo, g2p = DATA / "hp.obo", DATA / "genes_to_phenotype.txt"
        if not obo.exists() or not g2p.exists():
            raise FileNotFoundError("HPO data missing - run: python fetch_data.py")
        cache = DATA / "cache.pkl"
        stamp = (obo.stat().st_mtime, g2p.stat().st_mtime)
        if cache.exists():
            try:
                d = pickle.loads(cache.read_bytes())
                if d.get("stamp") == stamp:
                    h = cls(); h.__dict__.update(d["obj"]); return h
            except Exception:
                pass
        h = cls()
        h._parse_obo(obo)
        h._parse_genes(g2p, DATA / "phenotype.hpoa")
        cache.write_bytes(pickle.dumps(dict(stamp=stamp, obj=h.__dict__)))
        return h

    def _parse_obo(self, path: Path):
        syn = re.compile(r'^synonym: "(.*?)" (EXACT|RELATED|BROAD|NARROW)')
        terms, cur = [], None
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.startswith("data-version:"):
                self.version = line.split(":", 1)[1].strip()
            if line == "[Term]":
                cur = dict(id="", name="", syn=[], parents=[], alt=[], obs=False); terms.append(cur)
            elif line.startswith("["):
                cur = None
            elif cur is not None:
                if line.startswith("id: "): cur["id"] = line[4:].strip()
                elif line.startswith("name: "): cur["name"] = line[6:].strip()
                elif line.startswith("is_a: "): cur["parents"].append(line[6:].split("!")[0].strip())
                elif line.startswith("alt_id: "): cur["alt"].append(line[8:].strip())
                elif line.startswith("is_obsolete: true"): cur["obs"] = True
                else:
                    m = syn.match(line)
                    if m and m.group(2) == "EXACT":
                        cur["syn"].append(m.group(1))
        self.alt = {}
        for t in terms:
            if t["obs"] or not t["id"].startswith("HP:"):
                continue
            self.names[t["id"]] = t["name"]
            self.parents[t["id"]] = set(t["parents"])
            for a in t["alt"]:
                self.alt[a] = t["id"]
        memo: dict[str, frozenset] = {}

        def ancestors(i):
            if i in memo: return memo[i]
            s = {i}
            for p in self.parents.get(i, ()):
                s |= ancestors(p)
            memo[i] = frozenset(s); return memo[i]
        for i in self.names:
            self.anc[i] = ancestors(i)
        # label index (phenotypic abnormalities only; skip inheritance etc.)
        for t in terms:
            i = t["id"]
            if i not in self.names or PHENO_ROOT not in self.anc[i]:
                continue
            for label in [t["name"]] + t["syn"]:
                key = tuple(w for w, _ in _tokens(label))
                if not key or sum(len(w) for w in key) < 4:
                    continue
                self.index.setdefault(key, i)
                self.max_len = max(self.max_len, len(key))

    def _parse_genes(self, g2p: Path, hpoa: Path):
        dnames = {}
        if hpoa.exists():
            for line in hpoa.read_text(encoding="utf-8").splitlines():
                if line.startswith("#") or line.startswith("database_id"):
                    continue
                f = line.split("\t")
                if len(f) > 1:
                    dnames[f[0]] = f[1]
        gt, gd = defaultdict(set), defaultdict(dict)
        for line in g2p.read_text(encoding="utf-8").splitlines()[1:]:
            f = line.split("\t")
            if len(f) < 3:
                continue
            gene, hid = f[1], self.alt.get(f[2], f[2])
            if hid not in self.names:
                continue
            gt[gene].add(hid)
            if len(f) > 5:
                gd[gene][f[5]] = dnames.get(f[5], f[5])
        self.gene_terms, self.gene_diseases = dict(gt), dict(gd)
        df = defaultdict(int)
        for g, ts in self.gene_terms.items():
            cl = set()
            for t in ts:
                cl |= self.anc[t]
            self.gene_closure[g] = frozenset(cl)
            for t in cl:
                df[t] += 1
        n = len(self.gene_terms)
        self.ic = {t: math.log(n / c) for t, c in df.items()}

    # ------------------------------------------------------------ text -> HPO
    def extract(self, text: str) -> list[str]:
        """Longest-match phrase lookup of HPO names/exact synonyms; skips negated mentions."""
        toks, found, i = _tokens(text), [], 0
        while i < len(toks):
            hit = None
            for L in range(min(self.max_len, len(toks) - i), 0, -1):
                key = tuple(w for w, _ in toks[i:i + L])
                if key in self.index:
                    hit = (L, self.index[key]); break
            if hit:
                start = toks[i][1]
                before = re.split(r"[.;\n]| but | however ", text[max(0, start - 45):start])[-1]
                if not NEG.search(before + " "):
                    found.append(hit[1])
                i += hit[0]
            else:
                i += 1
        return list(dict.fromkeys(found))

    def find_by_name(self, name: str) -> str | None:
        key = tuple(w for w, _ in _tokens(name))
        return self.index.get(key)

    def ic_of(self, t: str) -> float:
        return self.ic.get(t, math.log(max(len(self.gene_terms), 2)))

    def closure(self, terms) -> frozenset:
        s = set()
        for t in terms:
            s |= self.anc.get(t, {t})
        return frozenset(s)

    def score_gene(self, patient: set, pclosure: frozenset, gene: str) -> tuple[float, list[str]]:
        """IC-weighted overlap: 70% of patient terms explained, 30% of gene's own terms seen."""
        gcl = self.gene_closure.get(gene)
        if not gcl or not patient:
            return 0.0, []
        explained = [t for t in patient if t in gcl and self.ic_of(t) > 0.3]
        denom_p = sum(self.ic_of(t) for t in patient if self.ic_of(t) > 0.3) or 1.0
        direct = [t for t in self.gene_terms[gene] if PHENO_ROOT in self.anc[t]]
        denom_g = sum(self.ic_of(t) for t in direct) or 1.0
        seen = sum(self.ic_of(t) for t in direct if t in pclosure)
        pc = sum(self.ic_of(t) for t in explained) / denom_p
        return 0.7 * pc + 0.3 * seen / denom_g, explained
