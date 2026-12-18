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
NEG = re.compile(r"\b(no|not|without|denies|denied|deny|negative for|nil|ruled out|family history of|h/o family)\b[^.;\n]{0,40}$", re.I)
PHENO_ROOT = "HP:0000118"
INHERITANCE_ROOT = "HP:0000005"
TOKEN = re.compile(r"[a-z0-9]+")


STOP = frozenset("of the a an and in with to at by on or for from is are was were".split())

# Clinical shorthand / phrasings that are not HPO labels -> HPO term name (looked up at run time).
_CENT = r"(?:below|under|less than|<|at|around)\s*(?:the\s*)?(?:2nd|3rd|5th|10th|2|3|5|10|second|third|fifth|tenth)\s*(?:st|nd|rd|th)?\s*(?:centile|percentile)"
ALIASES = [
    (r"\bpacc\b", "Partial agenesis of the corpus callosum"),
    (r"\bacc\b", "Agenesis of the corpus callosum"),
    (r"\bhcc\b", "Hypoplasia of the corpus callosum"),
    (r"\bcorpus callosum[^.;\n]{0,40}" + _CENT, "Short corpus callosum"),
    (r"\b(?:narrow|small|slit[- ]?like|thin)\s+(?:csp|cavum septi pellucidi|cavum septum pellucidum|cavum septi pellucid\w*)", "Abnormal septum pellucidum morphology"),
    (r"\b(?:csp|cavum septi pellucidi)\b[^.;\n]{0,20}\b(?:narrow|small|slit)", "Abnormal septum pellucidum morphology"),
    (r"\b(?:transcerebellar|cerebellar|tcd)\b[^.;\n]{0,30}" + _CENT, "Cerebellar hypoplasia"),
    (r"\bdilat\w+ (?:of )?(?:the )?(?:lateral )?ventricles?\b|\bventricular dilat\w+", "Ventriculomegaly"),
    (r"\biugr\b|\bfgr\b|growth restricted fetus", "Intrauterine growth retardation"),
    (r"\bvsd\b", "Ventricular septal defect"),
    (r"\basd\b", "Atrial septal defect"),
    (r"\bcdh\b", "Congenital diaphragmatic hernia"),
    (r"\bnt\b[^.;\n]{0,20}(?:increased|thickened|raised|>)|(?:increased|thickened|raised) (?:nt|nuchal translucency)", "Increased nuchal translucency"),
    (r"\bechogenic (?:intracardiac|cardiac) foc\w+|\b(?:eif|icef)\b", "Echogenic intracardiac focus"),
    (r"\bsingle umbilical artery\b|\bsua\b|\btwo[- ]vessel cord\b", "Single umbilical artery"),
    (r"\bfebrile (?:fits|convulsions?)\b", "Febrile seizure (within the age range of 3 months to 6 years)"),
    (r"\bfits\b|\bconvulsions?\b", "Seizure"),
    (r"\bgdd\b", "Global developmental delay"),
    (r"\bgtcs?\b|\bgeneral[iz]ed tonic[- ]clonic(?: seizures?)?|\btonic[- ]clonic seizures?", "Bilateral tonic-clonic seizure"),
    (r"\btonic (?:posturing|stiffening|extension)\b", "Tonic seizure"),
    (r"\b(?:vacant|blank) stare\b|\bstaring (?:spells?|episodes?)\b|\bstaring\b[^.;\n]{0,15}\bseizure", "Focal impaired awareness seizure"),
    (r"\bcrying (?:spells?|episodes?|bouts?)\b|\bepisodic crying\b", "Emotional lability"),
    (r"\bdsh\b|\bdeliberate self[- ]harm\b|\bself[- ]harm\w*|\bself[- ]injur\w+|\bself[- ]mutilat\w+", "Self-injurious behavior"),
    (r"\b(?:hitting|hits|beating|assault\w*|physically aggressive|violent toward\w*|abus\w+)\b[^.;\n]{0,25}\b(?:family|members|others|parents|people|staff|caregivers?)\b|\bviolent behaviou?r\b", "Aggressive behavior"),
    (r"\bsleep deprivation\b|\bsleeplessness\b|\bdecreased need for sleep\b|\breduced sleep\b|\bpoor sleep\b|\bdisturbed sleep\b", "Sleep disturbance"),
    (r"\bpet\b[^.;\n]{0,40}\bhypometab\w+|\bhypometabolism\b", "Brain imaging abnormality"),
    (r"\binterictal\b[^.;\n]{0,50}\bepileptiform\b", "Interictal epileptiform activity"),
    (r"\bid\b(?=[^.;\n]{0,20}(?:mild|moderate|severe|profound))", "Intellectual disability"),
]
ALIAS_RX = [(re.compile(a, re.I), n) for a, n in ALIASES]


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
        stamp = (obo.stat().st_mtime, g2p.stat().st_mtime, "v2-related-syn")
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
                cur = dict(id="", name="", syn=[], rel=[], parents=[], alt=[], obs=False); terms.append(cur)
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
                    elif m and m.group(2) == "RELATED":
                        cur["rel"].append(m.group(1))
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
        # related synonyms: lower priority, never override a name / exact synonym
        self.rel_index = {}
        for t in terms:
            i = t["id"]
            if i not in self.names or PHENO_ROOT not in self.anc[i]:
                continue
            for label in t["rel"]:
                key = tuple(w for w, _ in _tokens(label))
                if key and sum(len(w) for w in key) >= 6 and key not in self.index:
                    self.rel_index.setdefault(key, i)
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
    def _negated(self, text: str, start: int) -> bool:
        before = re.split(r"[.;\n]| but | however ", text[max(0, start - 45):start])[-1]
        return bool(NEG.search(before + " "))

    def _build_unordered(self):
        """Inverted index for word-order-free matching (built lazily, not pickled)."""
        labs, inv = [], defaultdict(list)
        for key, hid in list(self.index.items()) + list(getattr(self, "rel_index", {}).items()):
            content = frozenset(w for w in key if w not in STOP)
            if len(content) < 2:
                continue
            n = len(labs); labs.append((content, hid))
            for w in content:
                inv[w].append(n)
        self._labs, self._inv = labs, inv

    def extract(self, text: str, fuzzy: bool = True) -> list[str]:
        """Find HPO terms in free text.

        1. longest-match phrase lookup of HPO names + exact synonyms (then related synonyms)
        2. clinical abbreviations / phrasings (ALIASES: pACC, narrow CSP, 'below the 5th centile' ...)
        3. word-order-free match inside a clause ('left intracardiac echogenic focus' ->
           'Echogenic intracardiac focus'); skipped when fuzzy=False. Negated mentions are skipped.
        """
        toks = _tokens(text)
        found, used, i = [], set(), 0
        rel = getattr(self, "rel_index", {})
        low = text.lower()
        # clinical phrasings first, so e.g. "tonic clonic seizures" is not split into "clonic seizure"
        for rx, name in ALIAS_RX:
            for m in rx.finditer(low):
                hid = self.find_by_name(name)
                if hid:
                    if not self._negated(text, m.start()):
                        found.append(hid)
                    for k, (_, pos) in enumerate(toks):
                        if m.start() <= pos < m.end():
                            used.add(k)
        while i < len(toks):
            hit = None
            if i not in used:
                for L in range(min(self.max_len, len(toks) - i), 0, -1):
                    key = tuple(w for w, _ in toks[i:i + L])
                    hid = self.index.get(key) or rel.get(key)
                    if hid and not any(j in used for j in range(i, i + L)):
                        hit = (L, hid); break
            if hit:
                if not self._negated(text, toks[i][1]):
                    found.append(hit[1])
                used.update(range(i, i + hit[0]))
                i += hit[0]
            else:
                i += 1
        if fuzzy:
            if not hasattr(self, "_labs"):
                self._build_unordered()
            clause, cl = [], 0
            for k, (_, pos) in enumerate(toks):
                if k and re.search(r"[.;\n]", text[toks[k - 1][1]:pos]):
                    cl += 1
                clause.append(cl)
            for k in range(len(toks)):
                if k in used:
                    continue
                win = {}
                for j in range(k, min(k + 9, len(toks))):
                    if clause[j] != clause[k]:
                        break
                    if j not in used:
                        win.setdefault(toks[j][0], j)
                cand = {n for w in win for n in self._inv.get(w, ())}
                best = None
                for n in cand:
                    content, hid = self._labs[n]
                    if content <= win.keys():
                        pos = [win[w] for w in content]
                        if max(pos) - min(pos) + 1 <= len(content) + 3 and (best is None or len(content) > best[0]):
                            best = (len(content), hid, pos)
                if best and not self._negated(text, toks[min(best[2])][1]):
                    found.append(best[1]); used.update(best[2])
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
