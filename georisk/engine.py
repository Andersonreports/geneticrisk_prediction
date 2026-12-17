"""History + MRI -> ranked genes and genetic-risk score (online/seed + internal evidence)."""
from __future__ import annotations

import csv
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import kb

NEG = re.compile(r"\b(no|not|without|denies|denied|absent|negative for|nil|ruled out)\b[^.;\n]{0,40}$", re.I)


# ---------------------------------------------------------------- extraction
def _extract(text: str, vocab: dict, pat_index: int) -> list[str]:
    """Return vocabulary keys mentioned (and not negated) in free text."""
    found = []
    for key, entry in vocab.items():
        for pat in entry[pat_index]:
            hit = False
            for m in re.finditer(pat, text, re.I):
                before = text[max(0, m.start() - 45): m.start()]
                # only look back within the current sentence/clause
                before = re.split(r"[.;\n]| but | however ", before)[-1]
                if not NEG.search(before + " "):
                    hit = True
                    break
            if hit:
                found.append(key)
                break
    return found


def extract_phenotypes(history: str) -> list[str]:
    return _extract(history, kb.PHENOTYPES, 2)


def extract_mri(report: str) -> list[str]:
    found = _extract(report, kb.MRI_FEATURES, 1)
    if "mri_normal" in found:
        found = ["mri_normal"]
    return found


def split_terms(s: str) -> list[str]:
    return [t.strip() for t in re.split(r"[;|]", s or "") if t.strip()]


# ---------------------------------------------------------------- internal DB
@dataclass
class InternalDB:
    cases: list[dict] = field(default_factory=list)  # {case_id, gene, pheno:set, mri:set}

    @classmethod
    def load(cls, path: str | Path | None) -> "InternalDB":
        db = cls()
        if not path or not Path(path).exists():
            return db
        with open(path, newline="", encoding="utf-8-sig") as f:
            for row in csv.DictReader(row for row in f if not row.startswith("#")):
                db.cases.append(dict(
                    case_id=row.get("case_id", ""),
                    gene=(row.get("gene") or "").strip().upper(),
                    pheno=set(split_terms(row.get("phenotypes", ""))),
                    mri=set(split_terms(row.get("mri_findings", ""))),
                ))
        return db

    def for_gene(self, gene: str) -> list[dict]:
        return [c for c in self.cases if c["gene"] == gene]


# ---------------------------------------------------------------- scoring
def load_kb(extra_json: str | Path | None = None) -> dict:
    genes = dict(kb.GENES)
    if extra_json:
        genes.update({k.upper(): v for k, v in json.loads(Path(extra_json).read_text(encoding="utf-8")).items()})
    return genes


def _idf(genes: dict, field_name: str) -> dict:
    n = len(genes)
    df: dict[str, int] = {}
    for g in genes.values():
        for k in set(g[field_name]):
            df[k] = df.get(k, 0) + 1
    return {k: math.log(1 + n / c) for k, c in df.items()}


def _cover(patient: set, ref: set, idf: dict) -> float:
    """IDF-weighted overlap: 70% share of patient findings explained, 30% share of gene profile seen."""
    if not patient or not ref:
        return 0.0
    w = lambda k: idf.get(k, 1.0)
    inter = sum(w(k) for k in patient & ref)
    return 0.7 * inter / sum(w(k) for k in patient) + 0.3 * inter / sum(w(k) for k in ref)


_HPO = None


_EXT = None


def get_external():
    global _EXT
    if _EXT is None:
        from .external import NeuroimaGene, DBDB, GeneEvidence
        _EXT = (NeuroimaGene.load(), DBDB.load(), GeneEvidence.load())
    return _EXT


def get_hpo():
    """Lazy-load the HPO layer; returns None (seed-only mode) if data files are missing."""
    global _HPO
    if _HPO is None:
        try:
            from .hpo import HPO
            _HPO = HPO.load()
        except FileNotFoundError:
            _HPO = False
    return _HPO or None


# curated MRI feature key -> HPO term name (resolved against the loaded ontology; unresolved are skipped)
MRI_HPO_NAMES = {
    "lissencephaly": "Lissencephaly", "cobblestone": "Cobblestone lissencephaly", "sbh": "Subcortical band heterotopia",
    "nodular_het": "Periventricular nodular heterotopia", "polymicrogyria": "Polymicrogyria",
    "simplified_gyri": "Simplified gyral pattern", "acc": "Agenesis of corpus callosum",
    "cerebellar_hypoplasia": "Cerebellar hypoplasia", "cerebellar_cysts": "Cerebellar cyst",
    "brainstem_hypoplasia": "Pontine hypoplasia", "molar_tooth": "Molar tooth sign on MRI",
    "hydrocephalus_mri": "Hydrocephalus", "hypomyelination": "Hypomyelination",
    "cortical_atrophy": "Cerebral cortical atrophy", "tubers": "Cortical tubers",
    "porencephaly": "Porencephaly", "microcephaly_mri": "Microcephaly", "eye_of_tiger": "Eye of the tiger sign",
    "sen": "Subependymal nodules",
}


def _to_hpo_ids(hpo, items) -> set:
    """Accept HPO ids or curated keys (phenotype / MRI) and return HPO ids."""
    out = set()
    for t in items:
        if t.startswith("HP:"):
            out.add(hpo.alt.get(t, t))
        elif t in kb.PHENOTYPES and kb.PHENOTYPES[t][1]:
            out.add(kb.PHENOTYPES[t][1])
        elif t in MRI_HPO_NAMES and hpo.find_by_name(MRI_HPO_NAMES[t]):
            out.add(hpo.find_by_name(MRI_HPO_NAMES[t]))
    return out


def mri_links(gene: str) -> dict:
    """Search links (gene symbol only - no patient data) where example MRI images and descriptions can be found."""
    from urllib.parse import quote
    g = quote(gene, safe="")
    return {
        "PubMed (MRI)": f"https://pubmed.ncbi.nlm.nih.gov/?term={g}+AND+brain+AND+(MRI+OR+%22magnetic+resonance%22)",
        "Radiopaedia": f"https://radiopaedia.org/search?q={g}&scope=all",
        "Europe PMC open-access figures": f"https://europepmc.org/search?query={g}%20brain%20MRI%20OPEN_ACCESS%3Ay",
        "GeneReviews": f"https://www.ncbi.nlm.nih.gov/books/?term={g}+MRI",
        "Google Images": f"https://www.google.com/search?tbm=isch&q={g}+brain+MRI",
    }


_BRAIN_ROOTS = ("Abnormal brain morphology", "Abnormal cerebral white matter morphology",
                "Abnormal cerebellum morphology", "Morphological central nervous system abnormality")


def _hpo_mri_reference(hpo, sym: str, limit: int = 6) -> str:
    """For genes with no curated MRI pattern: brain-structure findings that HPO annotates for the gene (rarest first)."""
    if hpo is None:
        return ""
    roots = [r for r in (hpo.find_by_name(n) for n in _BRAIN_ROOTS) if r]
    ts = [t for t in hpo.gene_terms.get(sym, ()) if any(r in hpo.anc[t] for r in roots)]
    ts.sort(key=lambda t: -hpo.ic_of(t))
    return "; ".join(hpo.names[t] for t in ts[:limit])


def _ic_overlap(hpo, patient: set, pclosure, case_terms: set) -> float:
    if not patient or not case_terms:
        return 0.0
    ccl = hpo.closure(case_terms)
    w = hpo.ic_of
    pp = [t for t in patient if w(t) > 0.3]
    dp = sum(w(t) for t in pp) or 1.0
    dc = sum(w(t) for t in case_terms) or 1.0
    return 0.7 * sum(w(t) for t in pp if t in ccl) / dp + 0.3 * sum(w(t) for t in case_terms if t in pclosure) / dc


# Measured accuracy of the ranking (benchmark.py --boosts all, 800 independent published patients, history terms only).
# Level rule: lead = score of gene 1 minus score of gene 2. Higher: lead >= 0.05 and >= 6 findings; Low: lead < 0.02 or < 6 findings.
RELIABILITY_N = 800
RELIABILITY_STATS = {"Higher": (35.0, 55.3), "Moderate": (15.7, 47.9), "Low": (10.2, 34.3)}  # (% true gene ranked 1st, % in top 10)


# Measured with benchmark vs Phen2Gene on 300 independent patients: share of cases in which OUR top-10 held the true gene,
# by how many genes our top-10 and Phen2Gene's top-10 have in common.   (min overlap, % correct, cases)
AGREEMENT_STATS = [(4, 72.3, 47), (2, 51.4, 72), (0, 29.8, 181)]


def _second_opinion(rows: list, p2g: list) -> dict:
    """Compare our ranked genes with Phen2Gene's list; tag each row with its Phen2Gene rank (if within its top 100)."""
    prank = {g: i for i, (g, _) in enumerate(p2g, 1)}
    for r in rows:
        r["phen2gene_rank"] = prank.get(r["gene"])
    ours10 = [r["gene"] for r in rows[:10]]
    overlap = sum(1 for g in ours10 if prank.get(g, 999) <= 10)
    pct, n = next((p, c) for lo, p, c in AGREEMENT_STATS if overlap >= lo)
    text = (f"{overlap} of this tool's top-10 genes {'is' if overlap == 1 else 'are'} also in Phen2Gene's top 10. In testing ({sum(c for *_, c in AGREEMENT_STATS)} published patients), "
            f"when the two lists shared {'4 or more' if overlap >= 4 else '2 to 3' if overlap >= 2 else '0 to 1'} genes, "
            f"the true gene was in this tool's top 10 in about {pct:.0f}% of cases.")
    return dict(available=True, tool="Phen2Gene", overlap=overlap, expected_top10_pct=pct, n_tested=n, text=text,
                top=[g for g, _ in p2g[:10]])


def _reliability(rows: list, n_find: int, mode: str, has_internal: bool) -> dict:
    if n_find == 0 or not rows:
        return dict(level="Not assessable", text="No findings were recognised, so no reliability can be given.", validated=False)
    lead = rows[0]["score"] - (rows[1]["score"] if len(rows) > 1 else 0.0)
    level = "Higher" if (lead >= 0.05 and n_find >= 6) else "Low" if (lead < 0.02 or n_find < 6) else "Moderate"
    r1, r10 = RELIABILITY_STATS[level]
    why = []
    if n_find < 6:
        why.append(f"only {n_find} finding(s) recognised")
    if lead < 0.02:
        why.append("the top genes score almost the same")
    elif lead >= 0.05:
        why.append("the top gene clearly leads")
    validated = mode == "history" and not has_internal
    text = (f"In testing on {RELIABILITY_N} published patients with a similar profile, the true gene was ranked 1st in about {r1:.0f}% "
            f"and within the top 10 in about {r10:.0f}%." + (f" ({'; '.join(why)}.)" if why else ""))
    if not validated:
        text += " These figures come from history-only tests; with an MRI or the internal database the accuracy has not been measured."
    return dict(level=level, rank1_pct=r1, top10_pct=r10, n_tested=RELIABILITY_N, lead=round(lead, 3),
                n_findings=n_find, validated=validated, text=text)


def predict(history: str = "", mri_report: str = "", mri_features: list[str] | None = None,
            internal: InternalDB | None = None, genes: dict | None = None, top: int = 10,
            hpo_ids: list[str] | None = None, use_external: bool = True, second_opinion: bool = True) -> dict:
    """hpo_ids: pre-coded HPO terms (e.g. from a phenopacket) used as-is; use_external=False skips the
    NeuroimaGene/gene-evidence/DBDB boosts (used by the benchmark to measure the core ranking)."""
    genes = genes or load_kb()
    internal = internal or InternalDB()
    hpo = get_hpo()
    pheno = set(extract_phenotypes(history)) if history.strip() else set()
    mri = set(mri_features or []) | (set(extract_mri(mri_report)) if mri_report.strip() else set())
    mri_normal = mri == {"mri_normal"}
    if mri_normal:
        mri = set()

    # --- HPO terms from free text (full ontology) + curated keys mapped to HPO ids
    h_ids, m_ids = set(), set()
    if hpo:
        if history.strip():
            h_ids |= set(hpo.extract(history))
        if mri_report.strip():
            m_ids |= set(hpo.extract(mri_report))
        h_ids |= _to_hpo_ids(hpo, pheno)
        m_ids |= _to_hpo_ids(hpo, mri)
        h_ids |= {hpo.alt.get(t, t) for t in (hpo_ids or []) if hpo.alt.get(t, t) in hpo.names}
    p_ids = h_ids | m_ids
    has_mri = bool(mri or m_ids)
    mode = "history+mri" if ((pheno or h_ids) and (has_mri or mri_normal)) else "mri" if has_mri else "history"
    both = bool((pheno or h_ids) and has_mri)

    idf_p, idf_m = _idf(genes, "phenotypes"), _idf(genes, "mri")
    pclosure = hpo.closure(p_ids) if hpo else frozenset()
    universe = set(genes) | {c["gene"] for c in internal.cases} | (set(hpo.gene_terms) if hpo else set())

    # internal cases converted to HPO id sets once
    icases: dict[str, list] = {}
    for c in internal.cases:
        ids = _to_hpo_ids(hpo, c["pheno"] | c["mri"]) if hpo else set()
        icases.setdefault(c["gene"], []).append((c, ids))

    rows = []
    for sym in universe:
        g = genes.get(sym)
        H, explained = (hpo.score_gene(p_ids, pclosure, sym) if hpo and p_ids else (0.0, []))
        P = M = 0.0
        if g:
            P = _cover(pheno, set(g["phenotypes"]), idf_p)
            M = _cover(mri, set(g["mri"]), idf_m)
        seed_score = ((0.45 * P + 0.55 * M) if (pheno and mri) else (M if mri else P)) if g else 0.0
        if hpo and p_ids:
            online = (0.7 * H + 0.3 * M) if (g and mri) else H
        else:
            online = seed_score

        cases = icases.get(sym, [])
        I = 0.0
        if cases:
            if hpo and p_ids:
                sims = [_ic_overlap(hpo, p_ids, pclosure, ids) for _, ids in cases]
            else:
                sims = [(0.45 * _cover(pheno, c["pheno"], idf_p) + 0.55 * _cover(mri, c["mri"], idf_m)) if (pheno and mri)
                        else (_cover(mri, c["mri"], idf_m) if mri else _cover(pheno, c["pheno"], idf_p)) for c, _ in cases]
            I = max(sims) * (0.6 + 0.4 * min(1.0, len(cases) / 5))
            score = 0.6 * online + 0.4 * I
        else:
            score = online * (0.85 if internal.cases else 1.0)

        mri_ref_support = bool(g and g["mri"]) and (P > 0 or H > 0)
        if mode == "history" and mri_ref_support:
            score = min(1.0, score * 1.05)
        if score <= 0.05:
            continue

        agree = bool(cases) and online >= 0.35 and I >= 0.35
        conf = "High" if (agree and mri_ref_support and mode != "history") else "Moderate" if (agree or online >= 0.5) else "Low"
        diseases = list((hpo.gene_diseases.get(sym, {}) if hpo else {}).items())[:3]
        src = ("online (HPO" + (" + curated MRI KB" if g else "") + ")")
        rows.append(dict(
            gene=sym,
            disorder=g["disorder"] if g else ("; ".join(n for _, n in diseases) or "see HPO annotations"),
            diseases=[f"{n} ({i})" for i, n in diseases],
            inheritance=g["inh"] if g else "", score=round(score, 3),
            online_score=round(online, 3), internal_score=round(I, 3), internal_cases=len(cases),
            evidence=(src + "+internal") if cases else src,
            confidence=conf,
            matched_phenotypes=[f"{hpo.names[t]} ({t})" for t in sorted(explained)] if hpo else
                               [kb.PHENOTYPES[k][0] for k in g["phenotypes"] if k in pheno] if g else [],
            matched_mri=[kb.MRI_FEATURES[k][0] for k in g["mri"] if k in mri] if g else [],
            online_mri_reference=g["mri_summary"] if g else "",  # filled below for the genes actually returned
            reference_sources=g["sources"] if g else ["HPO genes_to_phenotype", "Radiopaedia", "PubMed"],
            internal_case_ids=[c["case_id"] for c, _ in cases],
        ))
    rows.sort(key=lambda r: -r["score"])
    rows = rows[:max(top, 25)]
    # optional external layers: NeuroimaGene (imaging<->gene) and DBDB export; small, capped boosts
    nig, dbdb, gev = get_external() if use_external else (None, None, None)
    mri_text = mri_report or ""
    for r in rows:
        r["neuroimagene"], r["dbdb"] = None, []
        if nig:
            ng = nig.for_gene(r["gene"], mri_text)
            if ng["n"]:
                r["neuroimagene"] = ng
                r["evidence"] += "+NeuroimaGene"
                if ng["region_hits"]:
                    r["score"] = round(min(1.0, r["score"] + 0.04), 3)
        r["gene_evidence"] = None
        if gev:
            ev = gev.for_gene(r["gene"])
            if ev["best"]:
                r["gene_evidence"] = ev
                r["evidence"] += "+" + "/".join(ev["sources"])
                # validity boost: strongest curated classification, +0.01 per extra agreeing source (capped)
                r["score"] = round(min(1.0, r["score"] + {"definitive": 0.04, "strong": 0.04, "moderate": 0.02, "limited": 0.0}[ev["best"]]
                                       + 0.01 * (len(ev["sources"]) - 1)), 3)
        if dbdb:
            r["dbdb"] = dbdb.for_gene(r["gene"])
            if r["dbdb"]:
                r["evidence"] += "+DBDB"
                r["score"] = round(min(1.0, r["score"] + 0.03), 3)
    rows.sort(key=lambda r: -r["score"])
    rows = rows[:top]
    total = sum(r["score"] for r in rows) or 1
    for r in rows:
        r["relative_share"] = round(r["score"] / total, 3)
        r["mri_links"] = mri_links(r["gene"])
        if not r["online_mri_reference"]:
            found = _hpo_mri_reference(hpo, r["gene"]) if top <= 1000 else ""
            r["online_mri_reference"] = (
                f"Brain / MRI findings reported for this gene (HPO annotations): {found}." if found else
                f"No brain-structure findings are annotated for this gene in HPO - use the links below to search the literature.")

    top_score = rows[0]["score"] if rows else 0.0
    n_find = len(p_ids) if hpo else len(pheno) + len(mri)
    tier = "High" if top_score >= 0.55 else "Moderate" if top_score >= 0.35 else "Low"
    if mode != "history+mri" and tier == "High":
        tier = "Moderate"  # history alone (nonspecific terms) is never enough for a High tier
    warnings = []
    if n_find == 0:
        tier = "Not assessable"
        warnings.append("No recognisable HPO phenotype terms found in the text, so no risk can be given "
                        "(this does NOT mean low risk). Try standard clinical wording, e.g. 'seizures', 'hypotonia', 'microcephaly'.")
    elif mode == "mri":
        warnings.append("MRI-only: imaging findings are shared by many conditions; tier capped at Moderate until a clinical history is added.")
    elif mode == "history":
        warnings.append("History-only: nonspecific phenotypes match many genes; tier capped at Moderate until MRI is available.")
    if 0 < n_find < 3:
        warnings.append("Fewer than 3 usable findings extracted - ranking is unreliable.")
    if not hpo:
        warnings.append("HPO data not found (run: python fetch_data.py) - using the small curated seed KB only.")
    if not internal.cases:
        warnings.append("No internal database loaded - risk uses online evidence only (internal anchor missing).")
    if mri_normal:
        warnings.append("MRI reported normal - many genetic disorders have normal MRI; this lowers but does not exclude risk.")
    second = dict(available=False)
    if second_opinion and use_external and hpo and p_ids and rows:
        from . import phen2gene as _p2g
        pr = _p2g.rank(sorted(p_ids))
        if pr:
            second = _second_opinion(rows, pr)
    rel = _reliability(rows, n_find, mode, bool(internal.cases))
    for r in rows:
        r["confidence"] = rel["level"]  # a property of the whole ranking, measured in testing (see _reliability)
    plist = [dict(key=t, label=hpo.names[t], hpo=t) for t in sorted(h_ids)] if hpo else \
            [dict(key=k, label=kb.PHENOTYPES[k][0], hpo=kb.PHENOTYPES[k][1]) for k in sorted(pheno)]
    mlist = [dict(key=t, label=hpo.names[t]) for t in sorted(m_ids)] if hpo else \
            [dict(key=k, label=kb.MRI_FEATURES[k][0]) for k in sorted(mri)]
    return dict(
        mode=mode, phenotypes=plist, mri_features=mlist,
        hpo_version=hpo.version if hpo else "none",
        genetic_risk_tier=tier, top_score=top_score, ranked_genes=rows, warnings=warnings, reliability=rel, second_opinion=second,
        disclaimer="Decision-support only. Score is a relative evidence-match, not a calibrated probability; "
                   "confirm with clinical genetic testing and specialist review.",
    )


# ---------------------------------------------------------------- text report
def format_report(res: dict) -> str:
    L = [f"INPUT MODE: {res['mode']}", ""]
    L.append("Phenotypes (from history): " + (", ".join(f"{p['label']} {p['hpo']}".strip() for p in res["phenotypes"]) or "none"))
    L.append("MRI findings: " + (", ".join(m["label"] for m in res["mri_features"]) or "none"))
    L += ["", f"GENETIC RISK: {res['genetic_risk_tier'].upper()}  (top evidence score {res['top_score']:.2f})",
          f"RELIABILITY OF THIS RANKING: {res['reliability']['level']} - {res['reliability']['text']}"]
    if res.get("second_opinion", {}).get("available"):
        L.append("SECOND OPINION (Phen2Gene): " + res["second_opinion"]["text"])
    L.append("")
    for i, r in enumerate(res["ranked_genes"], 1):
        L.append(f"{i}. {r['gene']}  score {r['score']:.2f}  [{r['evidence']}]")
        L.append(f"   {r['disorder']}" + (f" ({r['inheritance']})" if r["inheritance"] else ""))
        if r["matched_phenotypes"]:
            L.append("   HPO terms matched: " + "; ".join(r["matched_phenotypes"]))
        if r["matched_mri"]:
            L.append("   MRI match     : " + "; ".join(r["matched_mri"]))
        L.append("   online MRI ref: " + r["online_mri_reference"])
        L.append("   see           : " + ", ".join(r["reference_sources"]))
        ng = r.get("neuroimagene")
        if ng:
            L.append(f"   NeuroimaGene  : {ng['n']} imaging associations; " + "; ".join(f"{a['nidp']} (z={a['z']})" for a in ng["top"][:3]))
        ge = r.get("gene_evidence")
        if ge:
            L.append("   gene-disease  : " + "; ".join(f"{i['source']}: {i['disorder'][:50]} [{i['level']}]" for i in ge["items"][:3]))
        for d in r.get("dbdb") or []:
            L.append(f"   DBDB          : {d['disorder']} {d['url']}")
        if r["internal_cases"]:
            L.append(f"   internal      : {r['internal_cases']} case(s) {', '.join(r['internal_case_ids'])}")
    if res["warnings"]:
        L += [""] + [f"! {w}" for w in res["warnings"]]
    L += ["", res["disclaimer"]]
    return "\n".join(L)



