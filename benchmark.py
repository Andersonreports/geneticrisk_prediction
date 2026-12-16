"""Accuracy test: does the tool rank the true gene highly for published, genetically confirmed patients?

Data: GA4GH Phenopacket Store (published patients with HPO terms + the confirmed gene), downloaded to
data/benchmark/all_phenopackets.zip.  Only the patient's HPO terms are given to the tool; the gene is held out.

    python benchmark.py --n 500                  # random sample of 500 neuro cases
    python benchmark.py --n 500 --all-systems    # not only neurological cases
    python benchmark.py --n 500 --external       # also use NeuroimaGene / gene-evidence boosts

Caveat: HPO's gene-phenotype annotations come from literature/OMIM/Orphanet, and some phenopacket patients are
also cited there, so results are somewhat optimistic. Treat them as a relative yardstick for comparing changes.
"""
import argparse
import csv
import json
import random
import re
import statistics
import time
import zipfile
from pathlib import Path

from georisk import InternalDB
from georisk.engine import get_hpo, load_kb, predict

HERE = Path(__file__).parent
ZIP = HERE / "data" / "benchmark" / "all_phenopackets.zip"
NERVOUS = "HP:0000707"  # Abnormality of the nervous system


def gene_of(d):
    for i in d.get("interpretations", []):
        for g in i.get("diagnosis", {}).get("genomicInterpretations", []):
            s = g.get("variantInterpretation", {}).get("variationDescriptor", {}).get("geneContext", {}).get("symbol")
            if s:
                return s.upper()
    return None


def disease_pmids():
    """disease id -> PMIDs that HPO curators cited when annotating it (phenotype.hpoa)."""
    out = {}
    for line in (HERE / "data" / "hpo" / "phenotype.hpoa").read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or line.startswith("database_id"):
            continue
        f = line.split("\t")
        if len(f) > 4:
            out.setdefault(f[0], set()).update(re.findall(r"PMID:(\d+)", f[4]))
    return out


def load_cases(hpo, neuro_only, min_terms):
    dp = disease_pmids()
    cases = []
    with zipfile.ZipFile(ZIP) as z:
        for name in z.namelist():
            if not name.endswith(".json"):
                continue
            d = json.loads(z.read(name))
            gene = gene_of(d)
            terms = [f["type"]["id"] for f in d.get("phenotypicFeatures", []) if not f.get("excluded")]
            terms = [hpo.alt.get(t, t) for t in terms]
            terms = [t for t in dict.fromkeys(terms) if t in hpo.names]
            if not gene or len(terms) < min_terms:
                continue
            if neuro_only and not any(NERVOUS in hpo.anc[t] for t in terms):
                continue
            m = re.search(r"PMID_(\d+)", d.get("id", "") + name)
            dis = hpo.gene_diseases.get(gene, {})
            seen = set().union(*(dp.get(x, set()) for x in dis)) if dis else set()
            # leaky = this patient's paper was already used by HPO curators to annotate the gene's disease(s)
            cases.append(dict(id=d.get("id", name), gene=gene, terms=terms, leaky=bool(m and m.group(1) in seen),
                              source=name.split("/")[1] if "/" in name else ""))
    return cases


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=500)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--min-terms", type=int, default=3)
    ap.add_argument("--all-systems", action="store_true")
    ap.add_argument("--external", action="store_true")
    ap.add_argument("--include-leaky", action="store_true", help="also test patients whose paper HPO already used (optimistic)")
    ap.add_argument("--out", default=str(HERE / "data" / "benchmark" / "results.csv"))
    a = ap.parse_args()
    if not ZIP.exists():
        raise SystemExit("Missing data/benchmark/all_phenopackets.zip (see header of this file).")
    hpo = get_hpo()
    cases = load_cases(hpo, not a.all_systems, a.min_terms)
    rankable = [c for c in cases if c["gene"] in hpo.gene_terms]
    n_all = len(rankable)
    n_leaky = sum(c["leaky"] for c in rankable)
    print(f"{n_leaky} of {len(rankable)} rankable cases come from papers HPO already used for that gene (potential leakage)")
    if not a.include_leaky:
        rankable = [c for c in rankable if not c["leaky"]]
        print(f"testing only the {len(rankable)} independent cases (use --include-leaky to add the others)")
    print(f"{len(cases)} eligible cases; {n_all} have a gene present in the HPO annotation set "
          f"({len(cases) - n_all} cannot be ranked at all); {len(rankable)} will be tested")
    random.Random(a.seed).shuffle(rankable)
    sample = rankable[:a.n]
    genes, empty = load_kb(), InternalDB()  # empty internal DB: nothing synthetic leaks into the test
    ranks, rows, t0 = [], [], time.time()
    for k, c in enumerate(sample, 1):
        res = predict(hpo_ids=c["terms"], internal=empty, genes=genes, top=100000, use_external=a.external)
        order = [r["gene"] for r in res["ranked_genes"]]
        rank = order.index(c["gene"]) + 1 if c["gene"] in order else None
        ranks.append(rank)
        rows.append(dict(id=c["id"], leaky=c["leaky"], true_gene=c["gene"], n_terms=len(c["terms"]), rank=rank or "", top_gene=order[0] if order else ""))
        if k % 50 == 0:
            print(f"  {k}/{len(sample)}  ({time.time() - t0:.0f}s)")
    n = len(ranks)
    hit = lambda m: sum(1 for r in ranks if r and r <= m) / n
    found = [r for r in ranks if r]
    print("\n=== RESULTS ===")
    print(f"cases tested: {n}   |   candidate genes per case: ~{len(hpo.gene_terms)}  (random top-10 would be ~{10 / len(hpo.gene_terms):.1%})")
    for m in (1, 5, 10, 20, 50):
        print(f"true gene in top {m:>2}: {hit(m):6.1%}")
    print(f"mean reciprocal rank: {sum(1 / r for r in found) / n:.3f}   median rank (when found): {statistics.median(found) if found else '-'}")
    print("\nby number of patient HPO terms:")
    for lo, hi in ((3, 5), (6, 10), (11, 20), (21, 999)):
        g = [r for r, row in zip(ranks, rows) if lo <= row["n_terms"] <= hi]
        if g:
            print(f"  {lo:>2}-{hi if hi < 999 else '+':<3} terms  n={len(g):4}  top1 {sum(1 for r in g if r == 1) / len(g):5.1%}  top10 {sum(1 for r in g if r and r <= 10) / len(g):5.1%}")
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print("\nper-case results ->", a.out)


if __name__ == "__main__":
    main()
