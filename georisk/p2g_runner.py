"""Runs inside the Phen2Gene Python environment:  python p2g_runner.py <Phen2Gene folder>   (HPO ids as JSON on stdin).
Prints one JSON line: [[gene, score_0_to_1], ...] top 100."""
import json
import os
import sys

repo = sys.argv[1]
os.chdir(repo)
sys.path.insert(0, repo)
import phen2gene  # noqa: E402

ids = json.load(sys.stdin)
kb = open(os.path.join(repo, "lib", "h2gpath.config")).readline().strip()
gd, _, _ = phen2gene.results(kb, manuals=ids, weight_model="sk", cl=False)
rows = sorted(gd.values(), key=lambda r: -float(r[1]))[:100]  # row = [gene, score, status, rank, id]
top = float(rows[0][1]) or 1.0 if rows else 1.0
print(json.dumps([[r[0], float(r[1]) / top] for r in rows]))
