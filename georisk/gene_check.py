"""Look up genes reported elsewhere (e.g. in a lab exome report) against the phenotype ranking.

The ranking is by phenotype fit only, so a gene that does not fit the history is simply low or absent.  This module
makes that visible per gene instead of leaving the user to search the top-10 list.
"""
from __future__ import annotations

import html
import re

from .engine import get_external, get_hpo, predict


def parse_genes(text: str) -> list[str]:
    seen, out = set(), []
    for g in re.split(r"[\s,;]+", (text or "").upper()):
        g = g.strip("#*.")
        if g and g not in seen:
            seen.add(g); out.append(g)
    return out


def check_genes(history: str, mri: str, wanted: list[str], **kw) -> list[dict]:
    res = predict(history, mri, top=100000, **kw)
    ranked = {r["gene"]: (i, r) for i, r in enumerate(res["ranked_genes"], 1)}
    hpo, (_, _, gev) = get_hpo(), get_external()
    total = len(ranked)
    rows = []
    for g in wanted:
        row = dict(gene=g, total=total)
        ev = gev.for_gene(g) if gev else dict(best=None, items=[])
        row["evidence"] = [f"{i['disorder']} ({i['source']}, {i['level']}, {i['moi'] or 'MOI n/a'})" for i in ev["items"][:3]]
        if g in ranked:
            i, r = ranked[g]
            row.update(rank=i, score=r["score"], matched=r["matched_phenotypes"], diseases=r.get("diseases", [])[:3])
            row["verdict"] = ("fits the phenotype - in the top 10" if i <= 10 else "plausible fit - top 50" if i <= 50
                              else "weak fit" if i <= total // 4 else "poor fit - low in the ranking")
        else:
            annotated = bool(hpo and hpo.gene_terms.get(g))
            row.update(rank=None, score=None, matched=[],
                       diseases=list((hpo.gene_diseases.get(g) or {}).values())[:3] if hpo else [])
            row["verdict"] = ("no phenotype overlap with this history" if annotated
                              else "no HPO phenotype annotation for this symbol (e.g. non-coding/antisense gene)")
        rows.append(row)
    return rows


def render_gene_check(rows: list[dict]) -> str:
    if not rows:
        return ""
    o = ["<h3>Reported genes checked against this history</h3>",
         "<p><small>Ranking is by phenotype fit only. A low position means the gene does not explain this history "
         "(typical of incidental, carrier or unrelated findings); it says nothing about the variant's classification.</small></p>",
         "<table style='border-collapse:collapse;width:100%'><tr style='text-align:left'><th>Gene</th><th>Rank</th><th>Verdict</th>"
         "<th>Matched history terms</th><th>Known disease associations</th></tr>"]
    for r in rows:
        rank = f"{r['rank']} of {r['total']}" if r["rank"] else "not scored"
        matched = "; ".join(m.split(" (")[0] for m in r["matched"][:6]) or "-"
        dis = "; ".join(r["evidence"] or r["diseases"]) or "-"
        o.append("<tr style='border-top:1px solid #ddd;vertical-align:top'>"
                 f"<td><b>{html.escape(r['gene'])}</b></td><td>{rank}</td><td>{html.escape(r['verdict'])}</td>"
                 f"<td><small>{html.escape(matched)}</small></td><td><small>{html.escape(dis)}</small></td></tr>")
    o.append("</table>")
    return "".join(o)
