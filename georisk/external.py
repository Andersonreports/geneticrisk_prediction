"""Optional external evidence layers: NeuroimaGene (imaging <-> gene) and DBDB (gene/disorder export).

Both are optional; if their data files are absent the tool simply runs without them.
"""
from __future__ import annotations

import csv
import re
import sqlite3
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"

# MRI-report words -> keywords found in NeuroimaGene imaging-phenotype (NIDP) names
REGION_WORDS = {
    "cerebell": ["cerebell"], "corpus callosum": ["cc_", "callos"], "hippocamp": ["hipp"], "thalam": ["thalam"],
    "basal ganglia": ["putamen", "caudate", "pallid", "accumbens"], "putamen": ["putamen"],
    "brainstem": ["brainstem", "brain-stem", "pons", "medulla", "midbrain"], "pons": ["pons"], "ventric": ["ventric"],
    "white matter": ["white-matter", "wm-", "tbss"], "frontal": ["front"], "temporal": ["temporal"],
    "parietal": ["parietal"], "occipital": ["occipital"], "insula": ["insula"], "amygdala": ["amyg"],
    "cortical": ["thickness"], "gyri": ["thickness"], "gyral": ["thickness"],
}


class NeuroimaGene:
    """Gene -> significant brain-imaging-derived phenotypes (UK Biobank, genetically regulated expression)."""

    def __init__(self, path: Path):
        self.con = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True, check_same_thread=False)

    @classmethod
    def load(cls):
        p = DATA / "neuroimagene" / "index.sqlite"
        return cls(p) if p.exists() else None

    def for_gene(self, gene: str, mri_text: str = "", limit: int = 5) -> dict:
        rows = self.con.execute(
            "select nidp, modality, atlas, tissue, zscore, bh from assoc where gene=? order by abs(zscore) desc", (gene,)).fetchall()
        if not rows:
            return dict(n=0, top=[], region_hits=0)
        words = [k for k in REGION_WORDS if re.search(k, mri_text, re.I)]
        kws = {w for k in words for w in REGION_WORDS[k]}
        hits = [r for r in rows if kws and any(w in r[0].lower() for w in kws)]
        return dict(n=len(rows), region_hits=len(hits),
                    top=[dict(nidp=r[0], modality=r[1], atlas=r[2], tissue=r[3], z=round(r[4], 2)) for r in (hits or rows)[:limit]])


class DBDB:
    """Reads a user-supplied DBDB export at data/dbdb/dbdb_export.csv.

    The DBDB website (dbdb.urmc.rochester.edu) did not resolve when this was built, so there is no automatic
    download. Columns used (case-insensitive, extras ignored): gene, disorder, phenotypes, url.
    """

    def __init__(self, rows: dict):
        self.by_gene = rows

    @classmethod
    def load(cls):
        p = DATA / "dbdb" / "dbdb_export.csv"
        if not p.exists():
            return None
        rows: dict[str, list] = {}
        with open(p, newline="", encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                r = {k.strip().lower(): (v or "").strip() for k, v in r.items() if k}
                for g in re.split(r"[;,/ ]+", r.get("gene", "").upper()):
                    if g:
                        rows.setdefault(g, []).append(dict(disorder=r.get("disorder", ""), phenotypes=r.get("phenotypes", ""), url=r.get("url", "")))
        return cls(rows) if rows else None

    def for_gene(self, gene: str) -> list:
        return self.by_gene.get(gene, [])


# ---------------------------------------------------------------- gene-disease evidence (DBDB substitutes)
RANK = {"definitive": 4, "strong": 3, "moderate": 2, "limited": 1}
PANEL_LEVEL = {"3": "strong", "2": "moderate", "1": "limited"}  # PanelApp green / amber / red


class GeneEvidence:
    """Gene2Phenotype (DD panel), GenCC and PanelApp neuro panels: gene-disease validity per source."""

    def __init__(self, by_gene: dict):
        self.by_gene = by_gene

    @classmethod
    def load(cls):
        d = DATA / "evidence"
        by: dict[str, dict] = {}

        def add(gene, source, disorder, level, moi):
            gene = (gene or "").strip().upper()
            level = (level or "").strip().lower()
            if not gene or level not in RANK:
                return  # drops refuted / disputed / no-known-relationship
            e = by.setdefault(gene, {}).setdefault((source, disorder), dict(source=source, disorder=disorder, level=level, moi=moi, n=0))
            e["n"] += 1
            if RANK[level] > RANK[e["level"]]:
                e["level"] = level

        p = d / "g2p_DD.csv"
        if p.exists():
            with open(p, newline="", encoding="utf-8-sig") as f:
                for r in csv.DictReader(f):
                    add(r.get("gene symbol"), "Gene2Phenotype", r.get("disease name", ""), r.get("confidence"), r.get("allelic requirement", ""))
        p = d / "gencc.csv"
        if p.exists():
            with open(p, newline="", encoding="utf-8-sig", errors="replace") as f:
                for r in csv.DictReader(f):
                    add(r.get("gene_symbol"), "GenCC", r.get("disease_title", ""), r.get("classification_title"), r.get("moi_title", ""))
        p = d / "panelapp.csv"
        if p.exists():
            with open(p, newline="", encoding="utf-8-sig") as f:
                for r in csv.DictReader(f):
                    add(r.get("gene"), "PanelApp", r.get("panel", ""), PANEL_LEVEL.get(r.get("confidence", "")), r.get("inheritance", ""))
        return cls(by) if by else None

    def for_gene(self, gene: str) -> dict:
        items = list(self.by_gene.get(gene, {}).values())
        if not items:
            return dict(best=None, sources=[], items=[])
        items.sort(key=lambda i: -RANK[i["level"]])
        return dict(best=items[0]["level"], sources=sorted({i["source"] for i in items}), items=items[:4])
