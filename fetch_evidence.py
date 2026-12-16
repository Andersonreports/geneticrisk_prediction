"""Download the gene-disease evidence sources into data/evidence/.   python fetch_evidence.py

  - Gene2Phenotype DD panel (EBI)            -> g2p_DD.csv
  - GenCC submissions (all submitters)       -> gencc.csv
  - PanelApp (Genomics England) neuro panels -> panelapp.csv   (genes with confidence level)
"""
import csv
import json
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

D = Path(__file__).parent / "data" / "evidence"
D.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "georisk-tool/1.0"}


def get(url):
    for wait in (0, 5, 15, 30, 60, 90):
        time.sleep(wait)
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read()
        except urllib.error.HTTPError as e:
            if e.code != 429:
                raise
    raise RuntimeError("rate-limited: " + url)


if not (D / "g2p_DD.csv").exists():
    print("Gene2Phenotype DD ...")
    (D / "g2p_DD.csv").write_bytes(get("https://www.ebi.ac.uk/gene2phenotype/api/panel/DD/download/"))
if not (D / "gencc.csv").exists():
    print("GenCC ...")
    (D / "gencc.csv").write_bytes(get("https://search.thegencc.org/download/action/submissions-export-csv"))

import sys
if "--panelapp" not in sys.argv:
    print("skipping PanelApp (pass --panelapp to include it)")
    raise SystemExit
print("PanelApp ...")
KEY = re.compile(r"neuro|epilep|intellectual|cortical|brain|cerebr|cerebell|ataxi|leukodystroph|microcephal|hydrocephal|"
                 r"dystoni|spastic|mitochondri|encephalopath|developmental|hypomyelin|movement|ciliopath|joubert", re.I)
panels, url = [], "https://panelapp.genomicsengland.co.uk/api/v1/panels/"
while url:
    j = json.loads(get(url))
    panels += j["results"]
    url = j.get("next")
keep = [p for p in panels if KEY.search(p["name"]) or KEY.search(p.get("disease_group") or "")]
print(f"  {len(keep)} of {len(panels)} panels are neuro-related")
with open(D / "panelapp.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["gene", "panel", "panel_id", "confidence", "inheritance"])
    for p in keep:
        url = f"https://panelapp.genomicsengland.co.uk/api/v1/panels/{p['id']}/genes/"
        while url:
            time.sleep(0.7)
            j = json.loads(get(url))
            for g in j["results"]:
                sym = (g.get("gene_data") or {}).get("gene_symbol") or g.get("entity_name")
                w.writerow([sym, p["name"], p["id"], g.get("confidence_level"), g.get("mode_of_inheritance")])
            url = j.get("next")
print("done")
