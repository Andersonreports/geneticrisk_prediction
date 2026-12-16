"""Download / refresh HPO data into data/hpo/.   python fetch_data.py"""
import urllib.request
from pathlib import Path

D = Path(__file__).parent / "data" / "hpo"
D.mkdir(parents=True, exist_ok=True)
REL = "https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/"
FILES = {"hp.obo": "https://purl.obolibrary.org/obo/hp.obo",
         "genes_to_phenotype.txt": REL + "genes_to_phenotype.txt",
         "phenotype.hpoa": REL + "phenotype.hpoa"}
for name, url in FILES.items():
    print("downloading", name)
    urllib.request.urlretrieve(url, D / name)
(D / "cache.pkl").unlink(missing_ok=True)
print("done")
