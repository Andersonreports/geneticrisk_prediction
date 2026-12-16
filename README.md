# Genetic Risk Predictor (prototype)

Takes a clinical history (and optionally an MRI report or scan picture), extracts HPO terms, and ranks candidate genes with supporting evidence and a risk tier. It is a prioritised shortlist, not a diagnostic.

## Setup
```
pip install -r requirements.txt
python fetch_data.py          # HPO ontology + gene-phenotype annotations
python fetch_evidence.py      # Gene2Phenotype + GenCC (add --panelapp for PanelApp)
python build_neuroimagene.py  # optional; needs the NeuroimaGene SQLite from Zenodo 10994978
```

## Run
```
python app.py --serve         # web UI at http://127.0.0.1:8765
python app.py --history "..." # command line
```

## Notes
- All reference databases are stored locally; patient text stays on the machine.
- Scan pictures are sent to the Claude API only after a per-upload consent tick, and need `ANTHROPIC_API_KEY`. Remove names, IDs and dates first.
- `data/internal_db.csv` contains synthetic example rows. Replace with your own de-identified cohort.
- Accuracy benchmark: `python benchmark.py --n 300` (GA4GH Phenopacket Store). On independent published cases the true gene ranked 1st in about 15% and in the top 10 in about 41%.
