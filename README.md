# Genetic Risk Predictor (prototype)

Takes a clinical history (and optionally an MRI report or scan picture), extracts HPO terms, and ranks candidate genes with supporting evidence and a risk tier. It is a prioritised shortlist, not a diagnostic.

## Setup
```
pip install -r requirements.txt
python fetch_data.py          # HPO ontology + gene-phenotype annotations
python fetch_evidence.py      # Gene2Phenotype + GenCC (add --panelapp for PanelApp)
python build_neuroimagene.py  # optional; needs the NeuroimaGene SQLite from Zenodo 10994978
```

### Optional: Phen2Gene second opinion
If [Phen2Gene](https://github.com/WGLab/Phen2Gene) (MIT licence) is installed locally, each result also shows how many of the
tool's top-10 genes Phen2Gene agrees with, plus the measured accuracy for that level of agreement. Clone it to `~/tools/Phen2Gene`,
make a Python environment at `~/tools/p2g_venv` (`pip install numpy pandas scipy networkx matplotlib seaborn`), download its
knowledge base (`H2GKBs.zip` from its releases page) and write the extracted folder path into `Phen2Gene/lib/h2gpath.config`.
Other locations: set `GEORISK_PHEN2GENE` and `GEORISK_PHEN2GENE_PYTHON`. Without it the tool works as before. Only HPO term IDs
reach Phen2Gene, and it runs on your machine.

## Run
One click: run `./start.sh` (or double-click `GeneticRisk.desktop`; on first use right-click it and choose "Allow Launching"). It sets up a `.venv` on first run, starts the Gradio UI and opens it in your browser.
```
python app.py --serve         # web UI at http://127.0.0.1:8765
python gradio_app.py          # alternative Gradio UI at http://127.0.0.1:7860 (set GEORISK_USER / GEORISK_PASS for a login)
python app.py --history "..." # command line
```

## Notes
- All reference databases are stored locally; patient text stays on the machine.
- Scan pictures are sent to the Claude API only after a per-upload consent tick, and need `ANTHROPIC_API_KEY`. Remove names, IDs and dates first.
- `data/internal_db.csv` contains synthetic example rows. Replace with your own de-identified cohort.
- Accuracy benchmark: `python benchmark.py --n 300` (GA4GH Phenopacket Store). On independent published cases the true gene ranked 1st in about 15% and in the top 10 in about 41%.
