"""Build a compact, gene-indexed extract from the 1.8 GB NeuroimaGene database.

    python build_neuroimagene.py

Keeps only associations that pass Benjamini-Hochberg significance in the 'all' set (all_BHpval < 0.05),
joined to gene symbol, imaging phenotype (NIDP), tissue, and z-score.
Output: data/neuroimagene/index.sqlite (indexed by gene symbol).
"""
import sqlite3
import sys
from pathlib import Path

D = Path(__file__).parent / "data" / "neuroimagene"
SRC, OUT = D / "NeuroimaGenefast.db", D / "index.sqlite"
if not SRC.exists():
    sys.exit("Download NeuroimaGenefast.db first (see README / zenodo record 10994978).")
OUT.unlink(missing_ok=True)
con = sqlite3.connect(f"file:{SRC.as_posix()}?mode=ro", uri=True)
out = sqlite3.connect(OUT)
out.execute("create table assoc(gene text, nidp text, modality text, atlas text, tissue text, zscore real, bh real)")
q = """
select g.gene_name, n.gwas_phenotype, s.modality, s.atlas, t.training_model, p.zscore, a.all_BHpval
from all_BHID a
join Parent p on p.mainID = a.mainID
join Genes g on g.geneID = p.geneID
join Nidp n on n.gwas_phenotypeID = p.gwas_phenotypeID
join Tissue t on t.training_modelID = p.training_modelID
join Subset s on s.subsetID = p.subsetID
where a.all_BHpval < 0.05
"""
n = 0
for row in con.execute(q):
    out.execute("insert into assoc values (?,?,?,?,?,?,?)", row)
    n += 1
    if n % 200000 == 0:
        print(n, "rows...")
out.execute("create index ix_gene on assoc(gene)")
out.commit()
print("done:", n, "significant gene-imaging associations ->", OUT)

