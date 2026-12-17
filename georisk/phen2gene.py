"""Optional second opinion from Phen2Gene (https://github.com/WGLab/Phen2Gene, MIT licence), run locally.

Phen2Gene is installed separately (its own folder, its own Python environment, 570 MB knowledge base). Nothing is sent
online: only HPO term IDs go to the local subprocess. If it is not installed, every function here quietly returns None.

Locations (override with environment variables):
    GEORISK_PHEN2GENE         folder of the cloned repo       default ~/tools/Phen2Gene
    GEORISK_PHEN2GENE_PYTHON  python.exe that can run it      default ~/tools/p2g_venv/Scripts/python.exe
"""
import functools
import json
import os
import subprocess
from pathlib import Path

HERE = Path(__file__).parent
_HOME = Path.home() / "tools"
REPO = Path(os.environ.get("GEORISK_PHEN2GENE", _HOME / "Phen2Gene"))
_PY = Path(os.environ.get("GEORISK_PHEN2GENE_PYTHON",
                          _HOME / "p2g_venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")))
RUNNER = HERE / "p2g_runner.py"


def available() -> bool:
    return _PY.exists() and (REPO / "phen2gene.py").exists() and (REPO / "lib" / "h2gpath.config").exists()


@functools.lru_cache(maxsize=64)
def _run(ids: tuple):
    try:
        p = subprocess.run([str(_PY), str(RUNNER), str(REPO)], input=json.dumps(list(ids)), capture_output=True,
                           text=True, timeout=120)
        if p.returncode != 0 or not p.stdout.strip():
            return None
        return json.loads(p.stdout.strip().splitlines()[-1])
    except Exception:
        return None


def rank(hpo_ids) -> list | None:
    """[[gene, score 0-1], ...] best first (top 100), or None when Phen2Gene is unavailable or fails."""
    if not hpo_ids or not available():
        return None
    return _run(tuple(sorted(hpo_ids)))
