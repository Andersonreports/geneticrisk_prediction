#!/usr/bin/env bash
# One-click launcher: sets up a local Python environment on first run, starts the
# Gradio interface and opens it in the default browser. Close this window (or Ctrl+C) to stop.
set -e
cd "$(dirname "$(readlink -f "$0")")"

if [ ! -x .venv/bin/python ]; then
  echo "First run: creating Python environment..."
  python3 -m venv .venv
fi
if ! .venv/bin/python -c "import gradio" 2>/dev/null; then
  echo "Installing requirements (first run only)..."
  .venv/bin/pip install -q -r requirements.txt
fi
if [ ! -d data/hpo ]; then
  echo "Note: reference data missing - run '.venv/bin/python fetch_data.py' and 'fetch_evidence.py' for full results."
fi

export GEORISK_OPEN=1
echo "Starting Genetic Risk Predictor at http://127.0.0.1:${GEORISK_PORT:-7860} ..."
exec .venv/bin/python gradio_app.py
