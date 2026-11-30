#!/bin/bash
# Build the Zenodo tarball from the live project and validate the payload offline.
# Deposit (sandbox/production) and publication are separate, explicit steps — never run here.
# The manuscript (sources and PDFs, paper/prb, the Letter in paper/) is not part of the deposit:
# from paper/ only the figure generator and the figures are included.  The lab notebook results/NOTES.md stays out as well.
set -e
V=0.2.0
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../../.." && pwd)
cd "$ROOT"
tar czf "$HERE/skinheat-v$V.tar.gz" \
  --exclude='*.pkl' --exclude='*.pkl.tmp' --exclude='*.log' --exclude='__pycache__' --exclude='*.egg-info' --exclude='*.bak' --exclude='.DS_Store' \
  --exclude='*cktest*' --exclude='*.tex' --exclude='results/NOTES.md' \
  LICENSE README.md Makefile pyproject.toml skinheat scripts tests results paper/make_figures.py paper/figures
ls -la "$HERE/skinheat-v$V.tar.gz"
cd "$HERE" && /opt/anaconda3/bin/zenodo-deposit --config submission.json --dry-run
