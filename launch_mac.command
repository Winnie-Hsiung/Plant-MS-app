#!/bin/bash
# Double-click launcher for macOS (runs 100% locally on 127.0.0.1)
cd "$(dirname "$0")"

if [ -d ".venv" ]; then
  source .venv/bin/activate
fi

echo "Starting Plant MS/MS Metabolomics Local App..."
python3 app.py
