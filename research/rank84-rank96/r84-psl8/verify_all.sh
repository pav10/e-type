#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B compressions.py
python3 -B classify.py
python3 -B verify_k2.py
python3 -B verify_extensions.py
