#!/bin/bash
set -eu
cd "$(dirname "$0")/proofs"
for f in check_fixed.py check_seven.py check_u3.py check_17_bound.py check_17.py check_43.py; do python3 "$f"; done
