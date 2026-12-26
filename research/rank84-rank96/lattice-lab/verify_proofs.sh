#!/bin/bash
set -eu
cd "$(dirname "$0")/proofs"
for f in check_theta96.py check_two96.py check_three84.py check_primes84.py check_primes96.py check_nineteen.py check_fixed.py check_seven.py check_u3.py check_17_bound.py check_17.py check_43.py check_48.py; do python3 "$f"; done
