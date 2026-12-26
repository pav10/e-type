#!/bin/sh
set -eu
cd "$(dirname "$0")"
bash verify_proofs.sh
for f in verify_screen84.py verify_two84.py verify_odd84.py verify24.py verify_ct3.py verify_local7.py verify_e6.py verify_h0.py verify_sl17.py verify_psl17.py verify_image.py verify13.py verify_odd.py verify_real17.py verify_real13.py verify_mix.py verify_Q.py; do
  python3 "$f"
done
