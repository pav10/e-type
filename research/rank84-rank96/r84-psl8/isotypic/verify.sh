#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
python_command=${1:-python3}
scratch_dir=$(mktemp -d)
trap 'rm -rf -- "$scratch_dir"' EXIT

"$python_command" -B walsh.py
"$python_command" -B verify_ct.py > "$scratch_dir/deep.in"
cmp deep.in "$scratch_dir/deep.in"
g++ -O3 -std=c++17 deep.cpp -o "$scratch_dir/deep"
"$scratch_dir/deep" < "$scratch_dir/deep.in"
"$python_command" -B verify_pure8.py
