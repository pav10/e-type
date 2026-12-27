#!/bin/bash
# (Re)start the k0 / stage-1 background jobs that are not running (all resume from checkpoints or caches).
cd "$(dirname "$0")"
export K0TMP=/tmp/claude-0/s/163932664219/scratchpad; mkdir -p $K0TMP
run() { pgrep -f "$1" > /dev/null || { echo "start: $1"; nohup bash -c "$2" > /dev/null 2>&1 & } }
run "k0_exp8.py 0 1" "python3 -u k0_exp8.py 0 1 2 3 4 5 6 7 8 9 >> log_k0_exp8.txt 2>&1"
run "k0_exp8.py --t=" "python3 -u k0_exp8.py --t=2 0 1 2 3 4 5 6 7 8 9 >> log_k0_exp8_t2.txt 2>&1; python3 -u k0_exp8.py --t=4 --rho=3 --rmax=3 0 1 2 3 4 5 6 7 8 9 >> log_k0_exp8_t4.txt 2>&1; python3 -u k0_exp8.py --t=6 --rho=3 --rmax=3 0 1 2 3 4 5 6 7 8 9 >> log_k0_exp8_t6.txt 2>&1"
[ -f data_k0/exp4_r5.json ] && [ -f data_k0/exp4_r6.json ] || run "k0_exp4.py" "python3 -u k0_exp4.py $( [ -f data_k0/exp4_r5.json ] || echo 5 ) 6 >> log_k0_exp4_r56.txt 2>&1"
run "stage1_k2.py" "python3 -u stage1_k2.py --workers=1 2 4 1 5 3 >> log_stage1_k2.txt 2>&1"
[ -f data_complete/k6_c7.json ] || run "stage1_k6.py 7" "python3 -u stage1_k6.py 7 2 3 4 >> log_stage1_k6_c7.txt 2>&1"
