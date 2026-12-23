#!/usr/bin/env python3
"""Q(sqrt-5), brick 3: write results/secX_d20_3.jsonl with explicit vectors for Leech 41 (BKZ-70 vector of
results/bkz_d20_3_41.json, converted to V_A (x) V_P coordinates) and Leech 16 (the same vector moved by
1 (x) U^-1, U an O_K-isometry Leech 16 -> Leech 41 found by qfisom).  Check with scripts/verify_secX.py."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
from etype.core import _kron
K = (5, 0); N, t = K; D = disc(K)
leech = load("leech_d20.json"); B = json.load(open(os.path.join(RES, "bricks_d20_m4.json")))[3]
A, JA = pari(B["G"]), pari(B["J"])
def Pm(J): return -(_kron(JA, pari.matid(24)) + _kron(pari.matid(8), J) - t * pari.matid(192)) * _kron(2 * JA - t * pari.matid(8), pari.matid(24))
P41, P16 = leech[41], leech[16]
Bm = pari.mathnf(Pm(P41["J"])); G0 = pari.mattranspose(Bm) * _kron(A, P41["G"]) * Bm / D ** 2
U0 = pari.qflllgram(G0, 1)                                   # tensor_OK basis = columns of Bm U0 / D
x = pari.matrix(96, 1, json.load(open(os.path.join(RES, "bkz_d20_3_41.json")))["x"])
v41 = Bm * U0 * x / D
U = pari.qfisom([P16["G"], P16["G"] * P16["J"]], [P41["G"], P41["G"] * P41["J"]])
assert U != 0 and pari.mattranspose(U) * P41["G"] * U == P16["G"] and U * P16["J"] == P41["J"] * U
v16 = _kron(pari.matid(8), U ** -1) * v41
out = []
for j, v, G in ((41, v41, P41["G"]), (16, v16, P16["G"])):
    n = int((pari.mattranspose(v) * _kron(A, G) * v)[0, 0]); print("Leech %d: norm %d" % (j, n))
    out.append({"brick": 3, "leech": j, "norm": n, "via": "BKZ-70" if j == 41 else "isometry Leech 16 -> 41",
                "v": [str(v[k, 0]) for k in range(192)]})
with open(os.path.join(RES, "secX_d20_3.jsonl"), "w") as f:
    for r in out: f.write(json.dumps(r) + "\n")
