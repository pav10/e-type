#!/usr/bin/env python3
"""C2, d = 23: the BKZ-60 'survivors' K(zeta_8)#0, K(zeta_12)#0, K(zeta_12)#2 (x) J, J = K(zeta_28)#14, are killed by
moving the norm-8 vector of K(zeta_5)#1 (x) J, resp. K(zeta_5)#2 (x) J (results/c2_d23.jsonl, checked with integers there) along
U (x) 1, U an O_K-isometry between the E8-structures found by qfisom on [G, G(2J - 1)].
Every vector is written in V_E (x) V_J coordinates, checked to lie in HNF(P)/d of the target lattice, and its
norm is recomputed with v^T (G_E (x) G_J) v.  Writes results/c2_transfer_d23.jsonl."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
from etype.core import _kron
K = (6, 1); N, t = K; d = 23
bl = load("c2_blocks_d23.json")
E = {b["name"]: b for b in bl if b["kind"] == "E"}
Jb = [b for b in bl if b["kind"] == "J" and b["name"] == "K(zeta_28)#14"][0]; GJ, JJ = Jb["G"], Jb["J"]
def basis(GE, JE):
    n1, n2 = len(GE), len(GJ)
    P = -(_kron(JE, pari.matid(n2)) + _kron(pari.matid(n1), JJ) - t * pari.matid(n1 * n2)) * _kron(2 * JE - t * pari.matid(n1), pari.matid(n2))
    B = pari.mathnf(P); G0 = pari.mattranspose(B) * _kron(GE, GJ) * B / d ** 2
    return B, G0
PAIRS = [("K(zeta_5)#1", "K(zeta_8)#0"), ("K(zeta_5)#1", "K(zeta_12)#0"), ("K(zeta_5)#2", "K(zeta_12)#2")]
out = []
for src, tgt in PAIRS:
    rec = [json.loads(l) for l in open(os.path.join(RES, "c2_d23.jsonl")) if json.loads(l)["E"] == src and json.loads(l)["J"][0] == "K(zeta_28)#14"][0]
    assert rec["norm"] == 8
    B5, G05 = basis(E[src]["G"], E[src]["J"]); U0 = pari.qflllgram(G05, 1)
    x = pari.matrix(96, 1, rec["x"])
    assert (pari.mattranspose(x) * pari.mattranspose(U0) * G05 * U0 * x)[0, 0] == 8, "LLL basis differs from tensor_OK's"
    v5 = B5 * U0 * x / d
    if True:
        a, b = E[tgt], E[src]
        U = pari.qfisom([a["G"], a["G"] * (2 * a["J"] - 1)], [b["G"], b["G"] * (2 * b["J"] - 1)])   # U^T G_b U = G_a
        assert U != 0 and pari.mattranspose(U) * b["G"] * U == a["G"] and U * a["J"] == b["J"] * U
        v = _kron(U ** -1, pari.matid(24)) * v5
        Bt, _ = basis(a["G"], a["J"])
        y = pari.matsolve(Bt, d * v)
        assert all(pari.denominator(y[i, 0]) == 1 for i in range(96)), "not in the target lattice"
        Gt = [[int(e) for e in row] for row in (a["G"].sage() if False else [[a["G"][i, j] for j in range(8)] for i in range(8)])]
        n = (pari.mattranspose(v) * _kron(a["G"], GJ) * v)[0, 0]
        assert v != 0 and n == 8
        print("%s (x) K(zeta_28)#14: norm-8 vector, in the lattice  (via isometry with %s)" % (tgt, src))
        out.append({"d": d, "E": tgt, "J": "K(zeta_28)#14", "norm": 8, "via": "O_K-isometry with " + src,
                    "v": [str(v[k, 0]) for k in range(192)]})

with open(os.path.join(RES, "c2_transfer_d23.jsonl"), "w") as f:
    for r in out: f.write(json.dumps(r) + "\n")
