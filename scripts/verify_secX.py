#!/usr/bin/env python3
"""Independent check of results/secX_d43_<brick>.jsonl: for each record, rebuild A (x)_{O_K} P as in
tensor_OK (basis HNF(Pm)/D before LLL, 96 x 96 Gram G), express the saved vector v (in V_A (x) V_P coordinates)
in that basis, require integral coordinates, and recompute x^T G x with Python integers.
usage: verify_secX_d43.py brick [brick ...]"""
import sys, os, json, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
from etype.core import _kron
FIELDS = {43: (11, 1), 20: (5, 0), 24: (6, 0), 19: (5, 1)}
DD = int(os.environ.get("D", 43)); K = FIELDS[DD]; N, t = K; D = disc(K)
bricks = json.load(open(os.path.join(RES, "bricks_d%d_m4.json" % DD))); leech = load("leech_d%d.json" % DD)
for i in map(int, sys.argv[1:]):
    A, JA = pari(bricks[i]["G"]), pari(bricks[i]["J"])
    recs = {}
    for l in open(os.path.join(RES, "secX_d%d_%d.jsonl" % (DD, i))):
        r = json.loads(l); recs[r["leech"]] = r
    norms = collections.Counter(); bad = []
    for j in sorted(recs):
        r = recs.get(j)
        if r is None or "norm" not in r:
            bad.append((j, "no vector")); continue
        G2, J2 = leech[j]["G"], leech[j]["J"]
        Pm = -(_kron(JA, pari.matid(24)) + _kron(pari.matid(8), J2) - t * pari.matid(192)) * _kron(2 * JA - t * pari.matid(8), pari.matid(24))
        Bm = pari.mathnf(Pm)
        G0 = pari.mattranspose(Bm) * _kron(A, G2) * Bm / D ** 2
        U = pari.matid(96); G96 = G0                        # basis HNF(Pm)/D of A (x) P (tensor_OK LLL-reduces this one)
        assert pari.matdet(G96) == 1 and is_even(G96)
        ent = [pari(e) for e in r["v"]]
        if len(ent) == 1: ent = [ent[0][k] for k in range(192)]      # saved as one column vector
        v = pari.matrix(192, 1, ent)
        x = pari.matsolve(Bm * U, v * D)                     # columns of Bm U / D are the basis of A (x) P
        if pari.denominator(x) != 1 or Bm * U * x != v * D:
            bad.append((j, "not in lattice")); continue
        xs = [int(x[k, 0]) for k in range(96)]
        Gi = [[int(G96[a, b]) for b in range(96)] for a in range(96)]
        n = sum(xs[a] * Gi[a][b] * xs[b] for a in range(96) for b in range(96))
        norms[n] += 1
        if not 0 < n <= 8: bad.append((j, "norm %d" % n))
    print("D = %d brick %d: %d records (of %d Leech structures), norms %s, failures %s" % (DD, i, len(recs), len(leech), dict(norms), bad), flush=True)
