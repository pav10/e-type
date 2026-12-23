#!/usr/bin/env python3
"""Kill  A (x)_{O_K} P  (rank 96; field from env D = 43, 20, 24, 19; default 43) through the rank-48 lattices  X (x) P,
X a saturated rank-2 O_K-section of the brick A (X (x) P is a sublattice of A (x) P).

1. Saturated sections X of A spanned by pairs of brick vectors of norm <= 2*HB, Hermitian det <= DMAX,
   deduplicated up to isometry (qfisom on the pair (Tr h, Tr(eta h))).
2. For every Leech structure in the list and every X (smallest det first): BKZ on X (x) P (rank 48),
   then, if nothing <= 8 is found and EXACT is set, Fincke-Pohst for norm <= 8.
3. A vector of norm <= 8 is mapped into A (x) P (rank 96, Gram of tensor_OK) and its norm recomputed there.
usage: brick_sections_kill.py brick leech_list(comma or a:b) [DMAX] [HB]"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from fractions import Fraction as F
from etype.search import *
from etype.certify import ok_basis
from etype.core import _kron
FIELDS = {43: (11, 1), 20: (5, 0), 24: (6, 0), 19: (5, 1)}
DD = int(os.environ.get("D", 43)); K = FIELDS[DD]; N, t = K; D = disc(K)
i = int(sys.argv[1])
arg = sys.argv[2]
LST = list(range(*map(int, arg.split(":")))) if ":" in arg else [int(x) for x in arg.split(",")]
DMAX = F(sys.argv[3]) if len(sys.argv) > 3 else F(6); HB = int(sys.argv[4]) if len(sys.argv) > 4 else 10
B = json.load(open(os.path.join(RES, "bricks_d%d_m4.json" % DD)))[i]
A, JA = pari(B["G"]), pari(B["J"])
def np_(M): return np.array([[int(M[r, c]) for c in range(len(M))] for r in range(len(M))], dtype=np.int64)
An, JAn = np_(A), np_(JA)
VA = short_vectors(A, 2 * HB).T
secs = []                                                    # (det, Q (8x4 Z-basis), GQ, JQ)
for k1 in range(len(VA)):
    for k2 in range(k1 + 1, len(VA)):
        a, b = VA[k1], VA[k2]
        M = pari.mattranspose(pari.matrix(4, 8, [int(e) for w in (a, JAn @ a, b, JAn @ b) for e in w]))
        if pari.matrank(M) < 4: continue
        Q = pari.matrixqz(M, -2)
        GQ = pari.mattranspose(Q) * A * Q
        det = F(str(pari.matdet(GQ)))                        # = (d dW)^2
        dW = F(int(round(float(det) ** 0.5)), D)              # det_Z = (d * dW)^2
        if dW > DMAX: continue
        JQ = pari.matsolve(Q, JA * Q)
        inv = (dW, tuple(int(pari.qfminim(GQ, 2 * h, 0)[0]) for h in range(4, HB + 1)))   # cheap isometry invariant
        if any(inv == s[4] and pari.qfisom([GQ, GQ * (2 * JQ - t)], [s[2], s[2] * (2 * s[3] - t)]) != 0 for s in secs):
            continue
        secs.append((dW, Q, GQ, JQ, inv))
secs.sort(key=lambda s: s[0])
print("brick %d: %d saturated rank-2 sections with det <= %s (from vectors of h <= %d); dets %s"
      % (i, len(secs), DMAX, HB, [str(s[0]) for s in secs]), flush=True)
leech = load("leech_d%d.json" % DD)
out = os.path.join(RES, "secX_d%d_%d.jsonl" % (DD, i))
EXACT = bool(os.environ.get("EXACT"))
for j in LST:
    t0 = time.time(); P = leech[j]; G, J = P["G"], P["J"]
    res = {"brick": i, "leech": j}
    for si, (dW, Q, GQ, JQ, _) in enumerate(secs):
        # X (x) P inside A (x) P: projection of (Q Z^4) (x) Z^24
        Pm = -(_kron(JA, pari.matid(24)) + _kron(pari.matid(8), J) - t * pari.matid(192)) * _kron(2 * JA - t * pari.matid(8), pari.matid(24))
        Bx = pari.mathnf(Pm * _kron(Q, pari.matid(24)))         # D * (X (x) P) in V_A (x) V_P coordinates
        Gx = pari.mattranspose(Bx) * _kron(A, G) * Bx / D ** 2
        assert len(Gx) == 48
        nr, x = bkz_shortest(Gx, block=30, target=8, input_coords=True)
        if nr > 8 and EXACT:
            r = pari.qfminim(Gx, 8, 1, 2)
            if int(r[0]) > 0:
                nr = int(r[1]); x = [int(r[2][k, 0]) for k in range(48)]
        if nr <= 8:
            v = Bx * pari.matrix(48, 1, x) / D                   # in V_A (x) V_P
            # membership in A (x)_{O_K} P and exact norm in the rank-96 lattice
            B96 = pari.mathnf(Pm)
            assert pari.denominator(pari.matsolve(B96, v * D)) == 1
            n = int((pari.mattranspose(v) * _kron(A, G) * v)[0, 0])
            if not 0 < n <= 8:
                print("   mismatch: rank-48 norm %s, x^T Gx x = %s, rank-96 norm %s" % (nr, int((pari.mattranspose(pari.matrix(48, 1, x)) * Gx * pari.matrix(48, 1, x))[0, 0]), n), flush=True); continue
            res.update(norm=n, section=si, det=str(dW), v=[str(v[k, 0]) for k in range(192)])
            break
    print("brick %d (x) Leech %d: %s  (%.0fs)" % (i, j, ("norm %d via section %d (det %s)" % (res["norm"], res["section"], res["det"])) if "norm" in res else "no kill", time.time() - t0), flush=True)
    with open(out, "a") as f: f.write(json.dumps(res) + "\n")
