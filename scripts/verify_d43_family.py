#!/usr/bin/env python3
"""Independent check of the family-level norm-8 certificates over Q(sqrt-43) (user-supplied, 21 Dec 2026).
For brick index i (raw order of results/bricks_d43_m4.json) with vectors a, b, and every Leech structure
P (raw order of results/leech_d43.json): find y, z in P of norm 4 with z = J y (mod 2), set x = (z - J y)/2,
build t = a (x) x + b (x) y in the O_K-tensor lattice exactly as tensor_OK does, and compute its norm."""
import sys, os, json, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from etype.search import *
from etype.core import _kron
K = (11, 1); N, t = K; D = disc(K)
CERT = {3: ([0,0,0,0,0,-1,0,0], [-1,1,0,0,0,0,0,0]), 4: ([0,-1,0,0,0,0,0,0], [0,0,0,0,0,-1,-1,0]),
        5: ([1,0,0,1,-1,0,0,0], [0,0,0,2,-1,0,-1,-2]), 17: ([0,1,-1,0,0,0,0,0], [-1,0,0,0,0,0,-1,-1]),
        19: ([0,0,0,0,-1,0,0,0], [1,-2,-1,2,-1,0,0,0]), 20: ([0,-1,0,0,0,0,0,0], [0,0,1,-1,-1,0,0,0]),
        26: ([0,0,0,-1,0,0,0,0], [0,0,0,0,-1,-1,-2,-1]), 27: ([-1,0,0,0,0,0,0,0], [2,-1,-2,1,-2,-1,1,-2])}
bricks = json.load(open(os.path.join(RES, "bricks_d43_m4.json")))
leech = load("leech_d43.json")
print("%d bricks in file, %d Leech structures" % (len(bricks), len(leech)), flush=True)
def h(G, J, u, v):                       # trace-form data -> (g, g') = (u^T G v, u^T G J v)
    u = pari.matrix(len(G), 1, u); v = pari.matrix(len(G), 1, v)
    return int((pari.mattranspose(u) * G * v)[0, 0]), int((pari.mattranspose(u) * G * J * v)[0, 0])
for i, (a, b) in CERT.items():
    G, J = pari(bricks[i]["G"]), pari(bricks[i]["J"])
    print("brick %2d: Zmin %d parity %s | (a,a),(a,Ja) = %s  (b,b),(b,Jb) = %s  (a,b),(a,Jb) = %s"
          % (i, bricks[i]["Zmin"], bricks[i]["parity"], h(G, J, a, a), h(G, J, b, b), h(G, J, a, b)), flush=True)
# a norm-4 pair (y, z) with z = J y mod 2 in every Leech structure
pairs = []
for li, P in enumerate(leech):
    G, J = P["G"], P["J"]
    V = short_vectors(G, 4).T
    Jn = np.array([[int(J[r, c]) for c in range(24)] for r in range(24)])
    mod2 = collections.defaultdict(list)
    for k, w in enumerate(V):
        mod2[tuple(w % 2)].append(k)
    found = None
    for w in V:
        for k in mod2.get(tuple((Jn @ w) % 2), []):
            found = (list(map(int, w)), list(map(int, V[k]))); break
        if found: break
    assert found, "no pair in Leech %d" % li
    pairs.append(found)
print("norm-4 pairs with z = Jy (mod 2) found in all %d Leech structures" % len(pairs), flush=True)
# exact tensor norms
bad = 0; norms = collections.Counter()
for i, (a, b) in CERT.items():
    A, JA = pari(bricks[i]["G"]), pari(bricks[i]["J"])
    for li, P in enumerate(leech):
        G, J = P["G"], P["J"]
        y, z = pairs[li]
        Jy = J * pari.matrix(24, 1, y)
        x = [(z[k] - int(Jy[k, 0])) // 2 for k in range(24)]
        assert all((z[k] - int(Jy[k, 0])) % 2 == 0 for k in range(24))
        Pm = -(_kron(JA, pari.matid(24)) + _kron(pari.matid(8), J) - t * pari.matid(192)) * _kron(2 * JA - t * pari.matid(8), pari.matid(24))
        tv = Pm * pari.matrix(192, 1, [p * q for p in a for q in x]) + Pm * pari.matrix(192, 1, [p * q for p in b for q in y])
        tv = tv / D
        B = pari.mathnf(Pm)
        c = pari.matsolve(B, tv * D)                     # coordinates in the HNF basis of the tensor lattice
        assert pari.denominator(c) == 1, "t not in the lattice"
        n = int((pari.mattranspose(tv) * _kron(A, G) * tv)[0, 0])
        norms[n] += 1
        if n > 8 or n == 0:
            bad += 1
    print("brick %2d done: norms so far %s" % (i, dict(norms)), flush=True)
print("RESULT: %d pairs, norm distribution %s, failures %d" % (sum(norms.values()), dict(norms), bad))
