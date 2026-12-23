#!/usr/bin/env python3
"""Attack on the C2 survivors (BKZ-60 found nothing below 10):
  (1) O_K-isometry between their E8-structures (qfisom on [G, G(2J - t)], also against the conjugate structure);
  (2) J-side sections: every vector of E (x) J has tensor rank <= 4 = rank_{O_K} E and lies in E (x) Y for the
      saturated O_K-span Y of its J-components.  For Y = O_K y1 + O_K y2 with y1, y2 short vectors of J
      (Z-norm <= YB), E (x) Y has Z-rank 16: its exact minimum is computed (qfminim).  Norm <= 8 kills;
  (3) BKZ with block sizes 70, 80 on re-randomised bases.
usage: c2_attack.py d Ename Jname [YB]"""
import sys, os, json, time, random, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
d = int(sys.argv[1]); En = sys.argv[2]; Jn = sys.argv[3]; YB = int(sys.argv[4]) if len(sys.argv) > 4 else 12
K = ((d + 1) // 4, 1) if d % 4 == 3 else (d // 4, 0); N, t = K
bl = load("c2_blocks_d%d.json" % d)
E = [b for b in bl if b["kind"] == "E" and b["name"] == En][0]; Jb = [b for b in bl if b["kind"] == "J" and b["name"] == Jn][0]
GE, JE, GJ, JJ = E["G"], E["J"], Jb["G"], Jb["J"]
L, JL = tensor_OK(GE, JE, GJ, JJ, K)
assert len(L) == 96 and pari.matdet(L) == 1 and is_even(L)
print("%s (x) %s over Q(sqrt-%d): rank 96, even unimodular" % (En, Jn, d), flush=True)
out = {"d": d, "E": En, "J": Jn}
# (2) sections of J
t0 = time.time()
sv = pari.qfminim(GJ, YB, 10 ** 6, 2)[2]
vecs = [sv[:, i] for i in range(int(pari.matsize(sv)[1]))]
print("J: %d vectors (up to sign) of norm <= %d" % (len(vecs), YB), flush=True)
# O_K-lines: keep one representative per line O_K y (y ~ u y, units +-1 only for d > 4, so lines = {y, Jy, ...} spans)
def span(cols):
    M = pari.matconcat(cols); return pari.matrixqz(M, -2)
seen = set(); best = None; tested = 0
for i, j in itertools.combinations(range(len(vecs)), 2):
    Q = span([vecs[i], JJ * vecs[i], vecs[j], JJ * vecs[j]])
    if len(Q) != 4: continue
    GY = pari.mattranspose(Q) * GJ * Q
    key = str(pari.qfminim(GY, YB, 0, 2)[0]) + ":" + str(pari.matdet(GY))
    JY = Q ** -1 * JJ * Q
    hn = str(pari.mathnf(Q))
    if hn in seen: continue
    seen.add(hn)
    T, JT = tensor_OK(GE, JE, GY, JY, K)
    mn = int(minimum_exact(T)); tested += 1
    if best is None or mn < best[0]:
        best = (mn, int(pari.matdet(GY)))
        print("  section det %s: min(E (x) Y) = %d  (%d sections, %.0fs)" % (pari.matdet(GY), mn, tested, time.time() - t0), flush=True)
    if mn <= 8:
        break
print("J-side rank-2 sections: %d tested, smallest min(E (x) Y) = %s  (%.0fs)" % (tested, best, time.time() - t0), flush=True)
out["sections"] = {"tested": tested, "best": best}
if best and best[0] <= 8:
    out["verdict"] = "dead (section)"; print("DEAD by a rank-2 J-section", flush=True)
else:
    # (3) BKZ
    rng = random.Random(1)
    for blk in (70, 80):
        for k in range(2):
            U = pari.matid(96)
            if k:
                for _ in range(400):
                    a, b = rng.sample(range(96), 2); Em = pari.matid(96); Em[a, b] = rng.choice((-1, 1)); U = U * Em
            t1 = time.time(); nr = int(bkz_shortest(pari.mattranspose(U) * L * U, block=blk, target=8)[0])
            print("  BKZ-%d (basis %d): %d  (%.0fs)" % (blk, k, nr, time.time() - t1), flush=True)
            if nr <= 8: break
        if nr <= 8: break
    out["bkz"] = nr; out["verdict"] = "dead (BKZ)" if nr <= 8 else "survives"
print("VERDICT:", out["verdict"], flush=True)
with open(os.path.join(RES, "c2_attack_d%d_%s_%s.json" % (d, En.replace("(", "").replace(")", "").replace("#", "_"), Jn.replace("(", "").replace(")", "").replace("#", "_"))), "w") as f:
    json.dump(out, f)
