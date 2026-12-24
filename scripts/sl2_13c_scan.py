#!/usr/bin/env python3
"""Twist families of the SL2(13)-lattice classes of results/sl2_13c_classes.json (PLAN 8.25).
For the class with basis C:  L_a = (C, C~ (a0 B0 + a1 B1 + a2 B2) C),  a = a0 + a1 rho + a2 rho^2 totally positive,
up to squares of units and scaling (the same sample of twists as scripts/sl2_13c_family.py).  BKZ upper bounds for
min(L_a) min(L_a^*), and the bound  product(t s) <= (max s / min s) product(t)  for the whole real family.
usage: sl2_13c_scan.py cmax block nproc name1 [name2 ...]      (names as in the classes file, or 'all')
Output: results/sl2_13c_scanv_<name>.json (with the hermitian norms alpha, beta of the vectors found, for scripts/sl2_13c_pool.py)"""
import sys, json, os, math, itertools, time
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
n = 72
rho = [2 * math.cos(2 * math.pi * j / 7) for j in (1, 2, 3)]
def emb(c): return [c[0] + c[1] * r + c[2] * r * r for r in rho]
def logv(e):
    l = [math.log(x) for x in e]; m = sum(l) / 3; return [x - m for x in l]
U1 = [2 * math.log(abs(r)) for r in rho]; U2 = [2 * math.log(abs(1 + r)) for r in rho]
def spread(d):
    best = 1e9
    for i in range(-3, 4):
        for j in range(-3, 4):
            v = [d[k] + i * U1[k] + j * U2[k] for k in range(3)]
            best = min(best, max(v) - min(v))
    return best
def twists(cmax):
    cands = []
    for c in itertools.product(range(-cmax, cmax + 1), repeat=3):
        if math.gcd(*c) != 1: continue
        e = emb(c)
        if min(e) <= 1e-9: continue
        l = logv(e)
        if any(spread([l[k] - o[k] for k in range(3)]) < 1e-6 for _, o in cands): continue
        cands.append((c, l))
    return [c for c, _ in cands]
def grams(name):
    """the three Gram matrices of the class, LLL-reduced for B0 (cached)"""
    f = R + "/results/sl2_13c_grams_%s.json" % name
    if os.path.exists(f): return json.load(open(f))
    from etype.core import pari
    D = json.load(open(R + "/results/sl2_13c_lattice.json"))
    Cl = json.load(open(R + "/results/sl2_13c_classes.json"))
    C = next(c["basis"] for g in Cl["genera"] for c in g["classes"] if c["name"] == name)
    C = pari.matrix(n, n, [x for r in C for x in r]); Ct = pari.mattranspose(C)
    B = [Ct * pari.matrix(n, n, [x for r in D[k] for x in r]) * C for k in ("B0", "B1", "B2")]
    U = pari.qflllgram(B[0], 1); Ut = pari.mattranspose(U)
    out = [[[int(x) for x in r] for r in pari.Vec(pari.mattranspose(Ut * b * U))] for b in B]
    json.dump(out, open(f, "w")); return out
def pair(G, c):
    """primitive even forms of L and of L^* and the factor f with min(L) min(L^*) = m1 m2 f"""
    from etype.core import pari
    B = [pari.matrix(n, n, [x for r in g for x in r]) for g in G]
    Gm = c[0] * B[0] + c[1] * B[1] + c[2] * B[2]
    Gm = Gm / pari.content(Gm)
    if any(int(Gm[i, i]) % 2 for i in range(n)): Gm = 2 * Gm
    Gi = Gm**-1; lev = pari.denominator(Gi); Gd = lev * Gi; cd = pari.content(Gd); Gd = Gd / cd
    if any(int(Gd[i, i]) % 2 for i in range(n)): Gd = 2 * Gd; cd = cd / 2
    return Gm, Gd, float(cd) / float(lev)
def work(arg):
    name, c, block = arg
    from etype.core import pari, bkz_shortest
    G = grams(name); Gm, Gd, f = pair(G, c)
    m1, x1 = bkz_shortest(Gm, block=block, input_coords=True); m2, x2 = bkz_shortest(Gd, block=block, input_coords=True); m1, m2 = int(m1), int(m2)
    # hermitian norms: alpha = h(v, v) for v in N, beta = h(w, w) for w in N^# (dual for B0), as (Tr, Tr rho, Tr rho^2)
    B = [pari.matrix(n, n, [x for r in g for x in r]) for g in G]; B0i = B[0]**-1
    v = pari.matrix(n, 1, x1); w = B0i * pari.matrix(n, 1, x2)
    al = [str((pari.mattranspose(v) * b * v)[0, 0]) for b in B]; be = [str((pari.mattranspose(w) * b * w)[0, 0]) for b in B]
    det = pari.factor(pari.matdet(Gm)); ds = " ".join("%s^%s" % (det[i, 0], det[i, 1]) for i in range(int(pari.matsize(det)[0]))) or "1"
    return {"a": list(c), "N": round(math.prod(emb(c))), "det": ds, "min": m1, "min_dual_scaled": m2, "factor": f, "product": m1 * m2 * f, "log": logv(emb(c)),
            "alpha": al, "beta": be}
def family_bound(rows, K=60):
    worst = 0
    for i in range(K):
        for j in range(K):
            pt = [i / K * U1[k] + j / K * U2[k] for k in range(3)]
            worst = max(worst, min(r["product"] * math.exp(spread([pt[k] - r["log"][k] for k in range(3)])) for r in rows))
    return worst * math.exp(spread([U1[k] / K + U2[k] / K for k in range(3)]))
if __name__ == "__main__":
    cmax, block, nproc = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); names = sys.argv[4:]
    if names == ["all"]:
        names = [c["name"] for g in json.load(open(R + "/results/sl2_13c_classes.json"))["genera"] for c in g["classes"]]
    tw = twists(cmax)
    for name in names:
        out = R + "/results/sl2_13c_scanv_%s.json" % name
        if os.path.exists(out): continue
        t0 = time.time(); grams(name)
        with Pool(nproc) as P: rows = P.map(work, [(name, c, block) for c in tw], chunksize=1)
        rows.sort(key=lambda r: -r["product"])
        fb = family_bound(rows)
        json.dump({"name": name, "block": block, "cmax": cmax, "rows": rows, "best": rows[0]["product"], "family_bound": fb}, open(out, "w"), indent=0)
        print("%-10s %d twists: best product %.3f at a = %s (min %d, dual %d, det %s); above 40: %d; bound for the real family %.2f  (%.0f s)"
              % (name, len(rows), rows[0]["product"], rows[0]["a"], rows[0]["min"], rows[0]["min_dual_scaled"], rows[0]["det"], sum(r["product"] > 40 for r in rows), fb, time.time() - t0), flush=True)
