#!/usr/bin/env python3
"""Twist family of the SL2(13) rank-72 lattice of scripts/sl2_13_cusp_build.py: L_a = (M, a0 B0 + a1 B1 + a2 B2),
a = a0 + a1 rho + a2 rho^2 totally positive in Z[rho], rho = zeta_7 + 1/zeta_7, up to squares of units and scaling.
Reports BKZ upper bounds for min(L_a) min(L_a^*) and a bound for the whole real two-parameter family:
product(t s) <= (max s / min s) product(t) for s in R_+^3.    usage: sl2_13c_family.py cmax [block] [nproc]"""
import sys, json, os, math, itertools, time
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
cmax = int(sys.argv[1]); block = int(sys.argv[2]) if len(sys.argv) > 2 else 30; nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 4
n = 72
rho = [2 * math.cos(2 * math.pi * j / 7) for j in (1, 2, 3)]
def emb(c): return [c[0] + c[1] * r + c[2] * r * r for r in rho]
def logv(e):
    l = [math.log(x) for x in e]; m = sum(l) / 3; return [x - m for x in l]
U1 = [2 * math.log(abs(r)) for r in rho]; U2 = [2 * math.log(abs(1 + r)) for r in rho]       # squares of the units rho, 1 + rho
def spread(d):
    best = 1e9
    for i in range(-3, 4):
        for j in range(-3, 4):
            v = [d[k] + i * U1[k] + j * U2[k] for k in range(3)]
            best = min(best, max(v) - min(v))
    return best
def work(c):
    from etype.core import pari, bkz_shortest
    D = json.load(open(R + "/results/sl2_13c_lattice.json"))
    B = [pari.matrix(n, n, [x for r in D[k] for x in r]) for k in ("B0", "B1", "B2")]
    G = c[0] * B[0] + c[1] * B[1] + c[2] * B[2]
    cc = pari.content(G); G = G / cc
    if any(int(G[i, i]) % 2 for i in range(n)): G = 2 * G
    Gi = G**-1; lev = pari.denominator(Gi); Gd = lev * Gi; cd = pari.content(Gd); Gd = Gd / cd
    if any(int(Gd[i, i]) % 2 for i in range(n)): Gd = 2 * Gd; cd = cd / 2
    m1 = int(bkz_shortest(G, block=block)[0]); m2 = int(bkz_shortest(Gd, block=block)[0])
    det = pari.factor(pari.matdet(G)); ds = " ".join("%s^%s" % (det[i, 0], det[i, 1]) for i in range(int(pari.matsize(det)[0]))) or "1"
    return {"a": list(c), "N": round(math.prod(emb(c))), "det": ds, "min": m1, "min_dual_scaled": m2, "product": m1 * m2 * float(cd) / float(lev), "log": logv(emb(c))}
if __name__ == "__main__":
    cands = []
    for c in itertools.product(range(-cmax, cmax + 1), repeat=3):
        if math.gcd(*c) != 1: continue
        e = emb(c)
        if min(e) <= 1e-9: continue
        l = logv(e)
        if any(spread([l[k] - o[k] for k in range(3)]) < 1e-6 for _, o in cands): continue
        cands.append((c, l))
    print("%d twists up to unit squares (coefficients <= %d)" % (len(cands), cmax), flush=True)
    with Pool(nproc) as P: rows = P.map(work, [c for c, _ in cands], chunksize=1)
    rows.sort(key=lambda r: r["N"])
    print("%-12s %8s %-24s %6s %6s %9s" % ("a", "N(a)", "det", "min", "min*", "product"))
    for r in rows: print("%-12s %8d %-24s %6d %6d %9.3f %s" % (" ".join(map(str, r["a"])), r["N"], r["det"], r["min"], r["min_dual_scaled"], r["product"], "<-- WITNESS?" if r["product"] >= n - 1e-9 else ""))
    # covering bound on the torus  {log-embeddings, sum 0} / <U1, U2>
    worst = 0; K = 60
    for i in range(K):
        for j in range(K):
            pt = [i / K * U1[k] + j / K * U2[k] for k in range(3)]
            worst = max(worst, min(r["product"] * math.exp(spread([pt[k] - r["log"][k] for k in range(3)])) for r in rows))
    cell = math.exp(max(spread([i * U1[k] / K + j * U2[k] / K for k in range(3)]) for i in (0, 1) for j in (0, 1)))   # all cell vertices
    best = max(rows, key=lambda r: r["product"])
    print("best product found %.3f at a = %s;  bound for the whole real family %.2f (grid %.2f x cell factor %.3f)" % (best["product"], best["a"], worst * cell, worst, cell))
    json.dump({"block": block, "rows": rows, "family_bound": worst * cell}, open(R + "/results/sl2_13c_family_c%d.json" % cmax, "w"), indent=0)
