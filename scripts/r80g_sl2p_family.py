#!/usr/bin/env python3
# (r80g: copy of scripts/sl2p_family.py writing results/r80g_sl2_<p>_*.json instead of results/sl2_<p>_*.json)
"""Scan the twist family of the SL2(p) lattice M (scripts/sl2p_build.py): L_a = (M, x B1 + y B2), a = x + y omega totally
positive in O_F, F = Q(sqrt p), up to totally positive units and rational scaling.  For each a: determinant, upper bounds
(BKZ; exact with 'exact') for min(L_a) and min(L_a^*), and the product, to be compared with the rank n (witness iff >= n).
usage: sl2p_family.py p Nmax [block] [exact] [class=k]   (class k of results/sl2_<p>_classes.json; default: the lattice M)"""
import sys, json, os, math, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari, bkz_shortest
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
p = int(sys.argv[1]); Nmax = int(sys.argv[2]); block = int(sys.argv[3]) if len(sys.argv) > 3 else 30
exact = "exact" in sys.argv
cls = next((int(a[6:]) for a in sys.argv if a.startswith("class=")), None)
D = json.load(open(R + "/results/r80g_sl2_%d_lattice.json" % p)); n = D["rank"]
if cls is not None: D = dict(json.load(open(R + "/results/r80g_sl2_%d_classes.json" % p))["classes"][cls - 1], rank=n)
B1 = pari.matrix(n, n, [c for r in D["B1"] for c in r]); B2 = pari.matrix(n, n, [c for r in D["B2"] for c in r])
sq = math.sqrt(p)
# fundamental unit
eps = None
for yy in range(1, 10**6):
    for s in (-4, 4):
        xx2 = p * yy * yy + s; xx = math.isqrt(xx2)
        if xx * xx == xx2: eps = (xx + yy * sq) / 2; break
    if eps: break
def elems():
    """a = x + y omega = (u + w sqrt p)/2 totally positive, primitive, 1/eps^2 <= a/a' < eps^2, N(a) <= Nmax."""
    out = []
    umax = int(2 * math.sqrt(Nmax) * eps) + 2
    for u in range(1, umax):
        for w in range(-int(u / sq), int(u / sq) + 1):
            if (u - w) % 2: continue
            N4 = u * u - p * w * w
            if N4 <= 0 or N4 % 4 or N4 // 4 > Nmax: continue
            a, ac = (u + w * sq) / 2, (u - w * sq) / 2
            if not (1 / eps**2 <= a / ac < eps**2 * (1 - 1e-12)): continue
            y = w; x = (u - w) // 2
            if math.gcd(x, y) != 1: continue
            out.append((N4 // 4, x, y, a / ac))
    return sorted(out)
def mn(G):
    if exact:
        return int(pari("(G)->my(U=qflllgram(G,1)); qfminim(U~*G*U)[2]")(G))
    return int(bkz_shortest(G, block=block)[0])
rows = []
print("%6s %5s %5s %7s  %-26s %6s %6s %9s" % ("N(a)", "x", "y", "a/a'", "det", "min", "min*", "product"), flush=True)
for N, x, y, t in elems():
    G = x * B1 + y * B2
    c = pari.content(G); G = G / c
    if any(int(G[i, i]) % 2 for i in range(n)): G = 2 * G
    Gi = G**-1; lev = pari.denominator(Gi); Gd = lev * Gi; cd = pari.content(Gd); Gd = Gd / cd
    if any(int(Gd[i, i]) % 2 for i in range(n)): Gd = 2 * Gd; cd = cd / 2
    m1 = mn(G); m2 = mn(Gd)
    prod = m1 * m2 * float(cd) / float(lev)
    det = pari.factor(pari.matdet(G))
    ds = " ".join("%s^%s" % (det[i, 0], det[i, 1]) for i in range(int(pari.matsize(det)[0]))) or "1"
    rows.append({"N": N, "x": x, "y": y, "t": t, "det": ds, "min": m1, "min_dual_scaled": m2, "dual_scale": [str(cd), str(lev)], "product": prod})
    print("%6d %5d %5d %7.3f  %-26s %6d %6d %9.3f %s" % (N, x, y, t, ds, m1, m2, prod, "<-- WITNESS?" if prod >= n - 1e-9 else ""), flush=True)
json.dump({"p": p, "rank": n, "block": block, "exact": exact, "rows": rows}, open(R + "/results/r80g_sl2_%d_family%s_N%d.json" % (p, "" if cls is None else "_class%d" % cls, Nmax), "w"), indent=0)
best = max(rows, key=lambda r: r["product"]); print("best product %.3f (need %d) at N(a) = %d" % (best["product"], n, best["N"]))
# rigorous bound on the whole real family: for s >= 1, product(t s) <= s^2 product(t)  (t = sqrt(a/a'), period eps^2 in t)
pts = sorted((math.sqrt(r["t"]), r["product"]) for r in rows); pts.append((pts[0][0] * eps**2, pts[0][1]))
def gap(P, Q, rr):
    return P * rr * rr if P * rr * rr <= Q else Q * rr * rr if Q * rr * rr <= P else rr * math.sqrt(P * Q)
bound = max(gap(P, Q, t2 / t1) for (t1, P), (t2, Q) in zip(pts, pts[1:]))
print("upper bound for min(L) min(L*) over the whole family (all real twists): %.2f  -> %s" % (bound, "no witness in this class" if bound < n else "not excluded between sample points"))
D2 = json.load(open(R + "/results/r80g_sl2_%d_family%s_N%d.json" % (p, "" if cls is None else "_class%d" % cls, Nmax))); D2["family_bound"] = bound
json.dump(D2, open(R + "/results/r80g_sl2_%d_family%s_N%d.json" % (p, "" if cls is None else "_class%d" % cls, Nmax), "w"), indent=0)
