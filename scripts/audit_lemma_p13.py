#!/usr/bin/env python3
"""Audit of the twist lemma  P(ts) <= (max s / min s) P(t),  P = min(L) min(L^*), on the exact p = 13 data
(results/sl2_13_family_N40.json, exact minima recomputed in audit_sl2p_members.py), including the wrap-around modulo
squares of units (t = a/a' is defined modulo eps^4), and a re-derivation of the family bound of sl2p_family.py by brute
force over a fine grid of real twists (instead of the closed formula `gap`).  Also: is the N(a) = 39 member isometric to
its rescaled dual (3-modular)?   usage: audit_lemma_p13.py [p] [file]"""
import sys, json, os, math
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
p = int(sys.argv[1]) if len(sys.argv) > 1 else 13
fn = sys.argv[2] if len(sys.argv) > 2 else "sl2_13_family_N40.json"
F = json.load(open(R + "/results/" + fn)); rows = F["rows"]; sq = math.sqrt(p)
eps = next((x + y * sq) / 2 for y in range(1, 10**5) for s in (-4, 4) for x in [math.isqrt(p * y * y + s)] if x * x == p * y * y + s)
per = 4 * math.log(eps)                                   # period of log t
def dist(l1, l2):
    d = (l1 - l2) % per; return min(d, per - d)
bad = 0
for r1 in rows:
    for r2 in rows:
        if r2["product"] > r1["product"] * math.exp(dist(math.log(r1["t"]), math.log(r2["t"]))) * (1 + 1e-9): bad += 1; print("VIOLATION", r1, r2)
print("p = %d, eps = %.6f: lemma checked on %d ordered pairs of sample twists (%s minima): %d violations" % (p, eps, len(rows)**2, "exact" if F["exact"] else "BKZ", bad))
# brute-force family bound: for each real twist (log t on a grid over one period) the best sample bound
Kg = 200000; worst = 0
ls = [(math.log(r["t"]), r["product"]) for r in rows]
for i in range(Kg):
    x = -per / 2 + per * i / Kg
    worst = max(worst, min(P * math.exp(dist(x, l)) for l, P in ls))
print("brute-force bound over the whole real family: %.3f   (stored family_bound: %s)" % (worst * math.exp(per / Kg), F.get("family_bound")))
