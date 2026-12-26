#!/usr/bin/env python3
"""Cyclic 2-subgroup eigenlattice test for the 31 mixed U3(3).2 rows (PLAN 8.49).

For x of order n = 2^k (3-regular) and d | n let X_d = L cap V_d (the Phi_d-part), rank r_d.  Then
  det X_d = 2^(s_d) 3^(a_d),  a_d = dimension of the Phi_d-part of x on the radical module L#/L (from the Brauer vector),
  the lattice sqrt(3) L# cap V_d has determinant 2^(s_d) 3^(r_d - a_d), both have minimum >= 16, so
  2^(s_d) 3^(min(a_d, r_d - a_d)) >= (16/gamma_(r_d))^(r_d);
  s_d <= c_d r_d with 2^(c_d) the denominator of the idempotent of Phi_d in Q[x] (2^k for d <= 2, 2n/d otherwise);
  if x^(n/2) is the inner involution t: s_n is one of the saved gluing exponents s, and with A = L^t (det_2 = 2^s)
  n = 4:  s_1 + s_2 = s + 2g,                      g <= min(r_1, r_2, s_1, s_2);
  n = 8:  s' + s_4 = s + 2g1, s_1 + s_2 = s' + 2g2, g1 <= min(r_4, r_1 + r_2, s', s_4), g2 <= min(r_1, r_2, s_1, s_2),
          s' <= 2 (r_1 + r_2)   (s' = 2-exponent of the fixed lattice of x^2).
Usage: python3 cyclic_test.py [--blichfeldt]   (reads ../extension/restriction-results.json and eigen.log; writes cyclic-results.json)
"""
import json, math, os
H = os.path.dirname(os.path.abspath(__file__))
ex = {1: 1, 2: 2 / 3 ** .5, 3: 2 ** (1 / 3), 4: 2 ** .5, 5: 8 ** .2, 6: (64 / 3) ** (1 / 6), 7: 64 ** (1 / 7), 8: 2}
import sys
# Cohn-Elkies, "New upper bounds on sphere packings I", Table 3: centre-density bounds (same table and rounding as
# scripts/aut_types.py: printed value + 1e-5); gamma_n <= 4 delta^(2/n).  Option --blichfeldt restores the old bound.
CE = {9: 0.05900, 10: 0.05804, 11: 0.05932, 12: 0.06279, 13: 0.06870, 14: 0.07750, 15: 0.08999, 16: 0.10738, 17: 0.13150,
      18: 0.16503, 19: 0.21202, 20: 0.27855, 21: 0.37389, 22: 0.51231, 23: 0.71601, 25: 1.48001, 26: 2.18614, 27: 3.28537,
      28: 5.02059, 29: 7.79782, 30: 12.30390, 31: 19.71397, 32: 32.06222, 33: 52.90924, 34: 88.55925, 35: 150.29783,
      36: 258.54994}
BLICH = "--blichfeldt" in sys.argv
def gam(n):
    if n in ex: return ex[n]
    if n == 24: return 4.0
    b = (2 / math.pi) * math.gamma(2 + n / 2) ** (2 / n) * 1.000001
    if BLICH or n not in CE: return b
    return min(b, 4 * (CE[n] + 1e-5) ** (2 / n) * 1.000001)
classes = {}
L = [l for l in open(os.path.join(H, "eigen.log")).read().splitlines() if l.strip()]
for i in range(0, len(L), 3):
    _, c, n, sq = L[i].split()
    classes[int(c)] = (int(n), [dict(map(tuple, e)) for e in json.loads(L[i + 1][4:])], [dict(map(tuple, e)) for e in json.loads(L[i + 2][3:])])
res = json.load(open(os.path.join(H, "..", "extension", "restriction-results.json")))
def need(r, a):
    """least s with 2^s 3^min(a, r-a) >= (16/gamma_r)^r (minus a float margin)."""
    if r == 0: return 0
    v = r * math.log2(16 / gam(r)) - min(a, r - a) * math.log2(3) - 1e-9
    return max(0, math.ceil(v))
def feasible(n, r, a, slist):
    k = n.bit_length() - 1
    cap = {d: (k if d <= 2 else (2 * n // d).bit_length() - 1) * r[d] for d in r}
    lo = {d: need(r[d], a[d]) for d in r}
    if any(a[d] < 0 or a[d] > r[d] for d in r): return False
    if any(lo[d] > cap[d] for d in r): return False
    if n == 2:   # outer involution: s_1 = s_2 <= min rank
        return max(lo[1], lo[2]) <= min(r[1], r[2])
    ok = False
    for s in slist:
        if not (lo[n] <= s <= cap[n]): continue
        if n == 4:
            for s1 in range(lo[1], cap[1] + 1):
                for g in range(0, min(r[1], r[2], s1) + 1):
                    s2 = s + 2 * g - s1
                    if lo[2] <= s2 <= cap[2] and g <= s2: ok = True
        if n == 8:
            for s4 in range(lo[4], cap[4] + 1):
                for g1 in range(0, min(r[4], r[1] + r[2], s4) + 1):
                    sp = s + 2 * g1 - s4
                    if sp < g1 or sp > 2 * (r[1] + r[2]): continue
                    for s1 in range(lo[1], cap[1] + 1):
                        for g2 in range(0, min(r[1], r[2], s1) + 1):
                            s2 = sp + 2 * g2 - s1
                            if lo[2] <= s2 <= cap[2] and g2 <= s2: ok = True
    return ok
out = []; tot = keep = 0; killers = {}
for row in res["mixed"]:
    mult = [0] * 16
    for labels, m in row["components"]:
        for i in labels: mult[i - 1] = m
    good = []
    for q in row["quotients"]:
        tot += 1; bad = None
        for c, (n, O, B) in sorted(classes.items()):
            r = {d: sum(m * e[d] for m, e in zip(mult, O)) for d in O[0]}
            a = {d: sum(m * e[d] for m, e in zip(q["extension"], B)) for d in B[0]}
            assert sum(r.values()) == 84 and sum(a.values()) == 42
            if not feasible(n, r, a, q["gluing_exponents"]): bad = c; break
        if bad is None: keep += 1; good.append(q["extension"])
        else: killers[bad] = killers.get(bad, 0) + 1
    out.append(dict(index=row["index"], components=row["components"], base_index=row["base_index"], quotients=good))
    print("row %3d: %2d of %2d radical vectors remain" % (row["index"], len(good), len(row["quotients"])))
print("radical vectors: %d -> %d; rows with a vector left: %d of %d; first failing class counts: %s" % (
    tot, keep, sum(1 for r in out if r["quotients"]), len(out), dict(sorted(killers.items()))))
json.dump(out, open(os.path.join(H, "cyclic-results-blichfeldt.json" if BLICH else "cyclic-results.json"), "w"), indent=1)
