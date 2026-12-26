#!/usr/bin/env python3
"""Lemma G glue test for the 92 PSL2(7) characters (+ 12 chi_7), with the Hermite constant of each isotypic component
replaced by min(exact/Cohn-Elkies/Blichfeldt gamma_{nm}, Gamma_V * gamma_m) (PLAN 8.47).  Reads results/r84_psl27_local.json and
research/rank84-rank96/r84-nonisotypic/psl2-7/candidates.json.  Usage: python3 scripts/r84_psl27_gluetest.py"""
import json, math, os
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
R = json.load(open(os.path.join(H, "results", "r84_psl27_local.json")))
C = json.load(open(os.path.join(H, "research/rank84-rank96/r84-nonisotypic/psl2-7/candidates.json")))
def find(o):
    if isinstance(o, list) and o and all(isinstance(x, int) for x in o) and len(o) == 5: return [o]
    out = []
    for x in (o.values() if isinstance(o, dict) else o if isinstance(o, list) else []): out += find(x)
    return out
ex = {1: 1, 2: 2 / 3 ** .5, 3: 2 ** (1 / 3), 4: 2 ** .5, 5: 8 ** .2, 6: (64 / 3) ** (1 / 6), 7: 64 ** (1 / 7), 8: 2}
CE = {9: 0.05900, 10: 0.05804, 11: 0.05932, 12: 0.06279, 13: 0.06870, 14: 0.07750, 15: 0.08999, 16: 0.10738, 17: 0.13150,
      18: 0.16503, 19: 0.21202, 20: 0.27855, 21: 0.37389, 22: 0.51231, 23: 0.71601, 25: 1.48001, 26: 2.18614, 27: 3.28537,
      28: 5.02059, 29: 7.79782, 30: 12.30390, 31: 19.71397, 32: 32.06222, 33: 52.90924, 34: 88.55925, 35: 150.29783,
      36: 258.54994}   # Cohn-Elkies (math/0110009) Table 3, centre density; +1e-5 as in scripts/aut_types.py
def up(n):
    if n in ex: return ex[n]
    if n == 24: return 4.0
    b = (2 / math.pi) * math.gamma(2 + n / 2) ** (2 / n) * 1.000001
    return min(b, 4 * (CE[n] + 1e-5) ** (2 / n) * 1.000001) if n in CE else b
#           name   dim  168/chi(1)  mod2            mod3            mod7
comp = [("1", 1, 168, {"1": 1}, {"1": 1}, {"1": 1}),
        ("3+3b", 6, 56, {"3": 1, "3'": 1}, {"3": 1, "3'": 1}, {"3": 2}),
        ("6", 6, 28, {"3": 1, "3'": 1}, {"6": 1}, {"1": 1, "5": 1}),
        ("7", 7, 24, {"1": 1, "3": 1, "3'": 1}, {"7": 1}, {"7": 1}),
        ("8", 8, 21, {"8": 1}, {"1": 1, "7": 1}, {"3": 1, "5": 1})]
bdim = {"1": 1, "3": 3, "3'": 3, "5": 5, "6": 6, "7": 7, "8": 8}
Gam = {"6": R["chi6"]["Gamma"], "7": R["chi7"]["Gamma"], "8": R["chi8"]["Gamma"]}
def vp(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v
def test(mult, new):
    """True if excluded: some isotypic component U violates (16/B)^r <= |A|max * 3^floor(r/2)."""
    for i, (nm, n, idx, *red) in enumerate(comp):
        m = mult[i]
        if m == 0: continue
        r = n * m
        if r == 84: continue
        others = [j for j in range(5) if j != i and mult[j]]
        logA = 0.0
        for p, rd in zip((2, 3, 7), red):
            e = min(vp(idx, p), max(vp(comp[j][2], p) for j in others))
            c = 0
            for phi, mu in rd.items():
                oth = sum(mult[j] * comp[j][3 + (2, 3, 7).index(p)].get(phi, 0) for j in others)
                c += bdim[phi] * min(mu * m, oth)
            logA += e * c * math.log(p)
        B = up(r)
        if new and nm in Gam: B = min(B, Gam[nm] * up(m))
        if r * math.log(16 / B) > logA + (r // 2) * math.log(3) + 1e-6: return True
    return False
cands = sorted(set(tuple(x) for x in find(C)))
cands = [c for c in cands if c[0] + 6 * c[1] + 6 * c[2] + 7 * c[3] + 8 * c[4] == 84] + [(0, 0, 0, 12, 0)]
old = [c for c in cands if test(c, False)]; new = [c for c in cands if test(c, True)]
print("%d characters; excluded by Lemma G with exact/Cohn-Elkies/Blichfeldt: %d; with the block-weighted bound as well: %d" % (len(cands), len(old), len(new)))
for c in new: print("  excluded:", c, "(already by the plain bound)" if c in old else "(new)")
