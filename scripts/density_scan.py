#!/usr/bin/env python3
"""Hermite-constant scan for a non-E-type witness below rank 100 (PLAN 8.22).
A witness needs min(L) min(L*) >= n, hence max(gamma(L), gamma(L*)) >= sqrt(n).  For every record or family member,
gamma = 4 * delta^(2/n) (delta = centre density) is compared with sqrt(n); 'gain' is the factor by which the centre
density would have to grow to reach gamma = sqrt(n).
Sources: Nebe-Sloane table (as pasted by the user, last modified Feb 2012), Shioda's family y^2 = x^3 + 1 + t^(p+1)
(p = 5 mod 6; rank 2p-2, min (p+1)/3, det p^((p-5)/3)), Elkies' characteristic-2 family (rank 2q, q = 4^k,
min (q+2)/3, det q^((q-4)/3)), Chen arXiv:1110.1950 (dimensions 84-86).  Writes results/density_scan.json."""
import math, json, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
rows = []
def add(n, log2delta, name):
    g = 4 * 2 ** (2 * log2delta / n); r = g / math.sqrt(n)
    rows.append({"n": n, "name": name, "log2_centre_density": round(log2delta, 3), "gamma": round(g, 4), "sqrt_n": round(math.sqrt(n), 4),
                 "ratio": round(r, 4), "log2_density_gain_needed": round(n * math.log2(1 / r), 2) if r < 1 else 0.0})
l2 = math.log2
for n, d, nm in [(48, 24 * l2(3) - 24, "P48 (table)"), (54, 15.88, "Elkies MW54, char 3 (table)"), (56, 17.58, "MW56 (table)"), (64, 16 * l2(3), "Ne64 (table)"),
                 (72, 36, "Gamma72 (table)"), (80, 40.14, "MW80 (table)"), (128, 97.40, "MW128 (table)"),
                 (84, 37.006, "Chen analogous Craig A84"), (85, 35.83, "Chen (lower bound)"), (86, 37.33, "Chen (lower bound)")]:
    add(n, d, nm)
for p in (5, 11, 17, 23, 29, 41, 47, 53, 59):
    n = 2 * p - 2; add(n, (n / 2) * l2((p + 1) / 12) - ((p - 5) / 6) * l2(p), "Shioda j=0, p = %d: min %d, det %d^%d" % (p, (p + 1) // 3, p, (p - 5) // 3))
for q in (4, 16, 64):
    n = 2 * q; add(n, (n / 2) * l2((q + 2) / 12) - ((q - 4) / 6) * l2(q), "Elkies char 2, q = %d: min %d, det %d^%d" % (q, (q + 2) // 3, q, (q - 4) // 3))
rows.sort(key=lambda r: (r["n"], -r["ratio"]))
print("%4s %-46s %8s %8s %7s %s" % ("n", "lattice", "gamma", "sqrt n", "ratio", "log2 of density gain needed"))
for r in rows: print("%4d %-46s %8.3f %8.3f %7.3f %s" % (r["n"], r["name"], r["gamma"], r["sqrt_n"], r["ratio"], r["log2_density_gain_needed"]))
json.dump(rows, open(R + "/results/density_scan.json", "w"), indent=1)
