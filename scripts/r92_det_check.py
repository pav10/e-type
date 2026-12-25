#!/usr/bin/env python3
"""Existence of even lattices of determinant p^46 (p = 5, 11, 13, discriminant group (Z/p)^46) in the class
X = M_a (+) M_b of 2.theta_4 with type E at 47 (PLAN 8.35).  Form B (x) S, S = [[A, B], [B, C]] / 47: the Gram matrix is
[[A/47 G_a, B/47 G_ab], [B/47 G_ab~, C/47 G_b]], det = ((AC - B^2)/47^2)^46 det G_a det G_b.  Searches small A, B, C.
usage: r92_det_check.py thname types"""
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
thname, tspec = sys.argv[1], sys.argv[2]
sys.argv = [sys.argv[0], thname, tspec, "20", "1"]
import r92_scanIso as SI
pari = SI.setup()
from r92_common import setmat, getmat
pari("Ga = Ca~ * Gt * Ca; Gb = Cb~ * Gt * Cb; Gab = Ca~ * Gt * Cb")
print("det G_a =", pari("factor(matdet(Ga))"), " det G_b =", pari("factor(matdet(Gb))"),
      " contents:", pari("content(Ga)"), pari("content(Gab)"), pari("content(Gb)"))
found = {}
for p in (5, 11, 13):
    for A, B, C in itertools.product(range(47, 47 * 12, 47), range(0, 200), range(1, 200)):
        if A * C - B * B != p: continue
        pari("GS = matconcat([%d * Ga, %d * Gab; %d * Gab~, %d * Gb]) / 47" % (A, B, B, C))
        if pari("denominator(GS)") != 1: continue
        even = all(int(pari("GS[%d, %d]" % (i, i))) % 2 == 0 for i in range(1, 93))
        d = pari("matdet(GS)")
        if d != p ** 46: continue
        sn = pari("matsnf(GS)")
        elem = all(int(x) in (1, p) for x in sn)
        print("p = %d: S = [[%d, %d], [%d, %d]]/47: integral, det = %d^46, even: %s, discriminant group (Z/%d)^46: %s" % (p, A, B, B, C, p, even, p, elem), flush=True)
        if even and elem: found[p] = [A, B, C]; break
print("found:", found)
