#!/usr/bin/env python3
"""Timing test: class group of the maximal real subfield K+ of Q(zeta_m), phi(m) = 84 (degree 42), PARI bnfinit
(GRH-conditional, not certified).  Run under `timeout 600`.  usage: r84lit_bnf_kplus.py m"""
import sys, time, cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10 ** 9)
m = int(sys.argv[1]); t = time.time()
pari("P = galoissubcyclo(%d, -1)" % m); assert int(pari("poldegree(P)")) == 42
pari("bnf = bnfinit(P, 1)")
print("m=%d: K+ degree 42, bnfinit %.1f s, class group %s, regulator %s" % (m, time.time() - t, pari("bnf.cyc"), pari("precision(bnf.reg, 19)")), flush=True)
pr = pari("idealprimedec(bnf, 3)")
print("  primes over 3:", [(int(pari("(p) -> p.e")(p)), int(pari("(p) -> p.f")(p))) for p in pr],
      "principal:", [all(int(c) == 0 for c in pari("(b, p) -> bnfisprincipal(b, p, 0)")(pari("bnf"), p)) for p in pr], "(%.1f s)" % (time.time() - t))
