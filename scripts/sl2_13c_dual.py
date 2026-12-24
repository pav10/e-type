#!/usr/bin/env python3
"""Duality on the SL2(13)-lattice classes of results/sl2_13c_classes.json (PLAN 8.25): for each class N the class of
the dual lattice N^# (for B0) is found by the exact isomorphism test.  Since (N, a)^* = (N^#, 1/a), the twist family
of N^# consists of the duals of the twist family of N, so min(L) min(L^*) need be scanned on one class of each pair.
Output: results/sl2_13c_dual.json   {name: name of the dual class}"""
import sys, json, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sl2_13c_common import pari, R, n, setmat
t0 = time.time()
Cl = json.load(open(R + "/results/sl2_13c_classes.json"))
cls = [(g["type"], c) for g in Cl["genera"] for c in g["classes"]]
pari("hnfq(A) = my(d = denominator(A)); mathnf(d * A) / d")
# a totally positive element of norm 13 in Z[rho]
# totally positive generators of the three primes above 13 (root r of x^3+x^2-2x-1 mod 13 <-> rho = r mod q_r)
pari("""tp13(r) = { my(f = x^3 + x^2 - 2*x - 1, rt = polroots(f), a);
  forvec(c = vector(3, i, [-4, 4]), a = c[1] + c[2]*x + c[3]*x^2;
    if(polresultant(a, f) == 13 && vecmin(vector(3, k, real(subst(a, x, rt[k])))) > 0 && subst(a, x, r) % 13 == 0, return(c)));
  error("no generator"); }""")
pari("P13 = vector(3, k, my(c = tp13([7, 8, 10][k])); c[1] * matid(n) + c[2] * rho + c[3] * rho^2)")
pari("""isomF(C1, C2) = { \\\\ 0, or phi in D with phi C1 = s C2, s in F^*  (s = 2^m times a product of the generators above 13)
  my(dd = abs(matdet(C2) / matdet(C1)), nr, m, j, H, N, r, v, ph, C3);
  nr = sqrtnint(numerator(dd), 12) / sqrtnint(denominator(dd), 12); if(nr^12 != dd, return(0));
  m = -floor(valuation(nr, 2) / 6); j = -floor(valuation(nr, 13) / 2);
  nr = nr * 2^(6*m) * 13^(2*j); if(denominator(nr) != 1, return(0));
  forvec(e = vector(3, i, [-2, 3]), if(e[1] + e[2] + e[3] != j, next);
    C3 = 2^m * P13[1]^e[1] * P13[2]^e[2] * P13[3]^e[3] * C2;
    H = ghom(C1, C3); N = nform(H);
    r = qfminim(N, floor(3.9 * nr^(1/3)), , 2)[3];
    for(k = 1, #r, v = r[,k]; if(qfeval(N, v) < 3 * nr^(1/3) - 1e-9, next);
      ph = sum(i = 1, 12, v[i] * H[i]);
      if(abs(matdet(ph)) == nr^12, if(hnfq(ph * C1) != hnfq(C3), error("isom")); return(ph))));
  0; }""")
for i, (t, c) in enumerate(cls): setmat("K%d" % i, c["basis"])
dual = {}
for i, (t, c) in enumerate(cls):
    pari("Cd = B0i * (K%d^-1)~" % i)
    sw = t.translate(str.maketrans("AB", "BA")); found = []
    for j in range(len(cls)):                                   # the dual has type A <-> B, E <-> E (checked by the search succeeding)
        if cls[j][0] == sw and cls[j][1]["theta_End"] == c["theta_End"] and cls[j][1]["name"] not in dual.values() and pari("isomF(K%d, Cd) != 0" % j):
            found.append(cls[j][1]["name"]); break
    assert len(found) == 1, (c["name"], found)
    dual[c["name"]] = found[0]
    print("%-10s (type %s)  dual: %-10s (%.0f s)" % (c["name"], t, found[0], time.time() - t0), flush=True)
assert all(dual[dual[k]] == k for k in dual)
json.dump(dual, open(R + "/results/sl2_13c_dual.json", "w"), indent=0)
print("self-dual classes:", [k for k in dual if dual[k] == k])
