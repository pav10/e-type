#!/usr/bin/env python3
"""Export for c/ct40depth.c: the 128 independent minimal points Q_i (x, y as polynomials, coefficients as 12-bit ints
in PARI's basis of ffgen(2^12,'a)), and for k = 0..5 integer matrices N_k and moduli d_k such that, for the pairing
vector p = (<P, Q_i>)_i of P in L,  P in pi^k L*  <=>  N_k p == 0 mod d_k  (A_k = G Phi^-k G^-1 BB^T = N_k / d_k; the odd part of d_k
(an odd index [L : span Q_i]) is irrelevant since G Phi^-k has 2-power denominators: test N_k p == 0 mod 2^{v_2(d_k)}).
Writes results/mw128_ct40_export.txt."""
import sys, os, json, time, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
pari('read("%s/gp/mw128.gp")' % R)
src = open(os.path.join(R, "scripts", "mw128_ct32_depth.py")).read()
exec(src[src.index("NP, seed = 220, 0"):src.index('pari("ffi(n)')])
pari("ffint(c) = my(p = lift(c.pol)); if (type(p) != \"t_POL\", p = Pol(p, 'a)); sum(i = 0, 11, (polcoef(p, i, 'a) % 2) * 2^i)")
out = []
for i in range(1, 129):
    for which in ("QX", "QY"):
        d = int(pari("poldegree(%s[%d], 't)" % (which, i)))
        out.append(" ".join(str(int(pari("ffint(polcoef(%s[%d], %d, 't) + 0*g)" % (which, i, j)))) for j in range(d + 1)))
lines = ["%d" % len(out)] + ["%d %s" % (len(l.split()), l) for l in out]
for k in range(6):
    pari("A = G * PHI^(-%d) * Gi * BBt; dk = denominator(A); Nk = A * dk" % k)
    ek = int(pari("valuation(dk, 2)")); pari("mk = 2^%d" % ek)
    assert ek < 60
    lines.append("%d %d" % (k, ek))
    for r in range(1, 129):
        lines.append(" ".join(str(int(pari("Nk[%d, %d] %% mk" % (r, c)))) for c in range(1, 129)))
open(R + "/results/mw128_ct40_export.txt", "w").write("\n".join(lines) + "\n")
print("written")
