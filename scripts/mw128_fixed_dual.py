#!/usr/bin/env python3
"""MW128: short vectors of L* inside sublattices fixed by automorphisms (a search for dual vectors of norm < 6).
For an automorphism s of E (given as a GP expression in P), its matrix T on the lattice basis is computed from the
pairings <s(Q_i), Q_k> of the 128 minimal generators (pair).  On L* (dual basis, Gram G^-1) s acts by
M = G T G^-1.  For a list of automorphisms (and signs), the common sublattice {w in L*: M w = sign * w} is computed and
its minimum found with qfminim (PARI), after LLL.
Usage: mw128_fixed_dual.py name 'expr1[;sign]' 'expr2[;sign]' ...   (expr uses P, e.g. 'aut_shift(P, z^5)')
Writes results/mw128_fixed_dual_<name>.json"""
import sys, os, json, time, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10 ** 9)
pari('read("%s/gp/mw128.gp")' % R)
src = open(R + "/scripts/mw128_ct32_depth.py").read()
exec(src[src.index("NP, seed = 220, 0"):src.index("# validate the gcd pairing")])
name = sys.argv[1]; specs = sys.argv[2:]
pari("Tof(f) = { my(U = matrix(128, 128)); for (i = 1, 128, my(P = f(PTS[ix[i]])); U[, i] = Gi * BBt * vector(128, k, pair(P, PTS[ix[k]]))~); U * BB }")
Ms = []; res = {"automorphisms": specs}
for sp in specs:
    ex, sg = (sp.split(";") + ["1"])[:2]
    pari("T = Tof(P -> %s)" % ex)
    assert int(pari("denominator(T) == 1 && mattranspose(T) * G * T == G")), "not an isometry: " + ex
    o = 1; pari("Tp = T")
    while not int(pari("Tp == matid(128)")) and o < 400: pari("Tp = Tp * T"); o += 1
    print(ex, "order", o, "sign", sg, flush=True)
    pari("M = G * T * Gi - (%s) * matid(128)" % sg); Ms.append(pari("M"))
pari("MM = matconcat(%s~)" % ("[" + ", ".join(str(m) for m in Ms) + "]") if len(Ms) > 1 else "MM = M")
pari("K = matkerint(MM)"); d = int(pari("#K")); res["dim"] = d; print("fixed sublattice of L*: dimension", d, flush=True)
if d:
    pari("Gf = mattranspose(K) * Gi * K; Dg = denominator(Gf); Gz = Gf * Dg; Ul = qflllgram(Gz); Gz = mattranspose(Ul) * Gz * Ul")
    dg = int(pari("Dg")); diag = sorted(int(pari("Gz[%d, %d]" % (i, i))) / dg for i in range(1, d + 1))
    res["denominator"] = dg; res["lll_diagonal_min"] = diag[0]; print("after LLL: smallest basis norms", diag[:6], flush=True)
    if d <= 48:
        t0 = time.time(); mn = pari("qfminim(Gz, , 1, 2)"); res["min"] = float(pari("%s[2]" % "qfminim(Gz, , 0, 2)")) / dg if False else None
        v = pari("my(q = qfminim(Gz, , 1)); q"); res["min"] = int(v[1]) / dg; res["count_min"] = int(v[0])
        print("minimum of the fixed sublattice of L*: %s (%d vectors) %.0fs" % (res["min"], res["count_min"], time.time() - t0), flush=True)
    else:   # decide whether a vector of norm < 6 exists (Fincke-Pohst below the bound, after BKZ-like deep LLL)
        t0 = time.time(); pari("Ul = qflllgram(Gz, 1); Gz = mattranspose(Ul) * Gz * Ul")
        v = pari("qfminim(Gz, 6 * Dg - 1, 2)"); res["vectors_below_6"] = int(v[0]); res["max_norm_found_below_6"] = int(v[1]) / dg if int(v[0]) else None
        print("vectors of norm < 6 in the fixed sublattice: %d (largest %s) %.0fs" % (res["vectors_below_6"], res["max_norm_found_below_6"], time.time() - t0), flush=True)
        if int(v[0]): res["example"] = [int(x) for x in pari("K * Ul * qfminim(Gz, 6 * Dg - 1, 2)[3][, 1]")]
json.dump(res, open(R + "/results/mw128_fixed_dual_%s.json" % name, "w"), indent=1)
