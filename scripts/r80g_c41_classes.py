#!/usr/bin/env python3
"""SL2(41)-lattices in the rational 80-dim representation 2 theta'_7 (theta'_7 faithful cuspidal of degree 40, rational,
indicator -1; End_G(V) = D, definite quaternion algebra; End_G(L0) has reduced discriminant 3, so D = D_{3,inf}).
Local types (scripts/r80g_iso_local.py c41): one at 2, 3, 5, 7; three at 41 (P0, E, P1).  For each local type at 41 the
genus is the set of locally isomorphic lattices; End is a maximal order (P0, P1; class number 1) or an Eichler order of
level 41 (E).  Classes are found by 2-neighbours (maximal G-sublattices X' with 2X < X' < X, MeatAxe) and told apart by
End_G(X) (number of units, determinant and short-vector counts of the reduced-norm form, invariant under similitude);
the walk stops when the Eichler mass  sum 1/|End(X)^x| = (3-1)(41+1)/24 (E), 1/12 (P) is reached.
For each class: unique invariant form (up to scale), det, BKZ-40 upper bounds for min X and min X^#.
Output <SCR>/c41_classes.json.   usage: r80g_c41_classes.py"""
import sys, os, json, subprocess, time
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentN/c41")
from r92_common import pari, setmat, getmat, SCR, setup_gens, commutant, R, bkz_vectors
D = json.load(open(SCR + "/c41.json")); T = json.load(open(SCR + "/c41_types.json"))
gens = D["gens"]; setup_gens(gens); setmat("Gf", D["G"]); n = len(D["G"]); t0 = time.time()
assert commutant(len(gens), n) == 4
pari("Gfi = Gf^-1")
pari("nform(Od) = matrix(#Od, #Od, i, j, trace(Od[i] * Gfi * Od[j]~ * Gf) / %d)" % (n // 2))   # = 2 nrd on the diagonal
tr = lambda A: [list(r) for r in zip(*A)]
js = lambda M: json.dumps(M).replace(" ", "")
def inv(Cn):
    pari("Od = gorder(%s); Nf = nform(Od); Nf = Nf / content(Nf) * 2 / qfminim(Nf, , , 2)[2] * qfminim(Nf, , , 2)[2]" % Cn)
    pari("Nf = nform(Od)")
    u = int(pari("#qfminim(Nf, 2, , 2)[3]")) * 2           # vectors of norm 2 = units (+-)
    c4 = int(pari("#qfminim(Nf, 6, , 2)[3]")) * 2
    return (u, c4, str(pari("matdet(Nf)")))
def subs2(Cn):
    pari("Cl = %s; Cli = Cl^-1" % Cn)
    g = [tr(getmat("Cli * g%d * Cl" % (i + 1))) for i in range(len(gens))]
    fi, fo = SCR + "/cl_in.g", SCR + "/cl_out.json"
    open(fi, "w").write('DATA := rec(gens := [%s], primes := [2], word_order := 41, out := "%s");\n' % (",".join(js(x) for x in g), fo))
    r = subprocess.run("gap -q -o 8g %s %s/gap/r80g_local.g < /dev/null 2>&1" % (fi, R), shell=True, capture_output=True, text=True).stdout
    assert "rror" not in r, r[-1500:]
    c = json.loads(open(fo).read().replace("\\\n", "").replace("\n", ""))[0]
    out = []
    for s in c["subs"]:
        setmat("Cs", tr(s["basis"])); out.append(str(pari("mathnf(Cl * Cs)")).replace("\n", ""))
    return out
res = []
targets = {0: Fr(1, 12), 1: Fr(2 * 42, 24), 2: Fr(1, 12)}
for k, t in enumerate(T["types"]["41"]):
    pari("C0 = %s" % (t["C"] if t["C"] != "C0" else "matid(%d)" % n))
    cls = [("C0", inv("C0"))]; todo = ["C0"]; cnt = 0
    mass = lambda: sum(Fr(1, c[1][0]) for c in cls)
    while todo and mass() < targets[k]:
        cur = todo.pop(0)
        for H in subs2(cur):
            cnt += 1; nm = "X%d_%d" % (k, cnt); pari("%s = %s" % (nm, H))
            iv = inv(nm)
            # similitude-invariant test only up to the invariants: compare with known classes
            if iv not in [c[1] for c in cls]:
                cls.append((nm, iv)); todo.append(nm)
                print("type %d: class %d %s  mass %s / %s (%.0fs)" % (k, len(cls), iv, mass(), targets[k], time.time() - t0), flush=True)
            if mass() >= targets[k]: break
    print("type %d at 41: %d classes, mass %s (target %s)%s" % (k, len(cls), mass(), targets[k], "" if mass() == targets[k] else " INCOMPLETE"), flush=True)
    for nm, iv in cls:
        pari("X = %s; Gx = X~ * Gf * X; Gx = Gx / content(Gx); Gi = Gx^-1; dd = denominator(Gi); Gd = Gi * dd" % nm)
        v = bkz_vectors(getmat("Gx"), block=40); vd = bkz_vectors(getmat("Gd"), block=40)
        md = Fr(vd[0][0], int(pari("dd")))
        rec = {"type41": k, "units": iv[0], "det": str(pari("factor(matdet(Gx))")), "min_ub": v[0][0], "dualmin_ub": str(md),
               "product_ub": float(v[0][0] * md), "G": getmat("Gx")}
        res.append(rec)
        print("   class %s: det %s  min <= %d  min* <= %s  product <= %.3f" % (iv, rec["det"], v[0][0], md, rec["product_ub"]), flush=True)
json.dump(res, open(SCR + "/c41_classes.json", "w"))
