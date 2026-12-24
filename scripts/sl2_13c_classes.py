#!/usr/bin/env python3
"""All isomorphism classes of SL2(13)-lattices in the rank-72 representation W of scripts/sl2_13_cusp_build.py
(cuspidal character of degree 12; D = End_G(W) definite quaternion algebra over F = Q(zeta_7)^+).   PLAN 8.25.

Local structure (computed with the MeatAxe, gap/sl2_13c_local.g, and checked here):
  2, 3 : M/pM = X^2, X simple with End = F_8, F_27    -> all local lattices are M x, x in D_p^*.
  7    : D ramified; M has a unique maximal sublattice -> all local lattices are M P^k.
  13 = q8 q7 q10 (roots of x^3+x^2-2x-1 mod 13):  at q8 the reduction is simple (dimension 12);
         at q7 (factors of dimension 2, 10) and q10 (4, 8) the local lattices are L (x) N1 + L' (x) N2 with
         13 N1 <= N2 <= N1 lattices in Q_13^2: three local isomorphism types, named by the head of the lattice:
         'B' (N2 = N1: two copies of the big factor), 'A' (N2 = 13 N1: two copies of the small factor), 'E' (index 13).
So there are 9 genera (type at q7, type at q10); End is a maximal order for types A, B and an Eichler order of level q
for type E.  Classes in a genus = one-sided ideal classes of End; they are found by neighbours at 2 with an exact
isomorphism test (an element phi of Hom_G(N, N') with phi N = N'), and the list is closed by Eichler's mass formula
  sum 1/[End^* : O_F^*] = 2^(1-3) |zeta_F(-1)| (7 - 1) prod_{q | level} (13 + 1) = 14^e / 14,   [End^* : O_F^*] = |End^1| / 2.
Output: results/sl2_13c_classes.json (basis matrices in M-coordinates, columns)."""
import sys, json, os, subprocess, itertools, time
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sl2_13c_common import pari, R, DATA, n, setmat, getmat
SCR = os.environ.get("SL2_13C_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentA"); t0 = time.time()
CUNIT = 3.9    # sup over totally positive g of  min_u Tr(g u^2) / N(g)^(1/3)  is 3.8202 for F = Q(zeta_7)^+ (grid computation)
tr = lambda A: [list(r) for r in zip(*A)]
js = lambda M: json.dumps(M).replace(" ", "")
pari("hnfq(A) = my(d = denominator(A)); mathnf(d * A) / d")
pari("lint(A, B) = my(X = hnfq(matconcat([(A^-1)~, (B^-1)~]))); hnfq((X^-1)~)")          # intersection of two full lattices
pari("""idem13(r) = { my(rt = [7, 8, 10], E = matid(n));
  foreach(rt, s, if(s != r, E = E * (rho - s) * lift(Mod(1, 13) / (r - s)))); E; }""")   # = e_r mod 13 (integral polynomial in rho)
pari("scale13(C, r) = mathnf(matconcat([(matid(n) - idem13(r)) * C, 13 * C]))")         # C with the r-component multiplied by 13
def local(Cname, primes):
    """MeatAxe data of the lattice with basis Cname (GP variable): list of components with sublattice bases as GP strings"""
    pari("Cl = %s; Cli = Cl^-1" % Cname)
    g = [tr(getmat("Cli * %s * Cl" % X)) for X in ("S", "T", "rho")]
    fi, fo = SCR + "/loc_in.g", SCR + "/loc_out.json"
    open(fi, "w").write('DATA := rec(gens := [%s,%s], rho := %s, primes := %s, out := "%s");\n' % (js(g[0]), js(g[1]), js(g[2]), primes, fo))
    r = subprocess.run("gap -q %s %s/gap/sl2_13c_local.g < /dev/null 2>&1" % (fi, R), shell=True, capture_output=True, text=True).stdout
    assert "rror" not in r, r[-2000:]
    out = json.loads(open(fo).read().replace("\\\n", "").replace("\n", ""))
    for c in out:
        for s in c["subs"]:
            setmat("Csub", tr(s["basis"])); s["C"] = str(pari("mathnf(Cl * Csub)")).replace("\n", ""); del s["basis"]
    return out
def typ(comp):
    dims = sorted(f[0] for f in comp["factors"]); cod = sorted(set(s["codim"] for s in comp["subs"]))
    if len(dims) == 1: return "S"
    return "E" if len(cod) == 2 else ("A" if cod == [dims[0]] else "B")
# ---------------------------------------------------------------- the lattice M
pari("C0 = matid(n)")
L0 = local("C0", [2, 3, 7, 13])
print("local structure of M (prime, root, dimension, [dim, splitting degree, multiplicity], number of maximal submodules, codimensions):")
for c in L0: print("  ", c["p"], c["root"], c["dim"], c["factors"], len(c["subs"]), sorted(set(s["codim"] for s in c["subs"])), flush=True)
assert [len(c["subs"]) for c in L0] == [9, 28, 1, 14, 14, 14]
comp = {c["root"]: c for c in L0 if c["p"] == 13}
assert typ(comp[7]) == "B" and typ(comp[10]) == "B" and typ(comp[8]) == "S", "M is expected of type (B, B)"
pari("Od = gorder(C0); dsc = matdet(matrix(12, 12, i, j, trace(Od[i] * Od[j]) / 12))")
print("End_G(M): discriminant of the reduced trace form over Z:", pari("factor(dsc)"), " (maximal order of the algebra ramified at 7: 7^10)", flush=True)
assert pari("abs(dsc) == 7^10")
# at 7: the unique maximal sublattice M1 is M P; check M1 = pi M for an element pi of End(M)
c7 = [c for c in L0 if c["p"] == 7][0]; assert len(c7["subs"]) == 1 and c7["subs"][0]["codim"] == 12
# ---------------------------------------------------------------- the three local types at q7 and q10
rep = {}
for r in (7, 10):
    subs = comp[r]["subs"]; assert len(subs) == 14
    pari("E1 = %s; E2 = %s" % (subs[0]["C"], subs[1]["C"]))
    pari("Rr%d = lint(E1, E2); Er%d = E1" % (r, r))
    assert all(pari("lint(E1, %s) == Rr%d" % (s["C"], r)) for s in subs[1:]), "radical"
    LR = {c["root"]: c for c in local("Rr%d" % r, [13])}
    assert typ(LR[r]) == "A" and len(LR[r]["subs"]) == 14, "the radical must have head A^2 (exponent k = 1)"
    pari("R2 = lint(%s, %s)" % (LR[r]["subs"][0]["C"], LR[r]["subs"][1]["C"]))
    assert pari("R2 == scale13(C0, %d)" % r), "rad(rad) must be 13 M at this prime"
    LE = {c["root"]: c for c in local("Er%d" % r, [13])}
    assert typ(LE[r]) == "E" and len(LE[r]["subs"]) == 2
    print("q%d: radical series checked: M (head B^2, 14 maximal sublattices of type E) > rad (head A^2) > 13 M;  type E has 2 maximal sublattices" % r, flush=True)
    rep[r] = {"B": "C0", "A": "Rr%d" % r, "E": "Er%d" % r}
# ---------------------------------------------------------------- isomorphism test and neighbours
pari("""isom(C1, C2) = { \\\\ 0, or phi in D with phi C1 = C2 * (power of 2)
  my(nu = sqrtn(abs(matdet(C2) / matdet(C1)), 12), nr, m, H, N, r, v, ph, bd);
  nr = bestappr(nu, 10^6); if(abs(nu - nr) > 1e-9, error("index is not a 12th power"));
  m = -floor(valuation(nr, 2) / 6); nr = nr * 2^(6*m); if(denominator(nr) != 1, error("index"));
  H = ghom(C1, 2^m * C2); N = nform(H); bd = floor(%s * nr^(1/3));
  r = qfminim(N, bd, , 2)[3];
  for(k = 1, #r, v = r[,k]; if(qfeval(N, v) < 3 * nr^(1/3) - 1e-9, next);
    ph = sum(i = 1, 12, v[i] * H[i]);
    if(abs(matdet(ph)) == nr^12, if(hnfq(ph * C1) != hnfq(2^m * C2), error("isom")); return(ph)));
  0; }""" % CUNIT)
pari("""ginfo(C) = { my(Od = gorder(C), N = nform(Od), r = qfminim(N, 7, , 2)[3], tf = matrix(12, 12, i, j, trace(Od[i] * Od[j]) / 12));
  [vector(7, k, 2 * #select(v -> qfeval(N, v) == k, Vec(r))), abs(matdet(tf))]; }""")
pari("""nbrs2(C) = { \\\\ the 9 lattices phi C + 2 C, phi in End(C) of rank 1 in End/2 = M_2(F_8)
  my(Od = gorder(C), Ci = C^-1, Om = vector(12, i, Mod(Ci * Od[i] * C, 2)), L = List(), ph, H, c);
  forvec(c = vector(12, i, [0, 1]), if(c == vector(12), next);
    ph = sum(i = 1, 12, c[i] * Om[i]);
    if(matrank(ph) != 36, next);
    H = mathnf(C * mathnfmodid(lift(ph), 2));
    if(!#select(x -> x == H, Vec(L)), listput(L, H); if(#L == 9, break)));
  Vec(L); }""")
genera = []
for t7, t10 in itertools.product("BAE", repeat=2):
    nm = "G_%s%s" % (t7, t10)
    pari("%s = lint(%s, %s)" % (nm, rep[7][t7], rep[10][t10]))
    lc = {c["root"]: c for c in local(nm, [13])}
    assert (typ(lc[7]), typ(lc[10]), typ(lc[8])) == (t7, t10, "S"), "type"
    e = (t7 == "E") + (t10 == "E"); target = Fraction(14**e, 14)
    inf = pari("ginfo(%s)" % nm); assert int(inf[1]) == 7**10 * 13**(2 * e), "discriminant of End"
    classes = [{"name": nm, "units1": int(inf[0][2]), "theta": [int(x) for x in inf[0]]}]
    mass = lambda: sum(Fraction(2, c["units1"]) for c in classes)
    todo = [nm]; tested = 0
    print("genus (%s, %s): End has discriminant 7^10 13^%d, mass %s; first class |End^1| = %d (%.0f s)" % (t7, t10, 2 * e, target, classes[0]["units1"], time.time() - t0), flush=True)
    while todo and mass() < target:
        cur = todo.pop(0)
        pari("NB = nbrs2(%s)" % cur); assert int(pari("#NB")) == 9
        for k in range(1, 10):
            if mass() >= target: break
            pari("Cn = NB[%d]; inf = ginfo(Cn)" % k); th = [int(x) for x in pari("inf[1]")]
            new = True
            for c in classes:
                if c["theta"] != th: continue
                tested += 1
                if pari("isom(%s, Cn) != 0" % c["name"]): new = False; break
            if new:
                cn = "%s_%d" % (nm, len(classes)); pari("%s = Cn" % cn)
                classes.append({"name": cn, "units1": th[2], "theta": th}); todo.append(cn)
                print("   class %d (2-neighbour of %s): |End^1| = %d, theta of End %s; mass so far %s (%.0f s)" % (len(classes), cur, th[2], th, mass(), time.time() - t0), flush=True)
    ok = mass() == target
    print("   %d classes, mass %s (target %s) %s; %d isomorphism tests" % (len(classes), mass(), target, "COMPLETE" if ok else "INCOMPLETE", tested), flush=True)
    genera.append({"type": t7 + t10, "level_exponent": e, "mass_target": str(target), "mass": str(mass()), "complete": ok,
                   "classes": [{"name": c["name"], "units1": c["units1"], "theta_End": c["theta"], "basis": getmat(c["name"])} for c in classes]})
    json.dump({"convention": "basis matrices in coordinates of M (results/sl2_13c_lattice.json), columns; Gram(a) = C~ (a0 B0 + a1 B1 + a2 B2) C",
               "genera": genera}, open(R + "/results/sl2_13c_classes.json", "w"))
print("total: %d classes in %d genera; all complete: %s (%.0f s)" % (sum(len(g["classes"]) for g in genera), len(genera), all(g["complete"] for g in genera), time.time() - t0))
