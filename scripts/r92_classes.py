#!/usr/bin/env python3
"""Isomorphism classes of PSL2(47)-lattices in a 92-dimensional representation (PLAN 8.35).
Input: <SCR>/<name>.json (gens, G) and <SCR>/<name>_types.json (local types from scripts/r92_iso_local.py).
One lattice per combination of local types (intersection of representatives of different primes).  Then for each:
End_G (rank, reduced discriminant), det of the reference form, local types of the lattice and of its dual.
Class number one: End_G(V) = F = Q(sqrt 2), Q(sqrt 3) (class number 1) or M2(Q) (indefinite, strong approximation),
so every genus (= combination of local types) is one isomorphism class.
Output: <SCR>/<name>_classes.json (bases, columns, L-coordinates) and a summary on stdout.
usage: r92_classes.py name"""
import sys, os, json, itertools, subprocess, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, R, SCR, setmat, getmat, setup_gens, commutant
name = sys.argv[1]; t0 = time.time()
D = json.load(open(SCR + "/%s.json" % name)); T = json.load(open(SCR + "/%s_types.json" % name))
gens = D["gens"]; n = len(D["G"]); setup_gens(gens); setmat("Gf", D["G"])
dimE = commutant(len(gens), n)
tr = lambda A: [list(r) for r in zip(*A)]
js = lambda M: json.dumps(M).replace(" ", "")

def local(Cname, primes):
    pari("Cl = %s; Cli = Cl^-1" % Cname)
    g = [tr(getmat("Cli * g%d * Cl" % (i + 1))) for i in range(len(gens))]
    fi, fo = SCR + "/%s_cl_in.g" % name, SCR + "/%s_cl_out.json" % name
    open(fi, "w").write('DATA := rec(gens := [%s], primes := %s, out := "%s");\n' % (",".join(js(x) for x in g), primes, fo))
    r = subprocess.run("gap -q -o 8g %s %s/gap/r92_local.g < /dev/null 2>&1" % (fi, R), shell=True, capture_output=True, text=True).stdout
    assert "rror" not in r, r[-2000:]
    return json.loads(open(fo).read().replace("\\\n", "").replace("\n", ""))
def sig(c):
    heads = sorted((s["codim"], tuple(s["head"])) for s in c["subs"]); hs = sorted(set(heads))
    return [[list(f) for f in sorted(c["factors"])], [[h[0], list(h[1])] for h in hs], [heads.count(x) for x in hs], c["socle"]]
def norm_sig(s): return json.dumps(s)

multi = sorted([int(p) for p, v in T["types"].items() if len(v) > 1])
typelist = {p: [norm_sig(t["sig"]) for t in T["types"][str(p)]] for p in multi}
# the signatures stored by r92_iso_local are tuples converted to lists in a different nesting: recompute them here
for p in multi:
    typelist[p] = []
    for t in T["types"][str(p)]:
        pari("Ct = %s" % (t["C"] if t["C"] != "C0" else "matid(n)")); typelist[p].append(norm_sig(sig(local("Ct", [p])[0])))
    print("prime %d: %d local types" % (p, len(typelist[p])), flush=True)
def types_of(Cname):
    loc = local(Cname, multi)
    return [typelist[c["p"]].index(norm_sig(sig(c))) if norm_sig(sig(c)) in typelist[c["p"]] else -1 for c in loc]

classes = []
for combo in itertools.product(*[range(len(typelist[p])) for p in multi]):
    pari("X = matid(n)")
    for p, k in zip(multi, combo):
        cc = T["types"][str(p)][k]["C"]
        pari("Y = %s; X = lint(X, Y)" % (cc if cc != "C0" else "matid(n)"))
    pari("X = mathnf(X)")
    ty = types_of("X")
    assert list(ty) == list(combo), (combo, ty)
    pari("Od = gorder(X); dsc = matdet(matrix(#Od, #Od, i, j, trace(Od[i] * Od[j]) / 46))")
    pari("Gx = X~ * Gf * X; dX = matdet(Gx)")
    # dual (for the reference form): basis Gf^-1 X~^-1
    pari("Xd = Gf^-1 * (X~)^-1")
    tyd = types_of("Xd")
    rec = {"name": "%s_%s" % (name, "".join("abcdefgh"[k] for k in combo)), "types": list(combo), "dual_types": tyd,
           "C": str(pari("X")).replace(" ", ""), "End_rank": int(pari("#Od")), "End_disc": str(pari("factor(dsc)")),
           "det_ref": str(pari("factor(dX)")), "index_in_L": str(pari("factor(1/matdet(X))"))}
    classes.append(rec)
    print("%-14s types %s  dual types %s  End rank %d disc %s  det(ref form) %s  [L : X] = %s  (%.0fs)" % (rec["name"], combo, tyd, rec["End_rank"],
          rec["End_disc"], rec["det_ref"], rec["index_in_L"], time.time() - t0), flush=True)
json.dump({"name": name, "primes": multi, "classes": classes}, open(SCR + "/%s_classes.json" % name, "w"))
print("done: %d classes (%.0fs)" % (len(classes), time.time() - t0))
