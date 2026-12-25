#!/usr/bin/env python3
"""(r80g: copy of scripts/r92_iso_local.py using gap/r80g_local.g; args: name [primes] [word order]; SCR from R92_SCRATCH.)
PSL2(47)-lattices in an isotypic representation 2.theta (theta rational of degree 46): local structure and the
local types (PLAN 8.35).  Input: <SCR>/<name>.json with gens (column convention) and G (Gram matrix of an invariant form).
usage: r92_iso_local.py name [primes]
Prints End_G(V) (dimension, reduced discriminant of End_G(L)), the MeatAxe data of L/pL and, at every prime where
L/pL is not a sum of copies of one simple module, explores maximal sublattices until the set of local types closes.
Output: <SCR>/<name>_types.json : for each prime, representative sublattices (column bases in L-coordinates) per type."""
import sys, os, json, subprocess, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, R, SCR, setmat, getmat, setup_gens, commutant
name = sys.argv[1]; primes = eval(sys.argv[2]) if len(sys.argv) > 2 else [2, 3, 5, 41]; WORD = int(sys.argv[3]) if len(sys.argv) > 3 else 41
D = json.load(open(SCR + "/%s.json" % name)); t0 = time.time()
gens = D["gens"]; n = len(D["G"])
setup_gens(gens); setmat("Gf", D["G"])
assert pari("vecmin(vector(#g_, s, g_[s]~ * Gf * g_[s] == Gf))")
d = commutant(len(gens), n)
print("dim End_G(V) =", d, "(%.0fs)" % (time.time() - t0), flush=True)
tr = lambda A: [list(r) for r in zip(*A)]
js = lambda M: json.dumps(M).replace(" ", "")
pari("C0 = matid(n)")
pari("Od = gorder(C0); dsc = matdet(matrix(#Od, #Od, i, j, trace(Od[i] * Od[j]) / %d))" % (n // 2))
print("End_G(L): rank", pari("#Od"), " discriminant of the reduced trace form:", pari("factor(dsc)"), flush=True)

def local(Cname, primes):
    pari("Cl = %s; Cli = Cl^-1" % Cname)
    g = [tr(getmat("Cli * g%d * Cl" % (i + 1))) for i in range(len(gens))]
    fi, fo = SCR + "/%s_loc_in.g" % name, SCR + "/%s_loc_out.json" % name
    open(fi, "w").write('DATA := rec(gens := [%s], primes := %s, word_order := %d, out := "%s");\n' % (",".join(js(x) for x in g), primes, WORD, fo))
    r = subprocess.run("gap -q -o 8g %s %s/gap/r80g_local.g < /dev/null 2>&1" % (fi, R), shell=True, capture_output=True, text=True).stdout
    assert "rror" not in r, r[-2000:]
    out = json.loads(open(fo).read().replace("\\\n", "").replace("\n", ""))
    for c in out:
        for s in c["subs"]:
            setmat("Csub", tr(s["basis"])); s["C"] = str(pari("mathnf(Cl * Csub)")).replace("\n", ""); del s["basis"]
    return out

def sig(c):
    """local type signature: (factors, sorted multiset of codimensions of maximal submodules, socle dimension)"""
    heads = sorted((s["codim"], tuple(s["head"])) for s in c["subs"])
    hs = sorted(set(heads))
    return (tuple(tuple(f) for f in sorted(c["factors"])), tuple(hs), tuple(heads.count(x) for x in hs), c["socle"])

L0 = local("C0", primes)
types = {}
for c in L0:
    print("p=%d factors %s socle %d  maximal submodules: %d, codims %s" % (c["p"], c["factors"], c["socle"], len(c["subs"]), sorted(set(s["codim"] for s in c["subs"]))), flush=True)
    p = c["p"]
    ts = {sig(c): "C0"}; reps = {sig(c): str(pari("C0")).replace("\n", "")}
    if len(c["factors"]) > 1 or c["factors"][0][2] == 1 and False:
        frontier = [(sig(c), c)]
        while frontier:
            sg, cc = frontier.pop()
            seen_codims = set()
            for s in cc["subs"]:
                key = (s["codim"], tuple(s["head"]))
                if key in seen_codims: continue      # one sublattice per head type suffices to reach new types
                seen_codims.add(key)
                pari("Cs = %s" % s["C"])
                c2 = local("Cs", [p])[0]
                s2 = sig(c2)
                if s2 not in ts:
                    ts[s2] = s["C"]; frontier.append((s2, c2))
                    print("   new type at %d: %s  (from head %s)" % (p, s2, key), flush=True)
    types[p] = [{"sig": list(map(list, [list(x) if isinstance(x, tuple) else [x] for x in k])), "C": v} for k, v in ts.items()]
json.dump({"name": name, "local": [{"p": c["p"], "factors": c["factors"], "nsubs": len(c["subs"])} for c in L0], "types": types},
          open(SCR + "/%s_types.json" % name, "w"))
print("done (%.0fs)" % (time.time() - t0))
