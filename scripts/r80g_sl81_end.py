#!/usr/bin/env python3
"""End_G of the SL2(81)-lattice types at 3 (reduced discriminant), and the local type at 3 of the dual of type 0
(to identify duals).  usage: r80g_sl81_end.py"""
import sys, os, json, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentN/w81")
from r92_common import pari, setmat, getmat, SCR, setup_gens, commutant, R
D = json.load(open(SCR + "/sl81.json")); T = json.load(open(SCR + "/sl81_types.json"))
setup_gens(D["gens"]); setmat("Gf", D["G"]); n = len(D["G"])
print("dim End =", commutant(len(D["gens"]), n))
for k, t in enumerate(T["types"]["3"]):
    pari("X = %s" % (t["C"] if t["C"] != "C0" else "matid(%d)" % n))
    pari("Od = gorder(X); dsc = matdet(matrix(#Od, #Od, i, j, trace(Od[i] * Od[j]) / 40))")
    print("type", k, " End rank", pari("#Od"), " disc of reduced trace form", pari("factor(dsc)"))
# dual types: signature at 3 of X^# for each type
tr = lambda A: [list(r) for r in zip(*A)]
js = lambda M: json.dumps(M).replace(" ", "")
def sig3(Cexpr):
    pari("Cl = %s; Cl = Cl / content(Cl); Cli = Cl^-1" % Cexpr)
    g = [tr(getmat("Cli * g%d * Cl" % (i + 1))) for i in range(len(D["gens"]))]
    fi, fo = SCR + "/end_in.g", SCR + "/end_out.json"
    open(fi, "w").write('DATA := rec(gens := [%s], primes := [3], word_order := 41, out := "%s");\n' % (",".join(js(x) for x in g), fo))
    r = subprocess.run("gap -q -o 8g %s %s/gap/r80g_local.g < /dev/null 2>&1" % (fi, R), shell=True, capture_output=True, text=True).stdout
    c = json.loads(open(fo).read().replace("\\\n", "").replace("\n", ""))[0]
    heads = sorted((s["codim"], tuple(s["head"])) for s in c["subs"])
    return (sorted(set(heads)), c["socle"])
for k, t in enumerate(T["types"]["3"]):
    X = t["C"] if t["C"] != "C0" else "matid(%d)" % n
    print("type", k, "own:", sig3(X), "  dual:", sig3("Gf^-1 * ((%s)~)^-1" % X))
