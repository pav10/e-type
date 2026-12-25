#!/usr/bin/env python3
"""Short vectors in the dual of MW80 (upper bound for min L^*).  Input results/r80_mw80_gram.json.
D = 41 G^{-1} = Gram of sqrt(41) L^* in the dual basis (integral, even).  LLL + pruned BKZ (fpylll via
scripts/r92_common.bkz_vectors, norms recomputed exactly with integers).  Also BKZ on L itself (sanity: nothing < 14).
Saves results/r80_mw80_dual.json.   usage: r80lit_mw80_dual.py [block]"""
import sys, os, json, time
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentM")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, setmat, getmat, bkz_vectors
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
blk = int(sys.argv[1]) if len(sys.argv) > 1 else 40
G = json.load(open(os.path.join(ROOT, "results", "r80_mw80_gram.json")))["G"]
setmat("G", G); pari("D = 41 * G^-1"); assert int(pari("denominator(D)")) == 1
Dm = getmat("D")
res = {}
for name, M in (("L", G), ("Ldual_x41", Dm)):
    t = time.time()
    vs = bkz_vectors(M, blk)
    for nr, u in vs[:3]:
        setmat("Mx", M); assert int(pari("(%s) * Mx * (%s)~" % (u, u))) == nr
    res[name] = {"norms": [v[0] for v in vs[:12]], "u": vs[0][1]}
    print(name, "BKZ-%d (%.0fs):" % (blk, time.time() - t), [v[0] for v in vs[:12]], flush=True)
e = res["Ldual_x41"]["norms"][0]
print("min L* <= %d/41 = %.4f;  14 * that = %.3f" % (e, e / 41, 14 * e / 41))
res["note"] = "Ldual_x41: u = coordinates in the dual basis of r80_mw80_gram.json, |v|^2 = u G^-1 u^T = norm/41"
json.dump(res, open(os.path.join(ROOT, "results", "r80_mw80_dual.json"), "w"))
