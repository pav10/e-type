#!/usr/bin/env python3
"""Rank-84 automorphism types of prime order q >= 5 (and q = 3 with 'all') for the prime-level targets of
results/theta_targets_map.json, using the (proved) tests of scripts/aut_types.py (Lemma D for odd f on, as at ranks 80, 92).
Copy of scripts/r80g_auttypes.py with N = 84.  Usage: python3 scripts/r84g_auttypes.py [levels, default 3]"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import aut_types as A
A.D_ODD[0] = True
d = json.load(open(A.MAP_JSON))
N = 84
qs = [q for q in A.primes_for(N) if q >= 3]
levels = [int(x) for x in sys.argv[1:]] or [3]
for p in levels:
    lev = d["levels"]["%d,%d" % (N, p)]
    for rec in lev["targets"]:
        k, m, mp = rec["k"], rec["m"], rec["mp"]
        fam = A.target_family(p, N, k, m, mp)
        t = A.Target("", N, p, k, m, mp, fam["A"], fam["B"]); t.fam = fam
        sv = A.survivors(t, qs=qs)
        types = {}
        for (q, nq, n1, s), kFs in sv.items(): types.setdefault((q, nq, n1), []).append(s)
        print("(%d; %d; %d, %d) free=%d gamma=%.4f/%.4f :: %s" % (p, k, m, mp, rec["free"], rec["gamma"], rec["gamma_dual"],
              "; ".join("%d-(%d,%d)-%s" % (q, nq, n1, ",".join(map(str, sorted(ss)))) for (q, nq, n1), ss in sorted(types.items()))))
        sys.stdout.flush()
