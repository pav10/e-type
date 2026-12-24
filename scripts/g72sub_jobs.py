#!/usr/bin/env python3
"""Make the sampling jobs for gap/g72sub_sample.g from the feasibility table and the containment matrices:
maximal feasible pairs get NMAX samples, the other feasible pairs NMIN, the special (non-product) groups NSP.
usage: g72sub_jobs.py NMAX NMIN NSP   -> scratch files jobs_p5.g, jobs_p7.g and prints the maximal pairs"""
import sys, os, json, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g72sub_feas import rows
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentG"
NMAX, NMIN, NSP = (int(x) for x in sys.argv[1:4])
C = json.loads(open(os.path.join(SCR, "contain.json")).read().replace("\\\n", ""))
c1, c2 = C["L7"], C["S25"]
R = rows(); jobs = {5: [], 7: []}; maxi = []
for p, d in ((5, 17), (5, 16), (7, 14)):
    ok = [r for r in R if r["p"] == p and d in r["dims"]]
    for r in ok:
        ismax = not any((s is not r) and c1[r["i1"] - 1][s["i1"] - 1] and c2[r["i2"] - 1][s["i2"] - 1] for s in ok)
        if ismax: maxi.append((p, d, r["o1"] * r["o2"], r["n1"], r["n2"], r["i1"], r["i2"]))
        jobs[p].append([r["i1"], r["o1"], r["i2"], r["o2"], p, d, NMAX if ismax else NMIN])
    for k in range(1, 16): jobs[p].append([-k, 0, 0, 0, p, d, NSP])
    # the trivial group is not in the table
    jobs[p].append([1, 1, 1, 1, p, d, NMAX])
for p in (5, 7):
    jobs[p].sort(key=lambda j: (-j[6], -j[1] * j[3]))
    open(os.path.join(SCR, "jobs_p%d.g" % p), "w").write('JOBS := %s;;\nCANDFILE := "%s/cand_p%d.txt";;\nSUMFILE := "%s/sample_p%d.sum";;\n' % (json.dumps(jobs[p]), SCR, p, SCR, p))
    print("p =", p, "jobs", len(jobs[p]), "samples requested", sum(j[6] for j in jobs[p]))
json.dump(maxi, open(os.path.join(SCR, "maximal_pairs.json"), "w"))
for m in sorted(maxi, key=lambda m: (m[0], -m[1], -m[2])): print("maximal: p=%d d=%d order %d  %s x %s  (classes %d, %d)" % m)
