#!/usr/bin/env python3
"""Enumerate the G-invariant sublattices of results/glat_<name>.json at the given primes (gap/sublattices.g) and scan the
twist family of each (scripts/glat_family.py).   usage: glat_sublattices.py name depth maxsamples p1 [p2 ...]"""
import sys, json, os, subprocess, glob
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
name, depth, maxs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); primes = [int(x) for x in sys.argv[4:] if x != "resume"]
D = json.loads(open(R + "/results/glat_%s.json" % name).read().replace("\\\n", "").replace("\n", ""))
gp = "/tmp/glat_%s.gapin" % name
g = lambda M: json.dumps(M).replace(" ", "")
open(gp, "w").write("DATA := rec(gens := %s, gram := %s, Z := %s, primes := %s, depth := %d, maxlat := 60, out := \"%s/results/glat_%s\");\n"
                    % (g(D["gens"]), g(D["gram"]), g(D["Z"]), primes, depth, R, name))
r = subprocess.run("gap -q %s %s/gap/sublattices.g 2>&1" % (gp, R), shell=True, capture_output=True, text=True).stdout
print("\n".join(l for l in r.splitlines() if l.startswith("#") or "rror" in l), flush=True)
sf = R + "/results/glat_%s_sublattices.json" % name
summary = json.load(open(sf)) if os.path.exists(sf) and "resume" in sys.argv else []
done = {x["lattice"] for x in summary}
for p in primes:
    for f in sorted(glob.glob(R + "/results/glat_%s_p%d_*.json" % (name, p))):
        if f.endswith("_prep.json") or f.endswith("_family.json"): continue
        nm = os.path.basename(f)[5:-5]
        if nm in done:
            os.remove(f); continue
        subprocess.run([sys.executable, R + "/scripts/glat_family.py", nm, str(maxs), "30", "4"], capture_output=True, text=True)
        F = json.load(open(f[:-5] + "_family.json"))
        idx = json.loads(open(f).read().replace("\\\n", "").replace("\n", ""))["index_exponent"]
        summary.append({"lattice": nm, "p": p, "index_exponent": idx, "twists": len(F["rows"]), "best": F["best"], "best_base": max(r["base_product"] for r in F["rows"])})
        print("%-24s index %d^%-3d twists %3d  best product %.2f" % (nm, p, idx, len(F["rows"]), F["best"]), flush=True)
        for g in (f, f[:-5] + "_prep.json", f[:-5] + "_family.json"):
            if F["best"] < 50: os.remove(g)                    # keep only the summary
        json.dump(summary, open(R + "/results/glat_%s_sublattices.json" % name, "w"), indent=0)
print("%s: %d sublattices, best product %.2f (need %d)" % (name, len(summary), max([x["best"] for x in summary] or [0]), D["rank"]))
