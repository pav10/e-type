#!/usr/bin/env python3
"""Greedy climb through G-invariant sublattices: starting from results/glat_<name>.json, enumerate the depth-1
sublattices at the given primes (gap/sublattices.g), scan the twist family of each (scripts/glat_family.py, 1 process),
move to the best one if it beats the current lattice, and repeat.  Explores G-lattice classes beyond depth 1.
The products are BKZ-30 upper bounds: refine anything that looks high with scripts/glat_refine.py.
usage: glat_climb1.py name rounds maxsamples p1 [p2 ...]     (log: results/glat_<name>_climb.json)"""
import sys, json, os, subprocess, glob
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentB"
name, rounds, maxs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); primes = [int(x) for x in sys.argv[4:]]
load = lambda f: json.loads(open(f).read().replace("\\\n", "").replace("\n", ""))
g = lambda M: json.dumps(M).replace(" ", "")
def family(nm):
    if not os.path.exists(R + "/results/glat_%s_family.json" % nm):
        subprocess.run([sys.executable, R + "/scripts/glat_family1.py", nm, str(maxs), "30", "1"], capture_output=True, text=True)
    return json.load(open(R + "/results/glat_%s_family.json" % nm))
cur = name; curbest = family(cur)["best"]; log = [{"lattice": cur, "best": curbest}]
print("start %s: %.2f" % (cur, curbest), flush=True)
for rd in range(rounds):
    D = load(R + "/results/glat_%s.json" % cur)
    gp = SCR + "/climb_%s.gapin" % name
    open(gp, "w").write("DATA := rec(gens := %s, gram := %s, Z := %s, primes := %s, depth := 1, maxlat := 40, out := \"%s/results/glat_%s\");\n"
                        % (g(D["gens"]), g(D["gram"]), g(D["Z"]), primes, R, cur))
    subprocess.run("gap -q %s %s/gap/sublattices.g < /dev/null 2>&1" % (gp, R), shell=True, capture_output=True, text=True)
    res = []
    for p in primes:
        for f in sorted(glob.glob(R + "/results/glat_%s_p%d_*.json" % (cur, p))):
            if f.endswith("_prep.json") or f.endswith("_family.json"): continue
            nm = os.path.basename(f)[5:-5]
            if nm[len(cur):].count("_") != 2: continue           # only the direct children
            try: res.append((family(nm)["best"], nm))
            except Exception as ex: print("  failed", nm, ex, flush=True)
    if not res: break
    res.sort(reverse=True); b, nb = res[0]
    print("round %d from %s (%.2f): %d sublattices, products %s" % (rd + 1, cur, curbest, len(res), " ".join("%.1f" % x[0] for x in res[:10])), flush=True)
    for _, nm in res:
        if nm != nb or b <= curbest + 1e-9:
            for suf in (".json", "_prep.json", "_family.json"):
                try: os.remove(R + "/results/glat_%s%s" % (nm, suf))
                except OSError: pass
    log.append({"round": rd + 1, "from": cur, "sublattices": len(res), "products": [x[0] for x in res], "best": b, "best_lattice": nb})
    json.dump(log, open(R + "/results/glat_%s_climb.json" % name, "w"), indent=0)
    if b <= curbest + 1e-9: break
    cur, curbest = nb, b
print("%s: climb ends at %s with product %.2f" % (name, cur, curbest))
