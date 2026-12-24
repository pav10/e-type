#!/usr/bin/env python3
"""Summary of results/glat_*_family.json: best product on the twist family (base lattices), best product on the canonical
sublattices M cap p^k M^*, and the bound for the whole real family recomputed from the base lattices only."""
import json, glob, os, itertools, math
import numpy as np
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
out = []
for f in sorted(glob.glob(R + "/results/glat_*_family.json")):
    D = json.load(open(f)); P = json.load(open(f.replace("_family", "_prep"))); e = D["field_degree"]; rows = D["rows"]
    base = np.array([r["base_product"] for r in rows]); filt = max([x[2] for r in rows for x in r["filtration"]] or [0])
    bound = float(base.max())
    if e > 1:
        units = np.array(P["units"]).reshape(-1, e); L = np.array([r["log"] for r in rows])
        shifts = np.array([sum(i * u for i, u in zip(idx, units)) for idx in itertools.product(range(-2, 3), repeat=len(units))])
        def spread(d):
            v = d[..., None, :] + shifts; return (v.max(-1) - v.min(-1)).min(-1)
        K = {2: 400, 3: 60, 4: 22}.get(e, 10); worst = 0
        for idx in itertools.product(range(K), repeat=e - 1):
            pt = sum((i / K) * u for i, u in zip(idx, units)); worst = max(worst, float((base * np.exp(spread(pt - L))).min()))
        bound = worst * math.exp(sum(float(np.abs(u).max()) * 2 / K for u in units))
    out.append({"name": D["name"], "field_degree": e, "twists": len(rows), "best_base": float(base.max()), "best_sublattice": filt, "family_bound": bound})
    print("%-16s centre degree %d  twists %3d  best %6.2f  best sublattice %6.2f  family bound %6.2f" % (D["name"], e, len(rows), base.max(), filt, bound))
json.dump(out, open(R + "/results/glat_summary.json", "w"), indent=1)
