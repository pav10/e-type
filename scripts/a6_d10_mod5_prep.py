"""Route A, A6c: export admissible (FN, lambda) per D10 component for the module-level 5-adic gluing test.
2-/3-adic filters (results/a6_lattice_graph.md): the 32 and the 16s must be unimodular at 2 and 3; the 8s must be
unimodular at 3 and non-unimodular at 2 (the A-type glue between 67/68 and 26/27)."""
import json, gzip, sys
R = 'research/rank84-rank96/routeA/'
adm = json.load(open(R + 'a6_d10_adm.json'))
recs = {}
for line in gzip.open(R + 'a6_d10_lattices.jsonl.gz', 'rt'):
    import re
    r = json.loads(re.sub(r'(-?\d+/\d+)', r'"\1"', line))
    recs.setdefault(r['tag'], []).append(r)
out = []
for key, v in adm.items():
    k, c = map(int, key.split('_'))
    eight = k in (26, 27, 67, 68, 69, 70)
    byj = {}
    for j, lam, inv in v:
        if inv['3']: continue
        if eight and not inv['2']: continue
        if not eight and inv['2']: continue
        byj.setdefault(j, []).append(lam)
    ent = []
    for j, lams in sorted(byj.items()):
        FN = recs['d10_%d' % k][j]['FN']
        ent.append('[%s, [%s]]' % (json.dumps(FN).replace('"', ''), ', '.join(lams)))
    out.append('[%d, %d, [%s]]' % (k, c, ',\n'.join(ent)))
    print(key, 'pairs after 2/3-adic filter:', sum(len(l) for l in byj.values()), 'lattices:', len(byj))
open(R + 'a6_d10_adm5.g', 'w').write('ADM5 := [' + ',\n'.join(out) + '];\n')
