"""Route A, A8: evaluate gap/a8_sub_joint.g output (5-adic joint criterion on 5'-subgroups)."""
import ast, collections, json, math, sys
sys.path.insert(0, 'scripts')
from a8_joint import ok_side, reach
dead = {}; ids = set()
for fn in sys.argv[1:]:
    for line in open(fn):
        f = line.strip().split('|')
        if f[0] == 'END': ids.add(int(f[1])); continue
        if f[0] != 'SJ': continue
        i = int(f[1])
        if i in dead: continue
        P = ast.literal_eval(f[3]); out = ast.literal_eval(f[4])
        if 32 not in reach([(p[1], p[2]) for p in P]): dead[i] = (f[2], 'total'); continue
        for S, d, c, res in out:
            logH = sum(k * min(tq, d, 64 - d) * math.log(p) for p, k, tq in res)
            AS = reach([(p[1], p[2]) for p in P if p[0] in S]); AC = reach([(p[1], p[2]) for p in P if p[0] not in S])
            if not any(32 - a in AC and ok_side(d, logH, a) and ok_side(64 - d, logH, 32 - a) for a in AS): dead[i] = (f[2], S); break
L = json.load(open('research/rank84-rank96/routeA/a8/surv_list.json'))
C = collections.Counter(L[i - 1][0] for i in ids); K = collections.Counter(L[i - 1][0] for i in dead)
for t in C: print('%5d killed %5d  %s' % (C[t], K[t], t))
print(collections.Counter(v[0][:25] for v in dead.values()).most_common(6))
json.dump(sorted(ids - set(dead)), open('sjleft.json', 'w'))
