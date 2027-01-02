"""Route A, A8: generalised glue-rank + split criterion on gap/a8_glue_rank_gen.g output."""
import ast, collections, json, math, sys
sys.path.insert(0, 'scripts')
from a7_glue_rank_bound import g2
def split_killed(d, logH):
    lg = 0.5 * math.log(g2(d))
    return not any(d * math.log(18) <= d * lg + logH + j * math.log(5) + 1e-9 and d * math.log(18 / 5) <= d * lg + logH - j * math.log(5) + 1e-9 for j in range(d + 1))
C = collections.Counter(); K = collections.Counter(); left = []; how = collections.Counter()
for line in open(sys.argv[1]):
    i, t, out = line.strip().split('|', 2); i = int(i); C[t] += 1
    dead = None
    for S, d, c, res in ast.literal_eval(out):
        if d > 32: continue
        logH = sum(k * min(tq, d, 64 - d) * math.log(p) for p, k, tq in res)
        if g2(d) * math.exp(2 * logH / d) < 64.8: dead = ('hermite', d); break
        if all(p != 5 for p, k, tq in res) and split_killed(d, logH): dead = ('split', d); break
    if dead: K[t] += 1; how[dead[0]] += 1
    else: left.append(i)
for t in C: print('%6d killed %6d left %6d  %s' % (C[t], K[t], C[t] - K[t], t))
print(how, 'left', len(left)); json.dump(left, open(sys.argv[2], 'w'))
