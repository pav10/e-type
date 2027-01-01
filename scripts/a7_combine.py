"""Route A, A7: combine the table-level glue-rank results (results/a7_glue_rank.txt) with the subgroup-level ones
(results/a7_sub_*.txt); a character is killed if any candidate V_S gives gamma_d^2 |H|^(2/d) < 64.8."""
import ast, collections, glob, json, math, sys
sys.path.insert(0, 'scripts')
from a7_glue_rank_bound import g2
best = {}; table = {}
for f in ['results/a7_glue_rank.txt'] + sorted(glob.glob('results/a7_sub_*.txt')):
    for line in open(f):
        i, t, out = line.strip().split('|', 2); i = int(i); table[i] = t
        for S, d, c, res in ast.literal_eval(out):
            if d > 32: continue
            b = g2(d) * math.exp(2 * sum(k * min(tq, d) * math.log(p) for p, k, tq in res) / d)
            if b < best.get(i, (1e99,))[0]: best[i] = (b, f, S, d, c, res)
C = collections.Counter(table.values()); K = collections.Counter(table[i] for i in best if best[i][0] < 64.8)
for t in C: print('%5d  killed %5d  %s' % (C[t], K[t], t))
print('total killed', sum(K.values()), 'of', len(table))
json.dump({'killed': sorted(i for i in best if best[i][0] < 64.8),
           'survivors': {i: [table[i], best[i][0], best[i][2:]] for i in sorted(best) if best[i][0] >= 64.8}},
          open('results/a7_status.json', 'w'), indent=0)
