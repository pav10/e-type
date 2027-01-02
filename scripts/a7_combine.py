"""Route A, A7: combine the table-level glue-rank results (results/a7_glue_rank.txt) with the subgroup-level ones
(results/a7_sub_*.txt); a character is killed if any candidate V_S gives gamma_d^2 |H|^(2/d) < 64.8, or fails the
5-modular split criterion (no integer 0 <= j <= d with 18^d <= gamma_d^d |H| 5^j and (18/5)^d <= gamma_d^d |H| 5^-j), or is
killed by the (3xU4(2)):2 annihilator run (results/a7_3u42_verdict.json)."""
import ast, collections, glob, json, math, sys
sys.path.insert(0, 'scripts')
from a7_glue_rank_bound import g2
def split_killed(d, logH):
    lg = 0.5 * math.log(g2(d))
    return not any(d * math.log(18) <= d * lg + logH + j * math.log(5) + 1e-9 and d * math.log(18 / 5) <= d * lg + logH - j * math.log(5) + 1e-9 for j in range(d + 1))
best = {}; table = {}; split = set()
for f in ['results/a7_glue_rank.txt'] + sorted(glob.glob('results/a7_sub_*.txt')):
    for line in open(f):
        i, t, out = line.strip().split('|', 2); i = int(i); table[i] = t
        for S, d, c, res in ast.literal_eval(out):
            if d > 32: continue
            logH = sum(k * min(tq, d) * math.log(p) for p, k, tq in res)
            if split_killed(d, logH): split.add(i)
            b = g2(d) * math.exp(2 * logH / d)
            if b < best.get(i, (1e99,))[0]: best[i] = (b, f, S, d, c, res)
ann = {int(i) for f in ('results/a7_3u42_verdict.json', 'results/a7_86_verdict.json') for i, v in json.load(open(f)).items() if v[0] == 'KILLED'}
dead = {i for i in best if best[i][0] < 64.8} | split | ann
C = collections.Counter(table.values()); K = collections.Counter(table[i] for i in dead)
for t in C: print('%5d  killed %5d  %s' % (C[t], K[t], t))
print('total killed', sum(K.values()), 'of', len(table))
json.dump({'killed': sorted(dead),
           'survivors': {i: [table[i], best[i][0], best[i][2:]] for i in sorted(best) if i not in dead}},
          open('results/a7_status.json', 'w'), indent=0)
