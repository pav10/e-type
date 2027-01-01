"""Route A, A7: (3xU4(2)):2, all 214 survivors of a7_status.  For every candidate S: for every candidate S, |H_p| <= p^cap_p with cap_p = min(v_p(m_S) min(t_p, d),
sum_W mult_W ord_p(W, T)) (order bound for lambda-isotypic S), then the split criterion, and for d = 2 the exact binary check."""
import ast, json, math, sys, glob, pickle
sys.path.insert(0, 'scripts')
from a7_glue_rank_bound import g2
import a7_gamma_glue as gg
from a7_binary import feasible
gg.pari.allocatemem(3 * 10**9)
KP = {2: 11, 3: 8, 5: 2}
O = {}
for l in open('results/a7_3u42_modord.txt'):
    k, p, n, r = l.strip().split('|'); O[(int(k), int(p))] = ast.literal_eval(r)
s = open('research/rank84-rank96/routeA/a7_lin_list.g').read()
LIN = {i: cons for i, t, cons in ast.literal_eval(s[s.index('['):s.rindex(']')+1]) if t == '(3xU4(2)):2'}
cands = {}
for f in ['results/a7_glue_rank.txt', 'results/a7_sub_3u42.txt']:
    for l in open(f):
        i, t, out = l.strip().split('|', 2)
        if t == '(3xU4(2)):2': cands.setdefault(int(i), []).extend(ast.literal_eval(out))
cache = {}
# exact exponents v_p(m_S) computed by a7_gamma_glue (missing entries are recomputed)
for S, R, p, v in json.load(open('results/a7_3u42_mexp.json')): cache[(tuple(S), tuple(R), p)] = v
def v_exact(S, R, p):
    if (S, R, p) not in cache: cache[(S, R, p)] = 0 if not R else gg.m_exp(S, R, p, KP[p])
    return cache[(S, R, p)]
def split_killed(d, logH):
    lg = 0.5 * math.log(g2(d))
    return not any(d * math.log(18) <= d * lg + logH + j * math.log(5) + 1e-9 and d * math.log(18 / 5) <= d * lg + logH - j * math.log(5) + 1e-9 for j in range(d + 1))
import os
if os.path.exists('results/a7_3u42_verdict.json'): ids = sorted(int(i) for i in json.load(open('results/a7_3u42_verdict.json')))
else: ids = sorted(int(i) for i, v in json.load(open('results/a7_status.json'))['survivors'].items() if v[0] == '(3xU4(2)):2')
res = {}; n0 = len(cache)
for i in ids:
    cons = LIN[i]; verdict = None
    cl = [(tuple(S), d, eS, rr) for S, d, eS, rr in cands[i] if d <= 32]
    have = {S for S, d, eS, rr in cl}
    for j, (k, m) in enumerate(cons, 1):
        if (j,) not in have: cl.append(((j,), m * gg.MATS[k][0].shape[0], None, []))
    for S, d, eS, rr in sorted(cl, key=lambda x: x[1]):
        Sirr = tuple(sorted({cons[j - 1][0] for j in S})); Rirr = tuple(sorted({k for k, m in cons} - set(Sirr)))
        T = {(1,): 0, (2,): 1}.get(Sirr)
        caps, mS = {}, 1
        for p in (2, 3, 5):
            if eS is not None and eS % p: caps[p] = 0; continue
            Reff = tuple(W for W in Rirr if v_exact(Sirr, (W,), p) > 0)
            v = v_exact(Sirr, Reff, p); mS *= p ** v
            tp = next((x[2] for x in rr if x[0] == p), d)
            cap = v * min(tp, d)
            if T is not None: cap = min(cap, sum(m * O[(k, p)][T] for k, m in cons if k not in Sirr))
            caps[p] = cap
        logH = sum(caps[p] * math.log(p) for p in caps)
        if split_killed(d, logH): verdict = ('KILLED', [list(Sirr), d, 'split', caps]); break
        if d == 2 and mS % 5 and not feasible(mS, caps): verdict = ('KILLED', [list(Sirr), d, 'binary', mS, caps]); break
    res[i] = verdict or ('alive', None)
json.dump(res, open('results/a7_3u42_verdict.json', 'w'), indent=0)
print('new exact computations', len(cache) - n0)
print(sum(v[0] == 'KILLED' for v in res.values()), 'of', len(res))
