"""lambda-isotypic candidates with a central involution z acting as -1 on the faithful constituents F:
(1+z) kills V_F and acts as 2 on the rest, so v_p(lambda, R) <= v_p^exact(lambda, R \\ F) + [p = 2 and F nonempty]."""
import ast, json, math, sys, collections
sys.path.insert(0, 'scripts')
import numpy as np
import a7_gamma_glue as gg
from a7_glue_rank_bound import g2
from a7_binary import feasible
gg.pari.allocatemem(3 * 10**9)
tag, lib, faithful = sys.argv[1], sys.argv[2], set(ast.literal_eval(sys.argv[3]))
gg.MATS.clear()
for l in open('research/rank84-rank96/routeA/a7_86/mats_%s.txt' % tag):
    k, m = l.strip().split('|', 1); gg.MATS[int(k)] = [np.array(x, dtype=np.int64) for x in ast.literal_eval(m)]
gg.NG = len(next(iter(gg.MATS.values()))); gg.gamma.cache_clear()
def split_killed(d, logH):
    lg = 0.5 * math.log(g2(d))
    return not any(d * math.log(18) <= d * lg + logH + j * math.log(5) + 1e-9 and d * math.log(18 / 5) <= d * lg + logH - j * math.log(5) + 1e-9 for j in range(d + 1))
s = open('/home/user/e-type/research/rank84-rank96/routeA/a7_lin_list.g').read()
LIN = {i: (t, cons) for i, t, cons in ast.literal_eval(s[s.index('['):s.rindex(']')+1])}
st = json.load(open('/home/user/e-type/results/a7_status.json'))
ORDER = int(sys.argv[5]) if len(sys.argv) > 5 else None
def vpo(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k
KP = {p: max(1, vpo(ORDER, p)) for p in (2, 3, 5)} if ORDER else {2: 20, 3: 10, 5: 4}
ORD = {}
import os
if os.path.exists('research/rank84-rank96/routeA/a7_86/ord_%s.txt' % tag):
    for l in open('research/rank84-rank96/routeA/a7_86/ord_%s.txt' % tag):
        k, lm, p, n, mo, me = map(int, l.strip().split('|')); ORD[(k, lm, p)] = mo
cache = {}
def v_exact(S, R, p):
    if (S, R, p) not in cache: cache[(S, R, p)] = 0 if not R else gg.m_exp(S, R, p, KP[p])
    return cache[(S, R, p)]
res = {}
for i in sorted(int(x) for x in json.load(open('results/a7_86_verdict.json')) if LIN[int(x)][0] == lib):
    cons = LIN[i][1]; verdict = ('alive', None)
    for lam, d in cons:
        if lam not in gg.MATS or gg.MATS[lam][0].shape[0] != 1: continue
        exact = len(sys.argv) > 4 and sys.argv[4] == 'exact'
        R = tuple(sorted(k for k, m in cons if k != lam and (exact or k not in faithful))); F = [] if exact else [k for k, m in cons if k in faithful]
        caps = {}; mS = 1
        for p in (2, 3, 5):
            Reff = tuple(W for W in R if v_exact((lam,), (W,), p) > 0)
            v = v_exact((lam,), Reff, p) + (1 if p == 2 and F else 0)
            caps[p] = d * v; mS *= p ** v
            if p != 2:     # order bound: faithful constituents contribute 0 at odd p (1+z is a unit)
                tot = 0; ok = True
                for k, m in cons:
                    if k == lam or k in faithful: continue
                    if gg.MATS[k][0].shape[0] == 1: tot += m * (1 if p == 2 else 0); continue
                    if (k, lam, p) not in ORD: ok = False; break
                    tot += m * ORD[(k, lam, p)]
                if ok: caps[p] = min(caps[p], tot)
        logH = sum(caps[p] * math.log(p) for p in caps)
        if split_killed(d, logH): verdict = ('KILLED', [lam, d, 'split', mS]); break
        if d == 2 and mS % 5 and not feasible(mS, caps): verdict = ('KILLED', [lam, d, 'binary', mS]); break
        verdict = ('alive', [lam, d, mS])
    res[i] = verdict; print(i, verdict, flush=True)
json.dump(res, open('results/a7_eval_central_%s.json' % tag, 'w'))
