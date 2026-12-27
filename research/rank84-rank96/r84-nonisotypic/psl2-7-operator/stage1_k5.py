"""Stage 1 for k = 5 (class 3): complete list of data up to C(y), t = 0, 1, 2.

Any g in C(y) maps a datum T to the datum g^-1 T g, and its Lagrangian T(R) to (T(R))g.  So every C(y)-orbit of data
contains an operator whose Lagrangian is one of the 394 orbit representatives of k5_orbits.py, whatever t is.  We
generate all glued operators (q >= 8 on N and R) with Lagrangian in that set and test each one (q on K, character,
primal/dual Lambda_P).  The set is not C(y)-closed, so no orbit reduction is applied (duplicates are harmless).
Output data_complete/k5_c3_t<t>.json.   Usage: python3 stage1_k5.py t [t ...]"""
import sys, re, json, runpy, collections, time
import numpy as np
import operator_search as o
src = open(f'{o.HERE}/k5_orbits.py').read().split("o.F7_subspaces = lambda kk: iter(reps)")[0]
ns = runpy.run_path(f'{o.HERE}/k5_orbits.py', run_name='not_main') if False else None
g = {}
exec(compile(src, 'k5_orbits_head', 'exec'), g)
reps = g['reps']; print(len(reps), 'Lagrangian orbit representatives', flush=True)
o.F7_subspaces = lambda kk: iter(reps)
import stage1
stage1.F7 = None
ts = [int(a) for a in sys.argv[1:]]
stage1.watchdog()
t0 = time.time()
k, glued, yr = stage1.glued_all(3, set(ts)); assert k == 5
for t in ts:
    Ts = glued.get(t, []); d = 12-2*k-t
    print(f'k=5 class 3 t={t} d={d}: {len(Ts)} glued operators with representative Lagrangians ({time.time()-t0:.0f}s)', flush=True)
    recs = []
    for Tr in Ts:
        q = stage1.qmin(stage1.M(Tr.tolist())); rec = dict(T=Tr.tolist(), orbit=None, q=q)
        if q is not None and q >= 8:
            v7, mp, md = stage1.verdict(yr, Tr); a = (t + 5*k - v7)//2
            rec.update(a=a, char=[t, a, t+k-a, d, k], primal_le14=mp, dual_le14=md, survives=(mp == 0 and md == 0))
        recs.append(rec); print('  ', {x: rec[x] for x in rec if x != 'T'}, flush=True)
    json.dump(dict(k=k, cls=3, t=t, d=d, y=yr.tolist(), glued=len(Ts), orbits=recs, complete=True,
                   note='one operator set per Lagrangian orbit representative; not reduced'), open(stage1.OUT/f'k5_c3_t{t}.json', 'w'))
    chars = collections.Counter(tuple(r['char']) for r in recs if 'char' in r)
    surv = collections.Counter(tuple(r['char']) for r in recs if r.get('survives'))
    print(f'  summary t={t}: q>=8 operators per character {dict(chars)}; surviving {dict(surv)}', flush=True)
