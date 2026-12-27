"""Stage 1 for k = 5 (class 3), all t: complete list of data up to C(y), reduced by Lagrangian stabilisers.

Every C(y)-orbit of data has a member whose Lagrangian T(R) is one of the 394 C(y)-orbit representatives S of
k5_orbits.py.  Two such members with the same S are C(y)-conjugate iff they are conjugate under Stab_C(y)(S).  So for
each S we generate the glued operators (q >= 8 on N and R) with that Lagrangian, reduce them by Stab(S) (all of its
elements, from an explicit enumeration of C(y), |C(y)| = 11664), and test one per orbit.  Closure of each operator set
under Stab(S) is asserted.  Output data_complete/k5_c3_t<t>.json.   Usage: python3 stage1_k5b.py t [t ...]"""
import sys, json, collections, time
import numpy as np
import operator_search as o
src = open(f'{o.HERE}/k5_orbits.py').read().split("o.F7_subspaces = lambda kk: iter(reps)")[0]
g = {}; exec(compile(src, 'k5_orbits_head', 'exec'), g)
reps, acts, CG, rref = g['reps'], g['acts'], g['CG'], g['rref']
import stage1
stage1.watchdog()
ts = set(int(a) for a in sys.argv[1:]); t0 = time.time()
# C(y) with its action on U_pi coordinates
gens = [(np.array(x, dtype=np.int64), A % 7) for x, A in zip(CG, acts)]
I12 = np.eye(12, dtype=np.int64); kk = len(reps[0][0]) if reps[0] else 5
elems = {I12.tobytes(): (I12, np.eye(acts[0].shape[0], dtype=np.int64))}; frontier = list(elems.values())
while frontier:
    nf = []
    for G, A in frontier:
        for Gg, Ag in gens:
            H = G@Gg
            if H.tobytes() not in elems:
                elems[H.tobytes()] = (H, (A@Ag) % 7); nf.append(elems[H.tobytes()])
    frontier = nf
print(f'{len(reps)} Lagrangian representatives; |C(y)| = {len(elems)} ({time.time()-t0:.0f}s)', flush=True)
assert len(elems) == 11664
memo = {}
orig_TN = stage1.enum_TN
def enum_TN_memo(N):
    key = str(N)
    if key not in memo: memo[key] = orig_TN(N)
    return memo[key]
stage1.enum_TN = enum_TN_memo
allrecs = collections.defaultdict(list); nglued = collections.Counter(); yr = None
for si, S in enumerate(reps):
    Sa = np.array(S, dtype=np.int64).reshape(-1, acts[0].shape[0]); Sc = rref(Sa) if len(S) else ()
    stab = [G for G, A in elems.values() if (rref((Sa@A) % 7) if len(S) else ()) == Sc]
    o.F7_subspaces = lambda k, S=S: iter([S])
    k, glued, yr = stage1.glued_all(3, ts)
    for t in sorted(ts):
        Ts = glued.get(t, [])
        if not Ts: continue
        nglued[t] += len(Ts)
        orb = stage1.orbits(Ts, stab)
        for rep, size in orb:
            Tr = Ts[rep]; q = stage1.qmin(stage1.M(Tr.tolist())); d = 12-2*k-t
            rec = dict(T=Tr.tolist(), lagrangian=si, stab=len(stab), orbit=size*len(elems)//len(stab), q=q)
            if q is not None and q >= 8:
                v7, mp, md = stage1.verdict(yr, Tr); a = (t + 5*k - v7)//2
                rec.update(a=a, char=[t, a, t+k-a, d, k], primal_le14=mp, dual_le14=md, survives=(mp == 0 and md == 0))
            allrecs[t].append(rec)
        print(f'  S{si}: |Stab| {len(stab)}, glued {dict((t, len(v)) for t, v in glued.items())}, orbits so far '
              f'{dict((t, len(v)) for t, v in allrecs.items())}, survivors '
              f'{dict((t, sum(1 for r in v if r.get("survives"))) for t, v in allrecs.items())} ({time.time()-t0:.0f}s)', flush=True)
for t in sorted(ts):
    recs = allrecs[t]; d = 12-10-t
    json.dump(dict(k=5, cls=3, t=t, d=d, y=yr.tolist(), glued_with_rep_lagrangian=nglued[t], orbits=recs, complete=True,
                   note='one record per Stab(S)-orbit, S running over C(y)-orbit representatives of Lagrangians; '
                        'orbit = size of the C(y)-orbit of the datum'), open(stage1.OUT/f'k5_c3_t{t}.json', 'w'))
    chars = collections.Counter(tuple(r['char']) for r in recs if 'char' in r)
    surv = collections.Counter(tuple(r['char']) for r in recs if r.get('survives'))
    print(f'summary t={t}: orbits {len(recs)}, total C(y)-orbit size {sum(r["orbit"] for r in recs)}; q>=8 per character '
          f'{dict(chars)}; surviving {dict(surv)}', flush=True)
