"""Merge all k = 0 data (exp2.json, exp4_r*.json, exp8[_t<t>]_X*.json) into one list of Aut(K)-classes per t
(qfisom on the pair [B, (T+1)B]); writes data_k0/k0_classes.json and prints, per t, the numbers of classes with q >= 8
that die / survive stage 2."""
import json, glob, collections, numpy as np
from k0_neighbour import pari, M_, L_
import stage1
B0 = np.array(json.load(open('gram.json')), dtype=np.int64); I = np.eye(12, dtype=np.int64)
V0 = np.array(L_(pari('(G)->qfminim(G,4,,0)[3]')(M_(B0.tolist()))), dtype=np.int64).T
recs = []
for f in ['data_k0/exp2.json'] + sorted(glob.glob('data_k0/exp4_r*.json')) + sorted(glob.glob('data_k0/exp8*_X*.json')) + sorted(glob.glob('data_k0/partial_t*_X*.json')):
    d = json.load(open(f)); rs = d if isinstance(d, list) else d.get('records', d.get('recs'))
    for r in rs:
        if 'T' in r and r.get('q') is not None and r['q'] >= 8: recs.append((f, r))
classes = collections.defaultdict(list)       # key -> list of [A, T, t, q, survives, sources]
for f, r in recs:
    T = np.array(r['T'], dtype=np.int64); t = int(round((np.trace(T)+12)/8))
    if t not in (2, 3, 4, 6): continue
    A = (T + I)@B0
    key = (t, r['q'], tuple(sorted(collections.Counter(np.einsum('ij,jk,ik->i', V0, A, V0).tolist()).items())))
    for c in classes[key]:
        if pari('(a,b,c,d)->qfisom([a,b],[c,d])')(M_(B0.tolist()), M_(c[0].tolist()), M_(B0.tolist()), M_(A.tolist())) != 0:
            c[5].append(f); break
    else:
        sv = r.get('survives')
        if sv is None:
            v7, mp, md = stage1.verdict(I, T); sv = (mp == 0 and md == 0)
        classes[key].append([A, T, t, r['q'], bool(sv), [f]])
out = []; summ = collections.Counter()
for key, cs in classes.items():
    for A, T, t, q, sv, src in cs:
        out.append(dict(t=t, q=q, survives=sv, T=T.tolist(), sources=sorted(set(src)))); summ[(t, sv)] += 1
json.dump(out, open('data_k0/k0_classes.json', 'w'))
for t in (2, 3, 4, 6): print(f't={t}: {summ[(t, False)]} classes die, {summ[(t, True)]} survive stage 2')
