"""Existence check from a partial open_k2.py cache: glue the cached T_N (k = 2, given t) with all T_R and report the
q-minima of the glued operators on K.  A glued operator with q >= 8 proves that the triple survives step B;
an exclusion still needs the complete cache.   Usage: python3 glue_cache.py t"""
import glob, sys, collections, numpy as np
import open_k2 as ok
from operator_search import pari, M
t = int(sys.argv[1]); n = ok.n; TN = {}
fs = sorted(glob.glob(f'{ok.o.HERE}/cache_k2_t{t}/rep*.npy'))
for f in fs:
    for X in np.load(f): TN[X.tobytes()] = X + 3*np.eye(n, dtype=np.int64)
TN = list(TN.values()); good = []
for A in TN:
    Q = (7*np.eye(n, dtype=np.int64) - A)@ok.G
    img = pari.qflllgram(M(Q.tolist()), 4)[1]; Gm = img.mattranspose()*M(Q.tolist())*img
    if int(pari("(G)->#qfminim(G,7,1,2)[3]")(Gm)) == 0: good.append(A)
ntr, qs = ok.glue_and_q(good)
print(f't={t}: {len(fs)} representatives cached; {len(TN)} T_N, {len(good)} with q_N >= 8; {ntr} T_R; {len(qs)} glued; '
      f'q-min {dict(sorted(collections.Counter(qs).items()))}')
