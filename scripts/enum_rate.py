#!/usr/bin/env python3
# A2 timing run: random genus member (150 two-neighbour steps from 8(A4+sqrt5 A4*)), BKZ-30, rigorous fplll enumeration to norms 6, 8; compares with node_estimate.
import sys; sys.argv=['x']; sys.path.insert(0,'/home/user/e-type/scripts')
import enum_calibrate as EC, random, time, json
from fpylll import IntegerMatrix, GSO, LLL, BKZ, Enumeration, EnumerationError
from fpylll.algorithms.bkz2 import BKZReduction
pari=EC.pari; n=64
A4 = pari("[2,-1,0,0;-1,2,-1,0;0,-1,2,-1;0,0,-1,2]"); A4d = 5*A4**-1
G = pari.matrix(n,n,[0]*(n*n)); blk = pari.matconcat(pari.matdiagonal([A4, A4d]))
for k in range(8):
    for i in range(8):
        for j in range(8): G[8*k+i,8*k+j]=blk[i,j]
rng=random.Random(int(sys.argv[1]) if False else 1); d=0
while d<150:
    Gn=EC.neighbour(G,rng)
    if Gn is None: continue
    R=pari.qflllgram(Gn); G=R.mattranspose()*Gn*R; d+=1
A = IntegerMatrix.from_matrix([[int(G[i,j]) for j in range(n)] for i in range(n)])
M = GSO.Mat(A, gram=True); M.update_gso(); LLL.Reduction(M)()
BKZReduction(M)(BKZ.Param(block_size=30, max_loops=4, flags=BKZ.MAX_LOOPS)); M.update_gso()
r=[M.get_r(i,i) for i in range(n)]
for R2 in (6,8):
    est=EC.node_estimate(r,R2)[0]
    E=Enumeration(M, nr_solutions=10**8); t=time.time()
    try: s=E.enumerate(0,n,R2+0.01,0); c=len(s)
    except EnumerationError: c=0
    dt=time.time()-t
    print(f"R={R2}: {c} sols, {dt:.1f}s, estimate {est:.2e} nodes -> {est/dt:.2e} est-nodes/s; fplll nodes {E.get_nodes() if hasattr(E,'get_nodes') else '?'}", flush=True)
