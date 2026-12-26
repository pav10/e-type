"""Isometry and stabilizer calculations for quaternionic rank four."""
from Q13 import *
from quaternion_frame import frame,vectors,pack
def forms(G,R):
    return [G]+[G*x for x in R]
def all_isoms(F,T,level=-1,given=()):
    b,C,I,den=F
    V,W,A,K=T
    n=len(C);d=len(I)
    assert abs(I).max()<10**10 and abs(W).max()<10**5
    opts=[np.flatnonzero((K==C[i,:,i]).all(axis=1))for i in range(n)]
    if any(not len(o)for o in opts):return
    for j,k in enumerate(given):opts[j]=np.array([k],np.int64)
    def walk(prefix,remaining):
        j=len(prefix)
        for x in remaining[0]:
            Q=prefix+[x]
            if j==n-1:
                M=W[Q].reshape(d,d).T@I
                if (M%den).any():continue
                yield M//den,Q
                return
            nextlist=[]
            for k,t in enumerate(remaining[1:],start=j+1):
                u=t[(V[t]@A[x].T==C[j,:,k]).all(axis=1)]
                if not len(u):break
                nextlist.append(u)
            else:
                r=next(walk(Q,nextlist),None)
                if r is not None:
                    yield r
                    return
    yield from walk([],opts)
def frame_indices(F,T):
    b,C,I,den=F;U=arr(tr((pack(I)/den)**-1))
    V,W,A,K=T
    opts=[]
    for i in range(len(C)):
        O=np.flatnonzero((K==C[i,:,i]).all(axis=1))
        ix=np.flatnonzero((W[O]==U[8*i:8*i+8]).all(axis=(1,2)))
        assert len(ix)==1
        opts.append(int(O[ix[0]]))
    return opts
def group(F,T,G,R):
    b,C,I,den=F
    V,W,A,K=T
    inds=frame_indices(F,T)
    order=1;generators=[];sizes=[]
    # Work from the last frame vector forwards. All generators already in hand fix the earlier vectors.
    for i in reversed(range(len(C))):
        candidates=np.flatnonzero((K==C[i,:,i]).all(axis=1))
        for j in range(i):
            candidates=candidates[(V[candidates]@A[inds[j]].T==C[j,:,i]).all(axis=1)]
        loc={V[k].tobytes():int(k)for k in candidates}
        orb={inds[i]}
        def finish():
            q0=list(orb)
            for a in q0:
                for y in generators:
                    k=loc[(y@V[a]).tobytes()]
                    if k not in orb:q0.append(k);orb.add(k)
        for k in candidates:
            if k in orb:continue
            found=next(all_isoms(F,T,given=inds[:i]+[k]),None)
            if found is None:continue
            u=found[0];x=pack(u)
            assert gram(x,G)==G and all(x*y==y*x for y in R)
            generators.append(u)
            finish()
        sizes.append((len(candidates),len(orb)));order*=len(orb)
    return int(order),list(map(pack,generators))
def fingerprint(T):
    V,W,A,K=T
    # inner products of the lowest shell under the full order
    nr=(A[:,0]*V).sum(axis=1)
    return tuple(sorted(Counter(map(tuple,K.tolist())).items()))
def trial():
    G,R,P=initial()
    t=time.time();F,T=frame(G,R,d=4)
    say('frame',time.time()-t,F[0],len(T[0]))
    a,g=group(F,T,G,R)
    say('order',a,'gens',len(g),'time',time.time()-t)
    assert a==24**4*24
if __name__=='__main__':trial()
