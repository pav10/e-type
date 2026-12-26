from ctaut import *
def stab(i,output=True):
    subs=read(IN/'CTdeep.json');W=np.array(subs[i],np.int64)
    V=vec(12)
    A=V[W[1<<np.arange(6)]].T.copy()
    assert np.array_equal((vec(6)@A.T%2)@(1<<np.arange(12)),W)
    G=np.array(read(IN/'CTcosets.json')['G'],np.int64)
    H=mat(A.tolist())
    B=np.array(p.lift(p.matinverseimage(p.Mod(tr(H)*mat(G.tolist()),2),p.Mod(e(6),2))).python(),np.int64)
    for j in range(6):
        for k in range(j):
            if B[:,k]@G@B[:,j]%2:B[:,j]^=A[:,k]
        if B[:,j]@G@B[:,j]%4:B[:,j]^=A[:,j]
    assert np.all((B.T@G@B)%2==0) and not np.any(np.diag(B.T@G@B)%4)
    R=np.concatenate((A,B),axis=1)
    K=(V@R.T%2)@(1<<np.arange(12))
    d=np.array(read(IN/'CTcosets.json')['dist'])
    X=d[K].reshape((64,64))
    J=np.stack([np.flatnonzero(x==4) for x in X[1:]])
    assert np.all((vec(6)[J]*vec(6)[1:,None,:]).sum(axis=2)%2==0)
    gs=gens()
    ix={tuple(sorted(q)):j for j,q in enumerate(subs)}
    perm=np.array([[ix[tuple(z)] for z in np.sort(g[subs],axis=1)] for g in gs])
    pos=np.full(len(subs),-1);pos[i]=0
    trans=[np.arange(4096)];ti=[np.arange(4096)]
    inv=K.argsort()
    genm={}
    where=[i]
    for j,h in enumerate(where):
        for t,g in enumerate(gs):
            y=perm[t,h]
            h1=g[trans[j]]
            if pos[y]<0:
                pos[y]=len(where);where.append(y)
                trans.append(h1);ti.append(h1.argsort());continue
            u=ti[pos[y]][h1]
            mats=inv[u[K[1<<np.arange(6)]]]
            assert np.all(mats<64)
            genm[tuple(mats)]=u[1<<np.arange(12)].tolist()
    say(i,len(trans),len(genm))
    ops=np.array(list(genm))
    if output:
        text='data:='+json.dumps([vec(6)[row].T.tolist() for row in ops])+';;\n'
        text+='idx:='+str(i)+';;\n'
        (IN/f'CTorder-{i}.g').write_text(text)
        mkout(IN/f'CTorder-{i}.json',dict(X=J.tolist(),basis=R.tolist(),mats=[list(map(int,z)) for z in genm],lift=list(genm.values())))
    return J
if __name__=='__main__':
    for i in [0,12]:stab(i)
