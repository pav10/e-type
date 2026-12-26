"""Binary graph gluings for P48n: retain a prescribed symmetry on both sides."""
from base import *
import numpy as np
def closure(gens,ident,mod=False,limit=10000):
    queue=[ident]; seen={ident.tobytes()}
    for h in queue:
        for g in gens:
            z=h@g
            if mod:z&=1
            k=z.tobytes()
            if k not in seen:
                queue.append(z);seen.add(k)
                assert len(seen)<=limit
    return queue
def arr(z,dtype=np.int64):return np.array(ml(z) if hasattr(z,'type') else z,dtype=dtype)
def getdata():
    j=read(IN/'P48.json');s=arr(j['sigma']);H=list(map(arr,j['gensH']));T=list(map(arr,j['gensT']))
    n=48;Id=np.eye(n,dtype=np.int64)
    G=arr(j['G'])
    assert np.array_equal(s.T@G@s,G) and np.array_equal(np.linalg.matrix_power(s,13),Id)
    return G,s,H,T,Id

def normalizer(H,s,Id,G):
    D=closure(H,Id)
    assert len(D)==4368
    gens={j:[] for j in range(1,13)}
    # a fixed, separating probe
    v=Id[0]; sv=np.array([np.linalg.matrix_power(s,j) for j in range(13)])
    for y in D:
        if not np.array_equal(y.T@G@y,G):raise ArithmeticError()
        ys=y@s
        for k in np.flatnonzero(np.all((sv@(y@v))==(ys@v),axis=1)):
            if np.array_equal(ys,sv[k]@y):gens[int(k)].append(y)
    return gens

def commutant(gens):
    '''Basis over F2 of endomorphisms commuting with generators, in row-major coordinates.'''
    n=len(gens[0]);X=np.eye(n,dtype=np.uint8)
    R=None;size=n*n
    for gen in gens:
        A=np.array(gen%2,dtype=np.uint8)
        Y=np.kron(A,X)^np.kron(X,A.T)
        if R is not None:Y=(Y@R)&1
        # Same result as the GAP endomorphism equations. PARI uses packed binary arithmetic.
        q=p('a->lift(matker(Mod(a,2)))')(mat(Y.tolist()))
        Z=arr(q,np.uint8)
        R=Z if R is None else ((R@Z)&1)
        say('endomorphism dimension',R.shape[1])
    return R.T.reshape(-1,n,n).copy()
def isometry_conditions(G,M):
    n=len(G);gt=np.triu(G).copy()
    for i in range(n):gt[i,i]=G[i,i]//2
    Q=(gt%2).astype(np.uint8)
    return np.array_equal((M.T@(G%2)@M)%2,G%2) and np.all(((M.T@Q@M).diagonal()&1)==(Q.diagonal()&1))
def adjoint_units(B,G):
    n=len(G);d=len(B)
    Gi=arr(mat(G.tolist())**-1)%2
    adj=(Gi@B.transpose((0,2,1))@(G%2))&1
    # product coordinates from independent entries of B
    proj=np.array([int(a)-1 for a in p.matindexrank(p.Mod(mat(B.reshape(d,-1).tolist()),2))[1]])
    co=B.reshape(d,-1)[:,proj]
    inv=arr(p.lift(p.Mod(mat(co.tolist()),2)**-1),np.uint8)
    table=(((adj[:,None,:,:]@B[None,:,:,:])&1).reshape(d,d,-1)[:,:,proj]@inv)&1
    assert np.array_equal(((table@B.reshape(d,-1))&1),((adj[:,None,:,:]@B[None,:,:,:])&1).reshape(d,d,-1))
    vec=np.eye(n,dtype=np.uint8).reshape(-1)[proj]@inv&1
    assert d<=22
    for l in range(0,2**d,1<<14):
        rows=((np.arange(l,min(l+(1<<14),2**d))[:,None]>>np.arange(d))&1).astype(np.uint8)
        R=(rows@table.reshape(d,-1)).reshape(-1,d,d)
        C=np.einsum('ijk,ij->ik',R,rows,optimize=False)&1
        for x in rows[np.all(C==vec,axis=1)]:
            A=(x@B.reshape(d,-1)).reshape(n,n)&1
            assert isometry_conditions(G,A)
            yield A
def find_reps(lst,aut,extranorm=[]):
    def key(A):return np.packbits(A).tobytes()
    allkeys={key(z) for z in lst};left=allkeys.copy()
    representatives=[]
    for z0 in lst:
        if key(z0) not in left:continue
        todo=[z0];left.remove(key(z0))
        for z in todo:
            for h in [w@z&1 for w in aut]+[z@w&1 for w in aut]+[a@z@b&1 for a,b in extranorm]:
                k=key(h)
                assert k in allkeys
                if k in left:left.remove(k);todo.append(h)
        representatives.append((z0,len(todo)))
    assert not left
    return representatives
def glue_matrix(G,f):
    n=len(f); C=mat([[int(x) for x in row] for row in f])
    M=p('A->my(n=#A,Z=matrix(n,n),id=matid(n));matconcat([id,Z;A,2*id])')(C)
    H=gram(M,dsum(G,G))/2
    assert formok(H)
    return H
def main():
    G,s,H,T,I=getdata()
    N=normalizer(H,s,I,G)
    say('normalizer',[(k,len(v)) for k,v in N.items() if v])
    for label,gs in [('H',H),('N',[s,N[2][0]])]:
        B=commutant(gs)
        if len(B)>22:continue
        lst=list(adjoint_units(B,G))
        say(label,'total',len(lst))
        aut=[(x%2).astype(np.uint8) for x in T]
        more=[((x%2).astype(np.uint8),(arr(mat(x.tolist())**-1)%2).astype(np.uint8)) for x in N[1] if not np.array_equal((x@gs[-1]-gs[-1]@x)%2,np.zeros_like(x))]
        if label=='H':more=[]
        if label=='N':
            for x in N[1]:
                if all(np.array_equal((x@g)%2,(g@x)%2) for g in gs):
                    aut.append((x%2).astype(np.uint8))
        reps=find_reps(lst,aut)
        say('reps',len(reps),Counter(l for A,l in reps))
        mkout(IN/f'glue-{label}.json',[dict(f=A.tolist(),size=l) for A,l in reps])
if __name__=='__main__':
    from collections import Counter
    main()
