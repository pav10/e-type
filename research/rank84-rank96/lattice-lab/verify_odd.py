"""Nonzero fixed spaces for split 13:12 and 19:18, using exact arithmetic.
Requires Python 3.10+ and NumPy. No lattice reduction is run by this verifier.
"""
from pathlib import Path
from fractions import Fraction as Fr
from itertools import combinations_with_replacement,product,combinations,permutations
from collections import Counter
from functools import lru_cache
from math import gcd,prod,factorial
import json,numpy as np
here=Path(__file__).resolve().parent
def get(f):return json.loads((here/'proofs'/f).read_text())
def read(f):return json.loads((here/'inputs'/f).read_text())
@lru_cache(None)
def phi(n):return sum(gcd(i,n)==1 for i in range(n))
def gamma_power(d):
    small={1:1,2:Fr(4,3),3:2,4:4,5:8,6:Fr(64,3),7:64,8:256}
    if d in small:return small[d]
    pi=Fr(314159,100000)
    if d%2==0:return (2/pi)**d*factorial(d//2+1)**2
    return (2/pi)**d*pi*Fr(prod(range(1,d+3,2)),2**((d+3)//2))**2
def prime_type(p):
    n=7 if p==13 else 5
    for r in range(1,96//(p-1)+1):
        d=min(r*(p-1),96-r*(p-1))
        for s in range(r%2,min(r,d)+1,2):
            if d and p**s*gamma_power(d)>=10**d:assert r==n==s
def res(a,b):
    m,n=max(a,b),min(a,b)
    if m%n:return 1
    r=m//n
    for q in [2,3]:
        z=r
        while z%q==0:z//=q
        if z==1:return q**phi(n)
    return 1
def expressions(p,idx):
    n=7 if p==13 else 5
    e=p-1;f=96-e*n
    eigs=list(idx)+[e-j for j in idx]+[e//2]*(n-2*len(idx))
    freq=Counter(eigs);ds=[d for d in range(1,p) if e%d==0]
    required={d:max([0]+[freq[i] for i in range(1,p) if e//gcd(e,i)==d]) for d in ds}
    def tuples(left,r):
        if not left:
            if r==0:yield ()
            return
        d=left[0]
        for v in range(required[d],r//phi(d)+1):
            for t in tuples(left[1:],r-v*phi(d)):yield (v,)+t
    for vals in tuples(ds,f):
        u=dict(zip(ds,vals))
        active={d for d in ds if u[d]}
        fails=False
        for size in range(1,len(active)):
            for part in combinations(active,size):
                k=sum(1 for i in eigs if e//gcd(e,i) in part)
                r=sum(u[d]*phi(d) for d in part)
                m=p**k*prod(res(a,b)**min(u[a],u[b]) for a in part for b in active-set(part))
                if m*gamma_power(r)<10**r:fails=True;break
            if fails:break
        if not fails:yield u
def shapes(p):
    n=7 if p==13 else 5
    for r in range(n//2+1):
        for idx in combinations_with_replacement(range(1,(p-1)//2),r):
            if any(expressions(p,idx)):yield idx
def signedline(u,p):
    return min(tuple(sorted(min((t*x)%p,(-t*x)%p) for x in u)) for t in range(1,(p+1)//2))
def starters(p,n):
    return sorted({signedline(u,p) for u in combinations_with_replacement(range(1+p//2),n)
                   if any(u) and sum(t*t for t in u)%p==0})
def rank(a,p):
    if not a:return 0
    R=[list(map(int,x)) for x in a];r=0
    for j in range(len(R[0])):
        i=next((l for l in range(r,len(R)) if R[l][j]%p),None)
        if i is None:continue
        R[r],R[i]=R[i],R[r]
        z=pow(R[r][j],-1,p)
        for l in range(r+1,len(R)):
            if R[l][j]%p:R[l]=[(b-R[l][j]*z*c)%p for b,c in zip(R[l],R[r])]
        r+=1
    return r
def dot(x,y):return sum(int(a)*int(b) for a,b in zip(x,y))
def is_isotropic(U,p):
    return rank(U,p)==len(U) and all(dot(x,y)%p==0 for x in U for y in U)
def lines(d,p):
    for j in range(d):
        for t in product(range(p),repeat=d-1-j):yield [0]*j+[1]+list(t)
def subhyper(U,p):
    for w in lines(len(U),p):
        j=w.index(1)
        yield [[(x-w[i]*y)%p for x,y in zip(a,U[j])] for i,a in enumerate(U) if i!=j]
def extensions(U,p):
    # Collect representatives of the quotient U^perp/U by elementary elimination.
    a=np.array(U,np.int64);n=a.shape[1];r=len(U)
    V=np.column_stack((a.T,np.eye(n,dtype=np.int64)))
    piv=[]
    for i in range(r):
        z=next(j for j in range(i,n) if V[j,i]%p)
        V[[i,z]]=V[[z,i]]
        V[i]=V[i]*pow(int(V[i,i]),-1,p)%p
        for j in range(n):
            if j!=i:V[j]=(V[j]-V[j,i]*V[i])%p
    basis=U[:];q=[]
    for x in V[r:,r:].tolist():
        if rank(basis+[x],p)>len(basis):
            basis.append(x);q.append(x)
    assert len(q)==n-2*r
    X=np.array(list(lines(len(q),p)),np.int64)@np.array(q)%p
    Z=X[(X*X).sum(axis=1)%p==0]
    assert len(Z)==(p**(n-2*r-1)-1)//(p-1)
    return Z.tolist()
counts=Counter()
def verify(p,rec,c):
    m,neg,v=rec
    n=7 if p==13 else 5
    g=2
    assert len({pow(g,j,p) for j in range(p-1)})==p-1
    ell=(p-1)//m
    assert len(v)==n*ell and all(type(x)==int for x in v)
    Y=[None]*p
    for i in range(ell):
        for j in range(m):
            Y[pow(g,i+ell*j,p)]=[(-1 if neg and j%2 else 1)*x for x in v[i*n:(i+1)*n]]
    Y[0]=[-sum(q) for q in zip(*Y[1:])]
    s=sum(dot(x,x) for x in Y)
    assert 0<s<10*p and s%(2*p)==0
    for t in range(1,p-1):
        w=[sum(pow(j,t,p)*x for j,x in enumerate(col))%p for col in zip(*Y)]
        if not any(w):continue
        if t<=(p-1)//2:
            assert t in c and rank(c[t]+[w],p)==len(c[t])
        else:
            assert p-t in c and all(dot(x,w)%p==0 for x in c[p-t])
    counts[(p,m,neg,s//p)]+=1
def check19():
    prime_type(19)
    assert set(shapes(19))=={(),(3,),(6,),(3,3)}
    raw=get('odd19.json')
    allowed=set()
    for ix,V,record in raw:
        assert ix in ([],[3],[6],[3,3]) and len(ix)==len(V)
        assert is_isotropic(V,19)
        k=tuple(ix),tuple(map(tuple,V))
        assert k not in allowed;allowed.add(k)
        lower=ix[0] if ix else 9
        verify(19,record,{t:(V if t>lower else []) for t in range(1,10)})
    assert ((),()) in allowed
    plane_count=0
    for w in starters(19,5):
        for a in [3,6]:assert ((a,),(w,)) in allowed
        U=[list(w)]
        # The representatives supplied over w have the specified minimum
        # line, and cover every plane through w with that property.
        V=[list(z[1]) for k,z in allowed if k==(3,3) and z[0]==w]
        for v in extensions(U,19):
            if any(signedline([a+t*b for a,b in zip(v,w)],19)<w for t in range(19)):continue
            assert any(rank(U+[v,z],19)==2 for z in V)
            plane_count+=1
    assert plane_count==60
    print('Order 19 with fixed space. Moving-lattice cases',len(raw),flush=True)
@lru_cache(None)
def pbases(d):return np.array(list(permutations(range(7),d)),np.int64)
def canonical(A,d):
    # Normalize a tuple of independent columns to standard position, allowing
    # either sign on each. Encoding the resulting signed column multiset is
    # sufficient: a common code gives an actual signed permutation equivalence.
    V=np.asarray(A,np.int64)
    C=V.transpose(0,2,1)[:,pbases(d)]
    if d==2:
        a,b=C[:,:,0,:],C[:,:,1,:]
        D=np.stack((b,-a),axis=2)[...,::-1].copy()
        D[:,:,:,1]*=-1
    else:
        a,b,c=C[:,:,0,:],C[:,:,1,:],C[:,:,2,:]
        D=np.stack([np.cross(b,c),np.cross(c,a),np.cross(a,b)],axis=2)
    inv=np.array([0]+[pow(i,-1,13) for i in range(1,13)])
    z=inv[(a*D[:,:,0]).sum(axis=2)%13]
    assert np.all(np.any(z,axis=1))
    D=D*z[:,:,None,None]%13
    assert np.all((D@C.transpose(0,1,3,2)-np.eye(d,dtype=np.int64)*(z!=0)[:,:,None,None])%13==0)
    X=D@V[:,None]%13
    out=[]
    for signs in product((1,-1),repeat=d-1):
        W=X*np.array((1,)+signs)[None,None,:,None]%13
        b=(13**np.arange(d))[None,None,:,None]
        vals=np.minimum((W*b).sum(axis=2),((-W%13)*b).sum(axis=2))
        vals.sort(axis=2);vals[z==0]=9999
        out.append(vals)
    Y=np.concatenate(out,axis=1)
    valid=np.ones(Y.shape[:2],bool)
    for k in range(7):
        x=Y[:,:,k]
        valid&=x==np.where(valid,x,10000).min(axis=1)[:,None]
    return [tuple(map(int,s)) for s in Y[np.arange(len(Y)),valid.argmax(axis=1)]]
def canonical_list(A,d):
    out=set()
    for j in range(0,len(A),64):out.update(canonical(A[j:j+64],d))
    return out
def bases13():
    S=read('odd13U.json')
    assert S[0]==[[]] and S[1]==[[list(u)] for u in starters(13,7)]
    for r in [2,3]:
        keys=canonical_list(S[r],r)
        assert all(is_isotropic(U,13) for U in S[r])
        assert len(keys)==len(S[r])
        for U in S[r-1]:
            lifts=[U+[v] for v in extensions(U,13)]
            assert canonical_list(lifts,r)<=keys
    print('Order 13 with fixed space. Signed permutation orbits',list(map(len,S)),flush=True)
    return S
def check13():
    prime_type(13)
    assert set(shapes(13))=={(),(2,2),(3,3),(1,2,3),(1,3,4),(2,2,2),(2,2,4),(2,3,5),(3,4,5)}
    S=bases13()
    for name,r in [('',0),('22',2),('222',3)]:
        xs=read('odd13-'+name+'.json')
        assert len(xs)==len(S[r])
        for X,rec in zip(S[r],xs):
            assert rec[:2] in [[4,False],[6,False]]
            verify(13,rec,{4:X,5:X,6:X})
    extras=read('odd13coarse-3.json')
    assert len(extras)==len(S[3])
    minus={(i,t):w for i,t,w in read('odd13minus.json')}
    layer={(i,t):w for i,t,w in read('odd13layer-3.json')}
    last={(i,t):w for i,t,k,w in read('odd13_224_134.json') if k=='224'}
    for i,U in enumerate(S[3]):
        if extras[i]:
            m,sign,w=extras[i]
            assert m in [4,6] and not sign
            # D4 vanishes identically and D8 is perpendicular to U.
            verify(13,extras[i],{4:[],5:U,6:U})
            continue
        # C2=C3=0 or an arbitrary line in U.
        for j,t in enumerate(lines(3,13)):
            A=[(np.array(t)@np.array(U)%13).tolist()]
            verify(13,[4,True,minus[i,j]],{2:A,3:A,6:U})
        verify(13,[4,True,minus[i,'345']],{2:[],3:[],6:U})
        # C2 zero, C3=C4 a plane, C5=C6=U.
        for j,W in enumerate(subhyper(U,13)):
            rec=[4,False,layer[i,j]] if layer[i,j] else last[i,j]
            verify(13,rec,{1:[],2:[],3:W,4:W,5:U,6:U})
    print('All required 13:12 moving-lattice flags verified.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    check19();check13()
    print(counts)
