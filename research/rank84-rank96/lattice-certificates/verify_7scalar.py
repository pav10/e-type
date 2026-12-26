"""Check every explicit short-vector witness on seven Coxeter--Todd blocks."""
from base import *
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import io,gzip,numpy as np
def arr(M):return np.array(M.python(),np.int64)
def powers(s,x):return np.array([np.linalg.matrix_power(s,j)@x for j in range(6)]).T
def normalizer(G,a,D):
    # An intertwiner is determined by the images of two suitable roots of norm four.
    n,_,W=p.qfminim(G,4,1000)
    assert n==2*len(W)==756
    M=arr(W);M=np.column_stack([M,-M])
    g=arr(G);s=arr(a)
    X=powers(s,M[:,0]);B=None
    for y in M.T:
        B=np.column_stack([X,powers(s,y)])
        if p.matdet(mat(B.tolist())):break
    K=mat(B.tolist())**-1
    J=B.T@g@B
    assert int(np.max(abs(B)))<100
    swaps=False
    for j in range(1,7):
        t=np.linalg.matrix_power(s,j)
        roots=np.stack([np.linalg.matrix_power(t,i)@M for i in range(6)])
        def matches(v):
            z=(roots*(g@M)[None,:,:]).sum(axis=1)
            return np.flatnonzero((z==v[:,None]).all(axis=0))
        ix=matches(J[0,:6]);iy=matches(J[6,6:])
        count=0
        for i in ix:
            X=roots[:,:,i].T
            result=X.T@g@M[:,iy]
            for w in iy[(result==J[:6,6,None]).all(axis=0)]:
                Y=roots[:,:,w].T
                R=mat(np.column_stack([X,Y]).tolist())*K
                if not Z(R):continue
                assert gram(R,G)==G and R*a==a**j*R
                if j==1 and R*D==-D*R:swaps=True
                count+=1
        assert count==84,(j,count)
    assert swaps
    z=(D-1)/2
    assert z**3==1 and Z(z) and gram(z,G)==G and z*a==a*z
    assert len({tuple(sum(ml(((-1)**s)*a**i*z**j),[])) for s in range(2) for i in range(7) for j in range(3)})==42
    say('all six powers conjugate, centralizer of order 84')
def short_vectors(path,check_aut=True):
    f=read(IN/'seven84codes.json')
    G,a,t,Q,D=[mat(f[k]) for k in ['G','a','t','Q','D']]
    assert G==mat(read(IN/'ctchecks.json')['G'])
    assert a**7==1 and a!=1 and gram(a,G)==G
    assert (a-1)**6%7==0 and p.Mod(t,7)==sum((a-1)**i*p.Mod((-1)**(i+1),7)/i for i in range(1,6))
    assert gram(D,G)==3*G and D*D==-3 and a*D==D*a
    if check_aut:normalizer(G,a,D)
    h=p.lift(p.Mod(gram(Q,G),7))
    assert all(int(h[i,j])==int(i+j==11)*(1 if (i%2+i//2)%2==0 else 6) for i in range(12) for j in range(12))
    F=arr(Q)
    assert not np.any((arr(D)@F-F*np.array([2,-2]*6))%7)
    assert not np.any((arr(t)@F[:,:10]-F[:,2:])%7)
    assert not np.any((arr(t)@F[:,10:])%7)
    R=np.loadtxt(path,dtype=np.int64)
    assert R.shape==(51361,21) and np.max(np.abs(R))<=100
    X=R[:,9:]
    assert np.array_equal(((X@arr(G))*X).sum(axis=1),R[:,0])
    assert np.array_equal((X@arr(p.lift(p.Mod(Q,7)**-1)).T%7),np.column_stack([np.zeros((len(X),4)),R[:,1:9]]))
    return R
def affine(mask):
    return [np.array([(a*j+b)%7 for j in range(7)]) for a in range(1,7) for b in range(7)
            if all((mask>>j^mask>>((a*j+b)%7))%2==0 for j in range(7))]
def restrict(k,M):
    A=np.zeros((7**(7-k),7),dtype=np.int64)
    A[:,k:]=np.arange(len(A))[:,None]//(7**np.arange(7-k))%7
    x=A[:,M].copy()
    for j in range(k):
        row=np.array([math.comb(i,j) for i in range(7)])
        x=(x-x[:,j,None]*row[None,:])%7
    return x[:,k:]@(7**np.arange(7-k))
def check(path,mask,R):
    W=np.loadtxt(path,dtype=np.int64)
    assert W.shape[1]==15 and 0<=W.min() and W[:,0].max()<7**7
    assert W[:,1::2].max()<len(R) and W[:,2::2].max()<=6
    counts=Counter()
    # Q gives the coefficients in the truncated polynomial variable t.
    # All products below are on small residues or signed short-vector coordinates.
    m=np.arange(7)
    for i in range(0,len(W),5000):
        T=W[i:i+5000]
        u=T[:,0,None]//(7**(3+m))%7
        v=T[:,0,None]//(7**m)%7
        u=np.pad(u[:,:4],[(0,0),(3,0)])[:,:,None]
        v=np.pad(v[:,:3],[(0,0),(4,0)])[:,:,None]
        vec=R[T[:,1::2]]
        n=vec[:,:,0].sum(axis=1)
        assert n.min()>0 and n.max()<112 and not np.any(n%14)
        counts.update((n//7).tolist())
        h=T[:,2::2,None]
        # Independent checks using exp(h t), followed by the inverse twist.
        A,B,C,D=[vec[:,:,j:j+2].copy() for j in (1,3,5,7)]
        for j in range(7):
            if (mask>>j)%2:
                for X in (A,B,C,D):X[:,j]=X[:,j,::-1]*[1,-1]
        D=(D+h*C+4*h*h*B+6*h*h*h*A)%7
        C=(C+h*B+4*h*h*A)%7
        B=(B+h*A)%7
        D=(D-u*B*[1,-1]-v*A)%7
        C=(C-u*A*[1,-1])%7
        for k,X in enumerate((A,B,C,D)):
            # Evaluations of polynomials of degree <= k+2 on F7.
            for j in range(4-k):assert not np.any(((m**j)@X)%7)
    U,V=W[:,0]//343,W[:,0]%343
    covered=np.zeros(7**7,dtype=bool)
    for S in affine(mask):
        covered[343*restrict(3,S)[U]+restrict(4,S)[V]]=True
    assert covered.all(),(mask,covered.sum())
    say('mask',mask,'cases',len(W),'covered',covered.sum(),'witness norms',counts)
def main():
    assert __debug__
    masks=[0,1,3,7,11]
    seen=set()
    for mask in masks:
        for a in range(1,7):
            for b in range(7):
                h=sum(((mask>>((a*i+b)%7))%2)<<i for i in range(7))
                seen.update([h,127-h])
    assert len(seen)==128
    with TemporaryDirectory() as tmp:
        raw=Path(tmp)/'short.txt';raw.write_bytes(gzip.decompress((IN/'short7.txt.gz').read_bytes()))
        R=short_vectors(raw)
        exe=Path(tmp)/'scalar'
        run(['g++','-O3','-std=c++17',root/'seven84scalar.cpp','-o',exe],check=True)
        for mask in masks if '--all-signs' in sys.argv else [0]:
            path=Path(tmp)/'out'
            with path.open('w') as f:run([exe,str(mask),raw],stdout=f,check=True)
            check(path,mask,R)
if __name__=='__main__':main()
