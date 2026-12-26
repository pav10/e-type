"""The Ind(C22, sign) model of SL(2,43) from gap/r84g_induce43c.g.
Form the class sum directly in a signed coset basis. Recover its spectral projection
from the cyclic subspace of a single coordinate; transitivity gives the multiplicity."""
from base import *
from itertools import product
import numpy as np
P=43
I=(1,0,0,1)
def mul(g,h):
    a,b,c,d=g; x,y,z,w=h
    return ((a*x+b*z)%P,(a*y+b*w)%P,(c*x+d*z)%P,(c*y+d*w)%P)
def power(x,n):
    v=I
    for i in range(n):v=mul(v,x)
    return v
def rot(a,b):return (a,b,(-b)%P,a)
r=next(rot(a,b) for a,b in product(range(P),repeat=2) if (a*a+b*b)%P==1 and power(rot(a,b),22)!=I and power(rot(a,b),4)!=I)
j=next((a,b,b,(-a)%P) for a,b in product(range(P),repeat=2) if (a*a+b*b)%P==P-1)
minus=power(r,22)
assert minus==(42,0,0,42) and power(j,2)==minus and mul(j,r)==mul(power(r,43),j)
D=[power(r,2*i) for i in range(22)]
def sl2():
    for a,b,c in product(range(P),repeat=3):
        if a:yield (a,b,c,((1+b*c)*pow(a,-1,P))%P)
        elif (b*c+1)%P==0:
            for d in range(P):yield (a,b,c,d)
def idx(g):
    a,b,c,d=g
    return ((a*P+b)*P+c)*P+d
def vecmul(g,h):
    a,b,c,d=g.T; x,y,z,w=h.T
    return (((((a*x+b*z)%P)*P+((a*y+b*w)%P))*P+((c*x+d*z)%P))*P+((c*y+d*w)%P))
def construct():
    t0=time.time()
    tr2=(D[1][0]+D[1][3])%P
    key=np.zeros(P**4,np.int32)
    reps=[];cl=[]
    for g in sl2():
        if (g[0]+g[3])%P==tr2:cl.append(g)
        if not key[idx(g)]:
            reps.append(g)
            for i,h in enumerate(D):key[idx(mul(h,g))]=(-1)**i*len(reps)
    n=len(reps)
    assert len(cl)==1806 and n==3612
    say('cosets',n,'class',len(cl),'torus',r,'inverter',j)
    CL=np.array(cl,dtype=np.int32)
    A=np.zeros((n,n),dtype=np.int16)
    for i,g in enumerate(reps):
        a=key[vecmul(np.array(g,np.int32),CL)]
        A[i]=np.bincount(abs(a),weights=np.sign(a),minlength=n+1)[1:].astype(np.int16)
    assert np.array_equal(A,A.T)
    a=(0,1,42,0); b=(1,1,0,1)
    acts=[]
    for h in (a,b,power(r,4),power(r,11),j):
        s=key[vecmul(np.array(reps,np.int32),np.array(h,np.int32))]
        signs=np.sign(s);perm=abs(s)-1
        assert sorted(perm)==list(range(n))
        assert np.array_equal(A[perm][:,perm]*signs[None,:]*signs[:,None],A)
        acts.append((np.argsort(perm),signs))
    say('matrix and commuting generators',round(time.time()-t0,2),'s')
    # Work in vectors constant up to sign along the stabilizer of e_0.
    H=reps[0];Hinv=(H[3],-H[1],-H[2],H[0]); h=mul(mul(Hinv,D[1]),H)
    s=key[vecmul(np.array(reps,np.int32),np.array(h,np.int32))]
    perm=abs(s)-1;sig=-np.sign(s)
    starts=[];rows=[];seen=set()
    for i in range(n):
        if i in seen:continue
        v=np.zeros(n,dtype=np.int32); x=i;f=1
        while x not in seen:
            seen.add(x);v[x]=f;f*=sig[x];x=perm[x]
        assert i==x
        if f==1:starts.append(i);rows.append(v)
    T=np.array(rows).T
    assert T[0,0]==1 and sum(abs(T[:,0]))==1
    At=A[starts].astype(np.int32) @ T
    # A commutes with right multiplication by h, so At determines the full orbit sums.
    B=mat(At.tolist())
    kernel=p.matker(B-86*e(len(B)))
    ss=mat(np.diag((T*T).sum(0)).tolist())
    g=gram(kernel,ss)
    y=kernel*(g**-1)*tr(kernel)*ss[0]
    mult=n*y[0];assert mult==84
    y/=p.content(y);init=T@np.array([int(x) for x in y],dtype=np.int64)
    assert np.array_equal(A@init,86*init)
    say('reduced matrix',len(B),'fixed basis',len(kernel),'multiplicity',mult,'max entry',max(abs(init)),round(time.time()-t0,2))
    # The full eigenspace is the orbit span of this projection of a coordinate.
    vs=[];vsP=[];piv=[];basis=[]
    def include(x):
        w=x%1009
        for k,v in zip(piv,basis):
            w=(w-w[k]*v)%1009
        j=np.flatnonzero(w)
        if not len(j):return
        k=int(j[0]);piv.append(k);basis.append((w*pow(int(w[k]),-1,1009))%1009)
        vs.append(x)
    include(init)
    for x in vs:
        for inv,sgn in acts[:2]:include((x*sgn)[inv])
        if len(vs)==84:break
    assert len(vs)==84
    V=np.array(vs).T
    say('obtained 84 columns',round(time.time()-t0,2))
    # Saturation via the dual of the row lattice. HNF in batches uses small memory.
    W=mat(V.tolist())
    R=tr(mat(V[piv].tolist()));R=p.mathnf(R)
    for k in range(0,n,128):
        R=p.mathnf(p.matconcat([R,mat(V[k:min(k+128,n)].T.tolist())]))
    Zb=W*tr(R**-1)
    assert Z(Zb)
    say('saturated',round(time.time()-t0,2))
    H=tr(Zb)*Zb
    U=p.qflllgram(H,1);H=gram(U,H);H/=p.content(H)
    Zb=Zb*U
    # Read the action back on an invertible minor. Test every row.
    vals=[[int(v) for v in a] for a in tr(Zb)]
    sub=mat([vals[i] for i in piv])**-1
    gens=[]
    for inv,sgn in acts:
        t=mat([[int(sgn[j])*z for z in vals[j]] for j in inv])
        C=sub*mat([[int(sgn[inv[i]])*z for z in vals[inv[i]]] for i in piv])
        assert Z(C) and Zb*C==t and gram(C,H)==H
        gens.append(C)
    a,b,c,i,jj=gens
    assert c**11==e(84) and c!=e(84)
    assert i*i==jj*jj==-e(84) and i*jj==-jj*i and i*c==c*i and jj*c*jj**-1==c**-1
    F=p.matrixqz(p.matker(c-e(84)),-2); gf=gram(F,H)
    assert len(F)==4
    say('ambient determinant',p.factor(det(H)),'even',is_even(H),'min diagonal',min(H[k,k] for k in range(84)))
    say('fixed, rank',len(F),'det',p.factor(det(gf)),'gram',gf)
    mkout(OUT/'sl43.json',dict(G=ml(H),gens=[ml(u) for u in gens],fixed=ml(F),multiplicity=int(mult),stabilizer_dim=len(B),r=list(r),normalizer=list(j)))
    say('time',round(time.time()-t0,2))
if __name__=='__main__':construct()
