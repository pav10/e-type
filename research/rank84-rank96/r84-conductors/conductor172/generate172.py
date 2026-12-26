from etype.core import pari as p, bkz_shortest
from coverage172 import H,REPS,R,S,PRIME
from pathlib import Path
import json,time,sys
tr=p.mattranspose
def blk(A,B,C,D):
    return tr(p.matconcat([tr(p.matconcat([A,B])),tr(p.matconcat([C,D]))]))
def gram(X,G):
    return tr(X)*G*X
Z=p("matrix(42,42,i,j,if(j==42,-1,i==j+1))")
Q=p("matrix(42,42,i,j,43*(i==j)-1)")
D=sum((1 if pow(i,21,43)==1 else -1)*Z**i for i in range(1,43))
A=blk(2*Q,-13*Q*D/43,13*Q*D/43,2*Q)
assert A==tr(A)
U=p.matid(42)
E=p.matid(84)
X=blk(Z,0*Z,0*Z,Z)
Y=blk(0*Z,-U,U,0*Z)
def hn(B):
    d=p.denominator(B)
    return p.mathnf(d*B)/d
def generators():
    for h in H:
        r=pow(R,h,PRIME)
        f=(E+S*Y)*sum(pow(r,j,PRIME)*X**j for j in range(43))
        yield X-r*E,Y-S*E,f/PRIME
def step(B):
    for u,v,w in gens:
        B=hn(p.matconcat([PRIME*B,u*B,v*B,w*B]))
        assert abs(p.matdet(B))==1
    return B
def search(k,B):
    path=Path('w172-%d.json'%k)
    if path.exists():return
    C=(E-X)**-10*B
    G=gram(C,A)
    assert p.denominator(G)==1 and p.matdet(G)==3**42
    n,v=bkz_shortest(G,block=40,target=14,input_coords=True)
    assert p.Vec(v)*G*p.Col(v)==n
    print(k,'norm',n,time.time()-t,flush=True)
    if n<16:
        x=PRIME**k*B*p.Col(v)
        assert p.denominator(x)==1
        path.write_text(json.dumps([list(map(int,x[:42])),list(map(int,x[42:]))]))
if __name__=='__main__':
    t=time.time()
    gens=list(generators())
    B=E
    for k in range(max(REPS)+1):
        if k:B=step(B)
        print('model',k,time.time()-t,flush=True)
        if k in REPS:search(k,B)
