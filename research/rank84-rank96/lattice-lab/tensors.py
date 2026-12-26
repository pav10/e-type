"""Hermitian tensor product using the integral projection of etype.core.tensor_OK.
Carry the multiplication by sqrt(-3) from the second factor for a duality certificate."""
from base import *
from etype.core import _kron
def product(A,B):
    d=A['d'];assert B['d']==d
    N,t=Kd(d)
    g,j,h,k = [mat(x[y]) for x in (A,B) for y in ('G','J')]
    l=3 if 'D' in B else 1
    m,n=len(g),len(h)
    assert m*n//2 == (84 if l==3 else 96)
    assert is_structure(g,j,(N,t)) and is_structure(h,k,(N,t))
    assert det(g)==d**(m//2) and det(h)==l**(n//2)
    if l==1:
        G,_=tensor_OK(g,j,h,k,(N,t))
        assert formok(G,l)
        return G,None
    D=mat(B['D'])
    assert D*k==k*D and dualok(h,D*h**-1)
    P1=_kron(j,e(n));P2=_kron(e(m),k)
    P=-(P1+P2-t)*(2*P1-t)
    C=p.mathnf(P)
    assert len(C)==m*n//2 and P*C==d*C
    H=gram(C,_kron(g,h))/d**2
    L=p.qflllgram(H,1);W=C*L
    G=gram(L,H)
    U=p.matinverseimage(W,_kron(e(m),D)*W)*G**-1
    assert formok(G,3) and dualok(G,U)
    return G,U
def sample(a,b,ids,block,outdir,limit=None):
    limit=limit or (14 if 'D' in b else 8)
    start=time.monotonic()
    g,u=product(a,b)
    v,x=bkz_shortest(g,block=block,target=limit,input_coords=True)
    assert q(col(x),g)==v>0
    obj=dict(factors=ids,norm=v,vector=x,G=ml(g),limit=limit,block=block)
    if u is not None:obj.update(U=ml(u))
    mkout(outdir/('-'.join(str(i) for i in ids)+'.json'),obj)
    say(ids,'norm',v,'excluded' if v<=limit else 'inconclusive',round(time.monotonic()-start,2))
    return v
def run(aa,bb,num,bl=30,roundrobin=False):
    a,b=read(IN/(aa+'.json')),read(IN/(bb+'.json'))
    if not a or not b:return
    out=OUT/'tensors'
    out.mkdir(exist_ok=True)
    if roundrobin:
        seq=(((i+k)%len(a),i) for k in range(len(a)) for i in range(len(b)))
    else:
        seq=((j,(j+i)%len(b)) for i in range(len(b)) for j in range(len(a)))
    for v,(i,j) in enumerate(seq):
        if v>=num:break
        ids=[aa,i,bb,j]
        path=out/('-'.join(str(k) for k in ids)+'.json')
        if path.exists() and (read(path)['norm']<=read(path)['limit'] or read(path)['block']>=bl):continue
        sample(a[i],b[j],ids,bl,out)
if __name__=='__main__': 
    for d in map(int,sys.argv[1:]):
        run(f'A3-d{d}-s32',f'B32-d{d}-s33',16,30,True)
