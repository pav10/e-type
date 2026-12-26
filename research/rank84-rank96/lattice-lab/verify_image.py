"""Independent check of the simple or parabolic matrix algebras in the PSL cases."""
from verify_psl17 import extract,p
from collections import deque
def span2(gens):
    # Binary matrices encoded row by row.
    d=len(gens[0])
    def encode(A):
        return [sum((int(v)&1)<<i for i,v in enumerate(r)) for r in p.mattranspose(A)]
    def mul(u,v):
        a=0
        while u:
            t=u&-u
            a^=v[t.bit_length()-1]
            u^=t
        return a
    def times(A,B):
        return [mul(v,B) for v in A]
    gen=[encode(A) for A in gens]
    queue=deque([[1<<i for i in range(d)]])
    piv={}
    while queue:
        A=queue.popleft();x=sum(r<<(i*d) for i,r in enumerate(A))
        while x:
            k=x.bit_length()-1
            if k not in piv:
                piv[k]=x
                for g in gen:queue.append(times(A,g))
                break
            x^=piv[k]
    return len(piv)
def span(gens,r):
    if r==2:return span2(gens)
    d=len(gens[0])
    u=p.Mod(p.matid(d),r)
    s=p.Mod(p.matid(d),r)
    Y=[]
    for count in range(12):
        if count==0:X=p.Mat(p.Col(p.concat(list(u))))
        else:
            mats=[g*h for g in gens for h in Y]
            X=p.matconcat([X,p.Mat([p.Col(p.concat(list(M))) for M in mats])])
        indices=p.matindexrank(X)[1]
        if len(indices)==len(Y):break
        X=p.Mat([X[int(j)-1] for j in indices])
        Y=[p.matrix(d,d,list(z)).mattranspose() for z in X]
    return len(Y)
def restrict(S,T,R,l,r):
    W=p.matker(p.Mod(R-l,r))
    assert len(W)==16
    return [p.matinverseimage(W,h*W) for h in (S,T)]
def main():
    for f in [False,True]:
        Q,S,T,*rr=extract('psl17-1' if f else 'psl17q--1',f)
        assert span([S,T]+rr,2)==256*(3 if f else 1)
        print('mod 2 verified',f,flush=True)
        assert span(restrict(S,T,rr[0],-1,3) if f else [S,T],3)==256
        print('mod 3 verified',f,flush=True)
        for r,a in ([(7,7),(13,15),(14,3)] if f else [(0,5)]):
            X=restrict(S,T,rr[0],r,17) if f else [S,T]
            z=span(X,17)
            print('mod 17',f,r,z,'expected',256-a*(16-a),flush=True)
            assert z==256-a*(16-a)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
