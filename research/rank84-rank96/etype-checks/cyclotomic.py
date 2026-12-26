"""Construct and check a sample of cyclotomic trace lattices. Run from the e-type root."""
import json, sys, itertools, pathlib
sys.path.insert(0,'.')
from etype.core import pari as p, is_even, bkz_shortest
OUT = pathlib.Path(__file__).parent
def matrix(A):
    return [[int(x) for x in row] for row in A.mattranspose()]
def construct(m, twist=False):
    p(f'm={m};K=nfinit(polcyclo(m));z=Mod(x,K.pol);s=lift(1/z);n=poldegree(K.pol)')
    n=int(p('n'))
    assert n in (84,96)
    ell,minimum=(3,16) if n==84 else (1,10)
    scale=m//ell
    p('C=matrix(n,n,i,j,polcoef(K.zk[j],i-1));tr=vector(n,i,trace(z^(i-1)));T=matrix(n,n,i,j,tr[abs(i-j)+1]);TT=C~*T*C')
    assert p('matdet(TT)==abs(K.disc)')
    T=p('TT')
    if ell==3:
        D=p('matconcat(vector(n,i,nfalgtobasis(K,(1+2*z^(m/3))*nfbasistoalg(K,matid(n)[,i]))))')
    pairs=[]
    base=p('matid(n)')
    for q,e in zip(*p.factor(scale)):
        q,e=int(q),int(e)
        k=q**(e-1)
        if q==2:
            base=p('idealhnf(K,1+z^(m/4))')
            continue
        primes=list(p(f'apply(a->idealhnf(K,a),idealprimedec(K,{q}))'))
        while primes:
            a=primes.pop(0)
            b=p('nfgaloisapply')(p('K'),p('s'),a)
            assert b in primes
            primes.remove(b)
            pairs.append((a,b,k))
    def ideal(a,j):
        return p('idealhnf')(p('K'),p('idealpow')(p('K'),a,j))
    def prod(h,g):
        return p('idealmul')(p('K'),h,g)
    if n==84:
        assert len(pairs)==1
        k=pairs[0][2]
        choices=[(i,) for i in range(21) if i<=((k-i)%21)]
    else:
        # Select integral exponents, up to simultaneous conjugation and Galois action.
        allp=[a for pair in pairs for a in pair[:2]]
        acts=[]
        for t in p('znstar(m).gen'):
            s=p('lift')(p('z')**int(t.lift()))
            acts.append([allp.index(p('nfgaloisapply')(p('K'),s,a)) for a in allp[::2]])
        choices=[]
        unseen=set(itertools.product(*(range(k+1) for _,_,k in pairs)))
        while unseen:
            v=min(unseen)
            choices.append(v)
            stack=[v]
            while stack:
                u=stack.pop()
                if u not in unseen: continue
                unseen.remove(u)
                for act in acts:
                    stack.append(tuple(u[i//2] if i%2==0 else pairs[i//2][2]-u[i//2] for i in act))
    print('conductor',m,'cases',len(choices),flush=True)
    if twist:
        prime=next(i for i in range(1+m,10**6,m) if p.isprime(i))
        Q=p(f'idealprimedec(K,{prime})[1]')
        print('twisting by prime of norm',prime,flush=True)
    saved={}
    for v in choices:
        H=base
        for (a,b,k),j in zip(pairs,v):
            if j: H=prod(H,ideal(a,j))
            if k-j: H=prod(H,ideal(b,k-j))
        if twist:
            H=p('twist')(p('K'),p('s'),H,Q)
        G=H.mattranspose()*T*H/scale
        assert G==G.mattranspose() and is_even(G) and G.matdet()==ell**(n//2) and G.qfsign()==[n,0]
        # U maps a basis of the dual to an integral basis of the lattice, scaling norms by 3.
        if ell==3:
            U=(H**-1)*D*H*(G**-1)
            assert U.denominator()==1 and abs(U.matdet())==1 and U.mattranspose()*G*U==3*(G**-1)
        norm,x=bkz_shortest(G,block=40,target=minimum-2,input_coords=True)
        X=p.matrix(n,1,x)
        assert (X.mattranspose()*G*X)[0,0]==norm>0
        print(m,v,norm,'excluded' if norm<minimum else 'unresolved',flush=True)
        entry=dict(gram=matrix(G),vector=x,norm=norm,exponents=v)
        if ell==3: entry['dual_map']=matrix(U)
        saved[','.join(map(str,v))]=entry
        prefix='twisted' if twist else 'cases'
        (OUT/f'{prefix}-{m}.json').write_text(json.dumps(saved,separators=(',',':')))
if __name__=='__main__':
    for m in sys.argv[1:]: construct(abs(int(m)),int(m)<0)
