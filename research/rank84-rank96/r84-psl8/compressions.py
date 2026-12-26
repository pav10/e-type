"""Fourier compressions of the seven-dimensional characters of PSL(2,8)."""
from itertools import combinations

def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        a<<=1
        if a&8:a^=11
        b>>=1
    return z

def trace(x):
    y=mul(x,x)
    return x^y^mul(y,y)

def check():
    beta=[1]
    for j in range(6):
        beta.append(mul(2,beta[-1]))
    assert set(beta)==set(range(1,8))
    assert beta[3]==beta[1]^1
    assert [trace(x) for x in beta]==[1,0,0,1,0,1,1]
    lines={frozenset(b for b in beta if trace(mul(b,t))==0) for t in beta}
    assert lines=={frozenset([u,v,u^v]) for u,v in combinations(beta,2)}
    # In the integral basis 1, xi, xi^2, write xi_a=zeta9^a+zeta9^-a.
    # xi_2=xi^2-2, xi_4=-xi-xi_2
    Y=[(0,1,0),(-2,0,1),(2,-1,-1)]
    coeffs=[]
    for j,b in enumerate(beta):
        sign=lambda k:1-2*trace(mul(b,beta[k]))
        h=[sign(k) for k in (1,2,4)]
        r=-1-2*sign(0)+sum(h)
        s=[(-1+sign(0))*(i==0)-sum(a*v[i] for a,v in zip(h,Y)) for i in range(3)]
        assert not any(z%2 for z in [r]+s)
        c=tuple(v//2 for v in s)
        assert sum((v%2)<<i for i,v in enumerate(c))==b
        coeffs.append((r//2,c))
    assert coeffs[0]==(2,(-1,0,0))
    assert coeffs[1]==(-2,(0,-1,0))
    print("Seven Fourier coefficients and seven binary lines verified")
    print(coeffs)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions required")
    check()
