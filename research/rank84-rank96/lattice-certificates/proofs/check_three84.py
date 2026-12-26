"""Eliminate positive fixed dimensions through 20 for an element of order three."""
from check_theta96 import eta,Q,prod
from check_primes84 import reduce_add
from math import factorial
def verify(r,t,n=22):
    k=r//2
    A=eta(3,-1,3,n)
    # eta(9z)^3 / eta(3z), using the 3-dilate of eta(3z)^3 / eta(z).
    B=[0]*n;B[1]=1
    for i in range(3,n,3):
        for j in range(i,n):B[j]+=B[j-i]
        if i%9==0:
            for l in range(3):
                for j in range(n-1,i-1,-1):B[j]-=B[j-i]
    forms=[prod([(A,k-j),(B,j)],n) for j in range(k+1)]
    rows={}
    for j,X in enumerate(forms):
        assert X[j]==1 and not any(X[:j])
        Y=[z*Q(3)**((t+k)//2-3*j) for z in forms[k-j]]
        assert reduce_add(rows,X[:8]+Y[:3]+X+Y)
    assert all(i<11 for i in rows)
    ans=[sum(v[j] for i,v in rows.items() if i in [0,8]) for j in range(11+2*n)]
    if ans[:11]!=[1]+[0]*7+[1,0,0]:return
    assert any(v<0 or v%2 for v in ans[12:11+n]+ans[12+n:])
if __name__=='__main__':
    assert __debug__
    from check_primes96 import equations
    S,T=equations(3,6,6,2,2)
    assert S[2]==T[2]==[756]
    for r in range(2,21,2):
        for t in range((r//2)%2,2*r+1,2):verify(r,t)
    for d in range(2,35,2):
        assert (Q(200000,314159)**d)*factorial(d//2+1)**2*3**(d-(d//2)%2)<16**d
    print('Any order-three fixed space has rank zero or 22 through 48.')
