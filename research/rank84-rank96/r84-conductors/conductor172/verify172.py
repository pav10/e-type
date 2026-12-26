"""Check the 43 conductor-172 normalizer twists with standard-library integers."""
import json
from pathlib import Path
from coverage172 import verify, H, REPS, PRIME, R, S

def lift(x,n,k):
    for j in range(1,2*k):
        m = PRIME**(j+1)
        x = (x-(pow(x,n,m)-1)*pow(n*x**(n-1),-1,m))%m
    assert pow(x,n,PRIME**(2*k))==1
    return x

def member(a,b,k):
    assert len(a)==len(b)==42 and all(type(x) is int for x in a+b)
    if k==0:return
    r = lift(R,43,k)
    s = lift(S,4,k)
    assert r%PRIME==R and s%PRIME==S and (1+s*s)%PRIME**(2*k)==0
    for j in range(1,43):
        for sign in [1,-1]:
            if sign<0 and 43-j in H:continue
            m = PRIME**(2*k if sign>0 and j in H else k)
            assert sum((x+sign*s*y)*pow(r,i*j,m) for i,(x,y) in enumerate(zip(a,b)))%m==0

def mul(x,y):
    return [sum(x[i]*y[j-i] for i in range(43)) for j in range(43)]

def star(x):
    return [x[-i] for i in range(43)]

def tr(x):
    return 43*x[0]-sum(x)

def witness(k):
    a,b=json.loads(Path(__file__).with_name('w172-%d.json'%k).read_text())
    member(a,b,k)
    inv=[42-j for j in range(43)]
    x=a+[0]
    y=b+[0]
    for _ in range(10):
        x=mul(x,inv)
        y=mul(y,inv)
    delta=[0]+[1 if pow(i,21,43)==1 else -1 for i in range(1,43)]
    z=86*(tr(mul(x,star(x)))+tr(mul(y,star(y))))-26*tr(mul(delta,mul(y,star(x))))
    n,r=divmod(z,43*(PRIME**k*43**10)**2)
    assert r==0 and 0<n<16 and n%2==0
    print("Twist exponent",k,"squared norm",n)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Enable assertions")
    verify()
    for k in REPS:witness(k)
