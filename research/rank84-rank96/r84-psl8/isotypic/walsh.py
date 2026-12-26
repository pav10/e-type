"""Exact PSL₂(8) torus and translation calculations for the pure degree-21 orbit."""
from itertools import product

# 1, a, a² in successive bits with a³ = 1+a.
def mul(x,y):
    s=0
    for _ in range(3):
        if y&1:
            s^=x
        x*=2
        y>>=1
        if x&8:
            x^=11
    return s

def sq(x):
    return mul(x,x)

def tr(x):
    t=x^sq(x)^sq(sq(x))
    assert t in (0,1)
    return t

def inv(x):
    y=mul(sq(x),sq(sq(x)))
    assert mul(x,y)==1
    return y

def matmul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (mul(a,e)^mul(b,g),mul(a,f)^mul(b,h),mul(c,e)^mul(d,g),mul(c,f)^mul(d,h))

def order(x):
    u=(1,0,0,1)
    v=u
    for i in range(1,10):
        v=matmul(v,x)
        if v==u:
            return i
    raise AssertionError(x)

# w u_b = [[0,1],[1,b]]. The nonidentity odd orders have distinct traces per class.
orders=[order((0,1,1,b)) for b in range(8)]
assert orders==[2,3,9,7,9,7,9,7]
assert [sq(i) for i in (2,4,6)]==[4,6,2]
print("orders of w u_b", orders)

# Coordinates in (1, t, t²), where t=ζ₉+ζ₉^(-1), t³=3t-1.
# On traces 2,4,6 the values are -t, -(t²-2), -((t²-2)²-2).
chars=[(-1,0,0),(1,0,0),(0,-1,0),(0,0,0),(2,0,-1),(0,0,0),(-2,1,1),(0,0,0)]
H={}
for i in range(1,8):
    row=[sum((-1)**tr(mul(i,b))*chars[b][j] for b in range(8)) for j in range(3)]
    assert all(k%2==0 for k in row)
    H[sq(i)]=tuple(k//2 for k in row)
    assert sum((k%2)<<j for j,k in enumerate(H[sq(i)]))==i
assert H[1]==(-1,0,0) and H[4]==(0,-1,0)
print("coefficients H(i²) in basis 1,t,t²",[H[sq(i)] for i in range(1,8)])

# A line of weights 1, a, 1+a, and the squares of the inverse weights.
I=[1,sq(2),sq(3)]
assert I[0]^I[1]^I[2]==0
assert [sq(sq(x)) for x in I]==[1,2,3]
z=[inv(x) for x in I]
assert len({mul(a,z[0])^mul(b,z[1])^mul(c,z[2]) for a,b,c in product([0,1],repeat=3)})==8
print("line",I,"squares of inverse weights",z)
