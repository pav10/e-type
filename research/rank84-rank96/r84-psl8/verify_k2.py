"""PSL(2,8) compressed operators for the three doubled degree-27 cases."""
from itertools import product
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions required")


def mul(a,b):
    # Elements of F8 as bit vectors in 1,t,t^2 where t^3=t+1.
    x=0
    for i in range(3):
        if (b>>i)&1:
            x^=a
        a*=2
        if a>=8:
            a^=11
    return x


def permutation(a,b,c,d):
    def act(i):
        y,z=(mul(a,i)^b,mul(c,i)^d) if i<8 else (a,c)
        return mul(y,inv[z]) if z else 8
    return tuple(map(act,range(9)))


def compose(g,h):
    return tuple(g[i] for i in h)


def inverse(g):
    return tuple(g.index(i) for i in range(9))


def order(g):
    x=g
    for j in range(1,10):
        if x==identity:
            return j
        x=compose(x,g)
    raise ValueError("order")


inv={a:next(b for b in range(1,8) if mul(a,b)==1) for a in range(1,8)}
identity=tuple(range(9))
G=[permutation(a,b,c,d) for a,b,c,d in product(range(8),repeat=4) if mul(a,d)^mul(b,c)==1]
assert len(set(G))==504
P=[permutation(a,0,0,inv[a]) for a in range(1,8)]
orders={g:order(g) for g in G}
assert Counter(orders.values())=={1:1,2:63,3:56,7:216,9:168}


def pair(i,j):
    return next(g for g in G if g[0]==i and g[8]==j)


def scalar(g):
    values={1:7,2:-1,3:-2,7:0,9:1}
    return sum(values[orders[compose(h,g)]] for h in P)


# The prescribed coset gives 3 on the rational degree seven and zero on the
# anti-invariant vector in the nine-point augmentation representation.
g=pair(1,2)
coset=[compose(h,g) for h in P]
assert scalar(g)==3
assert Counter(orders[u] for u in coset)=={2:1,7:2,9:4}
assert Counter(u[0] for u in coset)==Counter(u[8] for u in coset)
r=next(u for u in coset if orders[u]==9)
classes=[]
for _ in range(3):
    classes.append({compose(inverse(h),compose(r,h)) for h in G})
    r=compose(r,r)
assert len(set.union(*classes))==168
hits=sorted(len(C.intersection(coset)) for C in classes)
assert hits==[0,2,2]
# For a root x of x^3 - 3x + 1 the scalar in degree seven is 2x-1.
def multiply(a,b):
    v=[0]*5
    for i in range(3):
        for j in range(3):
            v[i+j]+=a[i]*b[j]
    for j in (4,3):
        v[j-2]+=3*v[j]
        v[j-3]-=v[j]
    return v[:3]


t=[-1,2,0]
square=multiply(t,t)
cube=multiply(t,square)
assert [a+3*b-9*c for a,b,c in zip(cube,square,t)]==[3,0,0]
print("Order-nine class counts",hits,"cubic X^3+3X^2-9X-3")


# The two anisotropic layers in the rank-four lattice at three.
assert all((x*x+y*y)%3 for x,y in product(range(3),repeat=2) if x or y)


def inner(x,y):
    return sum(2*x[j]*y[j]-x[j]*y[j^1] for j in range(4))


def basis(j):
    return tuple(int(i==j) for i in range(4))


vectors=list(product(range(-4,5),repeat=4))
choices=[[v for v in vectors if inner(v,v)==3*inner(v,basis(j))] for j in range(4)]


def projections(columns):
    i=len(columns)
    if i==4:
        if sum(columns[j][j] for j in range(4))==6:
            yield tuple(columns)
        return
    for v in choices[i]:
        if all(inner(v,w)==3*inner(v,basis(j))==3*inner(w,basis(i)) for j,w in enumerate(columns)):
            yield from projections(columns+[v])


sol=set(projections([]))
assert sol=={tuple(tuple((3 if (j//2)==k else 0)*u for u in basis(j)) for j in range(4)) for k in range(2)}
print("Rank-two scaled projections",len(sol))


# Gram on the three translates of a single root in the rational degree-seven part.
reps=[pair(0,1),pair(2,3),pair(4,6)]
gram=[[4*scalar(compose(inverse(a),b)) for b in reps] for a in reps]
assert gram==[[28,12,-12],[12,28,12],[-12,12,28]]
signs=[1,-1,1]
norm=sum(gram[i][j]*signs[i]*signs[j] for i in range(3) for j in range(3))
assert norm==12
print("Translate Gram",gram,"witness norm",norm)
