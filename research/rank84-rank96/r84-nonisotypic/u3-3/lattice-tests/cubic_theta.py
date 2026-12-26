"""Fixed lattice theta gaps and projection bound for class 3A."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'proofs'))
from check_theta96 import eta,prod
from quaternion_theta import p,col,mat,lcm,Fraction,positive_integer_point
from functools import lru_cache
from math import factorial,ceil,floor
import json

@lru_cache(maxsize=None)
def theta(rank):
    k=rank//2
    n=33
    A=eta(3,-1,3,n)
    B=[0]*n
    B[1]=1
    for i in range(3,n,3):
        for j in range(i,n):
            B[j] += B[j-i]
        if i%9==0:
            for _ in range(3):
                for j in range(n-1,i-1,-1):
                    B[j] -= B[j-i]
    assert B[:9] == [0,1,0,0,1,0,0,2,0]
    return [prod([(A,k-j),(B,j)],n) for j in range(k+1)]

def possible(rank,t):
    k=rank//2
    forms=theta(rank)
    B=[[entry*p(3)**((t+k)//2-3*i) for entry in forms[k-i]]for i in range(k+1)]
    rows=[]; mods=[]; targets=[]
    for T,m in [(forms,8),(B,3)]:
        for i in range(len(T[0])):
            v=[f[i]for f in T]
            den=lcm(*(int(p.denominator(x))for x in v))
            w=[int(x*den)for x in v]
            rows.append(w)
            mods.append(0 if i<m else 2*den)
            targets.append(den if i==0 else 0)
    solution=p.matsolvemod(mat(rows),col(mods),col(targets),1)
    if solution==0:return False
    v,H=solution
    inequalities=[[Fraction(str(sum(a*b for a,b in zip(row,x))))for x in [v]+list(H)]for row in rows]
    for r in inequalities:
        if not any(r[1:]) and r[0]<0:return False
    m=len(H)
    if m==1:
        a=[ceil(-x/y)for x,y in inequalities if y>0]
        b=[floor(-x/y)for x,y in inequalities if y<0]
        return not a or not b or max(a)<=min(b)
    if m==2:
        return positive_integer_point(inequalities)
    return True

data={}
for rank in (24,30,36,42):
    gamma_power=Fraction(200000,314159)**rank*factorial(rank//2+1)**2
    values=[t for t in range((rank//2)%2, 3*rank//2+1,2)
            if 16**rank<=gamma_power*3**t and 6**rank<=gamma_power*3**(2*rank-t)
            and possible(rank,t)]
    data[rank]=values
    print(rank, values,flush=True)
Path(__file__).with_name('cubic-theta.json').write_text(json.dumps(data)+'\n')
