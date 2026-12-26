"""Coarse screening of cyclic constituents by determinant bounds."""
from functools import lru_cache
from collections import defaultdict,Counter
from base import *
from aut_types import gamma_ub,primes_for
from math import gcd,lcm,prod
from itertools import product,combinations
cache=lru_cache(maxsize=None)
@cache
def divs(n):
    return tuple(map(int,p.divisors(n)))
@cache
def primes(n):
    return [j for j in divs(n) if j>1 and len(divs(j))==2]
@cache
def phi(n):
    return n*prod(q-1 for q in primes(n))//prod(primes(n))
@cache
def mu(n):
    return 0 if any(n%(q*q)==0 for q in primes(n)) else (-1)**len(primes(n))
@cache
def csum(m,k):return sum(i*mu(m//i) for i in divs(gcd(m,k)))
@cache
def cyc(m,V):
    X=[]
    for r in divs(m):
        val=sum(a*csum(s,m//r) for s,a in zip(divs(m),V))
        assert val>=0 and val%m==0,(m,V,r,val)
        if val:X.append((r,val//m))
    assert sum(a*phi(r) for r,a in X)==V[0] and lcm(*(r for r,_ in X))==m
    return tuple(X)
@cache
def discr(m):
    return m**phi(m)//prod(q**(phi(m)//(q-1)) for q in primes(m))
@cache
def res(m,n):
    if n<m:return res(n,m)
    if n%m or len(primes(n//m))!=1:return 1
    return primes(n//m)[0]**phi(m)
@cache
def herm(d):
    return gamma_ub(d)*(1+1.e-8)
@cache
def admissible(n,d,cap,ds,dt):
    level=3 if n==84 else 1
    m=16 if n==84 else 10
    if any(herm(a)*(cap**(1/a))<m/math.sqrt(level) for a in (d,n-d)):return False
    for idx in reversed(divs(cap)):
        for k in (range(max(0,d-n//2),min(d,n//2)+1) if level==3 else [0]):
            valid=True
            for a,k0,ds0 in ((d,k,ds),(n-d,(n//2-k if level==3 else 0),dt)):
                if herm(a)*(idx*level**min(k0,a-k0))**(1/a)<m:
                    valid=False;break
                value=idx*level**k0
                if (a%2 and value%2) or (not a%2 and value%4 not in (0,(-1)**(a//2)%4)):
                    valid=False;break
                if ds0 and math.isqrt(value*ds0)**2!=value*ds0:
                    valid=False;break
            if valid:return True
    return False
@cache
def check_cyc(n,X):
    ndiv=len(X)
    if ndiv==1:
        if (75852 if n==84 else 4455360)%lcm(X[0][0],2):return 'orbit'
        return ''
    disc=lambda lst:0 if min(i for i,a in lst)<=2 else prod(discr(i)**(a%2) for i,a in lst)
    for sz in range(1,min(ndiv//2,5)+1):
        for I in combinations(X,sz):
            J=tuple(x for x in X if x not in I)
            if sz*2==ndiv and I[0]!=X[0]:continue
            d=sum(phi(i)*a for i,a in I)
            cap=prod(res(i,j)**min(a,b) for i,a in I for j,b in J)
            if not admissible(n,d,cap,disc(I),disc(J)):
                return str((I,d,cap))
    return ''
def screen(line):
    n,name,order,i,d,e,cf,ind,m,g,cs=line
    cs=[cyc(o,tuple(v)) for o,v in cs]
    brief=[n,name,order,i,d,e,cf,ind,m,g]
    if n==84 and any(order%q==0 for q in (343,121,43**2)):return brief+['prime powers']
    if n==96 and any(order%q==0 for q in (13**2,17**2,11**2,19)):return brief+['prime powers']
    for x in cs:
        why=check_cyc(n,x)
        if why:return brief+['cyclic',x,why]
    return brief+['pass']
def load():
    s=(LOG/'chars.log').read_text().replace('\\\n','')
    if not s.endswith('DONE\n'): say('INCOMPLETE')
    for z in s.split('@@')[1:]:
        raw=z.split('DONE')[0].strip()
        if not raw.endswith(']'):continue
        yield json.loads(raw)
def main():
    ans={84:[],96:[]}
    for line in load():ans[line[0]].append(screen(line))
    for n,L in ans.items():
        mkout(OUT/f'cyclic{n}.json',L)
        for candidates in [L,[r for r in L if gcd(r[4],r[9])%r[8]==0 and (r[7]==0 or r[8]<=2)]]:
            good=[r for r in candidates if r[10]=='pass']
            say(n,len(candidates),Counter(r[10] for r in candidates),len(set(r[1] for r in good)),'tables left')
        say('Largest',sorted(set((r[2],r[1]) for r in good),reverse=True)[:10])
if __name__=='__main__':main()
