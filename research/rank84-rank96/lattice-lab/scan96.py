from refine import *
P96={2:[0,48],3:[0,24,30,32,36,42,48],5:[0,8,16,20,24,28,32],7:[0,18],13:[0],17:[0]}
P84={2:[0,36,38,39,40,41,42,43,44,45,46,48],3:[0]+list(range(22,49,2)),7:[0,12],11:[4],43:[0]}
def filter1(r):
    n,name,order,i,d,e,cf,ind,m,g,cs=r
    A=P96 if n==96 else P84
    if any((n==96 and order%(p*p)==0 and p>5) or p not in A for p in primes(order)):return 'powers'
    if n==84 and any(order%p==0 for p in (343,121,43**2)):return 'powers'
    if g%m or ind and m>2:return 'mult'
    for o,x in cs:
        if o in A and (n+(o-1)*x[1])//o not in A[o]:return 'fixed'+str(o)
        if n==96 and o==34 and x[1]!=-96:return '17x2'
    if screen(r)[-1]!='pass':return 'cyclic'
    return 'pass'
def sig(r):return r[2],tuple(tuple([u,tuple(x)]) for u,x in r[-1])
def run(n):
    rr=[r for r in load() if r[0]==n]
    stats=Counter();b=defaultdict(list)
    for r in rr:
        a=filter1(r);stats[a]+=1
        if a=='pass':b[sig(r)].append(r)
    print(n,stats,len(b))
    for key in sorted(b,reverse=True):
        v=b[key];r=v[0]
        print(key[0],len(v),r[4:10],r[1],r[3],sorted(set(a for a,_ in r[-1])),[(f,x[1]) for f,x in r[-1] if len(x)==2])
    mkout(OUT/f'group{n}.json',[list(v) for v in b.values()])
if __name__=='__main__':run(96)
