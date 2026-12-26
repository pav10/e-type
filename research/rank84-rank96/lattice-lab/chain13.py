"""Combine C2,C3,C4 steps in the C13:C12 flags; certify where constraints overlap."""
from fixed13 import *
@lru_cache(maxsize=None)
def spacekeys(d):
    if not d:return {0:0}
    return {int(x):j for j,x in enumerate(codes(wedge(sp(d),d)[...,0]))}
def findid(M):
    d=M.shape[1]
    if d==0:return 0,0
    return d,spacekeys(d)[int(codes(wedge(M[None],d)[...,0])[0])]
@lru_cache(maxsize=None)
def smaller(n,d):
    return np.array([x[:n] for x in sp(d) if not np.any(x[n:])],dtype=np.int64)
def subs(v):
    for j in range(v.shape[1]+1):
        for a in smaller(v.shape[1],j):yield v@a%13
def piv(V):
    return [int(i)-1 for i in p.matindexrank(p.Mod(mat(V.tolist()),13))[1]] if V.size else []
def between(W,V):
    d=W.shape[1]
    if d==V.shape[1]:
        yield W;return
    M=np.column_stack((W,V));idx=piv(M)
    assert idx[:d]==list(range(d))
    Y=M[:,idx[d:]]
    for B in subs(Y):yield np.column_stack((W,B))
def allpairs(A,raw):
    gens=[np.array(t,dtype=np.int64) for t in A['gens']]
    action=[orbits(d,gens)[1] for d in range(5)]
    accepted_b={(d,j) for d,j,h,k,l,r in raw if not k}
    for d,j,h,k,l,r in raw:
        if h:continue
        V=sp(d)[j]
        if d==4:
            for ini in sorted(accepted_b):yield ini,(d,j)
            continue
        for W in subs(V):
            t,s=findid(W)
            if (t,int(action[t][s])) not in accepted_b:continue
            yield (t,s),(d,j)
def choices():
    for obj in read(IN/'sub13.json'):
        key=f"{obj['code']}-{obj['j']}"
        path=PR/'stab13'/(key+'.json')
        if not path.exists():continue
        Z=read(path)
        if Z['f6']:continue
        dest=IN/(key+'-pairs.json')
        if dest.exists():pairs=read(dest)
        else:
            pairs=list(allpairs(obj,Z['entries']))
            mkout(dest,pairs)
        yield key,obj,pairs
def stats():
    for key,obj,pairs in choices():
        c=Counter((b[0],v[0]) for b,v in pairs)
        say(key,len(pairs),sorted(c.items()))
def test(obj,pairs,code,block=20):
    H,U=map(mat,(obj['G'],obj['U']))
    dest=PR/'stab13'/(code+'-chains.json')
    if dest.exists():return
    za=[];stats=Counter()
    for i,(b,v) in enumerate(pairs):
        B=member(U,*b);V=member(U,*v)
        wit=witness([B,V,U,ort(V,H),ort(B,H),e(8)],2,H,method=block)
        cs=[]
        if not wit:
            for W in between(sp(b[0])[b[1]],sp(v[0])[v[1]]):
                w=findid(W);J=member(U,*w);D=ort(J,H)
                m=witness([J,D],6,H,-1)
                n=None if m else witness([J,U,D,e(8)],3,H)
                cs.append([w,m,n])
                if not (m or n):stats['triples left']+=1
        else:stats['pairs killed']+=1
        za.append([b,v,wit,cs])
    say(code,len(pairs),stats)
    mkout(dest,za)
if __name__=='__main__':
    if len(sys.argv)>1:stats()
    else:
        for key,obj,pairs in choices():test(obj,pairs,key)
