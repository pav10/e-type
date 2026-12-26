"""Test the 7-dimensional multiplicity flags at 13 by the moving summand."""
from canon13 import *
def coordinate(V):
    return tr(mat(V)) if V else p.matrix(7,0)
def simple(ix,U,block=25):
    V=coordinate(U);Z=coordinate([])
    c={t:(V if ix and t>ix[0] else Z) for t in range(1,7)}
    for b,neg in [(6,False),(4,False),(4,True),(6,True),(3,False),(2,False),(2,True),(1,False)]:
        x=witness(13,c,b,neg,block)
        if x:return [b,neg,x]
def basescans():
    A=read(IN/'odd13U.json')
    for r,S in enumerate(A):
        t0=time.monotonic();out=[];stats=Counter()
        for i,U in enumerate(S):
            V=coordinate(U);Z=coordinate([])
            w=witness(13,{6:V},6,False)
            out.append(w)
            stats[bool(w)]+=1
        say('C6',r,len(S),stats,round(time.monotonic()-t0,2))
        mkout(IN/f'odd13U6-{r}.json',out)
def singles():
    A=read(IN/'odd13U.json')
    for ix in [(),(2,2),(3,3),(2,2,2)]:
        r=len(ix);S=A[r]
        out=[];stats=Counter()
        for i,U in enumerate(S):
            w=read(IN/f'odd13U6-{r}.json')[i]
            obj=[6,False,w] if w else simple(ix,U)
            stats[tuple(obj[:2]) if obj else None]+=1
            out.append(obj)
        say(ix,stats)
        mkout(IN/f"odd13-{''.join(map(str,ix))}.json",out)
if __name__=='__main__':basescans();singles()
