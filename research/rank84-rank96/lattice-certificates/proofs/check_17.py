"""Check the finite C17:C16 exclusion by subspaces and integer witnesses.
No PARI, GAP, SageMath, fpylll or third-party packages are used.
"""
from frames17 import reps,dot
from collections import Counter
from pathlib import Path
from itertools import chain
import json
def read(name):return json.loads(Path(__file__).with_name(name+'-17.json').read_text())
if not __debug__:raise RuntimeError('Run without -O')
def basis(rows):
    t=[list(x) for x in rows]
    assert all(len(x)==6 for x in t)
    k=0
    for i in range(6):
        a=next((j for j in range(k,len(t)) if t[j][i]%17),None)
        if a is None:continue
        t[a],t[k]=t[k],t[a]
        u=pow(t[k][i],-1,17)
        t[k]=[(x*u)%17 for x in t[k]]
        for j in range(len(t)):
            if j==k:continue
            t[j]=[(x-t[j][i]*y)%17 for x,y in zip(t[j],t[k])]
        k+=1
    return tuple(tuple(row) for row in t[:k])
def space(cols):
    assert len(cols)==6
    V=basis(zip(*cols))
    assert all(len(x)==len(V) for x in cols)
    return V
def sub(A,B):return basis(B+A)==B
def perp(v,A):return all(dot(v,u)%17==0 for u in A)
stats=Counter()
def verify(v,m,sign,spaces):
    # Expand orbit values into 17 centered coefficient vectors.
    ell=16//m
    assert len(v)==ell*6 and all(type(x)==int for x in v)
    a=[None]*17
    for i in range(ell):
        for j in range(m):
            a[pow(3,i+ell*j,17)]=[sign**j*x for x in v[6*i:6*i+6]]
    a[0]=[-sum(y) for y in zip(*a[1:])]
    norm,rem=divmod(sum(dot(x,x) for x in a),17)
    assert rem==0 and 0<norm<10 and norm%2==0
    stats[(m,sign,norm)]+=1
    for t in range(1,16):
        w=tuple(sum(pow(i,t,17)*z[i] for i in range(1,17))%17 for z in zip(*a))
        if not any(w):continue
        if t<=8:
            assert t in spaces and sub((w,),spaces[t])
        else:
            assert 16-t in spaces and perp(w,spaces[16-t])
def main():
    frames=reps()
    assert len(frames)==2 and sum(n for M,n in frames)==36
    C=[]
    for a,n in frames:
        assert all(dot(x,y)==(17 if i==j else 0) for i,x in enumerate(a) for j,y in enumerate(a))
        C.append(basis(a))
        assert len(C[-1])==3
    # A runs through all subspaces of C. Distinctness and counts certify coverage.
    rows=read('C4');seen=set();keep={}
    for i,z in enumerate(rows):
        t=z['rep'];assert t in (0,1)
        U=C[t];A=space(z['A'])
        assert sub(A,U) and (t,A) not in seen
        seen.add((t,A))
        if z['v']:verify(z['v'],4,1,{4:A,8:U})
        else:
            assert len(A) in (1,2)
            keep[i]=(A,U)
    assert len(seen)==2*(1+307+307+1)
    assert len(keep)==116
    # B subset A subset D subset U. One side is a line and one a plane quotient.
    minus=read('C4minus');seen=set();last={}
    for i,z in enumerate(minus):
        j=z['idx'];A,U=keep[j];B=space(z['B']);D=space(z['D'])
        assert sub(B,A) and sub(A,D) and sub(D,U)
        assert (j,B,D) not in seen
        seen.add((j,B,D))
        if z['v']:verify(z['v'],4,-1,{2:B,6:D})
        else:last[str(i)]={2:B,4:A,6:D,8:U}
    assert len(seen)==len(keep)*2*(1+18+1)
    assert len(last)==216
    end=read('C2short')
    assert set(last)==set(end)
    for k,flag in last.items():verify(end[k],2,1,flag)
    print('C17:C16 verified. Frames',len(C),'C4',len(rows),'minus C4',len(minus),'C2',len(end))
    print('Witness counts by (orbit length, sign, norm)',sorted(stats.items()))
if __name__=='__main__':main()
