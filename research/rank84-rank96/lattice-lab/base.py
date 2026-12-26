from pathlib import Path
from etype.core import pari as p, is_even, is_structure, herm_to_z, disc, level, minimum_exact, count_short, lll, standard, dsum, tensor_OK, bkz_shortest, _kron
import os,json,sys,random,time,math
from cysignals.alarm import alarm, cancel_alarm, AlarmInterrupt
root=Path(__file__).resolve().parent
IN=root/'inputs'
OUT=root/'outputs'
LOG=root/'logs'
PR=root/'proofs'
def Kd(d):return ((d+1)//4,1) if d%4==3 else (d//4,0)
def tr(A):return p.mattranspose(A)
def ml(A):return [[int(x) for x in r] for r in tr(A)]
def mat(a):return p.matrix(len(a),len(a[0]),sum(a,[]))
def col(x):return p.Col(x)
def det(x):return int(p.matdet(x))
def e(n):return p.matid(n)
def Z(x):return p.denominator(x)==1
def q(x,G):return (tr(x)*G*x)[0,0] if x.type()=='t_MAT' else tr(x)*G*x
def mv(G):return int(minimum_exact(G))
def gram(A,G):return tr(A)*G*A
def mkout(path,val):
    tmp=path.with_name(path.name+'.'+str(os.getpid())+'.tmp')
    tmp.write_text(json.dumps(val,separators=(',',':')))
    tmp.rename(path)
def read(path):return json.loads(path.read_text())
def add(path,val):
    with path.open('a') as f:f.write(json.dumps(val,separators=(',',':'))+'\n')
def dualok(G,U,l=3):
    return Z(U) and abs(det(U))==1 and gram(U,G)*G==l*e(len(G))
def formok(G,l=1):
    return G==tr(G) and Z(G) and is_even(G) and p.qfsign(G)==[len(G),0] and p.matdet(G)==l**(len(G)//2)
def block(g,op,kind,**info):
    assert Z(g) and Z(op)
    return dict(G=ml(g),J=ml(op),kind=kind,**info)
def reprclass(G,J,K,seen,both=True):
    t=K[1];T=G*(2*J-t)
    for H,Y in seen:
        A=H*(2*Y-t)
        if p.qfisom([G,T],[H,A])!=0:return False
        if both and p.qfisom([G,T],[H,-A])!=0:return False
    seen.append((G,J))
    return True
def tot(G,J,K):
    assert is_structure(G,J,K)
    return int(p.matdet(G)),int(minimum_exact(G))
def say(*a):print(*a,flush=True)
