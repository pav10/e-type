"""Minimal integer matrix operations for checking the sextic field certificates."""
import json,sys,math
from pathlib import Path
from cypari2 import Pari
p=Pari();p.allocatemem(256000000,silent=True)
root=Path(__file__).resolve().parent
PR=root/'proofs'
def tr(A):return p.mattranspose(A)
def ml(A):return [[int(x) for x in r] for r in tr(A)]
def mat(a):return p.matrix(len(a),len(a[0]),sum(a,[]))
def col(x):return p.Col(x)
def det(x):return int(p.matdet(x))
def e(n):return p.matid(n)
def Z(x):return p.denominator(x)==1
def q(x,G):return tr(x)*G*x
def gram(A,G):return tr(A)*G*A
def read(path):return json.loads(path.read_text())
def say(*a):print(*a,flush=True)
def dsum(A,B):return p('(a,b)->matconcat([a,matrix(#a,#b);matrix(#b,#a),b])')(A,B)
def is_even(H):return Z(H) and all(H[i,i]%2==0 for i in range(len(H)))
def mv(H):return int(p.qfminim(H,None,1)[1])
import os,time,random
IN=root/'inputs'
OUT=root/'outputs'
LOG=root/'logs'
def mkout(filepath,value):
    filepath.parent.mkdir(parents=True,exist_ok=True)
    filepath.write_text(json.dumps(value,separators=(',',':')))
