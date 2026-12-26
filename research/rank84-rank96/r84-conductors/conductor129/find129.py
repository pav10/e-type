"""Regenerate explicit vectors using the project helper with the e-type root on PYTHONPATH."""
import json,time
from pathlib import Path
from model129 import *
from etype.core import bkz_shortest
start=time.time()
for a,b in models():
    path=Path(f"witness_{a}_{b}.json")
    if path.exists():continue
    B,G=model(a,b)
    U=G.qflllgram()
    K=U.mattranspose()*G*U
    idx=min(range(84),key=lambda j: K[j,j])
    m=int(K[idx,idx])
    if m>=16:
        m,vec=bkz_shortest(G,block=50,target=14,input_coords=True)
        x=p.Col(vec)
    else:
        x=U[idx]
    assert sum(j*k for j,k in zip(x,G*x))==m
    print(a,b,m,round(time.time()-start,2),flush=True)
    if m>=16:continue
    path.write_text(json.dumps(dict(a=a,b=b,norm=m,numerator=list(map(int,B*x))))+'\n')
