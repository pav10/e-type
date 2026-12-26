from ctbfs import *
from pathlib import Path
Z=read(IN/'CTcosets.json');X={}
for i in [0,12]:
    a=read(IN/f'CTorder-{i}.json');ids=sorted(random.Random(122+i).sample(range(len(a['mats'])),4))
    X[str(i)]=dict(R=a['basis'],lift=[a['lift'][j] for j in ids])
mkout(IN/'ctchecks.json',dict(G=Z['G'],aut=read(IN/'CTaut.json')['gens'],rep=X))
u=Path('ctpolar.py').read_text()
s="""# Verify all Coxeter-Todd polarizations and all cyclic gluings of three blocks.
from base import *
from itertools import combinations
from collections import Counter
from functools import lru_cache
from tempfile import TemporaryDirectory
from subprocess import run
import numpy as np
"""
s+=u[u.index('def ortho'):u.index('def all_deep')]
s+='''
def base_data(f):
    G=mat(f['G'])
    assert det(G)==3**6 and tr(G)==G and is_even(G)
    assert p.qfsign(G)==[12,0] and is_even(3*G**-1)
    assert p.qfminim(3*G**-1,3,1)[0]==0
    u,_,W=p.qfminim(G,9,30000)
    assert u==2*len(W)
    X=np.array(W.python(),np.int64)
    B=np.array(G.python(),np.int64)
    norms=(X*(B@X)).sum(axis=0)
    assert min(norms)==4 and max(norms)==8
    d=np.full(4096,99);d[0]=0
    np.minimum.at(d,(1<<np.arange(12))@(X%2),norms)
    assert Counter(d.tolist())=={0:1,4:378,6:2016,8:1701}
    gens=[]
    for g in f['aut']:
        assert gram(mat(g),G)==G
        P=(vec(12)@np.array(g).T%2)@(1<<np.arange(12))
        assert np.array_equal(d[P],d)
        gens.append(P)
    return d,gens
def all_deep(d):
  b=ortho(d,None)
  assert p.matrank(p.Mod(mat(numbers(b).tolist()),2))==12
  W=vec(12)
  assert np.array_equal((d[(W@numbers(b).T%2)@(1<<np.arange(12))]//2)%2,(W[:,:6]*W[:,6:]).sum(axis=1)%2)
  t=vec(6);D=[];tot=0;hist=Counter()
'''
s+=u[u.index('  for k in range(7):'):u.index("  print(tot,hist")].replace('        X=(t@A.transpose(0,2,1)%2)@H\n','').replace('        # input columns H may overlap, so sum the basis vectors in binary\n','')
s+='''
  assert tot==151470 and len(D)==1944
  return {tuple(sorted(x)) for x in D}
def cover(f,d,gens):
    missing=all_deep(d)
    counts=[]
    for row in f['rep'].values():
        R=np.array(row['R'])
        W=vec(6)@R[:,:6].T%2
        start=tuple(sorted(W@(1<<np.arange(12))))
        assert start in missing
        todo=[start];missing.remove(start)
        for y in todo:
            for g in gens:
                z=tuple(sorted(g[list(y)]))
                if z in missing:missing.remove(z);todo.append(z)
        counts.append(len(todo))
    assert counts==[324,1620] and not missing
    say("maximal singular subspaces 151470, deep orbits",counts)
'''
y=Path('cttriple.py').read_text()
s+=y[y.index('V6='):y.index('def go(')].replace('pairs[np.arange(15),*triu]','pairs[np.arange(15),triu[0],triu[1]]')
s+='''
def check_case(row,d,exe):
    V=vec(12);Q=1<<np.arange(12)
    R=np.array(row['R'],np.int64)
    assert p.matrank(p.Mod(mat(R.tolist()),2))==12
    L=(V@R.T%2)@Q;Z=d[L].reshape(64,64)
    assert np.array_equal((Z//2)%2,(V6@V6.T)%2)
    assert all(int(w)==8 for w in Z[0,1:])
    X=np.array([[0]*6]+[np.flatnonzero(w==4).tolist() for w in Z[1:]])
    assert X.shape==(64,6)
    gens=[]
    for lift in row['lift']:
        A=V[np.array(lift)].T
        P=(V@A.T%2)@Q
        assert len(set(P))==4096 and np.array_equal(d[P],d)
        G=L.argsort()[P[L[I2]]]
        assert max(G)<64
        gens.append((V6[G].T@I2).tolist())
    t=str(len(gens))+'\\n'+'\\n'.join(' '.join(map(str,g)) for g in gens)+'\\n'
    o=run([exe],input=t,text=True,capture_output=True,check=True).stdout.splitlines()
    assert o[-2:]==['covered 19109889','DONE']
    hist=Counter()
    for line in o[:-2]:
        g=V6[json.loads(line[2:])]
        z,S=solve(X,g)
        assert not S
        hist[z]+=1
    say('cyclic glue representatives',sum(hist.values()),'by invariant dimension',hist)
    return len(o)-2
def main():
    assert __debug__
    f=read(IN/'ctchecks.json')
    d,gens=base_data(f)
    cover(f,d,gens)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'conjugates'
        run(['g++','-O3','-std=c++17',root/'ctconjugates.cpp','-o',exe],check=True)
        assert [check_case(row,d,exe) for row in f['rep'].values()]==[194,1728]
if __name__=='__main__':main()
'''
Path('verify_ct3.py').write_text(s)
