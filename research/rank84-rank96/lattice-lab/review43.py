"""Independent checks on the remaining 43:7 gluings and common sublattice."""
from common43 import *
def redo(k,i,t,block=42):
    path=IN/f'e6-flag-{k}-{i}-{t}.json'
    y=read(path) if path.exists() else {}
    if y and (y['norm']<=14 or y['block']>=block):return
    F,eta=cyclo();Q,D=prep(forms()[k])
    m1=999;tic=time.monotonic()
    if t>=0:
        f=OUT/'Frob43_7'/f'{k}-{i}-{t}.json'
        if not f.exists():return
        obj=read(f)
        if obj['norm']<16:return
        G=mat(obj['G']);m1=obj['norm']
        m,w=bkz_shortest(G,block=block,target=14,input_coords=True)
        assert q(col(w),G)==m>0
        if m<=14:
            v=F.power(i-6);W=F.power(-i);O=0*F.I
            B=block2(v,O,t*v,W) if t!=43 else block2(O,W,v,O)
            g=gram(B,Q)
            A=B*p.qflllgram(g,1)
            assert gram(A,Q)==G
            z=43*A*col(w);assert Z(z) and q(z,Q)==m*43**2
        else:z=[]
    else:
        B=dsum(F.power(-i),F.power(-i));G=gram(B,Q)
        m,w=bkz_shortest(G,block=block,target=14,input_coords=True)
        z=43*B*col(w);assert Z(z) and q(z,Q)==m*43**2
    mkout(path,dict(norm=m,block=block,cyclo=list(map(int,z)),vector=w))
    say(k,i,t,m1,m,round(time.monotonic()-tic,1))
def batch(block=42,start=0,step=1):
    todo=[(k,0,t) for k in (1,0) for t in ([o[0] for o in read(IN/'e6orbs.json')[k]['orbits']])] 
    common=IN/'e6-flag-1-1--1.json'
    if not common.exists() or read(common)['norm']>=16:
        todo=[(1,1,o[0]) for o in read(IN/'e6orbs.json')[1]['orbits']]+todo
    for k,i,t in todo[start::step]:redo(k,i,t,block)
if __name__=='__main__':
    if len(sys.argv)>4:redo(*map(int,sys.argv[1:]))
    else:batch(*map(int,sys.argv[1:]))
