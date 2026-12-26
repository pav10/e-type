from ctpolar import *
from functools import lru_cache
V6=vec(6);B=np.eye(6,dtype=np.int64);I2=1<<np.arange(6)
triu=np.triu_indices(6,1)
pairs=np.zeros((15,6,6),np.int64)
pairs[np.arange(15),*triu]=1;pairs+=pairs.transpose(0,2,1)
@lru_cache(None)
def bit(n):return vec(n)
def allS(g,gsq):
    q=(pairs+g@pairs@g.T+gsq@pairs@gsq.T)%2
    bs=q[:,triu[0],triu[1]]@(1<<np.arange(15))
    pos={};ids=[]
    for j,u in enumerate(bs):
        u=int(u)
        while u:
            i=u.bit_length()
            if i in pos:u^=pos[i]
            else:pos[i]=u;ids.append(j);break
    return q[ids]
def solve(X,g):
    g2=g@g%2;assert np.array_equal(g2@g%2,B)
    ac=(V6@g.T%2)@I2;bc=ac[ac];p1=(V6@g2%2)@I2;p2=p1[p1]
    h=allS(g,g2)
    d0=np.arange(1,64)
    d=d0[(d0<=p1[d0])&(d0<=p2[d0])]
    v=X[d]
    y=bc[X[p1[d]]];z=ac[X[p2[d]]]
    A=(v[:,:,None,None]^y[:,None,:,None]^z[:,None,None,:]).reshape(len(d),-1)
    ok=np.ones((len(d),64),bool)
    ok[np.arange(len(d))[:,None],A]=False
    ix=np.argsort(ok.sum(axis=1))
    if not ok[ix[0]].sum()>32:return len(h),[]
    C=bit(len(h))
    for j in ix:
        T=(C@(h@V6[d[j]])%2)@I2
        C=C[ok[j,T]]
        if not len(C):return len(h),[]
    return len(h),((C@h.reshape(len(h),36))%2).reshape(-1,6,6).tolist()
def go(i):
    X=np.array([[0]*6]+read(IN/f'CTorder-{i}.json')['X'],np.int64)
    rows=(LOG/f'ctbfs-{i}.log').read_text().splitlines()
    gs=[json.loads(s[2:]) for s in rows if s.startswith('@@')]
    say('group',i,len(gs));assert rows[-1]=='DONE'
    hist=Counter();out=[]
    for j,g0 in enumerate(gs):
        g=V6[g0];n,T=solve(X,g)
        hist[n,len(T)]+=1
        if len(T):out.append([j,g0,T])
    say('survivors',i,len(out),hist)
    mkout(IN/f'CT3result-{i}.json',dict(reps=gs,solutions=out))
if __name__=='__main__':
    for i in [0,12]:go(i)
