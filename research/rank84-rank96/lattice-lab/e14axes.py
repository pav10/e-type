from e14 import *
from itertools import product
def candidates():
    lo,hi,Z=axes()
    K=hi+1-lo
    ary=[]
    for i in range(0,K**5,1<<17):
        a=np.arange(i,min(i+(1<<17),K**5))[:,None]
        Y=lo+(a//(K**np.arange(5)))%K
        Y=Y[np.all(Y[:,0,None]<=Y[:,1:],axis=1)]
        V=-129-np.sum(Y,axis=1)
        U=Z[5]-Z[6]
        X=Y@Z[:5]+V[:,None]*Z[6]
        P=-X/U
        A=np.maximum.reduce([Y[:,0], np.ceil(np.max(P[:,U>0],axis=1)-1e-7).astype(int),V-hi])
        B=np.minimum.reduce([V-Y[:,0],np.floor(np.min(P[:,U<0],axis=1)+1e-7).astype(int),np.full(len(V),hi)])
        for j in np.flatnonzero(B>=A):
            for t in range(A[j],B[j]+1):
                a=Y[j].tolist()+[t,int(V[j]-t)]
                if not all(a<=a[k:]+a[:k] for k in range(1,7)):continue
                v=a@Z
                if min(v)<0:continue
                n=round(np.prod(v))
                assert n%43==0
                ary.append([n//43,a])
    ary.sort()
    say('candidate count',len(ary),ary[:3],ary[-1])
    mkout(IN/'e14raw.json',ary)
def make():
    v=read(IN/'e14raw.json')
    out=[]
    U=np.array([ml(gram14([int(i==j) for i in range(7)]*2)*43) for j in range(7)])
    for i,(n,a) in enumerate(v):
        h=np.einsum('i,ijk->jk',a,U)
        assert not np.any(h%43)
        H=mat((h//43).tolist())
        L=p.qflllgram(H,1);g=gram(L,H)
        if min(g[j,j] for j in range(14))<6 or p.qfminim(g,4,1)[0]:continue
        assert det(g)==n*n*43
        out.append([n,a])
    say('survivors',len(out),out[:5])
    mkout(IN/'e14a.json',out)
if __name__=='__main__':candidates();make()
