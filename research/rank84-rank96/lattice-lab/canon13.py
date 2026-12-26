from oddflag import *
from itertools import permutations
P0=13
@lru_cache(None)
def indices(n,r):
    return np.array(list(permutations(range(n),r)),np.int64)
@lru_cache(None)
def signs(r):
    return np.array([[1]+list(v) for v in product((1,-1),repeat=r-1)],np.int64)
INV=np.array([0]+[pow(i,-1,13) for i in range(1,13)])
def can_many(A,r):
    if r==1:return [signedline(t[0],13) for t in A]
    v=np.array(A,np.int64).transpose(0,2,1)
    C=v[:,indices(7,r)]
    if r==2:
        a,b=C[:,:,0,:],C[:,:,1,:]
        D=np.stack([b,-a],axis=2)[...,::-1].copy()
        D[:,:,:,1]*=-1
        # rows are [d,-c],[-b,a]. This inverts the transpose.
    else:
        a,b,c=C[:,:,0,:],C[:,:,1,:],C[:,:,2,:]
        D=np.stack([np.cross(b,c),np.cross(c,a),np.cross(a,b)],axis=2)
    z=INV[(a*D[:,:,0]).sum(axis=2)%13]
    D=D*z[:,:,None,None]%13
    # Takes the chosen columns to the unit basis.
    X=(D@np.array(A,np.int64)[:,None,:,:])%13
    assert np.all((D@C.transpose(0,1,3,2)-np.eye(r,dtype=np.int64)*(z!=0)[:,:,None,None])%13==0)
    out=[]
    for t in signs(r):
        B=X*t[None,None,:,None]%13
        K=np.minimum((B*(13**np.arange(r))[None,None,:,None]).sum(axis=2),((-B%13)*(13**np.arange(r))[None,None,:,None]).sum(axis=2))
        K.sort(axis=-1);K[z==0]=9999
        out.append(K)
    D=np.concatenate(out,axis=1)
    ids=np.arange(len(D))
    good=np.ones(D.shape[:2],bool)
    for i in range(7):
        item=D[:,:,i]
        mx=np.min(np.where(good,item,10000),axis=1)
        good&=item==mx[:,None]
    return [tuple(map(int,row)) for row in D[ids,np.argmax(good,axis=1)]]
def compute():
    a=[ [list(x)] for x in starters(13)]
    out=[ [[]],a]
    f0=time.monotonic()
    for r in (2,3):
        keys={};c=0
        for L in a:
            B=list(extend(L,13))
            for j in range(0,len(B),100):
                V=B[j:j+100]
                for k,X in zip(can_many(V,r),V):keys.setdefault(k,X)
            c+=len(B)
        a=list(keys.values())
        say(r,c,len(keys),time.monotonic()-f0)
        out.append(a)
        mkout(IN/'odd13U.json',out)
if __name__=='__main__':compute()
