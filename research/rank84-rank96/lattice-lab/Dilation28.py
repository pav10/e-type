from sem7 import *
from color28 import mkcolors
from functools import lru_cache
@lru_cache(1)
def data():
    u,z=generators()
    V,K=fixed(u)
    W=tr(p.Mat([tr(p.lift(p.Mod(Y,7)**-1*V))[i]for i in [2,3,8,9]]))
    J=arr(p.lift(p.Mod(W,7)**-1))
    C,X,group=mkcolors()
    def diag(k):return K if k==1 else dsum(K,diag(k-1))
    return C,J,diag(7)/3,group
def residues(v):
    return np.array([0]*4+[v//(7**j)%7 for j in range(3)],np.int64)
def build(colors,v):
    C,J,H,_=data()
    d=residues(v)
    M=np.zeros((7,4,14),np.int64)
    for i,c in enumerate(colors):
        U=C[c]
        for j in range(2):
            M[i,:2,2*j:2*j+2]=U*i**j
            M[i,2:,2*j:2*j+2]=U*i**j*d[i]
        for j in range(5):
            M[i,2:,4+2*j:6+2*j]=U*pow(i,j,7)
    A=mat((J@M%7).reshape(28,-1).tolist())
    K=p.mathnfmodid(A,7)
    F=gram(K,H)/7
    assert is_even(F) and det(F)==3**14
    return K,F
def labels():
    for s in (OUT/'holes28.txt').read_text().splitlines():
        a=list(map(int,s.split()))
        for j,h in enumerate(a[7:]):
            while h:
                z=h&-h;h-=z
                yield tuple(a[:7]),64*j+z.bit_length()-1
def invariant(c,v):
    # A modular isometry normalizing the seven group and its free line
    # may be taken of 2-power order. On leading colors it is monomial locally.
    C,J,H,group=data()
    m=np.arange(7);D=residues(v)
    for r in [m]+[(j-m)%7 for j in range(7)]:
        for alpha in [-1,1]:
            if alpha==1 and np.array_equal(r,m):continue
            if (np.diff(D[r]-alpha*D,n=4)%7).any():continue
            W=group[np.isin(group[:,0],([3,5,6] if alpha==1 else [1,2,4]))]
            if ((W[:,1+np.array(c)]==np.array(c)[r]).all(axis=1)).any():return True
    return False
def run():
    t=time.time();ct=Counter();save=[];rest=[]
    for i,(c,v) in enumerate(labels()):
        ok=invariant(c,v)
        if not ok:ct['no modularity']+=1;continue
        K,F=build(c,v)
        n,m,R=p.qfminim(F,4,1)
        if n:
            w=R[0]
            x=K*w
            assert 0<q(x,data()[2])<=28
            ct[int(q(w,F))]+=1
            save.append([list(c),v,list(map(int,x))])
        else:
            rest.append([list(c),v]);ct['test full']+=1
        if i%100==0:say(i,ct,time.time()-t)
    say('total',ct)
    mkout(OUT/'fixed28.json',save)
    mkout(OUT/'rest28.json',rest)
if __name__=='__main__':run()
