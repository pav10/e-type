from h0alg import *
from collections import Counter
def encode(M):return sum(int(a)<<(8*j+i) for j,r in enumerate(M.T) for i,a in enumerate(r))
def decode(v):return np.array([[(v>>(8*j+i))&1 for j in range(8)] for i in range(8)],np.uint8)
def make_inputs():
    X=read(IN/'h0W.json')
    A,R,T,F=[np.array(X[k],np.uint8) for k in ['A','R','T','P']]
    I=np.eye(8,dtype=np.uint8)
    vals=list(range(1,256));random.Random(192).shuffle(vals)
    gens=[]
    for i in vals:
        w=colx=np.array([(i>>j)&1 for j in range(8)],np.uint8)
        b=w@A&1
        a=b@(R+I)&1
        g=(I+np.outer(w,a)+np.outer(R@w,b))&1
        assert np.array_equal(R@g&1,g@R&1) and np.array_equal(g.T@A@g&1,A)
        gens.append(g)
    assert np.array_equal(F@F&1,I)
    assert all(np.array_equal(a.T@A@a&1,A) for a in T)
    assert np.array_equal(F@R&1,(R+I)@F&1)
    assert all(np.array_equal(a@F&1,F@a&1) for a in T)
    say('T',len(closure(T,I,True)))
    (IN/'h0orbits.in').write_text(' '.join(map(str,[encode(A),encode(inv2(A)),encode(F),len(T),len(gens)]+list(map(encode,T))+list(map(encode,gens)))))
def reps():
    with (IN/'h0orbits.out').open() as w:
        for row in w:
            v,n=map(int,row.split())
            yield decode(v),n
def liftbasis():
    X=read(IN/'h0W.json');Z=read(IN/'h0.json')
    B=np.array(Z['B'],np.uint8);U=np.array(X['basis'],np.uint8)
    V=U.reshape(32,64);ix=piv2(V);C=inv2(V[:,ix])
    def lifts(S):
        a=S.reshape(-1,64)
        y=a[:,ix]@C&1
        assert np.array_equal(y@V&1,a)
        return (y@B.reshape(32,-1)&1).reshape(-1,48,48)
    return lifts
def summarize():
    R=list(reps());say('total',len(R),sum(z[1] for z in R),Counter(z[1] for z in R))
    lifts=liftbasis()
    G,s,H,T,I=getdata()
    X=read(IN/'h0W.json')
    A,P,J=[np.array(X[k],np.uint8) for k in ['A','P','R']]
    f=np.array([x for x,k in R],np.uint8)
    assert np.all((f@J-J@f)%2==0)
    assert np.all((f.transpose(0,2,1)@A@f-A)%2==0)
    say('commute with P',sum(np.all((f@P-P@f)%2==0,axis=(1,2))))
    F=lifts(f)
    assert all(isometry_conditions(G,m) for m in F)
    np.save(IN/'h0-full.npy',F)
if __name__=='__main__':
    if len(sys.argv)>1:summarize()
    else:make_inputs()
