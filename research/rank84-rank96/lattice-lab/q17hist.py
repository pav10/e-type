from q17classes import *
import hashlib
def invariant(G,R):
    n,_,A=p.qfminim(G,20,3000)
    if not n:return b''
    assert 2*len(A)==n
    X=arr(A).T
    H=arr(G)
    nr=((X@H)*X).sum(axis=1)
    ix=np.argsort(nr);X=X[ix];nr=nr[ix]
    sh=16
    U=X[nr<=sh];V=X[nr<=20]
    # For the quaternionic pairing compare its norms and the additional real and omega components.
    I=U@H@V.T
    N=U@arr(G*R[1])@V.T
    D=U@arr(G*R[2])@V.T
    a=np.stack([abs(I),abs(N),abs(D)])
    assert a.max()<128
    W=(I*I+N*N+I*N)
    d=hashlib.sha256()
    d.update(nr.astype('i1').tobytes())
    d.update(np.sort((abs(D)*256+W).ravel()).astype('<i4').tobytes())
    return d.digest()
def all_hist():
    t=time.time();H,R,M=initial()
    h=[];c=Counter()
    for i,s in enumerate(read(IN/'q17N.json')):
        G=mat(s['G']);P=mat(s['P'])/s['den']
        Z=[P**-1*a*P for a in R]
        k=invariant(G,Z);h.append(k)
    say('keys',len(h),len(set(h)),Counter(Counter(h).values()),'time',time.time()-t)
if __name__=='__main__':all_hist()
