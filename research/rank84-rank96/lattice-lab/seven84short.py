from seven84codes import *
def main():
    a,t,Q,G,D=ctcoordinates()
    r=OUT/'seven84-2-50.txt'
    X=np.loadtxt(r,dtype=np.int64)
    W=arr(X0:=p.qfminim(gram(Y:=p.mathnf(p.matconcat([p.Mat(list(Q)[6:]),7*e(12)])),G),28,1000)[2])
    W=arr(Y)@W
    W=np.column_stack([W,-W])
    C=arr(p.lift(p.Mod(Q,7)**-1))@W%7
    assert np.all(C[:6]==0) and W.shape[1]==756
    N=np.vstack([np.zeros((1,21),np.int64),X,np.column_stack([np.full(756,28),C[4:].T,W.T])])
    np.savetxt(OUT/'short7.txt',N,fmt='%d')
    mkout(IN/'seven84codes.json',dict(a=ml(a),t=ml(t),Q=ml(Q),G=ml(G),D=ml(D)))
if __name__=='__main__':main()
