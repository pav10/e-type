from ns17basefix import *
@lru_cache(1)
def dataN():
    return read(IN/'Ncomplete.json')
def coords(i):
    f=dataN()[i]
    P=mat(f['P'])/f['den'];M=mat(f['G'])
    z=initial()[1][2]
    Q=z*P*M**-1
    assert Z(Q**-1*P) and Z(P**-1*Q*17) and abs(p.matdet(Q))==Fr(1,17**2)
    return P,Q
def tensors(P,Q):
    O=common()[5]
    E=(module()[1]-1)**4
    A,B=[np.array([arr(S*o)for o in O])for S in [e(32),E]]
    d=math.lcm(int(p.denominator(P)),int(p.denominator(Q)))
    def blocks(Z,V):
        x=arr(Z*d).reshape(3,4,12)
        return np.einsum('akb,kij->aibj',x,V).reshape(96,384)
    W=np.hstack([blocks(P,A),blocks(Q,B)])
    return W,d
def buildN(i):
    t0=time.process_time()
    P,Q=coords(i)
    A,d=tensors(P,Q)
    k=int(p.denominator(P**-1))*d
    X=p.mathnfmodid(mat(A.tolist()),k)/d
    ts=[t0,time.process_time()]
    assert abs(p.matdet(X))==1
    G,H,z,y,U,O,pi=common()
    L=gram(X,H)
    assert is_even(L)
    K=p.qflllgram(L,1)
    ts.append(time.process_time())
    X*=K;L=gram(K,L)
    M=X**-1
    assert Z(M*z*X) and Z(M*y*X)
    ts.append(time.process_time())
    return X,L,np.diff(ts)
def run(i,block=32):
    t=time.process_time()
    filename=OUT/'N17'/f'N{i}.json';filename.parent.mkdir(exist_ok=True)
    if filename.exists() and read(filename)['n']<=8:return
    X,L,times=buildN(i)
    n,j=min((int(L[k,k]),k) for k in range(96))
    if n>8:
        n,v=bkz_shortest(L,block=block,target=8,input_coords=True)
        w=X*col(v)
    else:w=X[j]
    assert q(w,common()[1])==n
    d=int(p.denominator(w));h=int(p.denominator(X))
    mkout(filename,dict(n=n,x=list(map(int,w*d)),d=d,H=ml(X*h),den=h))
    say(i,dataN()[i]['order'],'norm',n,np.round(times,3),'t',round(time.process_time()-t,2))
if __name__=='__main__':
    p.allocatemem(1700000000,silent=True)
    indices=sorted(range(len(dataN())),key=lambda j:-dataN()[j]['order'])
    for j in indices[:int(sys.argv[1])]:run(j,int(sys.argv[2]))
