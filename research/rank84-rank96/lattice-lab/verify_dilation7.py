"""Seven-block order-three dilations. Includes an independent test of every local vector."""
from verify_local7 import *
from color28 import mkcolors
def shared():
    R=short_vectors(io.BytesIO(gzip.decompress((IN/'short7.txt.gz').read_bytes())),False)
    d=read(IN/'seven84codes.json')
    G,a,t,D,b=[mat(d[k])for k in ['G','a','t','D','b']]
    f=read(IN/'B4data.json')
    T,Y,U,V=[mat(f[k])for k in ['T','Y','U','V']]
    assert T*T==-3 and gram(T,G)==3*G and Z(T*G**-1)
    assert U**3==1 and gram(U,G)==G
    assert U*V==V and det(gram(V,G))==3**6
    assert T*U==U*T and T*D==D*T and T*b==b*T
    assert U*D==D*U and U*b==b*U
    assert Z(D**-1*T) and gram(D**-1*T,G)==G
    z=(D-1)/2;assert b*b==-1 and b*z==z**-1*b
    assert not np.any((arr(t)@arr(Y)[:,:10]-arr(Y)[:,2:])%7)
    assert not np.any(arr(t)@arr(Y)[:,10:]%7)
    assert p.Mod(gram(Y,G)-gram(mat(d['Q']),G),7)==0
    M=p.Mod(Y,7)**-1
    for x,c in [(T,6),(U,2),(z,1),(b,1),(D,1)]:
        assert x*a==a**c*x
        A=arr(p.lift(M*x*Y))
        assert np.array_equal(np.kron(np.diag([pow(c,k,7)for k in range(6)]),A[:2,:2])%7,A)
        assert int(A[0,0]*A[1,1]-A[0,1]*A[1,0])%7==c*(3 if x in (T,D) else 1)%7
        if x==U:assert np.array_equal(A[:2,:2],4*np.eye(2))
        if x==T:assert np.array_equal(A[:2,:2],2*np.eye(2))
        if x==z:assert A[0,1]==A[1,0]==0 and set(np.diag(A)[:2])=={2,4}
        if x==b:assert A[0,0]==A[1,1]==0
    S=R[:,9:]@arr(p.lift(M)).T%7
    assert not S[:,:4].any()
    return R,S[:,4:],arr(p.lift(M*V)),arr(gram(V,G)/3)
def nilpotent(R,S):
    h=mat(read(IN/'B4data.json')['C'][0])
    assert det(h)%7==1 and h[0,0]==h[1,1]==0
    Y=(S.reshape(-1,2)@arr(p.lift(p.Mod(h,7)**-1)).T%7).reshape(-1,8)
    for ind,f,d,n in [(50322,2,0,12),(34246,6,1,24),(8794,6,6,24),(25020,5,0,12)]:
        assert Y[ind].tolist()==[f,0,0,5*f%7,0,0,d,0] and R[ind,0]==n
    for x,y,z in product(range(7),repeat=3):
        assert any((b*(b-1)*x+a*(2*b-1)*y+a*a*z)%7 in [0,2,5] for a in range(1,7)for b in range(7))
    say('Nilpotent case checked with four local vectors and 343 moment triples')
def local28(R,S,X,A):
    W=A['local'].astype(np.int64);assert W.shape==(155889,7)
    assert W.min()>=0 and W[:,0].max()<28**5 and W[:,1].max()<7 and W[:,2:].max()<7*len(R)
    counts=Counter()
    for offset in range(0,len(W),8192):
        Y=W[offset:offset+8192]
        colors=Y[:,0,None]//(28**np.arange(5))%28
        idx=Y[:,2:]//7
        n=R[idx,0].sum(axis=1)
        assert np.all((n>0)&(n<112)&(n%14==0))
        counts.update((n//7).tolist())
        V=S[idx].reshape(-1,5,4,2)@X[colors].swapaxes(-1,-2)%7
        a,b,c,d=[V[:,:,j,:]for j in range(4)]
        h=Y[:,2:,None]%7
        d=(d+h*c+4*h*h*b+6*h**3*a)%7
        c=(c+h*b+4*h*h*a)%7
        b=(b+h*a)%7
        d[:,4]-=Y[:,1,None]*a[:,4]
        for j,f in enumerate([a,b,c,d]):
            for k in range(4-j):assert not np.any(((np.arange(5)**k)@f)%7)
    say('Five-block witnesses',counts)
    return W
def masks(W,group):
    # Form the masks on all 28^5 local charts. These are ordinary permutations.
    codes,ind=np.unique(W[:,0],return_inverse=True)
    occ=np.zeros(len(codes),np.uint8)
    np.bitwise_or.at(occ,ind,(1<<W[:,1]).astype(np.uint8))
    cc=(codes[:,None]//(28**np.arange(5))%28).astype(np.int32)
    result=np.zeros(28**5,np.uint8)
    sign=np.array([sum(((v>>j)&1)<<((-j)%7) for j in range(7)) for v in range(128)],np.uint8)
    pow28=(28**np.arange(5)).astype(np.int32)
    for A in group:
        h=A[1:][cc]@pow28
        result[h]|=occ if int(A[0]) in (1,2,4) else sign[occ]
    return result
def check_global(occ,group,X,M,H,fixed):
    with TemporaryDirectory()as tmp:
        cwd=Path(tmp);work=cwd/'outputs';work.mkdir()
        occ.tofile(work/'masks28.bin')
        group.tofile(work/'c28group.bin')
        prog=cwd/'chart28'
        run(['g++','-std=c++17','-O3',str(root/'chart28.cpp'),'-o',str(prog)],check=True)
        out=run([str(prog)],cwd=cwd,capture_output=True,text=True,check=True)
        say(out.stderr.splitlines()[-1])
    K={(tuple(y[:7]),int(y[7])):y[8:].reshape(7,4)for y in fixed.astype(np.int64)}
    cnt=Counter();m=np.arange(7)
    # In the fixed basis there are only t and t^4 coefficients.
    assert not np.any(M[[0,1,4,5,6,7,10,11]])
    M=M[[2,3,8,9]]
    assert det(mat(M.tolist()))%7
    for line in out.stdout.splitlines():
        w=list(map(int,line.split()));assert len(w)==13
        c=np.array(w[:7]);assert np.all((c>=0)&(c<28))
        perm=[(np.array_equal(r,m),r,group[(group[:,c+1]==c[r]).all(axis=1),0])for r in [m]+[(a-m)%7 for a in m]]
        for j,mask in enumerate(w[7:]):
            while mask:
                low=mask&-mask;mask-=low
                iv=64*j+low.bit_length()-1
                assert 0<=iv<343
                v=np.array([0,0,0,0,iv%7,iv//7%7,iv//49])
                def compatible():
                    for identity,r,ds in perm:
                        for d in ds:
                            alpha=-1 if d in (1,2,4) else 1
                            if alpha==1 and identity:continue
                            if not (np.diff(v[r]-alpha*v,n=4)%7).any():return True
                    return False
                if not compatible():
                    cnt['normalizer']+=1;continue
                y=K.pop((tuple(c),iv))
                assert np.max(np.abs(y))<100 and int(((y@H)*y).sum())==28
                a,b=((y@M.T).reshape(7,2,2)@X[c].swapaxes(-1,-2)%7).transpose(1,0,2)
                assert not (np.diff(a,n=2,axis=0)%7).any()
                assert not (np.diff(b-v[:,None]*a,n=5,axis=0)%7).any()
                cnt[12]+=1
    assert not K and cnt=={'normalizer':1734,12:22}
    say('Remaining cases',cnt)
def main():
    assert __debug__
    R,S,M,H=shared()
    nilpotent(R,S)
    C,X,group=mkcolors()
    assert C.shape==(28,2,2) and np.array_equal((C@X)%7,np.tile(np.eye(2,dtype=int),(28,1,1)))
    assert all((a[0,0]*a[1,1]-a[0,1]*a[1,0])%7==1 for a in C)
    with np.load(IN/'dil7.npz',allow_pickle=False) as A:
        W=local28(R,S,X,A);occ=masks(W,group)
        check_global(occ,group,X,M,H,A['fixed'])
if __name__=='__main__':main()
