from build43_7 import *
def matches(F,v):
    I=F.I;O=I*0
    def a(x):
        X=col(x)
        return [Z(F.power(-i)**-1*X/43) for i in range(7)]
    def val(x):
        y=F.power(-6)**-1*col(x)/43
        assert Z(y)
        return next((i for i in range(7) if Z(F.power(-i)**-1*col(x)/43)),7)
    x=col(v[:42]);y=col(v[42:])
    j=val(x);k=val(y)
    zs=[]
    for i in range(4):
        if max(j,k)>6-i:continue
        if max(j,k)<=i:zs.append((i,'all'));continue
        if j<=i:zs.append((i,43));continue
        C=F.power(-i)**-1
        u=43*C*x/43;v1=43*C*y/43
        assert Z(u) and Z(v1)
        m=next(l for l,z in enumerate(u) if int(z)%43)
        t=int(v1[m])*pow(int(u[m]),-1,43)%43
        if Z((v1-t*u)/43):zs.append((i,t))
    return zs
def collect():
    F,eta=cyclo()
    for k in range(2):
        w={}
        for path in sorted((OUT/'Frob43_7').glob(f'{k}-*.json')):
            y=read(path)
            if y['norm']>=16:continue
            assert 'passes' not in y
            for i,t in matches(F,y['cyclo']):
                w.setdefault(i,set()).add(t)
        print(k,w)
def search(k,maxblock=44):
    obj=forms()[k];F,eta=cyclo();Q,D=prep(obj)
    for i in range(1,-1,-1):
        path=IN/f'e6-common-{k}-{i}.json'
        if path.exists():continue
        W=F.power(-i);A=dsum(W,W)
        G=gram(A,Q);assert det(G)==3**42*43**(2*(3-2*i+ i)*2)
        v,z=bkz_shortest(G,block=maxblock,target=14,input_coords=True)
        x=43*A*col(z)
        say(k,i,v,matches(F,list(x)))
        assert q(x,Q)==43**2*v
        mkout(path,dict(norm=v,cyclo=list(map(int,x))))
if __name__=='__main__':
    if len(sys.argv)==1:collect()
    else:search(*map(int,sys.argv[1:]))
