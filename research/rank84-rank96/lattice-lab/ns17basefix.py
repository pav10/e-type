from q17lattices import *
def spanmod17(i):
    f=info()[i];P=mat(f['P'])/f['den']
    m=mat(f['G'])
    w=p.qfminim(m,None,1)[2][0]
    B=common()[5]
    x=P*w
    Y=tr(p.matconcat([tr(sum(a*b for a,b in zip(x[4*j:4*j+4],B)))for j in range(3)]))
    return Y
def group(i):
    f=info()[i];gen=[mat(x)for x in f['aut']]
    seen={};V=[e(12)]
    for x in V:
        for y in gen:
            z=x*y
            if str(z) not in seen:seen[str(z)]=z;V.append(z)
    assert len(seen)==f['order']
    return list(seen.values())
def large(i,x):
    f=info()[i];P=mat(f['P'])/f['den']
    O=common()[5]
    A=P*x*P**-1
    def row(j):
        return p.matconcat([sum(A[4*j+k,4*l]*z for k,z in enumerate(O)) for l in range(3)])
    B=tr(p.matconcat([tr(row(j))for j in range(3)]))
    assert gram(B,common()[1])==common()[1]
    return B
def record(i,v,method):
    path=OUT/'q17states'/f'base{i}.json'
    d=read(path)
    X=basis(i)
    assert Z(v)
    n=q(X*v,common()[1])
    assert 0<n<=8
    say('fixed',i,int(n),method)
    d.update(norm=int(n),witness=list(map(int,v)),method=method)
    mkout(path,d)
def basefix(i):
    f=info()[i];P=mat(f['P'])/f['den'];X=basis(i);U=X**-1
    G,H,z,y,Q,O,pi=common()
    path=OUT/'q17states'/f'base{i}.json';d=read(path)
    if d['norm']<=8:return
    y0=next((k for k in e(32)if q(k,G)==4),None)
    if y0 is None:y0=p.qfminim(G,None,1)[2][0]
    w=U*spanmod17(i)*y0
    if q(X*w,H)<=8:return record(i,w,'tensor')
    actions=group(i)
    B=gram(X,H)
    for typ in [2,4,3]:
        for a in actions:
            if typ==2 and not (a*a==1 and a!=1 and a!=-1):continue
            if typ==4 and a*a!=-1:continue
            if typ==3 and (a**3!=1 or a==1):continue
            M=large(i,a)
            if typ==4:M*=y**8
            J=U*M*X
            assert Z(J)
            for s in [1,-1] if typ!=3 else [1]:
                K=p.matkerint(J-s)
                if not 0<len(K)<=48:continue
                A=gram(K,B)
                n,x=bkz_shortest(A,block=30,target=8,input_coords=True)
                say('try',i,typ,len(K),n,p.factor(det(A)))
                if n<=8:return record(i,K*col(x),f'order{typ}')
                n,t,W=p.qfminim(A,8,1)
                if n:return record(i,K*W[0],f'order{typ}')
    say('unresolved',i)
if __name__=='__main__':
    p.allocatemem(1200000000,silent=True)
    for i in range(70):basefix(i)
