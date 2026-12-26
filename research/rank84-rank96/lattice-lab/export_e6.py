"""Build a compact certificate for every binary sextic Hermitian form."""
from e6flags import *
def base(obj):
    b=gram6(obj['b'])
    G=block2(gram6(obj['a']*2),b,tr(b),gram6(obj['c']))
    L=p.qflllgram(G,1)
    assert gram(L,G)==mat(obj['H'])
    return G,L
def make():
    axes=read(IN/'e6-axes.json')
    dest=PR/'e6';dest.mkdir(exist_ok=True)
    reps=forms()
    mkout(dest/'reps.json',[{k:x[k] for k in ['a','b','c']} for x in reps])
    LL=[base(z) for z in reps]
    isoms={(i,j):(k,s,mat(R)) for i,j,k,s,R in read(IN/'e6isoms.json')}
    ti=time.monotonic()
    for i,a in enumerate(axes):
        f=dest/f'axis-{i}.json'
        if f.exists():continue
        vals=[];aa=gram6(a*2)
        good=read(IN/f'e6c-{i}.json');j=0
        for b,c in get_y(a):
            w=P**-1*col(b);assert Z(w)
            w=list(map(int,w))
            t=gram6(b)
            G=block2(aa,t,tr(t),gram6(c))
            L=p.qflllgram(G,1);H=gram(L,G)
            if j<len(good) and good[j]['b']==b:
                assert H==mat(good[j]['H']) and c==good[j]['c']
                k,s,R=isoms[i,j];j+=1
                A=LL[k][1]*R*L**-1
                assert Z(A) and gram(A,LL[k][0])==G
                vals.append([w,k,s,ml(A)])
            else:
                z=next((e(12)[i] for i in range(12) if H[i,i]==2),None)
                if z is None:z=p.qfminim(H,2,1)[2][0]
                x=L*z
                assert q(x,G)==2
                vals.append([w,list(map(int,x))])
        assert j==len(good)
        mkout(f,[a,vals])
        say(i,len(vals),j,round(time.monotonic()-ti,1))
if __name__=='__main__':make()
