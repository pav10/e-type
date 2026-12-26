from ns17basefix import *
def parts(i):
    g0,G,*_=common()
    f=info()[i];P=mat(f['P'])/f['den'];m=mat(f['G'])
    O=common()[5]
    def make(v):
        x=P*v
        return tr(p.matconcat([tr(sum(a*b for a,b in zip(x[4*j:4*j+4],O)))for j in range(3)]))
    V=p.qfminim(m,10,2000)
    assert 2*len(V[2])==V[0]
    X=[];vals=Counter();best={}
    for u in V[2]:
        x=make(u);s=q(u,m)//2
        assert gram(x,G)==s*g0
        d=g0**-1*tr(x)*G
        for y,t in X:
            A=d*y
            r=(g0**-1*gram(A,g0))[0,0]
            if s*t==r:continue
            vals[(int(s),int(t),int(r))]+=1
            if (s+t-2)**2<=4*r:
                best.setdefault(str(A),(x,y,s,t,r,A))
        if s<=4:X.append((x,s))
    say(i,'size',V[0],'things',vals,'possible',len(best))
    return list(best.values())
if __name__=='__main__':
    for i in [40,65]:parts(i)
