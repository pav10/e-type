from Q13cal import *
from pathlib import Path
from collections import defaultdict
def bisignature(F,T):
    b,C,I,den=F;V,W,A,K=T
    sig=tuple(sorted(Counter(map(tuple,K.tolist())).items()))
    return b,sig
def graph():
    start=time.time();t0=time.process_time()
    G0,R0,I=initial();H0=diag(fixblock()[0],4)
    goal=Fr(453838624663,18114969600)
    file=IN/'Q13all.json'
    log=OUT/'Q13walk.json'
    st=[];seen=defaultdict(list);data=[];m=Fr()
    def add(G,R,P,old=None):
        nonlocal m
        fp,T,b=shells(G,R)
        # The traversal can skip a repeated label. All final classes are compared independently.
        if fp in seen and old is None:return seen[fp][0]
        F=select(T,b)
        if old is None:say('new signature',len(st),b,len(T[0]),F[-1],round(time.time()-start,1))
        for i in seen[fp]:
            y=isom(st[i][4],T)
            if y is not None:
                x=pack(y)
                assert gram(x,G)==st[i][0] and all(a*x==x*d for a,d in zip(R,st[i][1]))
                assert old is None
                return i
        i=len(st)
        if old is not None:
            u=old['order'];gens=list(map(mat,old['aut']))
        else:
            u,gens=getgroup(F,T,G,R)
        m+=Fr(1,u);assert m<=goal
        st.append((G,R,P,gens,F))
        seen[fp].append(i)
        if old is not None:
            data.append(old)
            return i
        den=int(p.denominator(P))
        assert gram(P,G0)==G and all(r*P==P*s for r,s in zip(R0,R))
        H=gram(P,H0);assert is_even(H) and det(H)==1
        roots=int(p.qfminim(H,2,1)[0])
        n=int((T[0]@arr(G)*T[0]).sum(axis=1).min())
        say('class',i,'order',u,'shell',n,'bound',b,'vectors',len(T[0]),'roots',roots,'mass',round(float(m),5),'goal',round(float(goal),5),'t',round(time.time()-start,2),'cpu',round(time.process_time()-t0,2))
        data.append(dict(P=ml(P*den),den=den,order=u,aut=list(map(ml,gens)),mn=n,roots=roots))
        mkout(file,data)
        return i
    if file.exists():
        for v in read(file):
            P=mat(v['P'])/v['den']
            add(gram(P,G0),[P**-1*x*P for x in R0],P,v)
    else:add(G0,R0,I)
    pos=read(log)if log.exists()else {}
    processed=0
    while m<goal:
        # Explore high-stabilizer vertices first, taking both primes when useful.
        opts=[(-x['order']/(1+2*j),i,j)for i,x in enumerate(data)for j in (0,1)if pos.get(f'{i},{j}',0)!=-1]
        if not opts:break
        _,i,j=min(opts);tag=f'{i},{j}';startrow=pos.get(tag,0)
        G,R,P,gens,F=st[i];orig=len(st)
        say('visiting',tag,'order',data[i]['order'],'from',startrow)
        for k,(x,w) in enumerate(orbits(R,gens,j)):
            if k<startrow:continue
            for A,W,D in nb3(G,R,x):
                add(A,W,P*D)
                processed+=1
                if m>=goal:break
            if m>=goal:break
            pos[tag]=k+1
            if k%5==0:
                mkout(log,pos)
                if k%10==0:say('at',tag,k,'tested',processed,'t',round(time.time()-start,2))
        pos[tag]=-1;mkout(log,pos)
        say('done',tag,k+1,'orbits','new',len(st)-orig,'total',len(st),'mass',m,'open',goal-m)
    assert m==goal
if __name__=='__main__':
    p.allocatemem(1800000000,silent=True)
    graph()
