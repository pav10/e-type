from Nincidence import *
import quaternion_frame as qf
def main():
    path=IN/'Ncomplete.json'
    data=read(path if path.exists()else IN/'Nincidence.json')
    target=Fr(8903,1134)*Fr(4914,290)
    keys=defaultdict(list);mass=Fr()
    B,R0,_=initial()
    states=[];t=time.time()
    def add(G,R,P,prev=None):
        nonlocal mass
        key=quickkey(G,R)
        if key in keys:
            for i in keys[key]:
                A=states[i][4]
                u=next(qf.isoms(A,G,R,True),None)
                if u is None:continue
                h=mat(u.tolist());assert gram(h,G)==states[i][0] and all(x*h==h*y for x,y in zip(R,states[i][1]))
                assert prev is None
                return
        f=qf.frame(G,R)[0]
        i=len(states)
        if prev is not None:n=prev['order'];g=list(map(mat,prev['aut']))
        else:n,g=aut(G,R)
        mass+=Fr(1,n);assert mass<=target
        states.append((G,R,P,g,f));keys[key].append(i)
        if prev is None:
            den=int(p.denominator(P))
            assert gram(P,B)==G
            data.append(dict(P=ml(P*den),den=den,order=n,aut=list(map(ml,g)),G=ml(G)))
            mkout(path,data)
            say(i,'aut',n,'mass',mass,'rem',target-mass,'t',time.time()-t)
    for d in data:
        P=mat(d['P'])/d['den']
        add(mat(d['G']),[P**-1*a*P for a in R0],P,d)
    say('loaded',len(states),target-mass,'time',time.time()-t)
    idx=list(range(len(states)))
    random.Random(95).shuffle(idx)
    tested=0
    old=list(range(15))
    for i in old+sorted([j for j in idx if j not in old],key=lambda j:-data[j]['order']):
        G,R,P,g,f=states[i]
        for x,v in orbits(R,g):
            for Y,A,U in nb2(G,R,x):
                add(Y,A,P*U)
                tested+=1
                if mass>=target:break
            if mass>=target:break
        say('at',i,'tested',tested,'rem',target-mass,'t',round(time.time()-t,1))
        if mass>=target:break
    assert mass==target
if __name__=='__main__':main()
