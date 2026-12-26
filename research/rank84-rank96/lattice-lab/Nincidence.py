from q17N import *
from q17flags import info,norm_line
from q17fastN import kpair
import hashlib
from collections import defaultdict
def quickkey(G,R):
    a,b=kpair(G,R)
    return (a,hashlib.sha256(b).digest())
def generators(i,ids):
    s=info()[i];G=mat(s['G']);P=mat(s['P'])/s['den'];E=[P**-1*x*P for x in initial()[1]]
    v=mm(bar[L[ids]],matrix(P))
    for j,q in zip(ids,v):
        B=mat([(q%17).tolist(),(q//17).tolist()])
        W=p.lift(p.matker(p.Mod(B,17)))
        X=p.mathnfmodid(W,17)
        X*=p.qflllgram(gram(X,G),1)
        U=X**-1;T=[U*a*X for a in E]
        H=gram(X,G)
        assert all(Z(a)for a in T) and det(H)==17**10
        yield j,H,T,P*X
def gather():
    t=time.time();t0=time.process_time()
    dfile=IN/'Nincidence.json'
    data=read(dfile if dfile.exists()else IN/'q17N.json')
    mass=sum(Fr(1,d['order'])for d in data)
    start=len(data);target=Fr(8903,1134)*Fr(4914,290)
    H,R,_=initial()
    states=[];keys=defaultdict(list)
    for i,d in enumerate(data):
        B=mat(d['G']);P=mat(d['P'])/d['den']
        T=[P**-1*a*P for a in R]
        states.append((B,T));keys[quickkey(B,T)].append(i)
    say('initial',len(data),'mass',mass,'rem',target-mass,'time',round(time.time()-t,1))
    todo=read(IN/'q17flags.json')
    count=0
    # First cover high-symmetry examples. Traverse in batches across parents.
    path=OUT/'Nvisited.json';pos=read(path)if path.exists()else{}
    rng=random.Random(32)
    steps=[]
    for i,(o,a)in enumerate(todo):
        order=info()[i]['order']
        W=[x[0]for x in o];rng.shuffle(W)
        for j in range(0,len(W),40):steps.append((j,-order,i,W[j:j+40]))
    steps.sort()
    for k,(a,_,i,ids) in enumerate(steps):
        if pos.get(str(i),0)>a:continue
        for j,G,T,P in generators(i,ids):
            key=quickkey(G,T)
            count+=1
            if key in keys:continue
            u,g=aut(G,T);id1=len(data)
            assert gram(P,H)==G
            states.append((G,T));keys[key].append(id1);den=int(p.denominator(P))
            data.append(dict(P=ml(P*den),den=den,aut=list(map(ml,g)),order=u,G=ml(G),source=[i,j]))
            mass+=Fr(1,u);assert mass<=target
            say(id1,'from',i,j,'aut',u,'mass',mass,'rem',target-mass,'num',count,'t',round(time.time()-t,2),'cpu',round(time.process_time()-t0,1))
            mkout(dfile,data)
            if mass==target:break
        if mass==target:break
        pos[str(i)]=a+len(ids)
        if k%10==0:mkout(path,pos);say('step',k,'total',count,'rem',target-mass,'t',round(time.time()-t,1))
        if count>=5000:break
    say('finished',len(data),'mass',mass,'rem',target-mass,'time',round(time.time()-t,1))
if __name__=='__main__':gather()
