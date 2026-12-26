from q17 import *
def equiv(G,R,g,r):
    S=p.qfisom(forms(G,R),forms(g,r))
    if S==0:return False
    if gram(S,g)!=G:S=S**-1
    assert gram(S,g)==G and all(a*S==S*b for a,b in zip(r,R))
    return True
def key(G,R):
    counts=p.qfrep(G,8,1)
    return tuple(map(int,counts))
def linekey(A):
    return tuple(sorted((1<<np.arange(12))@(arr(p.lift(p.Mod(A,2)))@np.array([[1,0,1],[0,1,1]])%2)))
def orbits(R,gens):
    L=submods(R)
    g={linekey(x):x for x in L}
    assert len(g)==63
    while g:
        _,x=g.popitem();todo=[x]
        for y in todo:
            for a in gens:
                w=linekey(a*y)
                if w in g:todo.append(g.pop(w))
        yield x,len(todo)
def bfs():
    target=Fr(8903,1134);states=[];mass=Fr();idx={};data=[];start=time.time()
    def add(H,R,P):
        nonlocal mass
        id0=key(H,R)
        for i in idx.get(id0,[]):
            if equiv(H,R,*states[i][:2]):return i
        u,g=aut(H,R)
        i=len(states)
        idx.setdefault(id0,[]).append(i)
        states.append((H,R,P,g))
        mass+=Fr(1,u);den=int(p.denominator(P))
        assert gram(P,initial()[0])==H
        data.append(dict(G=ml(H),P=ml(P*den),den=den,aut=[ml(a) for a in g],order=u))
        mkout(IN/'q17classes.json',data)
        say('class',i,'key',id0,'aut',u,'mass',mass,'remaining',target-mass,'percent',round(100*float(mass/target),4),'t',round(time.time()-start,2))
        return i
    add(*initial())
    for i,(G,R,P,H) in enumerate(states):
        for x,v in orbits(R,H):
            for g,r,X in nb2(G,R,x):
                add(g,r,P*X)
                if mass>=target:break
            if mass>=target:break
        if mass>=target:break
        say('end of',i)
    say('total',len(states),'mass',mass,'goal',target,'missing',target-mass)
    assert mass==target
if __name__=='__main__':bfs()
