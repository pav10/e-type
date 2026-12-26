from real13classes import *
def refine(stat,key,A,B):
    for i in stat.get(key,[]):
        r=stored[i]
        if 1/r['order']>1/311040 and False:return True
        G,V=mat(r['G']),mat(r['V'])
        if p.qfisom([A,A*B],[G,G*V])!=0:return True
    return False
def loop():
    global stored
    stored=read(IN/'real13even.json')
    keys={}
    for i,f in enumerate(stored):keys.setdefault(invariant(mat(f['G']),mat(f['V'])),[]).append(i)
    mass=sum(Fr(1,v['order']) for v in stored)
    target=Fr(28142383,9057484800)
    for i,r in enumerate(stored):
        G,V=mat(r['G']),mat(r['V']);H=[mat(h) for h in r['aut']]
        for sgn in [1,-1]:
            say('state',i,sgn)
            dec=orbits(G,V,H,sgn)
            for v,n in dec:
                A,B=three_nb(G,V,col(v));key=invariant(A,B)
                if refine(keys,key,A,B):continue
                u,h=autos(A,B);mass+=Fr(1,u)
                say('new',len(stored),keys.get(key),'mass',mass,'rem',target-mass)
                keys.setdefault(key,[]).append(len(stored))
                stored.append(dict(G=ml(A),V=ml(B),aut=[ml(g) for g in h],order=u))
                mkout(IN/'real13even.json',stored)
                if mass==target:return
    say('remaining',target-mass)
if __name__=='__main__':loop()
