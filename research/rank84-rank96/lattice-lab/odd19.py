from oddflag import *
def trial(ix,V,block=25):
    n=5;P=19
    C=tr(mat(V)) if V else p.matrix(n,0)
    Z=p.matrix(n,0)
    t=ix[0] if ix else 9
    c={j:(C if j>t else Z) for j in range(1,10)}
    for b,neg in [(9,False),(6,True),(6,False),(3,False),(2,False),(2,True),(1,False)]:
        x=witness(P,c,b,neg,block)
        if x:return b,neg,x
def go():
    out=[];T=time.monotonic()
    for ix,freq,opts in survivors(19):
        stats=Counter()
        for V in pruned(19,len(ix)):
            r=trial(ix,V)
            stats[(r[0],r[1]) if r else 'open']+=1
            out.append([ix,V,r])
            if r is None:say('open',ix,V)
        say(ix,stats,time.monotonic()-T)
        mkout(PR/'odd19.json',out)
if __name__=='__main__':go()
