from odd19 import *
def check(ix,V,B):
    Y=tr(mat(V)) if V else p.matrix(5,0);Z=p.matrix(5,0)
    W=tr(mat([B])) if B else Z
    c={i:(Y if i>6 else W if i>3 else Z) for i in range(1,10)}
    for b,neg in [(6,False),(6,True),(9,False),(3,False),(2,False),(2,True),(1,False)]:
        x=witness(19,c,b,neg,28)
        if x:return b,neg,x
def go():
    out=[];stats=Counter();T=time.monotonic()
    for V in pruned(19,2):
        a,b=V
        for i in range(21):
            B=[] if i==20 else b if i==19 else [(x+i*y)%19 for x,y in zip(a,b)]
            z=check(None,V,B)
            if z is None:say('open',V,i)
            stats[str(z[:2]) if z else 'open']+=1
            out.append([V,i,z])
        if len(out)%210==0:
            say(len(out),stats,round(time.monotonic()-T,2))
            mkout(PR/'odd19more.json',out)
if __name__=='__main__':go()
