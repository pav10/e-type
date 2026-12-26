from base import *
def data(sign=1):
    d=read(IN/f'psl17-{sign}.json')
    G,S,T,R=[mat(d[k]) for k in ('G','S','T','rho')]
    Q=G*(2-R)**(-1 if sign==1 else -2)
    return Q,S,T,R
def test():
    out=[]
    for sign in [1,-1]:
        Q,S,T,R=data(sign)
        for q in [2,3]:out.append([q,[ml(S),ml(T)],q])
        for k in [7,13,14]:
            W=p.matker(p.Mod(R-k,17))
            d=p.matker(p.Mod(Q,17)*W)
            Wd=W*d
            say(sign,k,len(W),len(Wd))
            L=[p.lift(p.matinverseimage(W,Y*W)) for Y in (S,T)]
            out.append([k,list(map(ml,L)),17])
    (IN/'psl17_gens.g').write_text('DATA:='+json.dumps(out)+';;\n')
if __name__=='__main__':test()
