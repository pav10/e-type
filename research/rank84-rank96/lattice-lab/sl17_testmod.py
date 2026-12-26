from sl17_local import *
G,S,T,r=data()
out=[]
for q in [2,3]:
    out.append([q,[ml(S),ml(T)],q])
for k in [7,13,14]:
    W=p.matker(p.Mod(r-k,17))
    L=[p.lift(p.matinverseimage(W,Y*W)) for Y in (S,T)]
    out.append([k,list(map(ml,L)),17])
(IN/'sl17_gens.g').write_text('DATA:='+json.dumps(out)+';;\n')
