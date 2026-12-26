from q17k22 import *
import quaternion_frame as qf
from collections import defaultdict
def run():
    N=read(IN/'q17N.json');R0=initial()[1];D=defaultdict(list)
    for i,z in enumerate(N):
        P=mat(z['P'])/z['den'];G=mat(z['G'])
        R=[P**-1*a*P for a in R0]
        K=kpair(G,R)
        Fcache=None
        for j,Y,S in D[K]:
            if not Fcache:Fcache=qf.frame(G,R)
            F,T=Fcache
            z=next(qf.isoms(F,Y,S,True),None)
            say(i,j,'aut',N[i]['order'],N[j]['order'],'iso',z is not None,'norm',F[0])
            if z is not None:
                x=mat(z.tolist());assert gram(x,Y)==G and all(x*b==a*x for a,b in zip(S,R))
        D[K].append((i,G,R))
if __name__=='__main__':run()
