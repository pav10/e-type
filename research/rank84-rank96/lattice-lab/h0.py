from glue import *
def findgens():
    G,s,H,T,I=getdata()
    A,B=H
    D=[x for x in [A,B,A@B,A@A,B@B,A@B@A,B@A@B,A@A@B,B@B@A] if len(closure([s,x],I))==2184]
    say('generators',len(D))
    gs=[s,D[0]]
    return G,gs,T,I
if __name__=='__main__':
    G,gs,T,I=findgens()
    B=commutant(gs)
    say('dim',len(B))
    mkout(IN/'h0.json',dict(gens=[a.tolist() for a in gs],B=B.tolist()))
