"""Coxeter-Todd from the Eisenstein hexacode; find quadratic actions in paired coordinates."""
from base import *
import itertools
w=(0,1); w2=(-1,-1); one=(1,0); zero=(0,0); two=(2,0)
def M(b):
    a,c=b
    return [[a,-c],[c,a-c]]
def embed(a):
    return mat([[x for b in row for x in M(b)[i]] for row in a for i in [0,1]])
def hexa():
    F=[[one,one,one],[one,w,w2],[one,w2,w]]
    B=embed([[(one if i==j else zero) for j in range(6)] for i in range(3)]+[F[i]+[two if i==j else zero for j in range(3)] for i in range(3)])
    g0=dsum(*[p('[2,-1;-1,2]')]*6)
    w0=dsum(*[p('[0,-1;1,-1]')]*6)
    G=gram(B,g0)/2; D=B**-1*(2*w0+1)*B
    assert formok(G,3) and dualok(G,D*G**-1) and mv(G)==4 and count_short(G,4)==756
    return G,B,D
def pairs(idx):
    if not idx:yield [];return
    i=idx[0]
    for k in range(1,len(idx)):
        for v in pairs(idx[1:k]+idx[k+1:]):yield [(i,idx[k])]+v
def enumerateJ(d,maxc=12):
    G,B,D=hexa();BI=B**-1
    N,t=K=Kd(d)
    allowed={}
    for a in range(-int(N**.5)-2,int(N**.5)+3):
        b1=2*a-t
        u=N-(a*a-a*b1+b1*b1)
        if u<0:continue
        for x,y in itertools.product(range(-2*math.isqrt(u),2*math.isqrt(u)+1),repeat=2):
            if x*x-x*y+y*y!=u:continue
            key=(a%2,x%2,y%2)
            allowed.setdefault(key,[]).append(((a,b1),(x,y),(y-x,y),(t-a,-b1)))
    if not allowed:return []
    acts=[];seen=[]
    def make(P,abc):
        A=[[zero]*6 for j in range(6)]
        for (i,j),(a,b,c,f) in zip(P,abc):
            A[i][i]=a;A[i][j]=b;A[j][i]=c;A[j][j]=f
        return BI*embed(A)*B
    for pr in pairs(list(range(6))):
        for keys in itertools.product(allowed,repeat=3):
            test=make(pr,[allowed[k][0] for k in keys])
            if not Z(test):continue
            for v in itertools.islice(itertools.product(*(allowed[k] for k in keys)),0,8):
                J=make(pr,v)
                assert Z(J) and is_structure(G,J,K) and J*D==D*J
                if reprclass(G,J,K,seen):
                    acts.append(block(G,J,'CT',d=d,D=ml(D),pair=pr,entries=v))
                    if len(acts)>=maxc:return acts
            if len(acts):return acts
    return acts
if __name__=='__main__':
    for d in map(int,sys.argv[1:]):
        out=enumerateJ(d)
        say('CT',d,'actions',len(out))
        if out:mkout(IN/f'CT-d{d}-paired.json',out)
