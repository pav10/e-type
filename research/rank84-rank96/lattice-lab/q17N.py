from q17classes import *
from q17flags import matrix,L,mm,bar
def firstN():
    G,R,P=initial()
    v=mm(bar[L[0:1]],matrix(P))
    B=mat([(v[0]%17).tolist(),(v[0]//17).tolist()])
    W=p.lift(p.matker(p.Mod(B,17)))
    X=p.mathnf(p.matconcat([W,17*e(12)]))
    X*=p.qflllgram(gram(X,G),1)
    T=[X**-1*a*X for a in R]
    assert all(Z(a) for a in T) and det(gram(X,G))==17**10
    return gram(X,G),T,X
def main():
    s=Path('q17classes.py').read_text()
    s=s[s.index('def equiv'):s.index("if __name__")]
    s=s.replace('p.qfrep(G,8,1)','p.qfrep(G,18,1)').replace('target=Fr(8903,1134)','target=Fr(8903,1134)*Fr(4914,290)').replace("q17classes.json","q17N.json").replace('    add(*initial())','    add(*firstN())').replace("        mkout(IN/'q17N.json',data)","        if len(states)%25==0 or mass>=target:mkout(IN/'q17N.json',data)")
    exec(s+'\nbfs()',globals())
if __name__=='__main__':main()
