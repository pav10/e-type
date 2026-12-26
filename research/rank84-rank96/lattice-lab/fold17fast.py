from fold17 import *
def check2():
    init=read(PR/'C4-17.json');raw=read(PR/'C4minus-17.json')
    P=PR/'C2short-17.json';zz=read(P) if P.exists() else {}
    C0=[coords(mat(list(map(list,zip(*A))))) for A,_ in reps()]
    t=time.monotonic()
    for i,z in enumerate(raw):
        if z['v'] or str(i) in zz:continue
        y=init[z['idx']]
        A=wmat(y['A']);B=wmat(z['B']);D=wmat(z['D']);C=C0[y['rep']]
        W,Q=scale_moment([B,A,D,C,ort(D),ort(A),ort(B),e(6)],2)
        n,x=short(Q,4,20)
        assert q(col(x),Q)==n
        v=list(map(int,W*col(x))) if n<=4 else []
        zz[str(i)]=v
        say(i,len(zz),n,round(time.monotonic()-t,2))
        mkout(P,zz)
    say('counts',Counter(bool(v) for v in zz.values()))
if __name__=='__main__':check2()
