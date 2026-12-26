from fixed17 import *
def test2():
    cases=read(PR/'C4-17.json');u=read(PR/'C4minus-17.json')
    P=PR/'C2-17.json'
    done=read(P) if P.exists() else {}
    U0=[coords(mat(list(map(list,zip(*A))))) for A,_ in reps()]
    start=time.monotonic()
    for i,s in enumerate(u):
        if s['v'] or str(i) in done:continue
        z=cases[s['idx']]
        B=wmat(s['B']);D=wmat(s['D']);A=wmat(z['A']);C=U0[z['rep']]
        W,Q=scale_moment([B,A,D,C,ort(D),ort(A),ort(B),e(6)],2)
        t=time.monotonic()
        chk=p.qfminim(Q,4,1)
        vs=list(map(int,W*chk[2][0])) if chk[0] else []
        say(i,len(done)+1,'test',bool(vs),round(time.monotonic()-t,3),round(time.monotonic()-start,3))
        done[str(i)]=vs
        mkout(P,done)
    say('counts',Counter(bool(v) for v in done.values()))
if __name__=='__main__':test2()
