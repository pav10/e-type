from p48match import *
from glue import closure
def swap(n):
    O=read(IN/'P48.json');G=mat(O['G'])
    f=mat(read(IN/'glue-H.json')[n]['f'])
    path=OUT/'glue'/f'H-{n}.json';rec=read(path)
    A=closure([intarr(mat(a)) for a in O['gensT']],np.eye(48,dtype=np.int64))
    tic=time.monotonic()
    for g in A:
        T=mat(g.tolist())
        W=p.lift(p.matker(p.Mod(T*f-1,2)))
        if len(W)<20:continue
        B=p.mathnf(p.matconcat([2*e(48),W]),4)[0]
        D=gram(B,G)
        V=p.qflllgram(D,1);D=gram(V,D)
        val,z=bkz_shortest(D,block=36,target=8,input_coords=True)
        say(len(W),val,p.factor(det(D)),is_even(D/2),round(time.monotonic()-tic,2))
        if val>=10:continue
        u=B*V*col(z);v=T**-1*u
        w=col(list(u)+list((v-f*u)/2))
        assert Z(w) and q(w,mat(rec['G']))==val
        rec.update(norm=val,vector=list(map(int,w)),method='diagonal section')
        mkout(path,rec)
        break
if __name__=='__main__':swap(23)
