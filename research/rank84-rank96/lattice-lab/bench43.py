from q43 import *
from time import perf_counter as now
v=prep(*start());rng=random.Random(341)
for j in range(11):
 h,l,z=step(v)
 v=child(v,h,l[rng.randrange(8)])
G,F,A,D=v
H=lincomb(F,BETAINV)
L=p.qflllgram(H,1)
Y=gram(L,H)
U=p.qfminim(Y,28,10000)[2]
def bench(f,N=20):
    t=now()
    for _ in range(N):f()
    print(str(f.__code__.co_firstlineno),round((now()-t)/N*1000,4))
bench(lambda:p.qflllgram(H,1))
bench(lambda:p.qfminim(H,28,10000))
bench(lambda:p.qfminim(Y,28,10000))
bench(lambda:p.qfminim(Y,28,10000,2))
bench(lambda:L*U)
bench(lambda:np.array(ml(U),np.int64))
bench(lambda:np.array(U.python(),np.int64))
bench(lambda:np.asarray(H.python(),np.int64))
bench(lambda:p.matdet(L))
bench(lambda:L**-1)
bench(lambda:p.qflllgram(H))
print(U.ncols(),Y[0,0],p.qfminim(H,28,0)[0])
