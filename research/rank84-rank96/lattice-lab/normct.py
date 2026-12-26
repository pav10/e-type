from verify_7scalar import *
import collections
def explore():
 f=read(IN/'seven84codes.json')
 G,a,Q,D=[mat(f[k]) for k in ['G','a','Q','D']]
 z=(D-1)/2
 import inspect
 src=inspect.getsource(normalizer).replace('def normalizer','def collect').replace('count+=1',"count+=1;allR.setdefault(j,[]).append(R)")
 gl=globals();gl['allR']={}
 exec(src,gl)
 gl['collect'](G,a,D)
 for j,rows in allR.items():
    def type0(R):
      r=R**(1 if j==1 else 2)
      s=next((i for i in range(1,100) if R**i==1),None)
      B=p.lift(p.Mod(Q,7)**-1*R*Q)
      return s, 1 if R*D==D*R else -1 if R*D==-D*R else 0
    print(j,collections.Counter(type0(R) for R in rows))
 mkout(IN/'ct_normalizer.json',{str(j):[ml(x)for x in a]for j,a in allR.items()})
if __name__=='__main__':explore()
