from glue import *
from collections import Counter
def permgroups(G,s,H,T,Id):
    j=read(IN/'P48.json')
    # enumerate the smaller integral model
    h=[arr(x) for x in j['A']]
    n=24
    left=closure(h,np.eye(n,dtype=np.int64))
    assert len(left)==4368
    C=Counter();rv=[];seen=set()
    for z in left:
        if z.tobytes() in seen:continue
        q=[z];seen.add(z.tobytes())
        for v in q:
            for w,wi in zip(h,hs):
                x=w@v@wi
                k=x.tobytes()
                if k not in seen: q.append(x);seen.add(k)
        c=z
        vec=[]
        while True:
            vec.append(int(np.trace(c)))
            if np.array_equal(c,np.eye(n,dtype=np.int64)):break
            c=c@z
        f=sum(vec)*2//len(vec)
        C[len(vec),f,vec[0]]+=len(q)
    return C
def sample_H():
    j=read(IN/'P48.json')
    h=[arr(x) for x in j['A']]
    global hs
    hs=[arr(mat(x.tolist())**-1) for x in h]
    say('classes',permgroups(*getdata()))
if __name__=='__main__':sample_H()
