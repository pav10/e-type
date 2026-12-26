"""Sextic fixed lattices, up to Hermitian isometry and Galois conjugation."""
from e6classes import *
J0=op([1,0,0,0,0,0])
coeff=p.Mat([col(elm(J0**k)) for k in range(6)])**-1
def twists(j):
    pw=[j**k for k in range(6)]
    return [sum(w*x for w,x in zip(pw,c)) for c in coeff]
def header(H,jj):
    W=p.qfminim(H,4,0)
    assert W[0]==756
    W=p.qfminim(H,4,378)[2]
    A=np.array(ml(W),dtype=np.int64)
    G=np.array([ml(H*J) for J in jj[:3]],dtype=np.int64)
    nums=np.einsum('ik,lij,jk->lk',A,G,A,optimize=True)
    def tag(k):
        # canonical rotate the 3 real periods, concatenate squared values as tuples
        t=np.roll(nums,-k,axis=0).T
        return tuple(sorted(map(tuple,t.tolist())))
    return [tag(i) for i in range(3)]
def iso(H1,J1,H2,J2):
    R=p.qfisom([H1,H1*J1],[H2,H2*J2])
    if R==0:return None
    if gram(R,H1)!=H2 or J1*R!=R*J2:R=R**-1
    assert gram(R,H1)==H2 and J1*R==R*J2 and Z(R) and abs(det(R))==1
    return R
def run():
    t0=time.monotonic()
    classes=[];headers={};work=[]
    for i in range(52):
        xs=read(IN/f'e6c-{i}.json')
        for j,x in enumerate(xs):
            H,J=mat(x['H']),mat(x['J'])
            Jlist=twists(J)
            k0,k1,k2=header(H,Jlist)
            h=0
            for k in range(6):
                sig=[k0,k1,k2][k%3]
                if sig not in headers:continue
                for num in headers[sig]:
                    HH,JJ=classes[num]
                    R=iso(HH,JJ,H,Jlist[k])
                    if R is not None:
                        work.append([i,j,num,k,ml(R)])
                        h=1;break
                if h:break
            if not h:
                num=len(classes)
                headers.setdefault(k0,[]).append(num)
                classes.append([H,J])
                work.append([i,j,num,0,ml(e(12))])
        say(i,len(work),len(classes),round(time.monotonic()-t0,2))
        mkout(IN/'e6isoms.json',work)
    out=[]
    for i,j,k,s,R in work:
        if k==len(out):out.append(read(IN/f'e6c-{i}.json')[j])
    mkout(IN/'e6forms.json',out)
if __name__=='__main__':run()
