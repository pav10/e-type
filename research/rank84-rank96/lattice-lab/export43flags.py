"""Lift the order-three symmetry of one sextic model and check the full set of flags."""
from common43 import *
from export_e6 import base
def symmetry(F,obj,Q):
    w=mat(obj['H']);j=mat(obj['J']);G,L=base(obj)
    R=iso(w,j,w,twists(j)[2])
    X=L*R*L**-1
    # X = P composed with Galois on both components.
    z=col([-1]*6+[0]*6)
    y=col([0]*6+[-1]*6)
    def mult(x):
        return sum(int(a)*u for a,u in zip(x,cyclo()[1]))
    u=X*z;v=X*y
    Y=block2(mult(u[:6]),mult(v[:6]),mult(u[6:]),mult(v[6:]))
    for k in [2,4]:
        phi=F.gal(pow(3,k,43))
        M=Y*dsum(phi,phi)
        if gram(M,Q)==Q:
            assert Z(M) and abs(det(M))==1
            return M
    raise ArithmeticError()
def witness(k,i,t):
    for f in [IN/f'e6-flag-{k}-{i}-{t}.json',OUT/'Frob43_7'/f'{k}-{i}-{t}.json']:
        if f.exists():
            r=read(f)
            if r['norm']<=14:return col(r['cyclo'])
def run():
    dest=PR/'e6';dest.mkdir(exist_ok=True)
    F,_=cyclo();out=[]
    for k,obj in enumerate(forms()):
        Q,D=prep(obj)
        X=symmetry(F,obj,Q) if k else None
        values={}
        def include(z):
            assert Z(z) and 0<q(z,Q)<=14*43**2
            for i,t in matches(F,list(z)):
                for s in (([0] if i==3 else range(44)) if t=='all' else [t]):
                    values.setdefault((i,s),list(map(int,z)))
        if k==0:include(col(read(IN/'e6-common-0-1.json')['cyclo']))
        for i in [3,2,1,0]:
            for t in range(1 if i==3 else 44):
                if (i,t) in values:continue
                z=witness(k,i,t)
                if z is None:continue
                include(z)
                if k:
                    include(X*z);include(X*X*z)
        missing=[(i,t) for i in range(3) for t in range(44) if (i,t) not in values]
        say(k,len(values),missing)
        out.append([[i,t,z] for (i,t),z in sorted(values.items())])
    mkout(dest/'flags.json',out)
if __name__=='__main__':run()
