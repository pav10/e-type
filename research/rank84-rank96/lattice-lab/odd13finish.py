"""The remaining flag forms after the rational-character and determinant tests."""
from odd13planes import *
def load_forms():
    S=read(IN/'odd13U.json')[3]
    return [coordinate(U) for U in S]
def pc(a):return tuple(map(tuple,a))
def test4():
    Z=coordinate([]);out=[]
    for i,U in enumerate(read(IN/'odd13U.json')[3]):
        V=coordinate(U)
        p6=read(IN/'odd13coarse-3.json')[i]
        if p6:continue
        x=witness(13,{2:Z,3:Z,6:V},4,True)
        out.append([i,'345',x])
        for j,w in enumerate(lines(3,13)):
            L=coordinate([(np.array(w)@np.array(U)%13).tolist()])
            x=witness(13,{2:L,3:L,6:V},4,True)
            out.append([i,j,x])
    say('negative',Counter(('line' if type(j)==int else 'zero',bool(x)) for i,j,x in out))
    mkout(IN/'odd13minus.json',out)
def lines3(U):
    return [tuple((np.array(w)@np.array(U)%13).tolist()) for w in lines(3,13)]
def normal_line(w):
    a=pow(next(int(x) for x in w if x%13),-1,13)
    return tuple(int(t)*a%13 for t in w)
def testp():
    ss=read(IN/'odd13U.json')[3];minus={(i,j) for i,j,x in read(IN/'odd13minus.json') if x}
    ct=Counter();Z=coordinate([]);res=[]
    points={i:{normal_line(r):j for j,r in enumerate(lines3(U))} for i,U in enumerate(ss)}
    for i,j,x in read(IN/'odd13layer-3.json'):
        if x:continue
        U=ss[i];W=list(hyper(U))[j];B=coordinate(W);V=coordinate(U)
        G={1:Z,2:Z,3:B,4:B,5:V,6:V}
        sol=trial(G,[(4,True),(6,True),(3,False),(2,True),(2,False),(1,False)])
        ct['224',sol[0] if sol else None]+=1
        res.append([i,j,'224',sol])
        for k,v in enumerate(hyper(W)):
            t=points[i][normal_line(v[0])]
            if (i,t) in minus:continue
            A=coordinate(v)
            G={1:Z,2:A,3:A,4:B,5:V,6:V}
            sol=trial(G,[(6,True),(3,False),(2,True),(2,False),(1,False)])
            ct['134',sol[0] if sol else None]+=1
            res.append([i,j,k,sol])
        if len(res)%50==0:say(len(res),ct)
    mkout(IN/'odd13_224_134.json',res)
    say('224/134',len(res),ct)
def trial(c,opts):
    for b,s in opts:
        v=witness(13,c,b,s)
        if v:return [b,s,v]
def testl():
    ss=read(IN/'odd13U.json')[3]
    left={i for i,j,x in read(IN/'odd13minus.json') if j=='345' and not x}
    Z=coordinate([]);res=[];ct=Counter()
    for i in sorted(left):
        U=ss[i];V=coordinate(U);W=lines3(U)
        seen={}
        # D3=0, D6=U, D9=L^perp. Take L varying over all lines before choosing plane.
        for v in W:
            L=coordinate([list(v)])
            seen[normal_line(v)]=witness(13,{3:Z,4:L,6:V},3)
        for j,Y in enumerate(hyper(U)):
            B=coordinate(Y)
            for k,Z0 in enumerate(hyper(Y)):
                t=normal_line(Z0[0])
                if seen[t]:
                    ct['order3']+=1;res.append([i,j,k,[3,False,seen[t]]]);continue
                A=coordinate(Z0)
                c={1:Z,2:Z,3:Z,4:A,5:B,6:V}
                sol=trial(c,[(4,False),(2,False),(2,True),(1,False)])
                ct[sol[0] if sol else None]+=1;res.append([i,j,k,sol])
        say('345 through',i,len(res),ct)
        mkout(IN/'odd13_345.json',res)
    say('345',len(res),ct)
if __name__=='__main__':
    for op in sys.argv[1:] or ['4','p','l']:
        {'4':test4,'p':testp,'l':testl}[op]()
