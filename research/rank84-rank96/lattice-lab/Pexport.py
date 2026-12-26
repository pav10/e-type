from Pplanes import *
def export():
    f=np.load(OUT/'Pcov3.npz')
    G,S,T,V,D,B,W=rad(3)
    Xs=[mat(a.tolist())for a in f['gens']]
    As=[arr(p.lift(p.Mod(D*x*V,17))).astype(np.int32) for x in Xs]
    ps=f['perms']
    Y=f['Y']
    seen=np.zeros(len(f['seen']),np.uint8)
    W=[]
    for ij,k in enumerate(code(Y@arr(D).T)):
        if seen[k]:continue
        seen[orbit(ps,k)]=1
        W.append(Y[ij].tolist())
    say('line seeds',len(W));assert np.array_equal(seen,f['seen'])
    A=read(OUT/'PSurv.json')
    def point(H):return tuple(sorted(code(all_lines(3)@np.array(H,np.int32)).tolist()))
    d={point(a):i for i,a in enumerate(A)}
    E=[]
    for i in range(2):
        h=read(OUT/f'Pperp{i}-3.json')
        a=h['A'];w=col(h['w'])
        k=point(a);todo=[(k,())];vis={k}
        for t,word in todo:
            if t in d:
                j=d.pop(t)
                v=w
                for b in word:v=Xs[b]*v
                C=V*tr(mat(A[j]));R=p.Mod(p.matconcat([C,S*C]),17)
                assert q(v,G)==289*8 and R*p.matinverseimage(R,p.Mod(v,17))==p.Mod(v,17)
                say(j,word)
                E.append([A[j],list(map(int,v))])
            if len(vis)==6048 and not d:break
            for l,x in enumerate(As):
                z=np.sort(code(all_lines(6)[list(t)]@x.T))
                j0=tuple(z.tolist())
                if j0 in vis: continue
                vis.add(j0)
                todo.append((j0,word+(l,)))
        if i==0:assert len(d)==1
    assert len(d)==0
    mkout(IN/'Pproof3.json',dict(w=W,extra=E))
if __name__=='__main__':export()
