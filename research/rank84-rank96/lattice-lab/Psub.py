from Pplanes import *
def stab():
    f=np.load(OUT/'Pcov3.npz')
    P=read(OUT/'PSurv.json')
    perms=f['perms'];L=all_lines(3)
    def point(H):return tuple(sorted(code(L@np.array(H,np.int32)).tolist()))
    s={point(H):i for i,H in enumerate(P)}
    for i,H in enumerate(P):
        k=point(H)
        if k not in s:continue
        seen={k};todo=[k]
        for v in todo:
            for x in perms:
                z=tuple(sorted(x[list(v)].tolist()))
                if z not in seen:todo.append(z);seen.add(z)
        say(i,'orbit',len(todo),'stab',12096//len(todo),'idx',[s.pop(k)for k in list(s)if k in seen])
if __name__=='__main__':
    stab()
    G,S,T,O,B,R=structure()
    H=17*G**-1
    say('dual',mv(H),list(enumerate(map(int,p.qfrep(H,56,1)),1)))
