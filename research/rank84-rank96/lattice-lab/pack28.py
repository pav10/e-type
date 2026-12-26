from Dilation28 import *
def export():
    g,z=generators();V,K=fixed(g)
    a=read(IN/'B4data.json');a.update(U=ml(g),V=ml(V))
    mkout(IN/'B4data.json',a)
    W=np.loadtxt(OUT/'coverage28.txt',np.int32)
    E=np.array([c+[j]+w for c,j,w in read(OUT/'fixed28.json')],np.int32)
    np.savez_compressed(IN/'dil7.npz',local=W,fixed=E)
    say(W.shape,E.shape)
if __name__=='__main__':export()
