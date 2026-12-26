from ns17basefix import *
def probe(i):
    path=OUT/'q17states'/f'base{i}.json'
    f=read(path)
    if f['norm']<=8:return
    G=gram(basis(i),common()[1])
    n,w=bkz_shortest(G,block=56,loops=8,target=8,verbose=True,input_coords=True)
    say(i,n)
    if n<=8:record(i,col(w),'full')
    elif n<f['norm']:
        f.update(norm=n,witness=w);mkout(path,f)
if __name__=='__main__':
    p.allocatemem(1500000000,silent=True)
    probe(65);probe(40)
