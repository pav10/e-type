from q17lattices import *
def check(i):
    X=basis(i)
    G=gram(X,common()[1])
    n,r=min((int(G[j,j]),j) for j in range(96))
    if n<=8:x=list(map(int,e(96)[r]))
    else:n,x=bkz_shortest(G,block=40,target=8,input_coords=True)
    assert Z(G) and is_even(G) and det(G)==1 and q(col(x),G)==n
    K=OUT/'q17states'/f'base{i}.json'
    a=read(K)
    a.update(norm=n,witness=x);mkout(K,a)
    return n
if __name__=='__main__':
    p.allocatemem(1500000000,silent=True)
    t=time.time()
    for i in range(70):say(i,check(i),round(time.time()-t,2))
