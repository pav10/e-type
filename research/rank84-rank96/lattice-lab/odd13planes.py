from odd13 import *
def hyper(U):
    # Each hyperplane of the subspace with ordered row basis U.
    n=len(U)
    for x in lines(n,13):
        i=x.index(1)
        yield [[(z-x[j]*t)%13 for z,t in zip(U[j],U[i])] for j in range(n) if j!=i]
def plane():
    for r in [1,2,3]:
        S=read(IN/'odd13U.json')[r]
        out=[]
        for i,U in enumerate(S):
            if read(IN/f'odd13coarse-{r}.json')[i]:continue
            v=coordinate(U)
            for j,A in enumerate(hyper(U)):
                Z=coordinate(A)
                x=witness(13,{4:Z,5:v},4)
                out.append([i,j,x])
        say('moving C4',r,len(out),sum(not z[2] for z in out))
        mkout(IN/f'odd13layer-{r}.json',out)
if __name__=='__main__':plane()
