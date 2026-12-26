from odd13 import *
def test():
    for r,S in enumerate(read(IN/'odd13U.json')):
        out=[];ct=Counter()
        flags=read(IN/f'odd13U6-{r}.json')
        for w,U in zip(flags,S):
            V=coordinate(U);Z=coordinate([])
            if w:
                out.append([6,False,w]);ct['C6']+=1;continue
            cases=[(4,False,{4:Z,5:V}),(4,True,{2:Z,3:V,6:V}),(3,False,{3:Z,4:V,6:V})]
            for b,s,spaces in cases:
                x=witness(13,spaces,b,s)
                if x:
                    ct[b,s]+=1;out.append([b,s,x]);break
            else:
                ct['open']+=1;out.append(None)
        say(r,ct)
        mkout(IN/f'odd13coarse-{r}.json',out)
if __name__=='__main__':test()
