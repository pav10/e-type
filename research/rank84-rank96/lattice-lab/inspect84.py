from compositeexact import *
for k,a,s in [(14,14,12),(14,14,14),(16,14,13),(18,18,12),(24,24,12)]:
    w=(8,8,2,2) if k<24 else (8,8,16,16)
    for z,l,M in expand(5,k,a,s,t=34,orders=w):
        bad=[(i,j,v[0]) for i,Q0 in enumerate(M) for j,v in enumerate(Q0) if v[0]<0 and max(v)<=0]
        if bad:continue
        say('GO',k,a,s,z,l)
        for j in [0,1,2,3]:
            for h in range(w[j],w[j]+12):
                v=M[j][h]
                if not all(x>=0 for x in v) or h==w[j]:say(j,h,*v)
