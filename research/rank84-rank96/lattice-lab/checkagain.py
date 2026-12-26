from base import *
def runfile(f,b,seeds=1):
    z=read(f)
    if z['norm']<=z.get('limit',8 if len(z['G'])==96 else 14):return
    g=mat(z['G'])
    for k in range(seeds):
        r=random.Random(41+k)
        ix=list(range(len(g)));r.shuffle(ix)
        w=p.Mat([e(len(g))[i] for i in ix])
        t0=time.monotonic();limit=z.get('limit',8 if len(z['G'])==96 else 14)
        m,u=bkz_shortest(gram(w,g),block=b,target=limit,input_coords=True)
        v=w*col(u)
        assert q(v,g)==m>0
        say(f.stem,k,m,round(time.monotonic()-t0,2))
        if m<z['norm']:
            z.update(norm=m,vector=list(map(int,v)),additional=b)
            mkout(f,z)
        if m<=limit:break
if __name__=='__main__':
    f=OUT/'tensors'/'A3-d67-s32-4-B32-d67-s33-3.json'
    runfile(f,60,2)
