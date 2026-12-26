from glue import *
def glue_sample(G,f,source,ix,bl=30):
    di=OUT/'glue';di.mkdir(exist_ok=True)
    out=di/(f'{source}-{ix}.json')
    if out.exists():return read(out)['norm']
    t=time.monotonic()
    assert isometry_conditions(G,f)
    g=glue_matrix(mat(G.tolist()),f)
    v,x=bkz_shortest(g,block=bl,target=8,input_coords=True)
    assert q(col(x),g)==v>0
    mkout(out,dict(G=ml(g),norm=v,vector=x,block=bl,source=source,ix=ix))
    say(source,ix,v,round(time.monotonic()-t,2))
    return v
def unique_src():
    G,s,H,T,I=getdata()
    a,b=[read(IN/f'glue-{name}.json') for name in ('H','N')]
    for src in (a,b):
        assert all(np.array_equal((h@arr(z['f'])-arr(z['f'])@h)%2,np.zeros_like(h)) for z in src for h in H)
    assert sum(x['size'] for x in a)==sum(x['size'] for x in b)==720
    for i,z in enumerate(a):glue_sample(G,arr(z['f']),'H',i)
def scalar():
    G,s,H,T,I=getdata()
    t=s%2
    powers=[I]
    for j in range(12):powers.append(powers[-1]@t%2)
    rest=set(range(1,4096));candidates=[]
    for ix in range(1,4096):
        if ix not in rest:continue
        A=sum(powers[i] for i in range(12) if ix>>i&1)%2
        if not isometry_conditions(G,A):continue
        candidates.append(A.astype(np.uint8))
    assert len(candidates)==65
    N=normalizer(H,s,I,G);a=N[2][0]
    b=arr(mat(a.tolist())**-1)
    reps=find_reps(candidates,[t.astype(np.uint8)],[((a%2).astype(np.uint8),(b%2).astype(np.uint8))])
    say('scalar reps',len(reps),[m for _,m in reps])
    mkout(IN/'glue-scalar.json',[dict(f=z.tolist(),size=m) for z,m in reps])
    for i,(z,_) in enumerate(reps):glue_sample(G,z,'scalar',i)
if __name__=='__main__':
    unique_src()
    scalar()
