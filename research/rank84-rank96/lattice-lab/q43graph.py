"""Persistent traversal of the sextic-degree-plus-one real-field quaternion classes.

Data go under the directory named in Q43_DATA. Each discovered class is
specified by a parent, a prime, a line, a 16-byte multiset label, a flag
for extra stabilizer checks, and the number of pairs of vectors of norm 2 or 4.
An empty shell triggers a separate, exact test and export, independently
of class deduplication.
"""
from q43fast import *
from struct import Struct
from multiprocessing import get_context
from pathlib import Path
import argparse,os
folder=Path(os.environ.get('Q43_DATA',str(root.parent/'quaternion43')))
vertex=Struct('<16siBBBH')
def init_worker():
    global cache
    cache=os.open(folder/'lattices.bin',os.O_RDWR|os.O_CREAT,0o600)
def state(i):
    raw=os.pread(cache,RECSIZE,i*RECSIZE)
    if len(raw)!=RECSIZE:raise ValueError(i,len(raw))
    return load(raw)
def save_state(i,V):
    assert os.pwrite(cache,dump(V),i*RECSIZE)==RECSIZE
def derive(v):
    k,parent,prime,line,need,nr=v
    if parent<0:return initial()
    P=state(parent)
    h=scale(P,prime)
    s=lifts(h,P[7])
    return child_fast(P,h,s[line],prime)
def prime_at(key,roundno):
    return sorted(range(7),key=lambda i:key[i])[roundno]
def run(item):
    i,vert,roundno,new,check=item
    key,par,j,y,flag,nr=vert
    if new:
        V=derive(vert)
        save_state(i,V)
    else:V=state(i)
    if new and (flag or check or i<5000 or i%256==0):
        k,w,t=direct(V)
        assert key==k and w.shape[1]==nr,(i,key,k,nr,w.shape[1])
    index=prime_at(key,roundno)
    objs,sub,h=children(V,index)
    out=[]
    for l,(label,need,n) in enumerate(objs):
        if not n:
            W=child_fast(V,h,sub[l],index)
            k,w,t=direct(W)
            if k:raise AssertionError((i,l,'check parent points'))
            G=-W[:7].sum(axis=0)
            assert det(pariM(G))==3**14
            nn=mv(pariM(G))
            mkout(folder/f'survivor-{i}-{index}-{l}.json',dict(parent=i,prime=index,line=l,G=G.tolist(),data=W.tolist(),minimum=nn))
            say('SURVIVING FIXED LATTICE',i,index,l,nn)
            continue
        out.append((label,i,index,l,need,n))
    return out
def load_vertices():
    f=folder/'vertices.bin'
    if not f.exists():
        V=initial()
        k,w,t=direct(V)
        f.write_bytes(vertex.pack(k,-1,0,0,1,w.shape[1]))
    return list(vertex.iter_unpack(f.read_bytes()))
def stats():
    V=load_vertices()
    print(len(V),'classes',sum(v[4] for v in V),'to check for extra stabilizers')
    print('shell size',min(v[5] for v in V),max(v[5] for v in V))
    print((folder/'progress.json').read_text())
def main(limit,workers,roundno,check):
    folder.mkdir(exist_ok=True)
    verts=load_vertices();keys=set(a[0] for a in verts)
    assert len(keys)==len(verts)
    path=folder/'progress.json'
    prog=read(path) if path.exists() else dict()
    r=str(roundno)
    assert not roundno or prog[str(roundno-1)]['done']
    p0=prog.get(r,dict(cursor=0,known=(len(verts) if roundno else 0)))
    cursor=p0['cursor'];known=p0['known']
    start=cursor;ti=perf_counter();record=ti
    need=sum(v[4] for v in verts);minimum=min(v[5] for v in verts)
    say('begin',roundno,'cursor',cursor,'size',len(verts),'special',need,'minimum shell pairs',minimum,'workers',workers)
    with (folder/'vertices.bin').open('ab') as f,get_context('spawn').Pool(workers,init_worker,maxtasksperchild=340) as pool:
        while cursor<min(len(verts),limit):
            hi=min(cursor+workers*64,len(verts),limit)
            items=[(i,verts[i],roundno,i>=known,check) for i in range(cursor,hi)]
            for out in pool.map(run,items,chunksize=4):
                for v in out:
                    if v[0] in keys:continue
                    keys.add(v[0]);verts.append(v);f.write(vertex.pack(*v))
                    need+=v[4];minimum=min(minimum,v[5])
            f.flush()
            cursor=hi
            t=perf_counter()
            prog[r]=dict(cursor=cursor,known=known,done=cursor==len(verts),classes=len(verts),special=need,smallest_shell=minimum)
            mkout(path,prog)
            if t-record>=60 or cursor>=min(len(verts),limit) or cursor in (1,9):
                say('progress',roundno,cursor,len(verts),need,minimum,round(t-ti,2),'rate',round((cursor-start)/(t-ti),2))
                record=t
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--limit',type=int,default=2000000)
    ap.add_argument('--workers',type=int,default=3)
    ap.add_argument('--round',type=int,default=0);ap.add_argument('--direct',action='store_true')
    ap.add_argument('--stats',action='store_true')
    args=ap.parse_args()
    if args.stats:stats()
    else:main(args.limit,args.workers,args.round,args.direct)
