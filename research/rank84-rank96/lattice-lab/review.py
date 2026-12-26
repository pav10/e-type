"""Check a batch of explicit matrices with the standard repository routine."""
from base import *
def retest(f,b):
    entry=read(f)
    t=entry.get('limit',8 if len(entry['G'])==96 else 14)
    if entry['norm']<=t or entry.get('block',0)>=b:return
    start=time.monotonic()
    G=mat(entry['G'])
    v,x=bkz_shortest(G,block=b,target=t,input_coords=True)
    assert q(col(x),G)==v>0
    say(f.stem,entry['norm'],'->',v,round(time.monotonic()-start,2))
    entry.setdefault('passes',[]).append([entry.get('block',0),entry['norm']])
    if v<entry['norm']:
        entry.update(norm=v,vector=x)
    entry['block']=b
    mkout(f,entry)
if __name__=='__main__':
    path=sys.argv[1]
    for f in sorted((OUT/path).glob('*.json')):
        retest(f,int(sys.argv[2]))
