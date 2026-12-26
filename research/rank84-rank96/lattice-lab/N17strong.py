# Second pass of N17lattices.run on the classes not yet excluded (saved norm > 8), with a larger block size.
# Usage: python3 N17strong.py BLOCK SHARD NSHARDS [LOGGLOB]
# With LOGGLOB, classes whose index starts a line of a matching log are skipped (already tried at this block size).
import sys,glob
from N17lattices import *
if __name__=='__main__':
    p.allocatemem(1700000000,silent=True)
    block,s,ns=map(int,sys.argv[1:4])
    seen=set()
    for f in glob.glob(sys.argv[4]) if len(sys.argv)>4 else []:
        for l in open(f):
            t=l.split()
            if t and t[0].isdigit():seen.add(int(t[0]))
    todo=[j for j in range(len(dataN())) if j not in seen and (not (OUT/'N17'/f'N{j}.json').exists() or read(OUT/'N17'/f'N{j}.json')['n']>8)]
    print('todo',len(todo),flush=True)
    for j in todo:
        if j%ns==s:run(j,block)
