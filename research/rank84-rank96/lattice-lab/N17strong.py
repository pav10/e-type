# Second pass of N17lattices.run on the classes not yet excluded (saved norm > 8), with a larger block size.
# Usage: python3 N17strong.py BLOCK SHARD NSHARDS
import sys
from N17lattices import *
if __name__=='__main__':
    p.allocatemem(1700000000,silent=True)
    block,s,ns=map(int,sys.argv[1:4])
    todo=[j for j in range(len(dataN())) if not (OUT/'N17'/f'N{j}.json').exists() or read(OUT/'N17'/f'N{j}.json')['n']>8]
    for j in todo:
        if j%ns==s:run(j,block)
