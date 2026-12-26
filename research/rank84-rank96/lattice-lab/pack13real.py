from fold13 import *
out={}
for f in sorted((OUT/'real13').glob('data*.json')):
    i=int(f.stem[4:])
    G,S=data(i)
    out[i]=dict(G=ml(G),S=ml(S),flags=read(f),sample=read(OUT/'real13'/f'sample{i}-0.json'))
mkout(IN/'real13cases.json',out)
