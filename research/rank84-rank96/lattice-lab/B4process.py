from verification_base import *
from subprocess import run
def main():
    start=time.time()
    folder=OUT/'B4res';folder.mkdir(exist_ok=True)
    bad=read(OUT/'B4rest.json');total=0
    for i,(c,v)in enumerate(bad):
        k=''.join(map(str,c));o=folder/f'{k}.txt'
        if o.exists() and o.stat().st_size:continue
        with open(folder/'list.txt','w')as f:print(*v,file=f)
        with open(o.with_suffix('.tmp'),'w') as g:
            r=run(['./B4sup',k,str(OUT/'B4short.txt'),str(folder/'list.txt')],stdout=g,capture_output=False,stderr=-1,text=True,check=True)
        o.with_suffix('.tmp').replace(o)
        n=sum(s.startswith('-')for s in o.read_text().splitlines())
        total+=n
        say(i,k,len(v),n,round(time.time()-start,1),r.stderr.splitlines()[-1])
    say('total missing',total)
if __name__=='__main__':main()
