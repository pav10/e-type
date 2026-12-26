from base import *
from collections import Counter
import re
def screen_input():
    L=(IN/'r84g_filter84.txt').read_text().splitlines()
    entries=[]
    for row in L:
        if not row.startswith('@@'):continue
        x=re.match(r'@@ (\w+) (\w+) (.*?) chi_(\d+) m=(\d+) \|G/ker\|=(\d+)',row)
        assert x is not None
        t,b,g,i,m,ordr=x.groups()
        entries.append([t=='true',b=='true',g,int(i),int(m),int(ordr)])
    return entries
def go():
    ent=screen_input()
    for a in [False,True]:
        y=[e for e in ent if e[:2]==[a,True]]
        z=[e for e in y if e[-1]%343==0]
        say(a,len(y),len(set(x[2] for x in y)),len(z),len(set(x[2] for x in z)))
    y=[e[2:] for e in ent if e[0]]
    (IN/'r84pass.g').write_text('ENT:='+json.dumps(y)+';;\n')
if __name__=='__main__':go()
