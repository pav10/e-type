import re
from r84report import *
def fano():
 def expand(m):return str(list(range(int(m[1]),1+int(m[2]))))
 for t in open('logs/r84fano.log'):
    if t.startswith('@@'):yield json.loads(re.sub(r'\[ (\d+) \.\. (\d+) \]',expand,t[2:]))
if __name__=='__main__':
 D=list(fano());print('total',len(D))
 r=[e for e,w,u in D if any(7*a>b for S,a,b in w)]
 print('fano',len(r))
 for e,w,u in D:
    if e not in r:print(e,str(u)[:75])
