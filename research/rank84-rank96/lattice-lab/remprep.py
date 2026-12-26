from r84post import *
E=[e for e,w,t in fano() if not any(7*a>b for S,a,b in w)]
open('inputs/r84fano2.g','w').write('ENT:='+json.dumps(E)+';;\n')
