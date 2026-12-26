"""Combine the quaternion theta test and the order-eight gluing bound."""
import argparse
import json
from pathlib import Path
import sys

parser=argparse.ArgumentParser()
parser.add_argument('earlier',type=Path)
args=parser.parse_args()
sys.path.insert(0,str(args.earlier/'baseline'))
# The previous screen has the character parsing routines.
from screen import parse_groups

root=Path(__file__).resolve().parent
casefile=args.earlier/'u3-3/final-candidates.json'
cases=json.loads(casefile.read_text())['U3(3)']
tables=args.earlier/'baseline/core-tables.log'
g=next(group for group in parse_groups(tables) if group[0]=='U3(3)')
bounds=json.loads((root/'quaternion-theta.json').read_text())
positive=json.loads((root/'positive-theta.json').read_text())
cubic=json.loads((root/'cubic-theta.json').read_text())
assert len(cases)==48
def trace(row):
    m={a[0]:b for a,b in row['components']}
    return [sum(m.get(a[0],0)*v[i]//tag for a,tag,v,_ in g[5])for i in range(len(g[3]))]

def restrictions(row):
    character=trace(row)
    rb=(84-character[1])//2
    ra=84-rb
    generators=rb//4
    # x on A: eigenvalues 1, -1 and the conjugate pair i,-i.
    first=(84+character[1]+2*character[4]+4*character[10])//8
    second=first-character[10]
    third=(84+character[1]-2*character[4])//8
    assert first+second+2*third==ra
    max_glue=min(first,generators)+min(second,generators)+2*min(third,generators)
    # Involutions are the first nonidentity 3-regular class.
    dims=[v[0] for v in g[6][4]]
    fixed=[v[1] for v in g[6][4]]
    exponents={
        sum((d-f)*m for d,f,m in zip(dims,fixed,q))
        for q in row['quotients']
    }
    # The theta calculation may swap L and sqrt(3)L*, so use min(a,rb-a).
    def eligible(exponent,s):
        if ra==36:
            return s==36 and exponent==24
        complement=42-exponent
        a_pos=min(complement,ra-complement)
        return any(v==s for _,v,_ in positive[f'{ra}:{a_pos}'])
    values=[(a,s) for a,s,_ in bounds[str(rb)] if s<=max_glue
            and any(min(e,rb-e)==a and eligible(e,s) for e in exponents)]
    return rb,max_glue,sorted(exponents),values

def cubic_pass(row):
    t=trace(row)
    rank=(84+2*t[2])//3
    def dimensions(r,square,quarter):
        return ((r+square+2*quarter)//4,(r+square-2*quarter)//4,(r-square)//2)
    full=dimensions(84,t[1],t[4])
    fixed=dimensions(rank,(t[1]+2*t[7])//3,(t[4]+2*t[12])//3)
    assert sum(fixed)==rank and sum(full)==84
    cap=rank//2+sum(min(r,(d-r)//2) for r,d in zip(fixed,full))
    return cap,[a for a in cubic[str(rank)] if a<=cap]

ret=[]; out=[]; out_cubic=[]
for j,r in enumerate(cases):
    rb,max_glue,exponents,values=restrictions(r)
    cube_cap,cube=cubic_pass(r)
    print(j,rb,max_glue,exponents,values,cube_cap,cube)
    if not values:
        out.append(j)
    elif not cube:
        out_cubic.append(j)
    else:
        ret.append(r)
print('Excluded by involution tests (zero-based):',out)
print('Additional exclusions from order-three fixed lattices:',out_cubic)
print('Remaining:',len(ret))
assert len(ret)==22 and len(out)==26 and not out_cubic
(root/'remaining.json').write_text(json.dumps(ret,separators=(',',':'))+'\n')
