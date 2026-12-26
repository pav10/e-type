from pathlib import Path
def cut(file,start,end=None):
    s=Path(file).read_text()
    s=s[s.index(start):]
    return s[:s.index(end)] if end else s
s='''"""Exact rank and determinant bounds for the smaller involution eigenspace.
Requires cypari2. All eliminations use rational arithmetic.
"""
from base import *
from functools import lru_cache
from itertools import product
from math import gcd
from fractions import Fraction as Q
from verify_odd import gamma_power
'''
s+=cut('two84.py','D=(1','@lru_cache(None)\ndef pre')
s+=cut('shadow84.py','def cusp','if __name__')
s+=cut('shadow84.py','@lru_cache(None)\ndef extra','@lru_cache(None)\ndef prep')
s+=cut('two84verify.py','def limits','def run()')
s+='''def run():
    assert __debug__
    assert ords(U)==(0,-1,0,0,0,1) and ords(V)==(0,0,0,0,-1,1)
    assert ords(X)==(0,Q(3,4),0,0,Q(1,4),0) and ords(Y)==(0,Q(1,4),0,0,Q(3,4),0)
    assert factor(2,U)==(0,Q(1,12),-1,3) and factor(2,V)==(1,Q(1,4),0,3)
    assert factor(6,U)==(0,Q(1,4),0,-1) and factor(6,V)==(0,Q(1,4),-1,-1)
    assert factor(2,X)[1:]==(2,Q(3,4),0)
    assert factor(2,Y)[1:]==(("sqrt",Q(4,3)),Q(1,4),0)
    assert factor(6,X)[1:]==(2,Q(1,4),0) and factor(6,Y)[1:]==(2,Q(3,4),0)
    counts=[];seen=0
    for r in range(1,38):
        for kind in [0,1]:
            for a,s in limits(r):
                z=ok(r,a,s,kind)
                seen+=1
                if z:counts.append((r,a,s,kind,len(z)))
    assert counts==[(36,18,36,0,1),(36,18,36,1,3)],counts
    say("Involution cases",seen,"with solutions through rank 37",counts)
if __name__=="__main__":run()
'''
Path('verify_two84.py').write_text(s)
