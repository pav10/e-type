"""Check witnesses in the original repository independently using integer products."""
from pathlib import Path
import sys
sys.path.insert(0,'.')
from etype.core import pari, is_even, level
assert __debug__, 'Run without -O'
files = [
    (84,'c147s1_G84','c147s1_short_vector'),
    (84,'c147s2_G84','c147s2_short_vector'),
    (96,'c520_G96','c520_short_vector'),
    (96,'four_leech_G96','four_leech_short_vector'),
    (96,'srfp_G96','srfp_G96_norm8_vector'),
    (96,'srfp_G96_seed142_uploaded','srfp_G96_seed142_norm8_vector'),
]
for n, matrix, witness in files:
    g=pari(Path('external',matrix+'.txt').read_text().strip())
    x=list(map(int,Path('external',witness+'.txt').read_text().split()))
    assert len(x)==len(g)==n and g==g.mattranspose() and g.qfsign()==[n,0] and is_even(g)
    assert g.matdet()==(3**42 if n==84 else 1) and level(g)==(3 if n==84 else 1)
    norm=sum(x[i]*int(g[i,j])*x[j] for i in range(n) for j in range(n))
    assert norm==(14 if n==84 else 8)
    print(matrix,norm)
