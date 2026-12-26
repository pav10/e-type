from pathlib import Path
def piece(f,a,b):return Path(f+'.py').read_text().split(a,1)[1].split(b,1)[0]
def part(f,a,b):return 'def '+a+piece(f,'def '+a,b)
text="""from base import *
from functools import lru_cache
from itertools import product
from collections import Counter
from fractions import Fraction as Fr
import numpy as np
def arr(M):return np.array(M.python(),np.int64)
def vect(A):return col(sum(ml(A),[]))
def diag(M,n):return M if n==1 else dsum(M,diag(M,n-1))
"""+part('mix17','data(typ):','def export()')+'@lru_cache(4)\n'+part('mixcore','structure(','def tensor(')+part('Pglue','rad(','def witnesses(')
text+=part('mixed','hommod(','def acting(').replace("    W=np.vstack([X.transpose(1,0,2).reshape(-1,len(m))]) if False else 0\n",'')
Path('mixdata.py').write_text(text)
text='from mixdata import *\ninv17='+piece('Pglue','inv17=','def coverage(')+part('Pplanes','lag4(',"if __name__")
text=text.replace('tab=np.full(17**n,-1,np.int32)','tab=np.full(17**(n-1)*2,-1,np.int32)').replace('X@np.power(17,np.arange(n))','X@np.power(17,np.arange(n)[::-1])').replace('np.arange(n,dtype=np.int32))','np.arange(n,dtype=np.int32)[::-1])')
Path('mixgeom.py').write_text(text)
