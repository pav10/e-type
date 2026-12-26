from fractions import Fraction as F
from math import factorial
if not __debug__:raise RuntimeError('Run without -O')
for r in range(1,6):
    f=min(96-16*r,16*r)
    gamma_power=F(200000,314159)**f*factorial(1+f//2)**2
    if f==16:gamma_power=4**16*F(10739,100000)**2
    assert gamma_power*17**r < 10**f,(r,f,float((gamma_power*17**r)**(1/f)))
print('Only fixed dimension zero survives for order 17.')
