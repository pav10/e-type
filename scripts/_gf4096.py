"""GF(2^12) arithmetic in PARI's basis of ffgen(2^12, 'a) (modulus a^12 + ... + 1); used by mw128_ct40.py."""
MOD = 0x1FFF            # a^12 + ... + a + 1  (PARI's ffgen(2^12, 'a) modulus, see gp/mw128.gp)
A6 = (1 << 10) | (1 << 9) | (1 << 5) | (1 << 4) | (1 << 3)
def mul_raw(x, y):
    r = 0
    while y:
        if y & 1: r ^= x
        y >>= 1; x <<= 1
        if x & 0x1000: x ^= MOD
    return r
# a has order 13; find a primitive element for log tables
def powr(x, e):
    r = 1
    while e:
        if e & 1: r = mul_raw(r, x)
        x = mul_raw(x, x); e >>= 1
    return r
for gen in range(2, 4096):
    if all(powr(gen, 4095 // p) != 1 for p in (3, 5, 7, 13)): break
EXP = [0] * 8190; LOG = [0] * 4096
v = 1
for i in range(4095): EXP[i] = EXP[i + 4095] = v; LOG[v] = i; v = mul_raw(v, gen)
def mul(x, y): return 0 if x == 0 or y == 0 else EXP[LOG[x] + LOG[y]]
def inv(x): return EXP[(4095 - LOG[x]) % 4095]
def pw(x, e):            # e may be a "Frobenius" exponent 2^j or its inverse mod 4095
    if x == 0: return 0 if e % 4095 else 1
    return EXP[(LOG[x] * e) % 4095]
def root2k(x, k): return pw(x, pow(2, 12 - (k % 12), 4095)) if k % 12 else x   # x^(1/2^k)
TR = [0] * 4096
for x in range(4096):
    s, y = 0, x
    for _ in range(12): s ^= y; y = mul(y, y)
    TR[x] = s & 1 if s in (0, 1) else None
assert TR[A6] == 1
def sqrtk(x): return root2k(x, 1)
