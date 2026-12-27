"""Klein-four splitting of the involution eigenlattices for the PSL2(7) survivors of gauss_theta.py (G = 4).

V = <z, b> (b a reflection in C(z) = D8 with b u b = u^-1).  N(V) = S4 permutes the three involutions of V, so the
three mixed eigenlattices X1 = L cap (z=+, b=-), X2 = L cap (z=-, b=+) = B^b, X3 = L cap (z=-, b=-) = u B^b are isometric
(rank r = rank B / 2); W = L^V has rank 84 - 3r.  At 3 (prime to |V|): 3-exponents e/2 (each X_i) and 42 - 3e/2 (W),
so rank B - 28 <= e <= 28 (W's exponent lies in [0, rank W]).  At 2: B > X2 + X3 and A > W + X1 with 2-elementary glue
of ranks g, g', so with det X = 2^x 3^(e/2), det W = 2^w 3^(42-3e/2):
    s = 2x - 2g,  0 <= g <= min(r, x);      s = w + x - 2g',  0 <= g' <= min(r, x, w, 84-3r).
Hermite (Blichfeldt, rigorous): 16^r <= gamma_r^r 2^x 3^(e/2) and 16^(84-3r) <= gamma^(84-3r) 2^w 3^(42-3e/2).
A character survives if some (e, s) passing gauss_theta.py admits integers x, g, w, g' with all of the above."""
import json, re, sys
from fractions import Fraction
from math import log2
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'reference'))
from verify_odd import gamma_power

def lg(v): return log2(v.numerator) - log2(v.denominator) if isinstance(v, Fraction) else log2(v)
def feasible(rb, e, s):
    r = rb//2; rw = 84-3*r; ew = 42-3*e//2
    if e % 2 or not (0 <= ew <= rw): return False
    for x in range(0, 2*r+1):
        if (16**r) > gamma_power(r)*2**x*3**(e//2): continue
        g = x - s//2
        if (s % 2) or not (0 <= g <= min(r, x)): continue
        for gp in range(0, min(r, x, rw)+1):
            w = s - x + 2*gp
            if w < 0 or gp > w: continue
            if rw and 16**rw > gamma_power(rw)*2**w*3**ew: continue
            return True
    return False

out, keep = [], []
for line in open(HERE/'log_G4.txt'):
    m = re.match(r'\((.*?)\) rank B (\d+) glue cap (\d+) exponents \[.*?\] passing \(e, s\): (\[.*\])', line)
    if not m: continue
    ch = [int(v) for v in m.group(1).split(',')]; rb = int(m.group(2)); pairs = eval(m.group(4))
    if not pairs: continue
    ok = [(e, s) for e, s in pairs if feasible(rb, e, s)]
    print(ch, 'rank B', rb, 'pairs', len(pairs), '-> feasible', ok, flush=True)
    (keep if ok else out).append(ch)
print(f'excluded {len(out)}: {out}\nremaining {len(keep)}')
