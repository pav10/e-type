"""The order-four glue bound on the U3(3) survivors, for every class of elements of order 4 (all square to the unique
involution class).  s <= min(m, u_+) + min(m, u_-) with m = rank(B)/2, u_+- = dims of u = +-1 on A (u^2 = 1 on A).
Compared with the (3-exponent, s) pairs that pass the quaternion and positive-eigenspace theta tests
(u3-3/lattice-tests/verification.log, recomputed here by the bundle's own routine)."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
T = ROOT/'u3-3/lattice-tests'
sys.argv = [sys.argv[0], str(ROOT)]
src = (T/'verify_screen.py').read_text().split("ret=[]; out=[]")[0]
src = src.replace("Path(__file__).resolve().parent", f"Path('{T}')")
exec(src)
rem = json.loads((T/'remaining.json').read_text())
order4 = [i for i, o in enumerate(g[3]) if o == 4]
print('classes of order 4:', order4, 'sizes', [g[4][i] for i in order4])
stepB = {1, 11, 13, 15, 20, 21}
out = []
for j, row in enumerate(rem):
    if j in stepB: continue
    ch = trace(row); rb = (84-ch[1])//2; ra = 84-rb; m = rb//2
    caps = []
    for c in order4:
        up, um = (84+ch[1]+2*ch[c])//4, (84+ch[1]-2*ch[c])//4
        assert up+um == ra
        caps.append(min(m, up)+min(m, um))
    _, _, _, values = restrictions(row)
    ok = [v for v in values if v[1] <= min(caps)]
    print(j, 'rank B', rb, 'order-4 caps', caps, 'passing (a, s)', values, '->', ok)
    if not ok: out.append(j)
print('U3(3) rows (zero-based in remaining.json) excluded by the order-4 bound:', out)
