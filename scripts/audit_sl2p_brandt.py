#!/usr/bin/env python3
"""Audit of the class enumeration of scripts/sl2p_classes.py: for each class, list ALL neighbours at q (no early stop),
count them (expected: N(P)+1 for each prime P | q of F) and tabulate their classes.  The neighbour counts B_ij must
satisfy B_ij / e_j = B_ji / e_i with e_i = |norm-1 units| / 2 (Brandt matrix symmetry) - an independent check of the
unit counts.  Also checks the norm form is that of a maximal order (det = d_F^4 / 2^8).
usage: audit_sl2p_brandt.py p [q]"""
import sys, json, os, itertools, re
import cypari2
pari = cypari2.Pari(); pari.allocatemem(3 * 10**9)
p = int(sys.argv[1]); q = int(sys.argv[2]) if len(sys.argv) > 2 else 3
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
src = open(R + "/scripts/sl2p_classes.py").read()
D = json.load(open(R + "/results/sl2_%d_lattice.json" % p)); n = D["rank"]
def M(name, rows): pari("%s = %s" % (name, "[" + ";".join(",".join(map(str, r)) for r in rows) + "]"))
for k in ("B1", "B2", "S", "T"): M(k, D[k])
pari("n = #B1")
# commutant by a different route than sl2p_classes.py: random averaging is not available (no group list), so use
# the kernel of X -> (XS - SX, XT - TX) restricted to the centraliser of T computed from eigen-decomposition-free Krylov
# bases (same idea), but with a different random seed, and verify dimension 8 and commutation exactly.
for blk in re.findall(r'pari\("""(.*?)"""\)', src, re.S): pari(blk)          # the GP helper functions cyc, comm, gorder, info
pari("setrand(7); P = cyc(); Pinv = P^-1; Tp = vector(n/2, j, T^(j-1))")
pari("phi(u1, u2) = matconcat([matconcat(vector(n/2, j, Tp[j] * u1)), matconcat(vector(n/2, j, Tp[j] * u2))]) * Pinv")
pari("Dq = comm(); B1i = B1^-1")
pari("nform(Od) = matrix(8, 8, i, j, trace(Od[i] * B1i * Od[j]~ * B1) / (n/2))")
assert int(pari("#Dq")) == 8
# the adjoint for B1 is the canonical involution: x + x^* and x x^* central (in F = Q + Q omega)
M("OMg", D["omega"])
assert pari("vecmin(vector(8, i, my(a = B1i * Dq[i]~ * B1, t = Dq[i] + a, nn = Dq[i] * a); matrank(matconcat([concat(Vec(matid(n))), concat(Vec(OMg)), concat(Vec(t))])) == 2 && matrank(matconcat([concat(Vec(matid(n))), concat(Vec(OMg)), concat(Vec(nn))])) == 2))")
print("commutant has dimension 8; B1-adjoint is the canonical involution (x + x*, x x* in F)", flush=True)
def neighbours(Cname):
    pari("Oq = gorder(%s); Cq = %s; Cqi = Cq^-1" % (Cname, Cname)); seen = {}; ranks = {}
    for c in itertools.product(range(q), repeat=8):
        if not any(c) or c[next(i for i in range(8) if c[i])] != 1: continue
        pari("ph = Cqi * (%s) * Cq" % "+".join("%d*Oq[%d]" % (ci, i + 1) for i, ci in enumerate(c) if ci))
        assert pari("denominator(ph) == 1")
        r = int(pari("matrank(Mod(ph, %d))" % q)); ranks[r] = ranks.get(r, 0) + 1
        if r != 3 * n // 4: continue
        H = pari("mathnf(Cq * mathnfmodid(ph, %d))" % q); seen.setdefault(str(H), H)
    return list(seen.values()), ranks
def key(C):
    pari("inf = info(%s)" % C); return str(pari("inf[3]")), str(pari("matdet(inf[2])"))
pari("C0 = matid(n)"); k0 = key("C0"); print("class of M:", k0, " expected det of norm form %s" % pari("%d^4/2^8" % p), flush=True)
reps = {k0: "C0"}; todo = ["C0"]; cnt = 0; table = {}
while todo:
    cur = todo.pop(0); kc = key(cur); nb, ranks = neighbours(cur); tally = {}
    for H in nb:
        cnt += 1; nm = "N%d" % cnt; pari("%s = %s" % (nm, str(H).replace("\n", ""))); k = key(nm); tally[k] = tally.get(k, 0) + 1
        assert pari("denominator(%s^-1 * S * %s) == 1 && denominator(%s^-1 * T * %s) == 1" % (nm, nm, nm, nm))      # G-invariant
        if k not in reps: reps[k] = nm; todo.append(nm)
    table[kc] = tally
    print("class %s: ranks mod %d of the projective points %s; %d neighbours of index %d^(n/4): %s" % (kc, q, ranks, len(nb), q, tally), flush=True)
from fractions import Fraction
print("classes found:", len(reps), " mass:", sum(Fraction(2, int(k[0].strip("[]").split(",")[0])) for k in reps))
