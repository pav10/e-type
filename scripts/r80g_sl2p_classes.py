#!/usr/bin/env python3
# (r80g: copy of scripts/sl2p_classes.py writing results/r80g_sl2_<p>_*.json instead of results/sl2_<p>_*.json)
"""All isomorphism classes of SL2(p)-lattices in the rank-2(p-1) representation W (p = 1 mod 4), from the lattice M of
scripts/sl2p_build.py.  D = End_G(W) (totally definite quaternion algebra over F = Q(sqrt p), unramified at finite primes),
Mx = End_G(M') for each lattice M'.  G-lattices M' with q M < M' < M at a prime q are images phi(M) + q M, phi in Mx singular
mod q.  Classes are told apart by the order End_G(M') (number of norm-1 units and short norm counts); the walk stops when
the Eichler mass  sum 2/|units of norm 1| = |zeta_F(-1)|/2  is reached.  Output: results/sl2_<p>_classes.json with, for each
class, the two Gram matrices B1, B2 of the twist family.   usage: sl2p_classes.py p [q]"""
import sys, json, os, itertools, time
from fractions import Fraction
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9)
p = int(sys.argv[1]); q = int(sys.argv[2]) if len(sys.argv) > 2 else 3
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
D = json.load(open(R + "/results/r80g_sl2_%d_lattice.json" % p)); n = D["rank"]; t0 = time.time()
def M(name, rows): pari("%s = %s" % (name, "[" + ";".join(",".join(map(str, r)) for r in rows) + "]"))
for k in ("B1", "B2", "S", "T"): M(k, D[k])
pari("n = #B1")
# ---- commutant: centraliser of T is determined by the images of two cyclic vectors
pari("""cyc() = {
  my(w1, w2, P, k = 0);
  while(1, k++;
    w1 = vectorv(n, i, random(5) - 2); w2 = vectorv(n, i, random(5) - 2);
    P = matconcat([matconcat(vector(n/2, j, T^(j-1) * w1)), matconcat(vector(n/2, j, T^(j-1) * w2))]);
    if(matdet(P) != 0, return(P)));
}""")
pari("setrand(1); P = cyc(); Pinv = P^-1; Tp = vector(n/2, j, T^(j-1))")
pari("phi(u1, u2) = matconcat([matconcat(vector(n/2, j, Tp[j] * u1)), matconcat(vector(n/2, j, Tp[j] * u2))]) * Pinv")
pari("""comm() = {
  my(cols = List(), E = matid(n), X, K);
  for(s = 1, 2, for(i = 1, n,
    X = if(s == 1, phi(E[,i], vectorv(n)), phi(vectorv(n), E[,i]));
    listput(cols, concat(Vec(X * S - S * X)))));
  K = matker(matconcat(Vec(cols)));
  vector(#K, j, phi(K[1..n, j], K[n+1..2*n, j]));
}""")
pari("Dq = comm()")
dimD = int(pari("#Dq")); assert dimD == 8, dimD
assert pari("vecmin(vector(8, i, Dq[i]*S == S*Dq[i] && Dq[i]*T == T*Dq[i]))")
print("commutant of dimension 8 found (%.0f s)" % (time.time() - t0), flush=True)
pari("B1i = B1^-1")
pari("""gorder(C) = { \\\\ End_G of the lattice with basis C (columns, M-coordinates): Z-basis as matrices in M-coordinates
  my(Ci = C^-1, A = matconcat(vector(8, i, concat(Vec(Ci * Dq[i] * C)))), U);
  U = matinverseimage(A, matrixqz(A * denominator(A), -2));
  vector(8, j, sum(i = 1, 8, U[i, j] * Dq[i]));
}""")
pari("nform(Od) = matrix(8, 8, i, j, trace(Od[i] * B1i * Od[j]~ * B1) / (n/2))")
pari("""info(C) = { my(Od = gorder(C), N = nform(Od), r); r = qfminim(N, 6, , 2);
  [Od, N, vector(3, k, 2 * #select(v -> qfeval(N, v) == 2*k, Vec(r[3])))]; }""")
pari("hnfmod(A, d) = mathnfmodid(A, d)")
def neighbours(Cname, q):
    """bases of all G-lattices M' with q C < M' < C and [C : M'] = q^(n/4), as HNF in M-coordinates"""
    pari("Oq = gorder(%s); Cq = %s; Cqi = Cq^-1" % (Cname, Cname))
    seen = {}
    for c in itertools.product(range(q), repeat=8):
        if not any(c) or c[next(i for i in range(8) if c[i])] != 1: continue
        pari("ph = Cqi * (%s) * Cq" % "+".join("%d*Oq[%d]" % (ci, i + 1) for i, ci in enumerate(c) if ci))
        if int(pari("matrank(Mod(ph, %d))" % q)) != 3 * n // 4: continue
        H = pari("Cq * mathnfmodid(ph, %d)" % q)
        key = str(pari("mathnf(%s)" % H))
        seen.setdefault(key, pari("mathnf(%s)" % H))
    return list(seen.values())
zF = Fraction(sum(sum(d for d in range(1, (p - b * b) // 4 + 1) if ((p - b * b) // 4) % d == 0) for b in range(-int(p**0.5), int(p**0.5) + 1) if b % 2 and b * b < p), 60)
mass_target = zF / 2
print("zeta_F(-1) = %s, Eichler mass = %s" % (zF, mass_target), flush=True)
classes = []                                             # (key, basis)
def key_of(C):
    pari("inf = info(%s)" % C)
    return str(pari("inf[3]")) + str(pari("matdet(inf[2])"))
pari("C0 = matid(n)")
todo = ["C0"]; classes.append((key_of("C0"), "C0")); cnt = 0
mass = lambda: sum(Fraction(2, int(k.split(",")[0].strip("[ "))) for k, _ in classes)
print("class 1: units of norm 1, 2, 3 counts and det of norm form:", classes[0][0], flush=True)
while todo and mass() < mass_target:
    cur = todo.pop(0)
    for H in neighbours(cur, q):
        if mass() >= mass_target: break
        cnt += 1; nm = "C%d" % cnt; pari("%s = %s" % (nm, str(H).replace("\n", "")))
        k = key_of(nm)
        if k not in [c[0] for c in classes]:
            classes.append((k, nm)); todo.append(nm)
            print("class %d (neighbour of %s at %d): %s   mass so far %s (%.0f s)" % (len(classes), cur, q, k, mass(), time.time() - t0), flush=True)
print("classes: %d, mass %s (target %s)%s" % (len(classes), mass(), mass_target, "" if mass() == mass_target else "  INCOMPLETE"))
out = []
for k, nm in classes:
    pari("Cc = %s; g1 = Cc~ * B1 * Cc; g2 = Cc~ * B2 * Cc; cc = content(matconcat([g1, g2])); g1 /= cc; g2 /= cc; U = qflllgram(g1, 1); g1 = U~*g1*U; g2 = U~*g2*U" % nm)
    out.append({"key": k, "B1": [[int(c) for c in r] for r in pari("Vec(g1~)")], "B2": [[int(c) for c in r] for r in pari("Vec(g2~)")]})
json.dump({"p": p, "rank": n, "mass": str(mass()), "mass_target": str(mass_target), "classes": out}, open(R + "/results/r80g_sl2_%d_classes.json" % p, "w"))
print("written results/sl2_%d_classes.json" % p)
