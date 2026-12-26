#!/usr/bin/env python3
"""Rank 2(p-1): the Hermitian tensor product  L_p = M (x)_O Lambda,  p = 3 mod 4, 3 inert in E = Q(sqrt(-p)).

M = P^m in Z[zeta_p], P = (1 - zeta_p), m = (p+1)/4, with the form Tr_{K/Q}(x conj(y))/p: the Craig lattice A_(p-1)^(m), of
determinant p^((p-1)/2), sqrt(-p)-modular; it is an O-lattice of rank (p-1)/2 (O = ring of integers of E), invariant under
PSL2(p) for the lattice of the Weil character psi of degree (p-1)/2 (results/aut_types84.md, section 6; not re-verified here).
Lambda = O^2 with Hermitian Gram matrix [[1, b], [conj b, c]], b = r / sqrt(-p), r^2 = -3 mod p, c = (r^2 + 3)/p:
det = 3/p, values in sqrt(-p)^-1 O.  L_p = M + M with the K-Hermitian form [[1, b], [conj b, c]] (K = Q(zeta_p), sqrt(-p) the
Gauss sum) and its trace to Q divided by p: a Hermitian Z[zeta_p]-lattice of rank 2, even, of determinant 3^(p-1), 3-elementary (all
verified exactly below).  For p = 43 this is the candidate of results/aut_types84.md for the target (3; 42; 16, 16).
The script computes the Gram matrix, checks it, and bounds the minimum from above (LLL + BKZ, exact vectors); for rank <= 36
the minimum is computed exactly (qfminim).
General level LEV (a prime inert in E): b = r / sqrt(-p) with r^2 = -LEV mod p, c = (r^2 + LEV)/p, determinant LEV^(p-1).
Usage: python3 scripts/r84_psl43_tensor.py P [LEV [BLOCK ...]]      (default LEV = 3; appends to results/r84_psl43_tensor.json)
       python3 scripts/r84_psl43_tensor.py enum P LEV NEED [BLOCK ...]
          all Lambda = [[a, b], [conj b, c]], b = beta / sqrt(-p), beta in O modulo a sqrt(-p) O, 43 a c - N(beta) = LEV,
          1 <= a <= sqrt(2 LEV)/2 (the minimum 2a of the even Z-lattice (Lambda, Tr h) of rank 4 and determinant LEV^2 is at
          most gamma_4 LEV^(1/2)); a superset of all isometry classes with Lambda'/Lambda = O/LEV (class number 1 needed:
          p = 7, 11, 19, 43, 67, 163).  Each L = M (x) Lambda is checked (even, det LEV^(p-1), LEV-elementary) and reduced
          until a vector of norm < NEED is found (BKZ, exact vectors).  Key "enum P,LEV" in the json.
"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from r92_common import pari, bkz_vectors
OUT = os.path.join(HERE, "..", "results", "r84_psl43_tensor.json")
if len(sys.argv) > 1 and sys.argv[1] == "enum":
    p, LEV, NEED = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); BLOCKS = [int(b) for b in sys.argv[5:]] or [24, 40]
    assert p in (7, 11, 19, 43, 67, 163) and pari.isprime(LEV) and pari.kronecker(-p, LEV) == -1
    t0 = time.time(); m = (p + 1) // 4; d = p - 1; n = 2 * d
    pari("p = %d; Phi = polcyclo(p); z = Mod(x, Phi); d = p - 1; m = %d" % (p, m))
    pari("gs = sum(t = 0, p - 1, z^(t^2)); om = (1 + gs) / 2"); assert pari("gs^2 == -p")
    pari("bas = vector(d, i, (1 - z)^m * z^(i - 1)); cj(a) = subst(lift(a), x, z^(p - 1))")
    pari("PR = matrix(d, d, i, j, bas[i] * cj(bas[j])); A = matrix(d, d, i, j, trace(PR[i, j])) / p")
    assert pari("matdet(A)") == p ** (d // 2)
    amax = int((2 * LEV) ** 0.5 / 2 + 1e-9)
    N0 = (p + 1) // 4                                                   # N(x + y om) = x^2 + x y + N0 y^2
    recs = []; seen = set()
    for a in range(1, amax + 1):
        for xx in range(p * a):
            for yy in range(a):
                Nb = xx * xx + xx * yy + N0 * yy * yy
                if (Nb + LEV) % (p * a): continue
                # beta ~ -beta (e1 -> -e1): canonical representative modulo the lattice <(p a, 0), (-(p+1)/2 a, a)>
                def canon(u, v):
                    v %= a; u %= p * a      # v in [0, a): shifts by (-(p+1)/2 a, a) not needed once v is reduced by multiples of a
                    return (u, v)
                x2, y2 = (-xx), (-yy)
                if y2 % a != y2:            # bring y into [0, a) with the vector (-(p+1)/2 a, a)
                    q_ = (y2 - (y2 % a)) // a; x2 -= q_ * (-(p + 1) // 2 * a); y2 -= q_ * a
                key = min((xx, yy), canon(x2, y2))
                if (a, key) in seen: continue
                seen.add((a, key))
                c = (Nb + LEV) // (p * a)
                pari("b = (%d + %d * om) / gs" % (xx, yy))
                pari("B = matrix(d, d, i, j, trace(b * PR[i, j])) / p; G = matconcat([%d * A, B; B~, %d * A])" % (a, c))
                assert pari("G == G~") and pari("denominator(G) == 1")
                G = [[int(t) for t in row] for row in pari("Vec(G~)")]
                assert all(G[i][i] % 2 == 0 for i in range(n)) and pari("matdet(G)") == LEV ** d and pari("denominator(%d * G^-1) == 1" % LEV)
                best = None; stages = []
                for blk in BLOCKS:
                    vec = bkz_vectors(G, block=blk, loops=8)
                    v = vec[0][1]; assert sum(v[i] * G[i][j] * v[j] for i in range(n) for j in range(n)) == vec[0][0]
                    stages.append([blk, vec[0][0]])
                    if best is None or vec[0][0] < best[0]: best = (vec[0][0], v)
                    if best[0] < NEED: break
                recs.append(dict(a=a, beta=[xx, yy], c=c, min_upper=best[0], bkz_stages=stages, killed=best[0] < NEED, witness_vector=best[1]))
                print("  a = %d, beta = %d + %d omega, c = %d: even, det %d^%d, %d-elementary; min <= %d %s  %s  (%.0f s)" % (
                    a, xx, yy, c, LEV, d, LEV, best[0], stages, "killed" if best[0] < NEED else "NOT KILLED", time.time() - t0), flush=True)
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    data["enum %d,%d" % (p, LEV)] = dict(p=p, level=LEV, rank=n, need=NEED, a_max=amax, lattices=len(recs), killed=sum(r["killed"] for r in recs),
                                         not_killed=[[r["a"], r["beta"], r["c"], r["min_upper"]] for r in recs if not r["killed"]],
                                         min_upper_bounds=sorted(r["min_upper"] for r in recs), records=recs, seconds=round(time.time() - t0, 1))
    json.dump(data, open(OUT, "w"), indent=1)
    print("enum p = %d, level %d: %d lattices (a <= %d), %d killed (min < %d); upper bounds %s" % (p, LEV, len(recs), amax, sum(r["killed"] for r in recs), NEED,
          sorted(r["min_upper"] for r in recs)), flush=True)
    sys.exit(0)


p = int(sys.argv[1]); LEV = int(sys.argv[2]) if len(sys.argv) > 2 else 3; BLOCKS = [int(b) for b in sys.argv[3:]] or [24, 40]
assert pari.isprime(p) and p % 4 == 3 and pari.isprime(LEV) and pari.kronecker(-p, LEV) == -1        # LEV inert in Q(sqrt(-p))
t0 = time.time()
m = (p + 1) // 4; d = p - 1; n = 2 * d
pari("p = %d; Phi = polcyclo(p); z = Mod(x, Phi); d = p - 1; m = %d" % (p, m))
pari("gs = sum(t = 0, p - 1, z^(t^2))"); assert pari("gs^2 == -p")
r = next(r for r in range(1, p) if (r * r + LEV) % p == 0); c = (r * r + LEV) // p
pari("b = %d / gs; c = %d" % (r, c))
pari("bas = vector(d, i, (1 - z)^m * z^(i - 1))")
pari("cj(a) = subst(lift(a), x, z^(p - 1))")
pari("A = matrix(d, d, i, j, trace(bas[i] * cj(bas[j]))) / p; B = matrix(d, d, i, j, trace(b * bas[i] * cj(bas[j]))) / p")
pari("G = matconcat([A, B; B~, c * A])")
assert pari("G == G~") and pari("denominator(G) == 1")
detM = pari("matdet(A)"); assert detM == p ** (d // 2), detM
even = all(int(pari("G[%d,%d]" % (i, i))) % 2 == 0 for i in range(1, n + 1))
det = pari("matdet(G)"); ok3 = bool(pari("denominator(3 * G^-1) == 1"))
print("p = %d: rank %d, M = A_%d^(%d) det %d^%d; Lambda = [[1, %d/sqrt(-%d)], [., %d]]; L: even %s, det = %d^%d: %s (LEV L^# in L checked below)" % (
    p, n, d, m, p, d // 2, r, p, c, even, LEV, d, det == LEV ** d), flush=True)
ok3 = bool(pari("denominator(%d * G^-1) == 1" % LEV))
assert even and det == LEV ** d and ok3
rec = dict(p=p, level=LEV, rank=n, m=m, r=r, c=c, det="%d^%d" % (LEV, d), even=True, elementary=True)
G = [[int(x) for x in row] for row in pari("Vec(G~)")]
Am = [[int(x) for x in row] for row in pari("Vec(A~)")]
if d <= 36:
    pari("mA = qfminim(A)"); rec["min_M"] = int(pari("mA[2]")); rec["kiss_M"] = int(pari("mA[1]"))
else:
    rec["min_M_upper"] = bkz_vectors(Am, block=30, loops=6)[0][0]
print("  M: %s" % {k: v for k, v in rec.items() if "M" in k}, flush=True)
if n <= 36:
    pari("mv = qfminim(G)"); rec["min_exact"] = int(pari("mv[2]")); rec["kissing"] = int(pari("mv[1]"))
    print("  L: exact minimum %d, kissing number %d" % (rec["min_exact"], rec["kissing"]), flush=True)
else:
    stages = []
    for blk in BLOCKS:
        vec = bkz_vectors(G, block=blk, loops=8); stages.append([blk, vec[0][0]])
        print("  L: BKZ-%d: shortest vector found has norm %d  (%.0f s)" % (blk, vec[0][0], time.time() - t0), flush=True)
        v = vec[0][1]; assert sum(v[i] * G[i][j] * v[j] for i in range(n) for j in range(n)) == vec[0][0]      # exact
        if "witness_vector" not in rec or vec[0][0] <= rec["witness_norm"]: rec["witness_vector"] = v; rec["witness_norm"] = vec[0][0]
    rec["bkz_stages"] = stages; rec["min_upper"] = min(s[1] for s in stages)
rec["extremal_min"] = 2 * (n // 12 + 1) if (n % 12 == 0 and LEV == 3) else None           # extremal 3-modular: 2 (floor(n/12) + 1)
rec["seconds"] = round(time.time() - t0, 1)
data = json.load(open(OUT)) if os.path.exists(OUT) else {}
data["%d,%d" % (p, LEV)] = rec; json.dump(data, open(OUT, "w"), indent=1)
print("  done: %s" % {k: v for k, v in rec.items() if k != "witness_vector"}, flush=True)
