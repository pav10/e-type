#!/usr/bin/env python3
"""Exact theta-series target lists for even lattices of even rank n and prime level p: a map over ranks.

Generalises scripts/theta_targets72.py (rank 72) to every even rank; that script is imported for the construction of
the spaces of modular forms (class Space: generators with exactly known Fricke images, Cohen-Oesterle dimension
cross-checked against PARI's mfdim, W-consistency of all surplus relations) and is not modified.

Setting.  L even, rank n = 2w, p L^* < L, L' := L^*(p) = sqrt(p) L^* even ("level p" in this strict sense; for p = 2
this excludes lattices whose rescaled dual is odd, which have level 4), det L = p^k, m = min L, m' = min L' = p min L^*.
Wanted: min(L) min(L^*) >= n, i.e. m m' >= n p.

Genus conditions (Conway-Sloane, SPLAG ch. 15, 7.7: existence of the local forms, product of the determinants, oddity
formula  signature + sum_{q odd} q-excess = oddity  mod 8; function genus_signs, checked on explicit lattices):
  p odd:  L_2 is even unimodular of rank n, so (-1)^w p^k = 1 mod 4 (its determinant is (-1)^w or (-1)^w (-3) times a
          square) and its oddity is 0;  L_p = 1^(e0 (n-k)) p^(e1 k) has p-excess k(p-1) + 4 [e1 = -] and e0 e1 = + when
          0 < k < n.  Hence a genus exists iff
              0 < k < n:  n + k(p-1) = 0 mod 4   (then e1, hence the genus, is unique);
              k = 0 or n: n = 0 mod 8.
          I.e. p = 1 mod 4: n = 0 mod 4, all k;  p = 3 mod 4: k = n/2 mod 2.
  p = 2:  L_2 = 1^(e0 (n-k))_II 2^(e1 k)_II (both constituents of type II because L and L' are even), so k is even, the
          oddity is 4 [e1 = -] = n mod 8, and the determinant forces w even and e0 = e1.  Hence: n = 0 mod 4, k even,
          and k = 0 or n only if n = 0 mod 8.  (No lattice of this kind exists for n = 2 mod 4.)
The character of theta_L is the Kronecker symbol of the discriminant D = (-1)^w p^k: trivial for k even, the Legendre
symbol chi_p for k odd; chi_p^k(-1) = (-1)^w is exactly the condition n + k(p-1) = 0 mod 4 (asserted).  So
theta_L in M_w(Gamma_0(p), chi_p^k), also for odd weight w (then p = 3 mod 4 and k is odd).

Fricke.  W f(tau) := (tau/i)^(-w) f(-1/(p tau));  theta_L' = p^(k/2 - w) W theta_L for every w (theta inversion formula;
no sign occurs for odd w with this normalisation).  Lattice generators: W theta_Lam = p^(v - j/2) theta_Lam' (rank 2v,
det p^j); eta(tau)^a eta(p tau)^b -> p^(a/2) eta(tau)^b eta(p tau)^a; E4, E6 as in theta_targets72.py.  The weight-1
theta series of the binary forms of discriminant -p (p = 3 mod 4) and of A2 supply the odd weights.

For each admissible (k, m, m') the same exact tests as in theta_targets72.py are applied (linear conditions, exact
rational LP for non-negativity of all coefficients of theta_L and theta_L' up to q^(T-1), both minima attained, even
integrality by matsolvemod).  The LP is a dictionary simplex over Q carried out by PARI (largest-coefficient rule,
Bland's rule after every degenerate pivot) with row generation (rows violated by the current points are added until
none is left).  Every "infeasible" verdict is backed by a Farkas certificate, every optimum by a dual certificate and
every "feasible" verdict by an explicit point, all verified exactly on the full system.  The verdicts and optima do
not depend on the pivoting, and results/theta_targets72.json is reproduced exactly (all six levels; about 100 s for
p = 13 instead of an hour).
Levels 17, 19, 23 (generators: a quaternary lattice of determinant 17, the binary forms of discriminant -19, -23)
are run in 'fast' mode (no kissing ranges, see run_level).  The monomials span the full space in every case used
(recorded per (n, p); the report flags any exception); they do not for a few small weights (e.g. p = 11, w = 3).

Usage:
  python3 scripts/theta_targets.py validate            known lattices, genus conditions, LP self-test
  python3 scripts/theta_targets.py one N P [fast]      one (n, p); writes SCRATCH/n{N}_p{P}.json (fast: no kissing ranges)
  python3 scripts/theta_targets.py map [NPROC] [PMAX] [PMIN]  all even n in 44..98, primes PMIN <= p <= PMAX (default 2..13;
                                                       up to 23), p <= 7 first; resumes; (p, n) >= FAST_FROM in fast mode
  python3 scripts/theta_targets.py report              results/theta_targets_map.{json,md} from the finished jobs
Not treated: odd ranks, composite levels (including level 4 and prime powers), odd lattices.
"""
import sys, os, json, math, time, random
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import theta_targets72 as tt
pari = tt.pari

SCRATCH = os.environ.get("THETA_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentH")
OUT_JSON = os.path.join(HERE, "..", "results", "theta_targets_map.json")
OUT_MD = os.path.join(HERE, "..", "results", "theta_targets_map.md")
REF72 = os.path.join(HERE, "..", "results", "theta_targets72.json")
RANKS = list(range(44, 100, 2))
PRIMES = [2, 3, 5, 7, 11, 13]
PRIMES_EXTRA = [17, 19, 23]
ALLP = PRIMES + PRIMES_EXTRA
FAST_FROM = (13, 92)                                           # (p, n) >= this (lexicographically): 'fast' mode, see run_level
# generators for the extra levels (theta_targets72.SMALL is extended in memory only): an even quaternary lattice of
# determinant 17 and the reduced binary forms of discriminant -19, -23; partners p G^-1 are added automatically
tt.SMALL.update({17: {"C17": "[2,-1,0,-1;-1,2,0,0;0,0,2,-1;-1,0,-1,4]"}, 19: {"B19": "[2,1;1,10]"},
                 23: {"B23": "[2,1;1,12]", "B23b": "[4,1;1,6]"}})

# ------------------------------------------------------------------------------------------------ genus conditions
def legendre(a, p): return tt.legendre(a, p)

def genus_signs(n, p, k):
    """All Conway-Sloane symbols of even lattices of rank n (positive definite), det p^k, with p L^* < L and L^*(p) even.
    Returned as a list of dicts of signs; empty iff no such lattice exists.  Direct enumeration of the conditions:
    (1) local forms exist, (2) the determinant p^k is matched at every prime, (3) oddity formula."""
    w, r = divmod(n, 2)
    if r or not 0 <= k <= n: return []
    out = []
    if p == 2:
        if k % 2: return []                                    # type II constituents have even rank
        for e0 in (1, -1):
            for e1 in (1, -1):
                if (n - k == 0 and e0 < 0) or (k == 0 and e1 < 0): continue
                # det of a type II form of rank 2a and sign e: (-1)^a (e = +) or (-1)^a (-3) (e = -), mod squares
                unit = (-1) ** ((n - k) // 2) * (-3 if e0 < 0 else 1) * (-1) ** (k // 2) * (-3 if e1 < 0 else 1)
                if unit % 8 != 1: continue                     # det / 2^k = 1 must be this unit times a 2-adic square
                oddity = 4 if (e1 < 0) else 0                  # scale 2 is not a square; type II has t = 0
                if (n - oddity) % 8 == 0: out.append(dict(e0_2=e0, e1_2=e1))
        return out
    # p odd.  2-adic: 1^(e n)_II, det = (-1)^w (e = +) or (-1)^w (-3) (e = -) mod squares; must equal p^k
    d2 = ((-1) ** w * p ** k) % 8
    if d2 not in (1, 5): return []
    e2 = 1 if d2 == 1 else -1
    for e0 in (1, -1):
        for e1 in (1, -1):
            if (n - k == 0 and e0 < 0) or (k == 0 and e1 < 0): continue
            if e0 * e1 != 1: continue                          # det / p^k = 1 is a p-adic square
            # SPLAG: p-excess of q^(e r) is r(q-1) + 4 [q not a square and e = -]; here q = 1 (rank n-k) and q = p (rank k)
            excess = k * (p - 1) + (4 if e1 < 0 else 0)
            if (n + excess) % 8 == 0: out.append(dict(e2=e2, e0_p=e0, e1_p=e1))
    return out

def allowed_k(p, n):
    """closed form of the genus conditions (asserted equal to genus_signs)"""
    ks = []
    for k in range(n + 1):
        if p == 2: ok = n % 4 == 0 and k % 2 == 0 and (0 < k < n or n % 8 == 0)
        else: ok = (n + k * (p - 1)) % 4 == 0 and (0 < k < n or n % 8 == 0)
        g = genus_signs(n, p, k)
        assert ok == bool(g) and len(g) <= 1, (n, p, k, g)
        if ok and p > 2:                                       # character parity: chi_p^k(-1) = (-1)^w
            assert (legendre(-1, p) if k % 2 else 1) == (-1) ** (n // 2)
        if ok: ks.append(k)
    return ks

def k_rule(p, n):
    if p == 2: return "none (n = 2 mod 4)" if n % 4 else ("even k" if n % 8 == 0 else "even k, 0 < k < n")
    if p % 4 == 1: return "none (n = 2 mod 4)" if n % 4 else ("all k" if n % 8 == 0 else "all k, 0 < k < n")
    return "odd k" if n % 4 == 2 else ("even k" if n % 8 == 0 else "even k, 0 < k < n")

# ------------------------------------------------------------------------------------------------ exact LP in PARI
for _gp in """
ttpiv(t, i, j) = { my(a = t[i,j], nw = t[i,] / (-a), c = t[,j]); nw[j] = 1/a; c[i] = 0; t[,j] = vectorv(#c);
  t = t + c * nw; t[i,] = nw; t }

ttrun(t, m, q, N, B, rule) = { my(nc = #N, j, i, best, c, rat, bv, deg = 0, x);
  while(1,
    j = 0;
    if(rule && !deg,
      bv = 0; for(s = 1, nc, x = t[q,1+s]; if(x > bv, bv = x; j = s)),
      for(s = 1, nc, if(t[q,1+s] > 0 && (!j || N[s] < N[j]), j = s)));
    if(!j, return([t, N, B, 1]));
    i = 0;
    for(s = 1, m, c = t[s,1+j];
      if(c < 0, rat = t[s,1] / (-c); if(!i || rat < best || (rat == best && B[s] < B[i]), i = s; best = rat)));
    if(!i, return([t, N, B, 0]));
    deg = (best == 0);
    t = ttpiv(t, i, j + 1); x = B[i]; B[i] = N[j]; N[j] = x) }

ttcert(row, N, r, m) = { my(y = vector(m)); for(s = 1, #N, if(N[s] > r && N[s] <= r + m, y[N[s]-r] = -row[1+s])); y }

ttlp(D, d, O, rule) = { my(m = #d, r = matsize(D)[2], no = matsize(O)[1], t, N, B, nr, R, i, j, z, res, x);
  t = matconcat([matconcat([Mat(d), D]); O]); N = vector(r, s, s); B = vector(m, s, r + s);
  if(vecmin(d) < 0,
    t = matconcat([t, concat(vectorv(m, s, 1), vectorv(no))]); t = matconcat([t; concat(vector(r + 1), [-1])]);
    N = concat(N, [r + m + 1]); nr = m + no + 1;
    i = 1; for(s = 2, m, if(t[s,1] < t[i,1], i = s));
    t = ttpiv(t, i, r + 2); x = B[i]; B[i] = N[r+1]; N[r+1] = x;
    R = ttrun(t, m, nr, N, B, rule); t = R[1]; N = R[2]; B = R[3];
    if(t[nr,1] < 0, return([0, ttcert(t[nr,], N, r, m)]));
    i = 0; for(s = 1, m, if(B[s] == r + m + 1, i = s));
    if(i, j = 0; for(s = 1, #N, if(!j && t[i,1+s] != 0, j = s)); t = ttpiv(t, i, j + 1); x = B[i]; B[i] = N[j]; N[j] = x);
    j = 0; for(s = 1, #N, if(N[s] == r + m + 1, j = s));
    t = t[^nr, ^(1+j)]; N = N[^j]);
  z = vector(r); for(s = 1, m, if(B[s] <= r, z[B[s]] = t[s,1]));
  res = vector(no, q, R = ttrun(t, m, m + q, N, B, rule);
    [R[4], R[1][m+q,1], ttcert(R[1][m+q,], R[2], r, m), ttz(R[1], R[3], r, m)]);
  [1, z, res] }

ttz(t, B, r, m) = { my(z = vector(r)); for(s = 1, m, if(B[s] <= r, z[B[s]] = t[s,1])); z }

ttviol(D, d, z) = { my(v = D * z~ + d); Vecsmall(select(x -> x < 0, v, 1)) }

ttpad(y, act, m) = { my(Y = vector(m)); for(s = 1, #act, Y[act[s]] = y[s]); Y }

ttfarkas(D, d, y) = { my(v = y * D); vecmin(y) >= 0 && vecmax(v) <= 0 && y * d < 0 }

ttdual(D, d, O, q, y, val) = { my(o = O[q,], v = y * D + o[2..#o]); vecmin(y) >= 0 && vecmax(v) <= 0 && o[1] + y * d == val }

ttpoint(D, d, z) = { vecmin(z) >= 0 && vecmin(D * z~ + d) >= 0 }

ttrowtype(D, d) = { vector(#d, i, if(D[i,] == 0, if(d[i] < 0, 2, 0), 1)) }

ttsub(D, d, idx, adj) = { [vecextract(D, idx, Vecsmall(vector(matsize(D)[2], s, s))), vecextract(d, idx) - adj~] }

ttobj(D, d, tg) = { my(r = matsize(D)[2]);
  if(#tg == 0, return(matrix(1, r + 1)));
  matconcat(vector(2 * #tg, s, my(i = tg[(s+1)\\2], v = concat([d[i]], D[i,])); if(s % 2, v, -v))~) }

ttcong(D, d, rows, tg) = { my(r = matsize(D)[2], Dr = vecextract(D, rows, Vecsmall(vector(r, s, s))), h = vecextract(d, rows) / 2,
    den = denominator(concat(Dr, h)), sol = matsolvemod(Dr * den, den, -h * den, 1), u0, U);
  if(type(sol) == "t_INT", return(0));
  u0 = sol[1]; U = sol[2];
  vector(#tg, s, my(i = tg[s]); [2 * D[i,] * u0 + d[i], if(#U, content(2 * D[i,] * U), 0)]) }
""".strip().split("\n\n"):
    try: pari(" ".join(_gp.split("\n")))
    except Exception: print(_gp); raise
GPF = {x: pari(x) for x in "ttlp ttfarkas ttdual ttpoint ttrowtype ttsub ttobj ttcong ttviol ttpad".split()}
RULE = 1
LPSTAT = dict(calls=0, time=0.0)

def lp_multi(D, d, O, init=None):
    """variables z >= 0; constraints D z + d >= 0 (PARI matrix m x r, column m); O = PARI matrix whose rows
    [c0, c_1..c_r] are objectives to maximise.  Returns ('infeasible', None) or ('feasible', [(status, value)]).
    Row generation: the LP is solved on a subset of the rows (init: 0-based row numbers to start with) and rows violated
    by the points found are added until none is left.  The verdicts are those of the full LP and are verified exactly
    on the full system, independently of the pivoting: Farkas certificate (padded with zeros) for 'infeasible', a point
    satisfying all rows for 'feasible', a dual certificate (padded) for every optimum; 'unbounded' is only reported
    by a run on all rows."""
    t0 = time.time(); m = len(d); no = len(O[0]) if len(O) else 0
    act = sorted(set(init)) if init else list(range(m))
    if not act: act = list(range(m))
    while True:
        full = len(act) == m
        va = pari.Vecsmall([i + 1 for i in act])
        Ds, ds = GPF["ttsub"](D, d, va, [0] * len(act))
        res = GPF["ttlp"](Ds, ds, O, RULE)
        if int(res[0]) == 0:
            assert GPF["ttfarkas"](D, d, GPF["ttpad"](res[1], va, m)) == 1, "bad Farkas certificate"
            out = ("infeasible", None); break
        pts = [res[1]] + [x[3] for x in res[2] if int(x[0]) == 1]
        unb = any(int(x[0]) != 1 for x in res[2])
        add = set()
        for z in pts:
            v = [int(x) - 1 for x in GPF["ttviol"](D, d, z)]
            add.update(v[:4]); add.update(v[-2:])
        if unb and not full and not add:                        # unbounded on a subset proves nothing: enlarge
            rest = [i for i in range(m) if i not in set(act)]; add.update(rest[:max(8, len(act))])
        if add:
            assert not (add & set(act)); act = sorted(set(act) | add); continue
        assert GPF["ttpoint"](D, d, res[1]) == 1, "bad feasible point"
        vals = []
        for q, x in enumerate(res[2]):
            if int(x[0]) == 1:
                assert GPF["ttpoint"](D, d, x[3]) == 1 and GPF["ttdual"](D, d, O, q + 1, GPF["ttpad"](x[2], va, m), x[1]) == 1, "bad dual certificate"
                vals.append(("optimal", Fr(int(x[1].numerator()), int(x[1].denominator()))))
            else:
                assert full; vals.append(("unbounded", None))
        out = ("feasible", vals); break
    LPSTAT["calls"] += 1; LPSTAT["time"] += time.time() - t0
    return out

# ------------------------------------------------------------------------------------------------ one target
fr = tt.fr

def test(S, C, m, mp, strict=True, ranges=True, eq_only=False, _prep=None):
    """Same specification and return values as theta_targets72.test (see there); linear algebra and LP kept in PARI."""
    T = S.T; ja, jb = m // 2, mp // 2
    capped = ja > T or jb > T
    ia = ja if ja < T else None; ib = T + jb if jb < T else None
    tgt = [i for i in (ia, ib) if i is not None]
    if _prep is None:
        idx = list(range(min(ja, T))) + [T + j for j in range(min(jb, T))]
        E = pari.matrix(len(idx), len(C), [C[c][i] for i in idx for c in range(len(C))])
        h = pari.matrix(len(idx), 1, [1 if i in (0, T) else 0 for i in idx])[0]
        c0 = pari.matinverseimage(E, h)
        if len(c0) == 0: return dict(status="eq")
        if eq_only: return dict(status="eq_ok")
        Nk = pari.matker(E); r = len(Nk)
        base = C * c0
        out = dict(free=r, capped=capped)
        if r == 0:
            vals = [fr(x) for x in base]
            if min(vals) < 0: return dict(out, status="neg")
            if strict and ((ia is not None and vals[ia] == 0) or (ib is not None and vals[ib] == 0)): return dict(out, status="notmin")
            if any(v.denominator != 1 or (v.numerator % 2 and j not in (0, T)) for j, v in enumerate(vals)): return dict(out, status="int")
            ka = int(vals[ia]) if ia is not None else None; kb = int(vals[ib]) if ib is not None else None
            return dict(out, status="ok", kiss=[ka, ka], kiss_dual=[kb, kb], next=[int(vals[ia + 1]), int(vals[ib + 1])] if ia is not None and ib is not None and ia + 1 < T and ib + 1 < 2 * T else None)
        R = C * Nk                                             # 2T x r
        rws = [int(x) - 1 for x in pari.matindexrank(R)[0]]
        P = pari.matrix(r, r, [R[c][i] for i in rws for c in range(r)])
        D = R * P ** (-1)
        d = base - D * pari.matrix(r, 1, [base[i] for i in rws])[0]
        zs = set(rws); rt = [int(x) for x in GPF["ttrowtype"](D, d)]
        cons = [i for i in range(2 * T) if i not in zs and rt[i]]
        bad = any(rt[i] == 2 for i in cons)
        _prep = (out, r, D, d, cons, bad)
    out, r, D, d, cons, bad = _prep; out = dict(out)
    if bad: return dict(out, status="lp")
    idx = cons + (tgt if strict else [])
    adj = [0] * len(cons) + ([2] * len(tgt) if strict else [])
    if idx: Dc, dc = GPF["ttsub"](D, d, pari.Vecsmall([i + 1 for i in idx]), adj)
    else: Dc, dc = pari.matrix(1, r), pari.matrix(1, 1, [1])[0]          # no constraint: the trivial row 1 >= 0
    O = GPF["ttobj"](D, d, pari.Vecsmall([i + 1 for i in tgt] if ranges else []))
    near = lambda i: i < ja + r + 6 or T <= i < T + jb + r + 6 or i in (T - 1, 2 * T - 1)
    st, res = lp_multi(Dc, dc, O, init=[q for q, i in enumerate(idx) if q >= len(cons) or near(i)])
    if st == "infeasible":
        if not strict: return dict(out, status="lp")
        st2 = test(S, C, m, mp, strict=False, ranges=False, _prep=_prep)["status"]
        return dict(out, status="lp" if st2 == "lp" else "notmin")
    out["status"] = "ok"
    cg = GPF["ttcong"](D, d, pari.Vecsmall([i + 1 for i in range(2 * T) if i not in (0, T)]), pari.Vecsmall([i + 1 for i in tgt]))
    if cg.type() == "t_INT": return dict(out, status="int")
    cong = []
    for v0, g in cg:
        assert v0.type() == "t_INT" and g.type() == "t_INT"
        g = abs(int(g)); cong.append([int(v0) % g if g else int(v0), g])
    out["cong"] = cong
    if ranges:
        rng = []
        for q, i in enumerate(tgt):
            hi = res[2 * q]; lo = res[2 * q + 1]
            hi = None if hi[0] != "optimal" else hi[1]; lo = None if lo[0] != "optimal" else -lo[1]
            v, g = cong[q]
            if g == 0: lo_i = hi_i = v if (lo is None or lo <= v) and (hi is None or v <= hi) else None
            else:
                lo_i = None if lo is None else (-((-(lo.numerator) // lo.denominator)))            # ceil
                hi_i = None if hi is None else hi.numerator // hi.denominator
                if lo_i is not None: lo_i += (v - lo_i) % g
                if hi_i is not None: hi_i -= (hi_i - v) % g
            if lo_i is not None and hi_i is not None and lo_i > hi_i: return dict(out, status="int")
            if g == 0 and lo_i is None: return dict(out, status="int")
            rng.append([lo_i, hi_i])
        out["kiss"] = rng[0] if ia is not None else None
        out["kiss_dual"] = rng[-1] if ib is not None else None
    return out

# ------------------------------------------------------------------------------------------------ one (n, p)
def run_level(p, n, verbose=True, ranges=True):
    """Same output structure as theta_targets72.run_level (and identical content at n = 72).
    ranges=False ('fast' mode, used for the expensive (n, p)): the kissing-number ranges of the surviving targets are not
    computed (kiss = None), and the exclusion 'the LP range contains no point of the congruence class' is not applied;
    all other verdicts are identical, so the target list can only be larger."""
    t0 = time.time()
    ks = allowed_k(p, n)
    if not ks:
        return dict(p=p, n=n, T=None, sturm=None, spaces={}, allowed_k=[], targets=[], log={})
    spaces = {}; targets, log = [], {}
    for k in [k for k in ks if 2 * k <= n]:
        par = k % 2
        if par not in spaces: spaces[par] = tt.Space(p, n, par, verbose=verbose)
        S = spaces[par]; C = S.rows(k); T = S.T
        cap = None; tested = []
        m = 2
        while True:
            if test(S, C, m, 2, eq_only=True)["status"] == "eq": break       # a_0 = 1, a_j = 0 (2j < m) already inconsistent
            mp = -(-(n * p) // m); mp += mp % 2
            while cap is None or mp < cap:
                res = test(S, C, m, mp, ranges=ranges)
                tested.append([m, mp, res["status"]])
                if res["status"] in ("eq", "lp", "neg"): cap = mp; break
                if res["status"] == "ok":
                    g1 = m / p ** (k / n); g2 = (mp / p) * p ** (k / n)
                    targets.append(dict(k=k, m=m, mp=mp, free=res["free"], kiss=res.get("kiss"), kiss_dual=res.get("kiss_dual"),
                                        cong=res.get("cong"), gamma=g1, gamma_dual=g2, capped=res["capped"]))
                    if verbose: print("   NOT EXCLUDED: k=%d m=%d m'=%d free=%d kiss=%s kiss'=%s gamma=%.4f gamma*=%.4f" % (k, m, mp, res["free"], res.get("kiss"), res.get("kiss_dual"), g1, g2), flush=True)
                mp += 2
            m += 2
        log[k] = dict(max_m_alone=m - 2, tested=tested)
        if verbose: print("n=%d p=%d k=%d: linear conditions alone allow min L <= %d; %d pairs tested; %.0fs" % (n, p, k, m - 2, len(tested), time.time() - t0), flush=True)
    s0 = next(iter(spaces.values()))
    return dict(p=p, n=n, T=s0.T, sturm=s0.sturm,
                spaces={str(par): dict(dim=S.dim, spanned=len(S.basis), full=S.full, W_relations_checked=S.nchk, basis=S.names) for par, S in spaces.items()},
                allowed_k=ks, targets=targets, log={str(k): v for k, v in log.items()})

def job_path(n, p): return os.path.join(SCRATCH, "n%d_p%d.json" % (n, p))

def run_job(args):
    """one (n, p) in a fresh interpreter (PARI's mfdim crashes in forked workers)"""
    import subprocess
    n, p = args
    path = job_path(n, p)
    if os.path.exists(path): return n, p, 0.0, "cached"
    try: os.close(os.open(path + ".lock", os.O_CREAT | os.O_EXCL))      # several drivers may run side by side
    except FileExistsError: return n, p, 0.0, "claimed by another driver"
    t0 = time.time()
    fast = ["fast"] if (p, n) >= FAST_FROM else []
    r = subprocess.run([sys.executable, os.path.abspath(__file__), "one", str(n), str(p)] + fast, capture_output=True, text=True)
    if r.returncode or not os.path.exists(path):                # recorded, never silently dropped
        open(path + ".err", "w").write(r.stdout[-5000:] + "\n" + r.stderr[-5000:])
        return n, p, time.time() - t0, "ERROR (see %s.err)" % path
    return n, p, time.time() - t0, r.stdout.strip().split("\n")[-1]

def run_map(nproc=3, pmax=13, pmin=2, ranks=RANKS):
    from concurrent.futures import ThreadPoolExecutor
    os.makedirs(SCRATCH, exist_ok=True)
    jobs = [(n, p) for p in ALLP if p <= pmax for n in ranks]
    jobs.sort(key=lambda j: ((j[1] > 7) + (j[1] > 13), j[1] if 7 < j[1] <= 13 else 0, j[0] * (j[1] + 1)))    # p <= 7 first, then 11, then 13, then 17-23; cheap first
    print("%d jobs, %d processes" % (len(jobs), nproc), flush=True)
    jobs = [j for j in jobs if j[1] >= pmin]
    with ThreadPoolExecutor(nproc) as ex:
        for n, p, sec, msg in ex.map(run_job, jobs):
            print("%s  n=%d p=%d: %s (%.0f s)" % (time.strftime("%H:%M:%S"), n, p, msg, sec), flush=True)

# ------------------------------------------------------------------------------------------------ validation
def an_thetas(n, T):
    """theta series of A_n and of A_n^*(n+1) to q^(T-1), from Z^(n+1): A_n = {x : sum x = 0};  A_n^* = Z^(n+1) / Z(1,..,1)
    with norm sum x^2 - s^2/(n+1), s = sum x (representatives 0 <= s <= n).  Independent of qfrep."""
    p = n + 1; B = max(2 * T, (2 * T) // p + n + 2); R = int(math.isqrt(B))
    st = {(0, 0): 1}                                           # (sum, sum of squares) -> count
    for _ in range(n + 1):
        new = {}
        for (s0, q0), c in st.items():
            for x in range(-R, R + 1):
                q1 = q0 + x * x
                if q1 <= B: new[(s0 + x, q1)] = new.get((s0 + x, q1), 0) + c
        st = new
    f = [0] * T; g = [0] * T
    for (s0, q0), c in st.items():
        if s0 == 0 and q0 < 2 * T: f[q0 // 2] += c
        if 0 <= s0 <= n:
            v = p * q0 - s0 * s0; assert v % 2 == 0
            if v < 2 * T: g[v // 2] += c
    return f, g

def gram_check(name, gs, p, T=None, thetas=None):
    """explicit lattice: its genus must be admissible and (theta_L, theta_L') must be Fricke-consistent, i.e. lie in the
    column space of Space.rows(k); also test() must accept (k, min L, min L') with the true kissing numbers."""
    if thetas: n, k = thetas
    else:
        G = pari(gs); n = len(G); k = tt.valuation(int(G.matdet()), p); Gp = p * G ** (-1)
        assert all(x.type() == "t_INT" for row in Gp for x in row) and all(int(Gp[i][i]) % 2 == 0 for i in range(n))
    assert k in allowed_k(p, n), "genus conditions reject an existing lattice: %s" % name
    S = tt.Space(p, n, k % 2, T=T, verbose=False); assert S.full
    f, g = an_thetas(n, S.T) if thetas else (tt.theta_gram(G, S.T), tt.theta_gram(Gp, S.T))
    C = S.rows(k)
    c = pari.matinverseimage(C, pari.matrix(2 * S.T, 1, f + g)[0])
    assert len(c) == len(C), "theta series of %s not Fricke-consistent" % name
    m = 2 * next(j for j in range(1, S.T) if f[j]); mp = 2 * next(j for j in range(1, S.T) if g[j])
    res = test(S, C, m, mp)
    inr = lambda r, x: (r[0] is None or r[0] <= x) and (r[1] is None or x <= r[1])
    ok = res["status"] == "ok" and inr(res["kiss"], f[m // 2]) and inr(res["kiss_dual"], g[mp // 2])
    print("%-34s p=%-2d n=%-2d w=%-2d k=%-2d (m,m')=(%d,%d) kiss=(%d,%d): in M_w(Gamma_0(p),chi^k) with Fricke partner, dim %d, T=%d; test %s -> %s"
          % (name, p, n, n // 2, k, m, mp, f[m // 2], g[mp // 2], S.dim, S.T, res["status"], "OK" if ok else "FAIL"), flush=True)
    assert ok

def direct_sum(*gs):
    Gs = [pari(g) for g in gs]; n = sum(len(G) for G in Gs)
    M = [[0] * n for _ in range(n)]; o = 0
    for G in Gs:
        for i in range(len(G)):
            for j in range(len(G)): M[o + i][o + j] = int(G[j][i])
        o += len(G)
    return "[" + ";".join(",".join(str(x) for x in row) for row in M) + "]"

def an(n): return "[" + ";".join(",".join(str(2 if i == j else -1 if abs(i - j) == 1 else 0) for j in range(n)) for i in range(n)) + "]"

def validate():
    from etype.theta import extremal_theta
    # ---- genus conditions: closed form = enumeration (asserted inside allowed_k) for all n <= 100 and primes <= 23
    cnt = 0
    for n in range(2, 102, 2):
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
            ks = allowed_k(p, n); cnt += len(ks)
            assert all((n - k) in ks for k in ks)              # duality L <-> L^*(p)
            if p > 2 and n > 2 and ks:                         # the character has the parity of the weight (so the space can be non-zero)
                assert tt.pari_dim(p, n // 2, ks[0] % 2) > 0 if n <= 16 else True
    assert allowed_k(3, 2) == [1] and allowed_k(3, 4) == [2] and allowed_k(3, 6) == [1, 3, 5] and allowed_k(3, 8) == [0, 2, 4, 6, 8]
    assert allowed_k(2, 4) == [2] and allowed_k(2, 8) == [0, 2, 4, 6, 8] and allowed_k(2, 6) == [] and allowed_k(5, 6) == []
    assert allowed_k(5, 4) == [1, 2, 3] and allowed_k(7, 2) == [1] and allowed_k(7, 4) == [2] and allowed_k(13, 4) == [1, 2, 3]
    assert genus_signs(2, 3, 1) == [dict(e2=-1, e0_p=-1, e1_p=-1)]            # A2 = 1^-1 3^-1 at 3, 1^-2_II at 2
    print("genus conditions: closed form = Conway-Sloane enumeration for all even n <= 100, p <= 23 (%d genera); small cases checked" % cnt)
    # ---- explicit lattices (true theta series of L and L^*(p), both weight parities, both characters)
    SM = tt.SMALL
    A2, E6, D4, A4, Q5, B7, A6, B11, C13 = SM[3]["A2"], SM[3]["E6"], SM[2]["D4"], SM[5]["A4"], SM[5]["Q5"], SM[7]["B7"], SM[7]["A6"], SM[11]["B11"], SM[13]["C13"]
    E8 = "[2,-1,0,0,0,0,0,0;-1,2,-1,0,0,0,0,0;0,-1,2,-1,0,0,0,-1;0,0,-1,2,-1,0,0,0;0,0,0,-1,2,-1,0,0;0,0,0,0,-1,2,-1,0;0,0,0,0,0,-1,2,0;0,0,-1,0,0,0,0,2]"
    for name, g, p, T in [("A2+A2+A2 (odd weight 3)", direct_sum(A2, A2, A2), 3, 40), ("E6 (odd weight 3)", E6, 3, 40),
                          ("E6^*(3) (odd weight 3)", str(3 * pari(E6) ** (-1)), 3, 40), ("E6+A2", direct_sum(E6, A2), 3, 30),
                          ("E6+E6+A2 (odd weight 7)", direct_sum(E6, E6, A2), 3, 7), ("E8+A2 (odd weight 5)", direct_sum(E8, A2), 3, 14),
                          ("D4", D4, 2, 40), ("D4+E8 (n = 4 mod 8)", direct_sum(D4, E8), 2, 10), ("D4+D4", direct_sum(D4, D4), 2, 30),
                          ("A4 (chi_5)", A4, 5, 40), ("A4+Q5 (chi_5)", direct_sum(A4, Q5), 5, 24), ("A4+A4", direct_sum(A4, A4), 5, 24),
                          ("A6 (odd weight 3)", A6, 7, 30), ("A6+B7 (weight 4)", direct_sum(A6, B7), 7, 20),
                          ("B7+B7+B7 (odd weight 3)", direct_sum(B7, B7, B7), 7, 40), ("A6+A6^*(7)+B7 (odd weight 7)", direct_sum(A6, str(7 * pari(A6) ** (-1)), B7), 7, 10),
                          ("A10 (odd weight 5)", an(10), 11, 14), ("B11^5 (odd weight 5)", direct_sum(B11, B11, B11, B11, B11), 11, 12),
                          ("A10+B11 (weight 6)", direct_sum(an(10), B11), 11, 10),
                          ("C13 (chi_13)", C13, 13, 40), ("A12 (chi_13, weight 6)", an(12), 13, 9), ("C13+C13+C13^*(13) (chi_13, weight 6)", direct_sum(C13, C13, str(13 * pari(C13) ** (-1))), 13, 16)]:
        gram_check(name, g, p, T)
    assert an_thetas(10, 14) == (tt.theta_gram(pari(an(10)), 14), tt.theta_gram(11 * pari(an(10)) ** (-1), 14))
    for nn, T in [(4, 40), (6, 40), (10, 40), (12, 40), (16, 30), (18, 40), (22, 50)]:     # A_(p-1): det p, min 2, dual min (p-1)/p
        gram_check("A%d via Z^%d (weight %d)" % (nn, nn + 1, nn // 2), None, nn + 1, T, thetas=(nn, 1))
    for p, g, T in [(17, direct_sum(tt.SMALL[17]["C17"], str(17 * pari(tt.SMALL[17]["C17"]) ** (-1))), 24), (19, direct_sum(*["[2,1;1,10]"] * 7), 13),
                    (23, direct_sum("[2,1;1,12]", "[4,1;1,6]", "[4,1;1,6]", "[2,1;1,12]", "[4,-1;-1,6]", "[2,1;1,12]", "[4,1;1,6]"), 15)]:
        gram_check("level %d, sum of generators" % p, g, p, T)
    # ---- known lattices through their kissing numbers / extremal theta series (etype.theta: Quebbemann's ring, independent code)
    def one(p, n, k, m, mp, kiss, name, ext=None):
        S = tt.Space(p, n, k % 2, verbose=False); C = S.rows(k); res = test(S, C, m, mp)
        ok = res["status"] == "ok" and res["kiss"][0] <= kiss <= res["kiss"][1] and S.full and k in allowed_k(p, n)
        extra = ""
        if ext:                                                # unique theta series = extremal l-modular theta series, all T coefficients
            f, mn = extremal_theta(n, ext, S.T); assert mn == m == mp and res["free"] == 0 and f[m // 2] == kiss
            T = S.T; idx = list(range(m // 2)) + [T + j for j in range(m // 2)]
            E = pari.matrix(len(idx), len(C), [C[c][i] for i in idx for c in range(len(C))])
            c0 = pari.matinverseimage(E, pari.matrix(len(idx), 1, [1 if i in (0, T) else 0 for i in idx])[0]); vals = [int(x) for x in C * c0]
            assert vals[:T] == f and vals[T:] == f; extra = "; all %d coefficients = extremal_theta(%d,%d)" % (T, n, ext)
        print("%-40s p=%-2d n=%-2d k=%-2d (m,m')=(%d,%d): %s free=%s kiss=%s kiss'=%s expected %d -> %s%s" % (name, p, n, k, m, mp, res["status"], res.get("free"), res.get("kiss"), res.get("kiss_dual"), kiss, "OK" if ok else "FAIL", extra), flush=True)
        assert ok
        return res
    one(3, 12, 6, 4, 4, 756, "Coxeter-Todd K12 (3-modular)", ext=3)
    one(3, 14, 7, 4, 4, 756, "Q14 (3-modular, odd weight 7)", ext=3)
    one(3, 24, 12, 6, 6, 26208, "3-modular rank 24 min 6", ext=3)
    one(3, 26, 13, 6, 6, extremal_theta(26, 3, 8)[0][3], "3-modular rank 26 min 6 (odd weight 13)", ext=3)
    one(2, 16, 8, 4, 4, 4320, "Barnes-Wall BW16 (2-modular)", ext=2)
    one(2, 32, 16, 6, 6, 261120, "Quebbemann Q32 (2-modular min 6)", ext=2)
    one(2, 32, 0, 4, 8, 146880, "BW32 / BW32(2) (unimodular)")
    one(3, 32, 0, 4, 12, 146880, "BW32 / BW32(3)")
    one(2, 20, 10, 4, 4, extremal_theta(20, 2, 8)[0][2], "2-modular rank 20 min 4 (n = 4 mod 8)", ext=2)
    one(7, 6, 3, 4, 4, 42, "A6^(2) (7-modular, odd weight 3)", ext=7)
    one(7, 18, 9, 8, 8, extremal_theta(18, 7, 8)[0][4], "7-modular rank 18 min 8 (odd weight 9)", ext=7)
    one(7, 20, 10, 8, 8, extremal_theta(20, 7, 8)[0][4], "7-modular rank 20 min 8", ext=7)
    one(5, 8, 4, 4, 4, 120, "icosian Q8(5) (5-modular)", ext=5)
    one(5, 16, 8, 6, 6, 2400, "5-modular rank 16 min 6", ext=5)
    one(2, 24, 0, 4, 8, 196560, "Leech / Leech(2)")
    one(3, 24, 0, 4, 12, 196560, "Leech / Leech(3)")
    one(7, 24, 0, 4, 28, 196560, "Leech / Leech(7)")
    one(2, 48, 0, 6, 12, 52416000, "P48 / P48(2)")
    one(3, 48, 0, 6, 18, 52416000, "P48 / P48(3)")
    one(5, 48, 0, 6, 30, 52416000, "P48 / P48(5)")
    for p in (2, 3, 5, 7):
        one(p, 72, 0, 8, 8 * p, 6218175600, "Gamma72 / Gamma72(%d)" % p)
    one(5, 72, 36, 20, 20, 295069884480, "5-modular rank 72 min 20", ext=5)
    # ---- LP self-test: PARI simplex (both pivoting rules) against the independent exact simplex scripts/_exact_lp.lp_max
    global RULE
    from _exact_lp import lp_max
    rng = random.Random(7); cnt = {}
    for trial in range(400):
        r = rng.randint(1, 4); mm = rng.randint(1, 7)
        D = [[rng.randint(-4, 4) for _ in range(r)] for _ in range(mm)]; d = [rng.randint(-6, 6) for _ in range(mm)]
        c = [rng.randint(-3, 3) for _ in range(r)]
        A = D + [[int(i == j) for j in range(r)] for i in range(r)]; b = d + [0] * r
        st2, val2, _ = lp_max(c, A, b)
        for RULE in (0, 1):
            st, res = lp_multi(pari.matrix(mm, r, [x for row in D for x in row]), pari.matrix(mm, 1, d)[0], pari.matrix(1, r + 1, [5] + c))
            mine = "infeasible" if st == "infeasible" else res[0][0]
            assert mine == st2, (D, d, c, mine, st2)
            if mine == "optimal": assert res[0][1] == val2 + 5, (D, d, c)
        cnt[mine] = cnt.get(mine, 0) + 1
    RULE = 1
    print("LP self-test (both pivoting rules) against _exact_lp.lp_max:", cnt)
    # ---- the new test() against theta_targets72.test on random triples (both rules)
    nt = 0
    for p, n in [(3, 24), (5, 24), (7, 22), (7, 32), (11, 18), (2, 28), (13, 20)]:
        for k in [k for k in allowed_k(p, n) if 2 * k <= n][-3:]:
            S = tt.Space(p, n, k % 2, verbose=False); C = S.rows(k)
            for m in range(2, 12, 2):
                for mp in range(2, 4 * p, 2 * max(1, p // 3)):
                    a = tt.test(S, C, m, mp)
                    for RULE in (0, 1):
                        b = test(S, C, m, mp); assert a == b, (p, n, k, m, mp, a, b)
                    nt += 1
    RULE = 1
    print("test() agrees with theta_targets72.test on %d triples (statuses, free parameters, kissing ranges, congruences)" % nt)
    print("validation passed")

# ------------------------------------------------------------------------------------------------ bounds and known lattices
def levenshtein_gamma(n):
    """gamma_n <= 4 delta^(2/n), centre density delta <= j_{n/2}^n / (4^n Gamma(n/2+1) pi^(n/2))  (Levenshtein 1979;
    also Cohn-Elkies, math/0110009, Prop. 6.1 -- their linear programming bound is at least this good)."""
    j = float(pari.besseljzero(Fr(n, 2), 1))
    logdelta = n * math.log(j) - n * math.log(4) - math.lgamma(n / 2 + 1) - (n / 2) * math.log(math.pi)
    return 4 * math.exp(2 * logdelta / n) * (1 + 1e-9)

LP_QUOTED = {44: 6.33, 48: 6.79, 56: 7.697, 64: 8.5948}      # gamma_n bounds from Cohn's table as quoted in the e-type-lattices skill
                                                             # notes (computations.md, SKILL.md); NOT re-verified (PLAN section 1, item 10)
def lp_estimate(n):
    """NON-RIGOROUS estimate of the linear programming (Cohn-Elkies) bound for gamma_n: the quoted value if there is one,
    otherwise 0.948 x Levenshtein (the four quoted values are 0.9477, 0.9476, 0.9467, 0.9458 x Levenshtein, decreasing in n)."""
    return LP_QUOTED.get(n, 0.948 * levenshtein_gamma(n))

CE36 = 258.54994            # Cohn-Elkies Table 3 (math/0110009), centre density bound in dimension 36, the last entry of the table

def best_known():
    """best known Hermite invariant per rank: results/density_scan.json (Nebe-Sloane table as pasted + Mordell-Weil families), PLAN 8.22"""
    d = json.load(open(os.path.join(HERE, "..", "results", "density_scan.json")))
    best = {}
    for x in d:
        if x["n"] not in best or x["gamma"] > best[x["n"]][0]: best[x["n"]] = (x["gamma"], x["name"])
    return best

# ------------------------------------------------------------------------------------------------ report
def fmt_range(r): return tt.fmt_range(r)

def collect():
    data = {}
    for n in RANKS:
        for p in ALLP:
            if os.path.exists(job_path(n, p)): data.setdefault(n, {})[p] = json.load(open(job_path(n, p)))
    return data

def report():
    data = collect(); known = best_known()
    ref72 = json.load(open(REF72))
    repro = {}
    for p in PRIMES:
        if 72 in data and p in data[72]:
            mine = {k: v for k, v in data[72][p].items() if k not in ("seconds", "kissing_ranges")}
            repro[p] = json.loads(json.dumps(mine)) == ref72[str(p)]
    out = dict(description="theta-series targets by rank and prime level; see scripts/theta_targets.py and theta_targets_map.md",
               ranks=RANKS, primes=ALLP, reproduces_theta_targets72=repro, not_treated="odd ranks; composite levels (including 4 and prime powers); odd lattices; p >= 29",
               per_rank={}, levels={})
    rows = []; missing = []; notfull = []
    for n in RANKS:
        ub = levenshtein_gamma(n); bk = known.get(n)
        est = lp_estimate(n)
        per = dict(n=n, sqrt_n=math.sqrt(n), gamma_upper_levenshtein=ub, gamma_lp_estimate_nonrigorous=est, lp_estimate_is_quoted=n in LP_QUOTED, best_known_gamma=bk[0] if bk else None, best_known_name=bk[1] if bk else None, levels={})
        best = None; allt = []
        for p in ALLP:
            R = data.get(n, {}).get(p)
            if R is None:
                missing.append((n, p)); per["levels"][str(p)] = dict(status="not reached"); continue
            if any(not s["full"] for s in R["spaces"].values()): notfull.append((n, p))
            ts = R["targets"]
            for t in ts: t["max_gamma"] = max(t["gamma"], t["gamma_dual"]); t["exceeds_upper_bound"] = t["max_gamma"] > ub; t["exceeds_lp_estimate"] = t["max_gamma"] > est
            viable = [t for t in ts if not t["exceeds_upper_bound"]]
            lv = dict(status="done", k_rule=k_rule(p, n), genus_exists=bool(R["allowed_k"]), n_targets=len(ts), n_targets_exceeding_upper_bound=len(ts) - len(viable),
                      n_targets_exceeding_lp_estimate=sum(t["exceeds_lp_estimate"] for t in ts),
                      proved_no_witness=not viable, seconds=R.get("seconds"),
                      reason=("no genus of even lattices of level %d in this rank" % p if not R["allowed_k"] else
                              "no (k, m, m') passes the theta-series conditions" if not ts else
                              "every surviving (k, m, m') needs a Hermite invariant above the Levenshtein bound" if not viable else None))
            if ts:
                b = min(ts, key=lambda t: (t["max_gamma"], t["k"])); lv["best_target"] = b
                for t in ts: allt.append((t["max_gamma"], p, t))
            per["levels"][str(p)] = lv
            out["levels"]["%d,%d" % (n, p)] = R
        if allt:
            main = [x for x in allt if x[1] in PRIMES]            # the six levels computed for every rank
            ga, pa, ta = min(allt, key=lambda x: (x[0], x[1], x[2]["k"]))
            per["best_all_levels"] = dict(p=pa, k=ta["k"], m=ta["m"], mp=ta["mp"], free=ta["free"], max_gamma=ga, ratio_to_sqrt_n=ga / math.sqrt(n))
            per["best_is_from_extra_levels"] = not main
            g, p, t = min(main or allt, key=lambda x: (x[0], x[1], x[2]["k"]))
            g2, p2, t2 = min(allt, key=lambda x: (x[2]["free"], x[0], x[1], x[2]["k"]))
            per["most_rigid"] = dict(p=p2, k=t2["k"], m=t2["m"], mp=t2["mp"], free=t2["free"], gamma=t2["gamma"], gamma_dual=t2["gamma_dual"], max_gamma=g2,
                                     kiss=t2["kiss"], kiss_dual=t2["kiss_dual"], ratio_to_sqrt_n=g2 / math.sqrt(n), ratio_to_best_known=g2 / bk[0] if bk else None,
                                     n_targets_with_this_free=sum(1 for x in allt if x[2]["free"] == t2["free"]))
            per["n_targets_all_levels"] = len(allt)
            per["best"] = dict(p=p, k=t["k"], m=t["m"], mp=t["mp"], free=t["free"], gamma=t["gamma"], gamma_dual=t["gamma_dual"], max_gamma=g,
                               kiss=t["kiss"], kiss_dual=t["kiss_dual"], ratio_to_sqrt_n=g / math.sqrt(n), ratio_to_best_known=g / bk[0] if bk else None,
                               ratio_to_upper_bound=g / ub, exceeds_upper_bound=g > ub,
                               ratio_to_lp_estimate=g / est, exceeds_lp_estimate=g > est,
                               log2_centre_density_gain_over_best_known=(n / 2) * math.log2(g / bk[0]) if bk else None)
        per["levels_done"] = [p for p in ALLP if per["levels"][str(p)]["status"] == "done"]
        out["per_rank"][str(n)] = per; rows.append(per)
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w") as f: json.dump(out, f, separators=(",", ":"))
    # ------------------------------------------------------------ markdown
    L = ["# Theta-series targets by rank (even n, 44 <= n <= 98) and prime level p in {%s}" % ", ".join(map(str, ALLP)), "",
         "Generated by `scripts/theta_targets.py` (method and proofs of the genus conditions in its docstring); data in",
         "`theta_targets_map.json` (`per_rank`: the summary below; `levels[\"n,p\"]`: full record of every (n, p), with the list of",
         "all tested pairs and their verdicts).  The rank-72 script `scripts/theta_targets72.py` is the special case n = 72.", "",
         "**Setting.** L even of rank n, p L^* < L and L' = L^*(p) even, det L = p^k, m = min L, m' = min L' = p min L^*.",
         "A witness for the E-type question needs min L min L^* >= n, i.e. m m' >= n p.  gamma(L) = m / p^(k/n),",
         "gamma(L^*) = (m'/p) p^(k/n); gamma(L) gamma(L^*) = m m'/p >= n, so max(gamma(L), gamma(L^*)) >= sqrt(n) for every target.",
         "The *required Hermite invariant* of a target is max(gamma(L), gamma(L^*)).", "",
         "**Status of the statements.** A triple (k, m, m') with m m' >= n p that is not listed as a target is *proved impossible*:",
         "no genus exists (oddity formula), or theta_L in M_{n/2}(Gamma_0(p), chi_p^k) (full space, dimension = Cohen-Oesterle = PARI",
         "mfdim) and its Fricke partner theta_L' cannot both have the prescribed leading terms and non-negative even integral",
         "coefficients up to q^(T-1) (exact rational LP; Farkas certificates verified).  Listed targets are only *not excluded*.",
         "Upper bound used for gamma_n: Levenshtein's bound (rigorous; reproduced by Cohn-Elkies, math/0110009, Prop. 6.1).",
         "The Cohn-Elkies table (their Table 3) stops at dimension 36 and no copy of a longer table of the linear programming",
         "bound was available (cohn.mit.edu and dspace.mit.edu are not reachable from this environment).  For scale: in dimension 36",
         "the tabulated Cohn-Elkies bound gives gamma_36 <= %.4f against Levenshtein's %.4f (%.1f %% smaller)."
         % (4 * CE36 ** (2 / 36), levenshtein_gamma(36), 100 * (1 - 4 * CE36 ** (2 / 36) / levenshtein_gamma(36))),
         "*LP estimate (not rigorous here):* the skill notes quote values from Cohn's table of the linear programming bound,",
         "gamma_44 <= 6.33, gamma_48 <= 6.79, gamma_56 <= 7.697, gamma_64 <= 8.5948 (never re-verified in this project, PLAN section 1 item 10);",
         "they are 0.9477, 0.9476, 0.9467, 0.9458 times Levenshtein's bound.  The column 'LP est.' uses the quoted value where there is",
         "one and 0.948 x Levenshtein otherwise.  Statements based on it are marked 'LP est.' and are NOT proofs until the table is checked.", "",
         "**Not treated:** odd ranks; composite levels (including level 4, i.e. even lattices whose rescaled dual is odd, and prime",
         "powers); odd lattices; primes p >= 29.  A rank is therefore never closed by this table alone.", ""]
    if repro:
        L += ["**Check at n = 72:** the records for p = %s coincide exactly (targets, kissing ranges, congruences, list of tested pairs)" % ", ".join(str(p) for p in sorted(repro) if repro[p]),
              "with `results/theta_targets72.json`." + ("  **MISMATCH for p = %s.**" % ", ".join(str(p) for p in sorted(repro) if not repro[p]) if not all(repro.values()) else ""), ""]
    if notfull: L += ["**WARNING: the monomials did not span the full space for (n, p) = %s; exclusions there are not proofs.**" % notfull, ""]
    else: L += ["The full space of modular forms was reached for every (n, p) below.", ""]
    if missing:
        L += ["**Not reached** (no result; time budget): " + "; ".join("p = %d: n = %s" % (p, ", ".join(str(n) for n, q in missing if q == p)) for p in ALLP if any(q == p for _, q in missing)) + ".", ""]
    else: L += ["All (n, p) were computed.", ""]

    # (1) ranking
    L += ["## 1. Ranking of the ranks", "",
          "Per rank: the target with the smallest required Hermite invariant over all levels computed, compared with the best known",
          "Hermite invariant in that rank (results/density_scan.json, PLAN 8.22: Nebe-Sloane table and Mordell-Weil families; '-' = no",
          "value available there) and with the Levenshtein upper bound.  Ranked by required / best known where a value is known;",
          "the other ranks follow, ordered by required / sqrt(n).  'free' = number of free parameters of the pair of theta series.",
          "'log2 density gain' = (n/2) log2(required / best known): the factor in centre density over the best known lattice (delta = (gamma/4)^(n/2)).",
          "(results/density_scan.json and PLAN 8.22 list n log2(sqrt(n) / gamma), which is twice the centre-density exponent.)",
          "Since every level contributes targets within 0-2 % of sqrt(n), 'required' is essentially sqrt(n) and the order is that of sqrt(n) / (best",
          "known gamma); the theta-series analysis discriminates between ranks through the *rigid* targets (next table), not through this column.",
          "The best target is taken over the levels 2, ..., 13 (complete for every rank); 'incl. 17-23' gives req / sqrt n of the best target when",
          "the levels 17, 19, 23 are included as far as they were computed (levels done); * = the rank has targets only at levels >= 17.", "",
          "| rank | n | levels done | best target (p; k; m, m') | gamma(L) | gamma(L^*) | required | sqrt n | req / sqrt n | best known gamma | req / known | log2 density gain | Levenshtein | req / Lev. | LP est. | req / LP est. | free | incl. 17-23 |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    have = [r for r in rows if "best" in r]
    ranked = sorted([r for r in have if r["best_known_gamma"]], key=lambda r: r["best"]["ratio_to_best_known"]) + \
             sorted([r for r in have if not r["best_known_gamma"]], key=lambda r: r["best"]["ratio_to_sqrt_n"])
    for i, r in enumerate(ranked):
        b = r["best"]
        L.append("| %s | %d | %s | (%d; %d; %d, %d) | %.4f | %.4f | %.4f | %.4f | %.4f | %s | %s | %s | %.4f | %.4f%s | %s%.4f | %.4f%s | %d | %s |" % (
            ("%d" % (i + 1) if r["best_known_gamma"] else "-") + ("*" if r["best_is_from_extra_levels"] else ""), r["n"], ",".join(str(p) for p in r["levels_done"]), b["p"], b["k"], b["m"], b["mp"], b["gamma"], b["gamma_dual"], b["max_gamma"],
            r["sqrt_n"], b["ratio_to_sqrt_n"], "%.4f" % r["best_known_gamma"] if r["best_known_gamma"] else "-",
            "%.4f" % b["ratio_to_best_known"] if r["best_known_gamma"] else "-",
            "%.1f" % b["log2_centre_density_gain_over_best_known"] if r["best_known_gamma"] else "-", r["gamma_upper_levenshtein"], b["ratio_to_upper_bound"], " **>1**" if b["exceeds_upper_bound"] else "",
            "" if r["lp_estimate_is_quoted"] else "~", r["gamma_lp_estimate_nonrigorous"], b["ratio_to_lp_estimate"], " **>1**" if b["exceeds_lp_estimate"] else "", b["free"],
            "%.4f (%d; %d; %d, %d)" % ((r["best_all_levels"]["ratio_to_sqrt_n"],) + tuple(r["best_all_levels"][x] for x in ("p", "k", "m", "mp")))))
    none = [r for r in rows if "best" not in r]
    L.append("")
    if none: L += ["Ranks with no target at any computed level: %s." % ", ".join("%d (levels %s)" % (r["n"], ",".join(str(p) for p in r["levels_done"]) or "none") for r in none), ""]
    L += ["### Most rigid target per rank", "",
          "The target with the fewest free parameters over all levels computed (ties: smallest required Hermite invariant).  A target with",
          "free = 0 has uniquely determined theta series for L and L^*(p), hence known kissing numbers; 'same' = number of targets of the",
          "rank with this number of free parameters; 'all' = number of targets of the rank at all levels computed.", "",
          "| n | target (p; k; m, m') | free | same | all | gamma(L) | gamma(L^*) | req / sqrt n | req / known | kiss(L) | kiss(L^*) |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in have:
        b = r["most_rigid"]
        L.append("| %d | (%d; %d; %d, %d) | %d | %d | %d | %.4f | %.4f | %.4f | %s | %s | %s |" % (r["n"], b["p"], b["k"], b["m"], b["mp"], b["free"], b["n_targets_with_this_free"], r["n_targets_all_levels"],
                 b["gamma"], b["gamma_dual"], b["ratio_to_sqrt_n"], "%.4f" % b["ratio_to_best_known"] if b["ratio_to_best_known"] else "-", fmt_range(b["kiss"]), fmt_range(b["kiss_dual"])))
    L.append("")
    L += ["Best known lattices used: " + "; ".join("%d: %s (gamma %.4f)" % (r["n"], r["best_known_name"], r["best_known_gamma"]) for r in rows if r["best_known_gamma"]) + ".", ""]

    # (2) existence table
    L += ["## 2. Targets per rank and level", "",
          "Entry: number of surviving triples (k, m, m') with k <= n/2 (mirror images (n-k, m', m) not counted) and, in brackets, the",
          "smallest required Hermite invariant divided by sqrt(n).  **0** = no target: no even lattice of rank n and level p has",
          "min L min L^* >= n (proof).  'no genus' = no even lattice of level p exists in this rank (also a proof).  '?' = not reached.",
          "[j > Lev.] = j of the targets need a Hermite invariant above Levenshtein's bound (impossible, proof); [j > LP est.] = j of them",
          "are above the LP estimate (impossible if the quoted / extrapolated linear programming bound is right; not a proof).", "",
          "| n | " + " | ".join("p = %d" % p for p in ALLP) + " |", "|---|" + "---|" * len(ALLP)]
    for r in rows:
        cells = []
        for p in ALLP:
            lv = r["levels"][str(p)]
            if lv["status"] != "done": cells.append("?")
            elif not lv["genus_exists"]: cells.append("no genus")
            elif lv["n_targets"] == 0: cells.append("**0**")
            else:
                b = lv["best_target"]
                cells.append("%d (%.4f)%s%s" % (lv["n_targets"], b["max_gamma"] / r["sqrt_n"], " [%d > Lev.]" % lv["n_targets_exceeding_upper_bound"] if lv["n_targets_exceeding_upper_bound"] else "",
                                                " [%d > LP est.]" % lv["n_targets_exceeding_lp_estimate"] if lv["n_targets_exceeding_lp_estimate"] else ""))
        L.append("| %d | " % r["n"] + " | ".join(cells) + " |")
    L.append("")

    # (3) proved impossibilities
    L += ["## 3. Proved impossibilities", ""]
    for p in ALLP:
        if not any(r["levels"][str(p)]["status"] == "done" for r in rows): L.append("- p = %d: not reached." % p); continue
        ng = [r["n"] for r in rows if r["levels"][str(p)]["status"] == "done" and not r["levels"][str(p)]["genus_exists"]]
        z = [r["n"] for r in rows if r["levels"][str(p)]["status"] == "done" and r["levels"][str(p)]["genus_exists"] and r["levels"][str(p)]["n_targets"] == 0]
        ub = [r["n"] for r in rows if r["levels"][str(p)]["status"] == "done" and r["levels"][str(p)]["n_targets"] > 0 and r["levels"][str(p)]["proved_no_witness"]]
        L.append("- p = %d: no witness of level %d in ranks %s (theta series)%s%s." % (p, p, ", ".join(map(str, z)) or "(none)",
                 "; no lattice of this level at all in ranks %s (genus)" % ", ".join(map(str, ng)) if ng else "",
                 "; all targets above the Levenshtein bound in ranks %s" % ", ".join(map(str, ub)) if ub else ""))
    tot_ex = [(r["n"], p, r["levels"][str(p)]["n_targets_exceeding_upper_bound"]) for r in rows for p in ALLP if r["levels"][str(p)]["status"] == "done" and r["levels"][str(p)].get("n_targets_exceeding_upper_bound")]
    L.append("")
    if tot_ex: L += ["Individual targets whose required Hermite invariant exceeds the Levenshtein bound (hence impossible): " + "; ".join("n = %d, p = %d: %d" % x for x in tot_ex) + ".", ""]
    else: L += ["No surviving target has a required Hermite invariant above the Levenshtein bound: the bound excludes nothing here", "(it is %.0f-%.0f %% above sqrt(n) in this range)." % (100 * (min(r["gamma_upper_levenshtein"] / r["sqrt_n"] for r in rows) - 1), 100 * (max(r["gamma_upper_levenshtein"] / r["sqrt_n"] for r in rows) - 1)), ""]
    lpx = [r["n"] for r in rows if "best" in r and r["best"]["exceeds_lp_estimate"] and not r["best"]["exceeds_upper_bound"]]
    lvx = [r["n"] for r in rows if "best" in r and r["best"]["exceeds_upper_bound"]]
    if lvx: L += ["Ranks in which every surviving target (all levels computed) is above Levenshtein's bound, hence no witness at these levels (proof): %s." % ", ".join(map(str, lvx)), ""]
    if lpx: L += ["Ranks in which every surviving target is above the LP estimate (no witness at these levels if the estimate is right; not a proof): %s." % ", ".join(map(str, lpx)), ""]
    gen = [r["n"] for r in rows if r["gamma_lp_estimate_nonrigorous"] < r["sqrt_n"]]
    genl = [r["n"] for r in rows if r["gamma_upper_levenshtein"] < r["sqrt_n"]]
    L += ["Independently of the level: min L min L^* <= gamma_n^2, so a rank with gamma_n < sqrt(n) has no witness at all (any lattice, any level).",
          "Levenshtein's bound gives this for: %s.  The LP estimate would give it for: %s (PLAN section 6: 44-48 claimed, 49-51 borderline)." % (", ".join(map(str, genl)) or "no even rank in 44..98", ", ".join(map(str, gen)) or "none"), ""]
    closed = [r["n"] for r in rows if len(r["levels_done"]) == len(ALLP) and "best" not in r]
    if closed: L += ["Ranks with no target at any of the %d levels: %s." % (len(ALLP), ", ".join(map(str, closed))), ""]

    # (4) per rank detail
    L += ["## 4. Per rank: the three cheapest targets at each level", "",
          "kiss = necessary range for the number of minimal vectors (exact LP optimum intersected with the congruence class).", ""]
    for r in rows:
        n = r["n"]
        L += ["### n = %d   (sqrt n = %.4f, Levenshtein bound %.4f, LP est. %.4f, best known %s)" % (n, r["sqrt_n"], r["gamma_upper_levenshtein"], r["gamma_lp_estimate_nonrigorous"], "%.4f, %s" % (r["best_known_gamma"], r["best_known_name"]) if r["best_known_gamma"] else "not available"), ""]
        any_t = False
        for p in ALLP:
            lv = r["levels"][str(p)]
            if lv["status"] != "done": L.append("- p = %d: not reached." % p); continue
            R = data[n][p]
            if not lv["genus_exists"]: L.append("- p = %d: no even lattice of this level (n = 2 mod 4)." % p); continue
            sp = "; ".join("chi^%s: dim %d%s" % (par, s["dim"], "" if s["full"] else " NOT FULL (%d)" % s["spanned"]) for par, s in sorted(R["spaces"].items()))
            hdr = "- p = %d: admissible %s; %s; T = %d; %d pairs tested; %.0f s." % (p, lv["k_rule"], sp, R["T"], sum(len(v["tested"]) for v in R["log"].values()), R.get("seconds") or 0)
            if not R["targets"]: L.append(hdr + "  **No target (proof).**"); continue
            L.append(hdr + "  %d targets." % len(R["targets"])); any_t = True
        if any_t:
            L += ["", "| p | k | m | m' | free | kiss(L) | kiss(L^*) | gamma(L) | gamma(L^*) | required / sqrt n |", "|---|---|---|---|---|---|---|---|---|---|"]
            for p in ALLP:
                if r["levels"][str(p)]["status"] != "done": continue
                for t in sorted(data[n][p]["targets"], key=lambda t: (t["max_gamma"], t["k"]))[:3]:
                    L.append("| %d | %d | %d | %d | %d | %s | %s | %.4f | %.4f | %.4f |" % (p, t["k"], t["m"], t["mp"], t["free"], fmt_range(t["kiss"]), fmt_range(t["kiss_dual"]), t["gamma"], t["gamma_dual"], t["max_gamma"] / r["sqrt_n"]))
        L.append("")
    fastl = sorted((p, n) for n in data for p in data[n] if data[n][p].get("kissing_ranges") is False and data[n][p]["targets"])
    L += ["## 5. Validation (`python3 scripts/theta_targets.py validate`, all asserts pass)", "",
          "- Genus conditions: the closed form used here equals the Conway-Sloane enumeration (local existence, determinant, oddity formula) for",
          "  all even n <= 100 and p <= 23; every explicit lattice below lies in an admissible genus; the character parity equals the weight parity.",
          "- Explicit lattices, true theta series of L and L^*(p) by enumeration, required to lie in M_w(Gamma_0(p), chi^k) with the Fricke relation",
          "  (membership of the pair in the column space) and to pass the target test with their true kissing numbers: A2^3, E6, E6^*(3), E6+A2,",
          "  E6^2+A2 (weight 7), E8+A2 (weight 5), D4, D4+E8, D4^2, A4, A4+Q5, A4^2, A6, A6+B7, B7^3, A6+A6^*(7)+B7 (weight 7), A10 (weight 5),",
          "  B11^5, A10+B11, C13, A12, C13^2+C13^*(13); A_(p-1) for p = 5, 7, 11, 13, 17, 19, 23 with theta series computed from Z^p (weights 2, 3,",
          "  5, 6, 8, 9, 11; independent of qfrep); sums of the generators at levels 17, 19, 23.",
          "- Known lattices through kissing numbers, and for modular ones all 100 coefficients against the independent module etype.theta",
          "  (Quebbemann's ring): K12 (756), the 3-modular lattices of rank 14 (756, weight 7), 24 (26208), 26 (21840, weight 13), BW16 (4320),",
          "  Q32 (261120), 2-modular rank 20 (3960), A6^(2) (42, weight 3), 7-modular rank 18 (7434, weight 9) and 20 (6160), Q8(5) (120),",
          "  5-modular rank 16 (2400), BW32 at levels 2, 3 (146880), Leech at 2, 3, 7 (196560), P48 at 2, 3, 5 (52416000), Gamma72 at 2, 3, 5, 7",
          "  (6218175600), extremal 5-modular rank 72 (295069884480).",
          "- Map itself: rank 84 level 3 gives the unique target (42; 16, 16) with 119421161244 minimal vectors and rank 64 level 5 the unique",
          "  target (32; 18, 18) with 21281280000, as in PLAN section 1 item 1; rank 96 level 2 keeps exactly the unimodular minimum-10 and the",
          "  2-modular minimum-14 targets.",
          "- LP: the PARI simplex (both pivoting rules) against the independent exact simplex `scripts/_exact_lp.py` on 400 random LPs; the new",
          "  test() against `theta_targets72.test` on 675 triples (status, free parameters, kissing ranges, congruences) at 7 pairs (n, p).",
          "- n = 72: see the top of this file.", ""]
    if fastl:
        L += ["Fast mode (no kissing ranges; the weak exclusion 'LP range misses the congruence class' not applied, so the list can only be longer): "
              + "; ".join("p = %d: n = %s" % (p, ", ".join(str(n) for q, n in fastl if q == p)) for p in sorted({q for q, _ in fastl})) + ".", ""]
    open(OUT_MD, "w").write("\n".join(L) + "\n")
    print("wrote", OUT_JSON, "and", OUT_MD, "; missing:", len(missing), "; not full:", notfull, "; repro72:", repro)

if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if arg == "validate": validate()
    elif arg == "report": report()
    elif arg == "one":
        n, p = int(sys.argv[2]), int(sys.argv[3]); os.makedirs(SCRATCH, exist_ok=True)
        fast = "fast" in sys.argv
        t0 = time.time(); res = run_level(p, n, verbose="-v" in sys.argv, ranges=not fast); res["seconds"] = round(time.time() - t0, 1); res["kissing_ranges"] = not fast
        tmp = job_path(n, p) + ".tmp"; json.dump(res, open(tmp, "w")); os.replace(tmp, job_path(n, p)); print("n=%d p=%d: %d targets, %.0f s (LP %d calls, %.0f s)" % (n, p, len(res["targets"]), res["seconds"], LPSTAT["calls"], LPSTAT["time"]))
    elif arg == "map":
        run_map(int(sys.argv[2]) if len(sys.argv) > 2 else 3, int(sys.argv[3]) if len(sys.argv) > 3 else 13, int(sys.argv[4]) if len(sys.argv) > 4 else 2)
    else: raise SystemExit(__doc__)
