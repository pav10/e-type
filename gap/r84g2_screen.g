# r84g2: screen of NON-ISOTYPIC rational characters of degree 84 for the rank-84 target
# (even 3-modular, min 16).  For every character table T in CTblLib (no duplicates) whose group order
# has prime divisors in {2,3,7,11} only (5 is excluded by proofs/prime-orders84.md, 43 by
# results/r84g2_order43.md, other primes by results/aut_types84.md), enumerate all rational
# characters X = sum_j k_j R_j of degree 84, R_j = m_j * (sum of Galois conjugates of chi_j),
# with at least two distinct R_j (non-isotypic), and test
#   * prime-order fixed dimensions in the image G/ker X:
#       order 2: fixed dim in {0} or min(f,84-f) in {36,38,...,42}   (two84.md)
#       order 3: 0 or 22..48                                       (three84.md)
#       order 7: 0 or 12, order 11: 4                              (prime-orders84.md, fixed-spaces.md)
#   * 7-part of |image| at most 49                                  (fixed-spaces.md)
#   * the 3-modular Brauer condition of screen84.md (if T mod 3 is in the library).
# Schur indices: m_j runs over all values compatible with the indicator and with
# g = gcd_C <chi|C,1_C> (m divides g); at most one value of m per Galois orbit is used in one X.
# Output lines "@@ name | survivors ..." ; "##" lines record budget overruns (incomplete tables).
LoadPackage("ctbllib");
N := 84;
if not IsBound(BUDGET) then BUDGET := 2*10^6; fi;
if not IsBound(MAXSOLS) then MAXSOLS := 30000; fi;
if not IsBound(OUT) then OUT := "r84g2_screen.out"; fi;
okprimes := n -> IsSubset([2,3,7,11], Set(Factors(n)));
ALLOW := function(p, f)
  if f = N then return true; fi;        # element in the kernel
  if p = 2 then return f = 0 or (Minimum(f, N-f) in [36,38,39,40,41,42]); fi;
  if p = 3 then return f = 0 or (f >= 22 and f <= 48); fi;
  if p = 7 then return f in [0,12]; fi;
  if p = 11 then return f = 4; fi;
  return false;
end;
# can a partial (fix, moved) still reach an allowed value?
REACH := function(p, f, mv)
  local a;
  if mv = 0 then return true; fi;
  for a in [f..N-mv] do
    if a <> N and ALLOW(p, a) then return true; fi;
  od;
  return false;
end;
BrauerOK := function(T, X)
  local br, B, h, m, J, U, j, v, fr, du, ind, avoid;
  br := T mod 3;
  if br = fail then return "nobrauer"; fi;
  B := Irr(br); h := RestrictedClassFunction(X, br);
  m := SolutionMat(List(B, ValuesOfClassFunction), ValuesOfClassFunction(h));
  if m = fail or ForAny(m, x -> not IsInt(x) or x < 0) then Error("decomposition"); fi;
  J := Filtered([1..Length(B)], i -> m[i] > 0);
  U := []; ind := Indicator(br, 2);
  for j in J do
    v := B[j]; fr := Position(J, Position(B, GaloisCyc(v, 3)));
    du := Position(J, Position(B, ComplexConjugate(v)));
    if du = fail or fr = fail then Error("orbits"); fi;
    Add(U, [v[1], m[j], fr, du, Position([false,true], ind[j] = -1) - 1]);
  od;
  avoid := function(y)
    local i;
    for i in [1..Length(y)] do
      if y[i] <> y[U[i][3]] or y[i] <> y[U[i][4]] then return false; fi;
      if U[i][5] = 1 and y[i] mod 2 = 1 then return false; fi;
    od;
    return Sum([1..Length(y)], i -> y[i]*U[i][1]) = 42;
  end;
  if Product(U, u -> u[2]+1) > 10^6 then return "brauer-too-big"; fi;
  if ForAny(Cartesian(List(U, u -> [0..u[2]])), avoid) then return "ok"; fi;
  return "fail";
end;


# ---- glue test (results/r84g2_glue.md): for a proper G-invariant U = sum of isotypic components,
# A = L/(L_U + L_{U^perp}) satisfies  log|A| >= d log(16/gamma_d) - floor(d/2) log 3  (d = dim U, and
# also with d = dim U^perp), while  |A| <= prod_p p^(e_p c_p),  e_p = v_p(gcd(lcm_{U}|G|/chi(1), lcm_{U^perp}|G|/chi(1))),
# c_p = sum_phi phi(1) min(mult_U(phi), mult_Uperp(phi)) (Brauer table mod p), or min(dim U, dim U^perp) if no table.
LOGGAMMA := function(d)
  # natural log of an upper bound for the Hermite constant gamma_d
  if d = 1 then return 0.; elif d = 2 then return Log(4./3)/2; elif d = 3 then return Log(2.)/3;
  elif d = 4 then return Log(2.)/2; elif d = 5 then return Log(8.)/5; elif d = 6 then return Log(64./3)/6;
  elif d = 7 then return Log(64.)/7; elif d = 8 then return Log(2.); elif d = 24 then return Log(4.); fi;
  # Blichfeldt: gamma_d <= (2/pi) Gamma(2+d/2)^(2/d); log Gamma via exact factorial / half-integer formula
  if IsEvenInt(d) then
    return Log(2./3.14159) + 2./d * Log(Float(Factorial(1 + d/2)));
  else
    # Gamma(2+d/2) = Gamma(n+1/2) with n = (d+3)/2 : (2n)!/(4^n n!) sqrt(pi)
    return Log(2./3.14159) + 2./d * (Log(Float(Factorial(d+3))) - Log(Float(4^((d+3)/2) * Factorial((d+3)/2))) + Log(3.1416)/2);
  fi;
end;
LOWERLOGA := d -> d * (Log(16.) - LOGGAMMA(d)) - QuoInt(d, 2) * Log(3.);
BRT := rec();
GlueTest := function(T, nm, items, s, img, kersz)
  local comps, n, p, B, dec, j, sub, U, W, dU, logup, cp, ep, lU, lW, ord, lo, bestfail, vU, vW, bt, key;
  comps := Filtered([1..Length(items)], j -> s[j] > 0);
  n := Length(comps);
  if n > 9 then return "toomany"; fi;
  dec := rec();
  for p in Filtered([2,3,7,11], q -> img mod q = 0) do
    key := Concatenation(nm, "_", String(p));
    if not IsBound(BRT.(key)) then BRT.(key) := T mod p; fi;
    bt := BRT.(key);
    if bt = fail then dec.(p) := fail; else
      B := List(Irr(bt), ValuesOfClassFunction);
      dec.(p) := List(comps, j -> s[j] * SolutionMat(B, ValuesOfClassFunction(RestrictedClassFunction(ClassFunction(T, items[j].R), bt))));
      dec.(Concatenation("deg",String(p))) := List(Irr(bt), x -> x[1]);
    fi;
  od;
  for sub in Combinations([1..n]) do
    if Length(sub) = 0 or Length(sub) = n or not 1 in sub then continue; fi;  # U and U^perp give the same test
    W := Difference([1..n], sub);
    dU := Sum(sub, i -> s[comps[i]] * items[comps[i]].deg);
    lo := Maximum(LOWERLOGA(dU), LOWERLOGA(N - dU));
    if lo <= 0. then continue; fi;
    lU := Lcm(List(sub, i -> img / (items[comps[i]].deg / (items[comps[i]].m * items[comps[i]].e))));
    lW := Lcm(List(W, i -> img / (items[comps[i]].deg / (items[comps[i]].m * items[comps[i]].e))));
    logup := 0.;
    for p in Filtered([2,3,7,11], q -> img mod q = 0) do
      ep := 0; ord := Gcd(lU, lW);
      while ord mod p = 0 do ep := ep + 1; ord := ord / p; od;
      if ep = 0 then continue; fi;
      if dec.(p) = fail then cp := Minimum(dU, N - dU);
      else
        vU := Sum(sub, i -> dec.(p)[i]); vW := Sum(W, i -> dec.(p)[i]);
        cp := Sum([1..Length(vU)], k -> dec.(Concatenation("deg",String(p)))[k] * Minimum(vU[k], vW[k]));
      fi;
      logup := logup + ep * cp * Log(Float(p));
    od;
    if logup < lo - 1.e-6 then return Concatenation("glue:", String(dU), ":", String(Int(lo/Log(10.))), ">", String(Int(logup/Log(10.)))); fi;
  od;
  return "ok";
end;


# ---- cyclic glue test: Lemma G applied to H = <y> for every power y of x (results/r84g2_glue.md).
# Input: element order n and F[t] = dim ker(x^t - 1) for t | n.
CycGlue := function(n, Ft)
  local divs, mult, d, e, t, mp, comps, sub, S, W, dU, lo, up, p, m, am, bm, k, vp, val;
  divs := DivisorsInt(n);
  mult := rec();
  for d in divs do
    val := Sum(DivisorsInt(d), e -> MoebiusMu(d/e) * Ft[Position(divs, e)]) / Phi(d);
    if not IsInt(val) or val < 0 then Error("mult"); fi;
    mult.(d) := val;
  od;
  for t in divs do
    if t = 1 then continue; fi;
    mp := rec();
    for d in divs do
      if mult.(d) = 0 then continue; fi;
      e := d / Gcd(d, n/t);
      if not IsBound(mp.(e)) then mp.(e) := 0; fi;
      mp.(e) := mp.(e) + mult.(d) * Phi(d) / Phi(e);
    od;
    comps := List(RecNames(mp), Int);
    if Length(comps) < 2 or Length(comps) > 12 then continue; fi;
    for sub in Combinations(comps) do
      if Length(sub) = 0 or Length(sub) = Length(comps) or not comps[1] in sub then continue; fi;
      W := Difference(comps, sub);
      dU := Sum(sub, e -> mp.(e) * Phi(e));
      lo := Maximum(LOWERLOGA(dU), LOWERLOGA(N - dU));
      if lo <= 0. then continue; fi;
      up := 0.;
      for p in Set(Factors(t)) do
        vp := 0; k := t; while k mod p = 0 do vp := vp + 1; k := k/p; od;
        for m in DivisorsInt(k) do
          am := Sum(Filtered(sub, e -> e / p^Valuation(e, p) = m), e -> mp.(e) * Phi(e)) / Phi(m);
          bm := Sum(Filtered(W, e -> e / p^Valuation(e, p) = m), e -> mp.(e) * Phi(e)) / Phi(m);
          up := up + vp * Phi(m) * Minimum(am, bm) * Log(Float(p));
        od;
      od;
      if up < lo - 1.e-6 then return [t, sub, dU]; fi;
    od;
  od;
  return true;
end;
CYCCACHE := rec();
CycTestChar := function(T, X, ker)
  local os, i, n, divs, Ft, y, cnt, seen, qo, key;
  os := OrdersClassRepresentatives(T);
  seen := [];
  for i in [1..Length(os)] do
    # order of x modulo the kernel
    n := First(DivisorsInt(os[i]), dd -> PowerMap(T, dd, i) in ker);
    if n = 1 or [n, X[i]] in seen then continue; fi;
    divs := DivisorsInt(n);
    Ft := List(divs, t -> Sum([0..n/t - 1], j -> X[PowerMap(T, (t*j) mod os[i], i)]) / (n/t));
    # X[PowerMap(T,0,i)] is the identity class
    key := String([n, Ft]);
    if not IsBound(CYCCACHE.(key)) then CYCCACHE.(key) := CycGlue(n, Ft); fi;
    if CYCCACHE.(key) <> true then return [i, n, CYCCACHE.(key)]; fi;
    Add(seen, [n, X[i]]);
  od;
  return true;
end;

Screen := function(nm)
  local T, irr, os, ind, orbs, items, done, c, d, e, F, g, cyc, s, lo, m, R, i, P, pr, nodes,
        sols, rec_, gl, X, ker, sz, k, img, qord, bad, p, fs, br, res, info, chosen, over, endo, ncomp;
  T := CharacterTable(nm);
  irr := Irr(T); os := OrdersClassRepresentatives(T); ind := Indicator(T, 2);
  sz := SizesConjugacyClasses(T);
  # rational irreducible candidates
  items := []; done := [];
  for i in [1..Length(irr)] do
    if i in done then continue; fi;
    c := irr[i];
    orbs := Set(List(PrimeResidues(Conductor(c)), z -> Position(irr, GaloisCyc(c, z))));
    UniteSet(done, orbs);
    d := c[1]; e := Length(orbs);
    if d*e > N then continue; fi;
    g := 0;
    for cyc in [1..Length(os)] do
      s := Sum([1..os[cyc]], kk -> c[PowerMap(T, kk, cyc)]) / os[cyc];
      g := Gcd(g, s);
    od;
    if ind[i] = -1 then lo := 2; else lo := 1; fi;
    for m in DivisorsInt(g) do
      if m mod lo <> 0 or d*e*m > N then continue; fi;
      R := m * Sum(orbs, j -> irr[j]);
      Add(items, rec(orb := i, m := m, deg := d*e*m, R := ValuesOfClassFunction(R), e := e,
                     certain := (m = g) or (m = 2 and lo = 2 and g = 2) or (g = 1)));
    od;
  od;
  Sort(items, function(a, b) return a.deg > b.deg; end);
  P := Filtered([1..Length(os)], i -> os[i] in [2,3,7,11]);
  nodes := 0; sols := []; over := false;
  chosen := List(items, x -> 0);
  rec_ := function(idx, rem, fixv, degsum)
    local it, kmax, kk, nf, ok, j, f2, mv, usedorb;
    if over then return; fi;
    nodes := nodes + 1;
    if nodes > BUDGET then over := true; return; fi;
    if rem = 0 then
      if Number(chosen, x -> x > 0) >= 2 then Add(sols, ShallowCopy(chosen));
        if Length(sols) >= MAXSOLS then over := true; fi; fi;
      return;
    fi;
    if idx > Length(items) then return; fi;
    it := items[idx];
    usedorb := ForAny([1..idx-1], j -> chosen[j] > 0 and items[j].orb = it.orb);
    kmax := QuoInt(rem, it.deg);
    if usedorb then kmax := 0; fi;
    for kk in [kmax, kmax-1 .. 0] do
      ok := true;
      nf := ShallowCopy(fixv);
      if kk > 0 then
        for j in [1..Length(P)] do
          nf[j] := fixv[j] + kk * (it.deg + (os[P[j]]-1)*it.R[P[j]]) / os[P[j]];
          mv := degsum + kk*it.deg - nf[j];
          if not REACH(os[P[j]], nf[j], mv) then ok := false; break; fi;
        od;
      fi;
      if ok then
        chosen[idx] := kk;
        rec_(idx+1, rem - kk*it.deg, nf, degsum + kk*it.deg);
        chosen[idx] := 0;
      fi;
    od;
  end;
  rec_(1, N, List(P, x -> 0), 0);
  res := [];
  for s in sols do
    X := Sum([1..Length(items)], j -> s[j]*items[j].R);
    ker := Filtered([1..Length(X)], j -> X[j] = N);
    k := Sum(sz{ker}); img := Size(T)/k;
    qord := List([1..Length(os)], i -> First(DivisorsInt(os[i]), dd -> PowerMap(T, dd, i) in ker));
    bad := false;
    if img mod 343 = 0 then bad := "seven"; fi;
    if bad = false then
      for i in [1..Length(os)] do
        p := qord[i];
        if IsPrimeInt(p) then
          fs := (N + (p-1)*X[i]) / p;
          if not ALLOW(p, fs) or fs = N then bad := Concatenation("fix", String(p)); break; fi;
        fi;
      od;
    fi;
    # distinct constituents after removing ... (non-isotypic is guaranteed by construction)
    if bad = false then
      br := BrauerOK(T, ClassFunction(T, X));
      if br = "fail" then bad := "brauer"; fi;
    else br := "-"; fi;
    if bad = false then
      gl := CycTestChar(T, X, ker);
      if gl <> true then bad := Concatenation("cyc:", String(gl[2])); fi;
    fi;
    if bad = false then
      gl := GlueTest(T, nm, items, s, img, k);
      if gl{[1..Minimum(4,Length(gl))]} = "glue" then bad := gl; fi;
    fi;
    endo := Sum([1..Length(items)], j -> s[j]^2 * items[j].m^2 * items[j].e);
    ncomp := Filtered([1..Length(items)], j -> s[j] > 0);
    info := List(ncomp, j -> [items[j].orb, items[j].m, items[j].deg, s[j], items[j].certain]);
    Add(res, [bad, br, img, k, endo, info]);
  od;
  return [over, nodes, res];
end;

names := [];
if IsBound(ONLY) then names := ONLY; else
for nm in AllCharacterTableNames(IsDuplicateTable, false) do
  t := CharacterTable(nm);
  if t <> fail and Size(t) > 1 and okprimes(Size(t)) and not IsSolvableCharacterTable(t) then Add(names, nm); fi;
od; fi;
if not IsBound(APPEND) then PrintTo(OUT, ""); fi;
for nm in names do
  ostr := OutputTextFile(OUT, true); SetPrintFormattingStatus(ostr, false);
  AppendTo(ostr, "%% start ", nm, "\n"); CloseStream(ostr);
  r := Screen(nm);
  ostr := OutputTextFile(OUT, true); SetPrintFormattingStatus(ostr, false);
  if r[1] then AppendTo(ostr, "## ", nm, " budget exceeded after ", r[2], " nodes; partial results follow\n"); fi;
  for x in r[3] do
    AppendTo(ostr, "@@ ", nm, " | ", Size(CharacterTable(nm)), " | ", x, "\n");
  od;
  AppendTo(ostr, "%% ", nm, " done nodes=", r[2], " sols=", Length(r[3]),
           " surv=", Number(r[3], x -> x[1] = false), "\n");
  CloseStream(ostr);
od;
ostr := OutputTextFile(OUT, true);
AppendTo(ostr, "DONE\n");
QUIT;
