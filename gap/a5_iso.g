# Route A, step A5a: isotypic ("multiplicity lattice") screen.
# Theorem M.  Let H <= Aut(L), W a rational irreducible constituent of V|_H with Schur index 1, K = Q(psi) (psi a complex
# constituent), and suppose that for every prime p | |H| the reductions mod p of the Galois conjugates of psi are
# irreducible Brauer characters and pairwise distinct ("W globally irreducible").  Then for the W-isotypic component V_S
# (K-multiplicity m) one has L cap V_S = X tensor_{O_K} N with X an H-lattice in W and N an O_K-lattice of O_K-rank m
# (image of Z_p H = End_{O_p}(X_p) by Burnside + Nakayama; Morita).  Split vectors give
#     min(L_S) min(L_S^#) <= (R / [K:K0]^2) gamma'(X)^2 gamma'(N)^2,
# R = min over delta in the different of max |delta^sigma|^2 (= |d_K| for K imaginary quadratic, 1 for K = Q).
# Output per (H, constituent): dimension of W, [K:Q], type of K, m, global irreducibility, glue exponent c_S of the
# component (gap/a3_cexp.g).  Lines:  ISO|idx|path|H|dW:e:ktype:dK:m:glob:cS:schur;...
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a3_cexp.g");
Read("/home/user/e-type/gap/a3_maxes.g");      # GaloisOrbitsOf

GlobIrr := function(tH, orb)
  # (b) psi irreducible mod p for every p | |H|;  (a) O_K tensor Z_p inside the image of Z_p H, certified by the central
  # characters: M = Z-span of 1 and omega_psi(C); p must not divide disc(M), or (K quadratic) v_p(disc M) = v_p(d_K).
  local p, bt, dec, psi, F, e, cls, N, vecs, B, basis, dM, dK;
  psi := Irr(tH)[orb[1]];
  F := Field(Rationals, ValuesOfClassFunction(psi)); e := Dimension(F);
  dM := 1; dK := 1;
  if e > 1 then
    cls := SizesConjugacyClasses(tH); N := Conductor(ValuesOfClassFunction(psi));
    vecs := Concatenation([CoeffsCyc(1, N)], List([1..Length(cls)], C -> CoeffsCyc(cls[C] * psi[C] / psi[1], N)));
    B := Filtered(HermiteNormalFormIntegerMat(vecs), r -> not IsZero(r));
    if Length(B) <> e then return false; fi;
    basis := List(B, r -> r * List([0..N-1], k -> E(N)^k));
    dM := DeterminantMat(List(basis, x -> List(basis, y -> Trace(F, x * y))));
    if e = 2 then dK := Conductor(F); fi;
  fi;
  for p in Set(Factors(Size(tH))) do
    bt := tH mod p;
    if bt = fail then return false; fi;
    dec := DecompositionMatrix(bt);
    if Sum(dec[orb[1]]) <> 1 then return false; fi;
    if e > 1 and dM mod p = 0 then
      if not (e = 2 and Valuation(dM, p) = Valuation(dK, p)) then return false; fi;
    fi;
  od;
  return true;
end;

IsoScreen := function(idx, path, tH, chiH)
  IsoTokens(Concatenation("ISO|", String(idx), "|", path, "|", Identifier(tH), "|"), tH, chiH);
end;

IsoTokens := function(line, tH, chiH)
  local irr, mult, cons, orbs, D, which, j, o, psi, F, e, real, kt, dK, ind, schur, g, cS, ords, c;
  irr := Irr(tH); ords := OrdersClassRepresentatives(tH);
  mult := List(irr, x -> ScalarProduct(tH, x, chiH));
  cons := Filtered([1..Length(irr)], i -> mult[i] <> 0);
  orbs := GaloisOrbitsOf(tH, cons);
  if Length(orbs) > 1 then
    D := GlueSetup(tH, Concatenation(orbs));
    which := Concatenation(List([1..Length(orbs)], j -> List(orbs[j], h -> j)));
  fi;
  for j in [1..Length(orbs)] do
    o := orbs[j]; psi := irr[o[1]];
    F := Field(Rationals, ValuesOfClassFunction(psi)); e := Dimension(F);
    real := ForAll(ValuesOfClassFunction(psi), x -> x = ComplexConjugate(x));
    if e = 1 then kt := "Q"; dK := 1;
    elif e = 2 and not real then kt := "IQ"; dK := Conductor(F);
    elif real then kt := "R"; dK := 0; else kt := "CM"; dK := 0; fi;
    ind := Indicator(tH, 2)[o[1]];
    g := 0;
    for c in [1..Length(ords)] do g := Gcd(g, Sum([1..ords[c]], k -> psi[PowerMap(tH, k, c)]) / ords[c]); od;
    if ind = -1 then schur := 2; elif g = 1 then schur := 1; else schur := 0; fi;   # 0: unknown
    if Length(orbs) = 1 then cS := 1; else cS := GlueExpS(D, List(which, i -> i = j)); fi;
    Append(line, Concatenation(String(e * psi[1]), ":", String(e), ":", kt, ":", String(dK), ":", String(mult[o[1]]), ":",
           String(GlobIrr(tH, o)), ":", String(cS), ":", String(schur), ";"));
  od;
  AppendTo(OS, line, "\n");
end;

IsoRec := function(idx, path, tH, chiH, depth)
  local subs, nm, tM, fus;
  IsoScreen(idx, path, tH, chiH);
  if depth >= DEPTH then return; fi;
  subs := [];
  if HasMaxes(tH) then subs := ShallowCopy(Maxes(tH)); fi;
  for nm in NamesOfFusionSources(tH) do if not nm in subs then Add(subs, nm); fi; od;
  for nm in subs do
    tM := CharacterTable(nm);
    if tM = fail or Size(tM) >= Size(tH) or Size(tH) mod Size(tM) <> 0 then continue; fi;
    fus := GetFusionMap(tM, tH);
    if fus = fail or Length(fus) <> NrConjugacyClasses(tM) then continue; fi;
    IsoRec(idx, Concatenation(path, "/", nm), tM, ClassFunction(tM, chiH{fus}), depth + 1);
  od;
end;

# candidate subgroups H of G known from the structure of G (stated per family); every possible class fusion is tried and the
# kill is accepted only if it holds for all of them.   FUS|idx|Hname|k|tokens
IsoFus := function(idx, t, chi, tH, hname)
  local fusions, k, f, save;
  fusions := PossibleClassFusions(tH, t);
  for k in [1..Length(fusions)] do
    f := fusions[k];
    save := Concatenation("FUS|", String(idx), "|", hname, "|", String(k), "|");
    IsoTokens(save, tH, ClassFunction(tH, chi{f}));
  od;
  if fusions = [] then AppendTo(OS, "NOFUS|", idx, "|", hname, "\n"); fi;
end;
