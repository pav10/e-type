# Central glue-exponent bound (route A, A-T2).  t: character table; cons: list of complex irreducible indices occurring in V
# (all Galois conjugates included); S: sublist of cons (a union of Galois orbits).  Returns the least c > 0 such that some
# z in Z(ZG) (Z-combination of class sums) acts as c on every constituent in S and as 0 on every constituent in cons \ S;
# then c * pi_S(L) is contained in L for every G-lattice L in V, and c * (L cap V_S)^# is contained in L^*.
CentralExponent := function(t, cons, S)
  local irr, cls, N, rows, C, row, h, w, B, tv, sol, c;
  irr := Irr(t); cls := SizesConjugacyClasses(t);
  N := Lcm(List(cons, h -> Conductor(ValuesOfClassFunction(irr[h]))));
  if N = 1 then N := 1; fi;
  rows := [];
  for C in [1..Length(cls)] do
    row := [];
    for h in cons do
      w := cls[C] * irr[h][C] / irr[h][1];
      Append(row, CoeffsCyc(w, N));
    od;
    Add(rows, row);
  od;
  B := HermiteNormalFormIntegerMat(rows);
  B := Filtered(B, r -> not IsZero(r));
  tv := [];
  for h in cons do
    if h in S then Append(tv, CoeffsCyc(1, N)); else Append(tv, CoeffsCyc(0, N)); fi;
  od;
  sol := SolutionMat(B, tv);
  if sol = fail then return fail; fi;
  return Lcm(List(sol, DenominatorRat));
end;

# p-glue criterion: Gamma_p = (pi_S L / L_S) tensor Z_p has composition factors common to the mod-p reductions of V_S and
# V_{S^c}; if there are none, Gamma_p = 0 and c_p = 1.  Uses the decomposition matrix (t mod p) when the library has it,
# otherwise p-blocks (coarser: different blocks => no common factor).  Returns true if V_S and V_{S^c} share no factor.
BrauerDisjoint := function(t, cons, S, p)
  local bt, dec, ordpos, f1, f2, bl;
  bt := t mod p;
  if bt <> fail then
    dec := DecompositionMatrix(bt);
    f1 := Set(Concatenation(List(Filtered(cons, h -> h in S), h -> PositionsProperty(dec[h], x -> x <> 0))));
    f2 := Set(Concatenation(List(Filtered(cons, h -> not h in S), h -> PositionsProperty(dec[h], x -> x <> 0))));
    return Intersection(f1, f2) = [];
  fi;
  bl := PrimeBlocks(t, p).block;
  return Intersection(Set(bl{Filtered(cons, h -> h in S)}), Set(bl{Filtered(cons, h -> not h in S)})) = [];
end;

# exponent bound c_S = prod over p | |G| not Brauer-disjoint of the p-part of the central exponent
GlueExponent := function(t, cons, S)
  local cc, c, p;
  cc := CentralExponent(t, cons, S); c := 1;
  for p in Set(Factors(Size(t))) do
    if not BrauerDisjoint(t, cons, S, p) then c := c * p^Valuation(cc, p); fi;
  od;
  return c;
end;

# precomputed version for many S: data for one V (cons fixed)
GlueSetup := function(t, cons)
  local irr, cls, N, rows, C, row, h, B, fac, p, bt, dec, bl;
  irr := Irr(t); cls := SizesConjugacyClasses(t);
  N := Lcm(List(cons, h -> Conductor(ValuesOfClassFunction(irr[h]))));
  rows := List([1..Length(cls)], C -> Concatenation(List(cons, h -> CoeffsCyc(cls[C] * irr[h][C] / irr[h][1], N))));
  B := Filtered(HermiteNormalFormIntegerMat(rows), r -> not IsZero(r));
  fac := rec();
  for p in Set(Factors(Size(t))) do
    bt := t mod p;
    if bt <> fail then dec := DecompositionMatrix(bt);
      fac.(p) := List(cons, h -> Set(PositionsProperty(dec[h], x -> x <> 0)));
    else bl := PrimeBlocks(t, p).block; fac.(p) := List(cons, h -> [-bl[h]]); fi;     # negative: block numbers (fallback)
  od;
  return rec(t := t, cons := cons, N := N, B := B, fac := fac, primes := Set(Factors(Size(t))),
             brauer := List(Set(Factors(Size(t))), p -> t mod p <> fail));
end;

GlueExpS := function(D, Smask)          # Smask: list of booleans over D.cons
  local tv, i, sol, cc, c, p, f1, f2;
  tv := Concatenation(List([1..Length(D.cons)], function(i) if Smask[i] then return CoeffsCyc(1, D.N); else return CoeffsCyc(0, D.N); fi; end));
  sol := SolutionMat(D.B, tv);
  if sol = fail then return fail; fi;
  cc := Lcm(List(sol, DenominatorRat)); c := 1;
  for p in D.primes do
    f1 := Union(List(Filtered([1..Length(D.cons)], i -> Smask[i]), i -> D.fac.(p)[i]));
    f2 := Union(List(Filtered([1..Length(D.cons)], i -> not Smask[i]), i -> D.fac.(p)[i]));
    if Intersection(f1, f2) <> [] then c := c * p^Valuation(cc, p); fi;
  od;
  return c;
end;

# Sharper bound: Z(ZG) Z(ZH) for a subgroup H (table tH, fusion fus: classes of H -> classes of G).
# The products (G-class sum C)(H-class sum K) act on the (h, theta)-part of V (theta | h|_H) as omega_h(C) omega_theta(K).
# Returns the least c with c * 1_S in their Z-span (an upper bound for the glue exponent, valid in Z G).
CentralExponentH := function(t, cons, S, tH, fus)
  local irr, irrH, cls, clsH, pairs, h, th, N, rows, C, K, wG, wH, B, tv, sol;
  irr := Irr(t); irrH := Irr(tH); cls := SizesConjugacyClasses(t); clsH := SizesConjugacyClasses(tH);
  pairs := [];
  for h in cons do
    for th in [1..Length(irrH)] do
      if ScalarProduct(tH, irrH[th], ClassFunction(tH, irr[h]{fus})) <> 0 then Add(pairs, [h, th]); fi;
    od;
  od;
  N := Lcm(Concatenation(List(cons, h -> Conductor(ValuesOfClassFunction(irr[h]))),
                         List(Set(pairs, x -> x[2]), th -> Conductor(ValuesOfClassFunction(irrH[th])))));
  wG := List(pairs, x -> List([1..Length(cls)], C -> cls[C] * irr[x[1]][C] / irr[x[1]][1]));
  wH := List(pairs, x -> List([1..Length(clsH)], K -> clsH[K] * irrH[x[2]][K] / irrH[x[2]][1]));
  rows := [];
  for C in [1..Length(cls)] do
    for K in [1..Length(clsH)] do
      Add(rows, Concatenation(List([1..Length(pairs)], i -> CoeffsCyc(wG[i][C] * wH[i][K], N))));
    od;
  od;
  B := Filtered(HermiteNormalFormIntegerMat(rows), r -> not IsZero(r));
  tv := Concatenation(List(pairs, function(x) if x[1] in S then return CoeffsCyc(1, N); else return CoeffsCyc(0, N); fi; end));
  sol := SolutionMat(B, tv);
  if sol = fail then return fail; fi;
  return Lcm(List(sol, DenominatorRat));
end;
