# Route A, A5b: quaternionic single modules die mod 5.
# If chi = 2 rho with rho of indicator -1 and rho mod 5 = phi irreducible, then Q = L/5L^# (dimension 32 = rho(1)) is phi,
# whose only invariant forms are alternating (indicator of phi = indicator of rho: reduce an invariant lattice M with
# M^# = 5^k M, unique up to scaling).  But Q carries a nondegenerate symmetric form.  Contradiction.
# Irreducibility of rho mod 5 is certified on a subgroup N: rho|_N = beta_1 + ... with pairwise distinct irreducible
# Brauer characters that are G-conjugate (Clifford), here N = 2.A6 o 2.A6 via the direct product 2.A6 x 2.A6.
LoadPackage("ctbllib");
t := CharacterTable("2.(A6xA6).2^2"); irr := Irr(t);
rhos := Filtered(irr, x -> x[1] = 32 and Indicator(t, [x], 2)[1] = -1);
Print("indicator -1 32s: ", Length(rhos), " fields ", List(rhos, x -> Conductor(x)), "\n");
D := CharacterTableDirectProduct(CharacterTable("2.A6"), CharacterTable("2.A6"));
zpos := Filtered([2..NrConjugacyClasses(D)], i -> SizesConjugacyClasses(D)[i] = 1 and ForAll(Irr(D), x -> x[i] in [x[1], -x[1]]));
bD := D mod 5; decD := DecompositionMatrix(bD);
for rho in rhos do
  res := [];
  for zp in zpos do
    F := CharacterTableFactorGroup(D, [1, zp]); fac := GetFusionMap(D, F);
    for f in PossibleClassFusions(F, t) do
      r := ClassFunction(D, rho{f{fac}});
      ord := List(Irr(D), y -> ScalarProduct(D, y, r));
      Add(res, [List(Filtered([1..Length(ord)], i -> ord[i] <> 0), i -> [Irr(D)[i][1], ord[i]]), Filtered(ord * decD, x -> x <> 0)]);
    od;
  od;
  Print("rho restricted (ordinary; Brauer mult): ", Set(res), "\n");
od;
QUIT;
