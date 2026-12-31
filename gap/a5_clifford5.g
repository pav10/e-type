# Route A, A5b: the 2^{1+6}_-.U4(2) family dies by Theorem Q + Clifford theory (no 5-modular table of the group needed).
# Facts verified here:
#  (1) the faithful 32-dimensional characters of H = 2^{1+6}_-.U4(2) (and of 3 x H) have values in Q(sqrt(-3)), restrict
#      to E = O_2(H) as 4 * psi (psi the faithful 8 of E), and chi_32 and its complex conjugate differ on 5-regular classes;
#  (2) the faithful 4-dimensional characters of 2.U4(2) are irreducible mod 5.
# Then chi_32 = psi~ (x) theta (Clifford, theta a faithful 4 of 2.U4(2)) is irreducible mod 5 (every composition factor is
# psi~ (x) T with T a constituent of theta mod 5), and since 5 is inert in Q(sqrt(-3)) the Frobenius twist of its Brauer
# character is the conjugate one.  Q = L/5L^# is an F_5-module of dimension 32 whose Brauer character is Frobenius-stable
# and a sum of these 32-dimensional Brauer characters: impossible.  Kills every chi whose restriction to H (or 3 x H)
# consists of faithful 32s only.
LoadPackage("ctbllib");
t2 := CharacterTable("2.U4(2)"); b := t2 mod 5; dec := DecompositionMatrix(b);
four := Filtered([1..Length(Irr(t2))], i -> Irr(t2)[i][1] = 4);
Print("(2) 2.U4(2) faithful 4s mod 5 irreducible: ", ForAll(four, i -> Sum(dec[i]) = 1), "\n");
for nm in ["2^1+6.u4q2", "3x2^(1+6)_-.U4(2)"] do
  t := CharacterTable(nm); irr := Irr(t);
  # E = the normal subgroup 2^{1+6}: classes in O_2 -- take the normal subgroup of order 128
  N := Filtered(ClassPositionsOfNormalSubgroups(t), n -> Sum(SizesConjugacyClasses(t){n}) = 128);
  reg := Filtered([1..NrConjugacyClasses(t)], i -> OrdersClassRepresentatives(t)[i] mod 5 <> 0);
  for x in Filtered(irr, x -> x[1] = 32 and ClassPositionsOfKernel(x) = [1]) do
    Print(nm, ": 32 with field ", Field(ValuesOfClassFunction(x)), ", 4*psi on E: ",
          ForAll(N, n -> ForAll(n, i -> x[i] in [32, -32, 0])) and Sum(N[1], i -> SizesConjugacyClasses(t)[i] * x[i]^2) = 128 * 16,
          ", differs from conjugate on 5-regular classes: ", x{reg} <> ComplexConjugate(x){reg}, "\n");
  od;
od;
# which characters restrict to faithful 32s only
for nm in ["2^(1+6)_-.U4(2).2", "(3x2^(1+6)_-.U4(2)).2"] do
  t := CharacterTable(nm); 
  for s in ["2^1+6.u4q2", "3x2^(1+6)_-.U4(2)"] do
    h := CharacterTable(s); f := PossibleClassFusions(h, t); if f = [] then continue; fi;
    for x in Filtered(Irr(t), x -> x[1] = 64 and ClassPositionsOfKernel(x) = [1]) do
      Print(nm, " 64 -> ", s, ": ", Set(f, ff -> List(Filtered(Irr(h), y -> ScalarProduct(h, y, x{ff}) <> 0), y -> [y[1], ClassPositionsOfKernel(y) = [1], Conductor(y)])), "\n");
    od;
  od;
od;
QUIT;
