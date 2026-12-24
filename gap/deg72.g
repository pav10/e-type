# Screen the GAP character table library for irreducible characters whose rational span has dimension N
# (chi(1) * [Q(chi):Q] * m, m = 1 or 2; m = 2 is forced when the Frobenius-Schur indicator is -1, and is
# listed as "possible" otherwise).   usage: gap -q gap/deg72.g   (set N below)
LoadPackage("ctbllib");
N := 72;
for nm in AllCharacterTableNames() do
  t := CharacterTable(nm);
  if t = fail or Size(t) > 10^13 then continue; fi;
  irr := Irr(t); ind := Indicator(t, 2);
  for i in [1..Length(irr)] do
    chi := irr[i]; d := chi[1];
    if N mod d <> 0 then continue; fi;
    F := Field(Rationals, ValuesOfClassFunction(chi)); e := Dimension(F);
    if d*e = N and ind[i] <> -1 then typ := "m=1";
    elif 2*d*e = N and ind[i] = -1 then typ := "m=2";
    elif 2*d*e = N then typ := "m=2?";
    else continue; fi;
    if Conductor(F) = 1 then fs := "Q"; else fs := String(F); fi;
    real := ForAll(ValuesOfClassFunction(chi), x -> x = ComplexConjugate(x));
    if real then fplus := e; else fplus := e/2; fi;
    Print("@@", nm, " | size ", Size(t), " | chi_", i, " deg ", d, " | field deg ", e, " cond ", Conductor(F), " | ind ", ind[i],
          " | ", typ, " | twist params ", fplus - 1, " | kernel ", Sum(SizesConjugacyClasses(t){ClassPositionsOfKernel(chi)}), ";;\n");
  od;
od;
QUIT;
