# (r84g: copy of gap/r80g_deg80.g with N = 84; START := name resumes after that table)
# Screen of the GAP character table library for irreducible characters chi with chi(1)*[Q(chi):Q]*m = 84.
# Schur index m is NOT guessed from the indicator alone:
#   g  = gcd over cyclic subgroups C=<x> of <chi|_C, 1_C>  (m divides g, since 1_C^G is rational)
#   ind = -1  => m even (m >= 2);  g = 1 => m = 1 proved;  otherwise m is "unknown, divides g".
# An entry is printed if d*e*m = 84 is possible for some m with (lower bound) | m | g.
LoadPackage("ctbllib");
N := 84;
if not IsBound(START) then START := fail; fi;
started := START = fail;
for nm in AllCharacterTableNames() do
  if not started then if nm = START then started := true; fi; continue; fi;
  t := CharacterTable(nm);
  if t = fail or Size(t) > 10^13 then continue; fi;
  irr := Irr(t); ind := fail;
  for i in [1..Length(irr)] do
    chi := irr[i]; d := chi[1];
    if N mod d <> 0 then continue; fi;
    F := Field(Rationals, ValuesOfClassFunction(chi)); e := Dimension(F);
    if N mod (d*e) <> 0 then continue; fi;
    mneed := N/(d*e);
    if ind = fail then ind := Indicator(t, 2); ords := OrdersClassRepresentatives(t); fi;
    g := 0;
    for c in [1..Length(ords)] do
      s := Sum([1..ords[c]], k -> chi[PowerMap(t, k, c)]) / ords[c];
      g := Gcd(g, s);
    od;
    if ind[i] = -1 then lo := 2; else lo := 1; fi;
    if g mod mneed <> 0 or mneed mod lo <> 0 then continue; fi;
    if g = mneed and (lo = mneed or mneed = 1) then typ := "PROVED";
    elif mneed = 2 and lo = 2 then typ := "m>=2 (ind -1), m|g";
    else typ := "POSSIBLE(unproved)"; fi;
    real := ForAll(ValuesOfClassFunction(chi), x -> x = ComplexConjugate(x));
    if real then fplus := e; else fplus := e/2; fi;
    Print("@@", nm, " | size ", Size(t), " | chi_", i, " deg ", d, " | field deg ", e, " cond ", Conductor(F), " | ind ", ind[i],
          " | m needed ", mneed, " gcd ", g, " ", typ, " | twist params ", fplus - 1, " | kernel ", Sum(SizesConjugacyClasses(t){ClassPositionsOfKernel(chi)}), ";;\n");
  od;
od;
QUIT;
