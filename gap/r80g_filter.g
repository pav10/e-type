# Filter the degree-80 screen (gap/r80g_deg80.g) by the automorphism types allowed at rank 80 (scripts/r80g_auttypes.py):
# for each entry [table, chi, m]: the rational character X = m * (sum of Galois conjugates of chi) of G/ker; every prime q
# dividing |G/ker| must be 2, 3 or have an element class whose type q-(nq, n1) is allowed (n1 = <X|_<g>, 1>, nq = (80-n1)/(q-1)).
# Input files: ENT (list) and ALLOW_ANY, ALLOW_5_40 (lists [q, nq, n1]).  Output lines "@@ ok_any ok_5_40 name chi ...".
LoadPackage("ctbllib");
Filt := function(e)
  local t, chi, gal, X, ker, ords, okA, ok5, c, q, n1, nq, bad, primes, cond;
  t := CharacterTable(e[1]); chi := Irr(t)[e[2]];
  cond := Conductor(chi);
  gal := Set(List(PrimeResidues(cond), k -> GaloisCyc(chi, k)));
  X := e[3] * Sum(gal);
  if X[1] <> 80 then return [false, false, "dim", X[1]]; fi;
  ker := ClassPositionsOfKernel(X);
  primes := Set(Factors(Size(t) / Sum(SizesConjugacyClasses(t){ker})));
  ords := OrdersClassRepresentatives(t);
  okA := true; ok5 := true; bad := [];
  for q in primes do
    if not q in [2, 3, 5, 7, 11, 13, 41] then okA := false; ok5 := false; Add(bad, [q]); fi;
  od;
  for c in [1..Length(ords)] do
    q := ords[c];
    if q >= 5 and IsPrime(q) and not c in ker then
      n1 := Sum([0..q-1], k -> X[PowerMap(t, k, c)]) / q;
      nq := (80 - n1) / (q - 1);
      if not [q, nq, n1] in ALLOW_ANY then okA := false; Add(bad, [q, nq, n1]); fi;
      if not [q, nq, n1] in ALLOW_5_40 then ok5 := false; fi;
    fi;
  od;
  return [okA, ok5, Set(bad), Size(t) / Sum(SizesConjugacyClasses(t){ker})];
end;
for e in ENT do
  r := Filt(e);
  Print("@@ ", r[1], " ", r[2], " ", e[1], " chi_", e[2], " m=", e[3], " |G/ker|=", r[4], " bad=", r[3], "\n");
od;
QUIT;
