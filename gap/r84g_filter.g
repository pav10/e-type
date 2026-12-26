# (r84g: copy of gap/r64g_filter.g for rank 84.)
# Filter the degree-84 screen (gap/r84g_deg84.g) by the automorphism types allowed at rank 84 (scripts/r84g_auttypes.py):
# for each entry [table, chi, m]: the rational character X = m * (sum of Galois conjugates of chi) of G/ker; every prime-order
# class c outside the kernel must have an allowed type q-(nq, n1) (n1 = <X|_<g>, 1>, nq = (84-n1)/(q-1)).
#   ok3   : types of the 3-modular target (3; 42; 16, 16), all q >= 2  (list ALLOW3)
#   okany : union of the types of all prime-level targets (levels 3, 5, 7, 11, 13), q >= 3; q = 2 unconstrained (list ALLOWANY)
# Input files: ENT (list), ALLOW3, ALLOWANY (lists [q, nq, n1]).  Output lines "@@ ok3 okany name chi ...".
LoadPackage("ctbllib");
Filt := function(e)
  local t, chi, gal, X, ker, ords, ok3, okA, c, q, n1, nq, bad, cond;
  t := CharacterTable(e[1]); chi := Irr(t)[e[2]];
  cond := Conductor(chi);
  gal := Set(List(PrimeResidues(cond), k -> GaloisCyc(chi, k)));
  X := e[3] * Sum(gal);
  if X[1] <> 84 then return [false, false, "dim", X[1]]; fi;
  ker := ClassPositionsOfKernel(X);
  ords := OrdersClassRepresentatives(t);
  ok3 := true; okA := true; bad := [];
  for c in [1..Length(ords)] do
    q := ords[c];
    if IsPrime(q) and not c in ker then
      n1 := Sum([0..q-1], k -> X[PowerMap(t, k, c)]) / q;
      nq := (84 - n1) / (q - 1);
      if not [q, nq, n1] in ALLOW3 then ok3 := false; Add(bad, [q, nq, n1]); fi;
      if q > 2 and not [q, nq, n1] in ALLOWANY then okA := false; fi;
    fi;
  od;
  return [ok3, okA, Set(bad), Size(t) / Sum(SizesConjugacyClasses(t){ker})];
end;
for e in ENT do
  r := Filt(e);
  Print("@@ ", r[1], " ", r[2], " ", e[1], " chi_", e[2], " m=", e[3], " |G/ker|=", r[4], " bad3=", r[3], "\n");
od;
QUIT;
