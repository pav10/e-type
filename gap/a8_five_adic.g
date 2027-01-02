# 5-adic lemma (5 does not divide |G|): L_5 = orthogonal sum of L cap V_i over rational isotypic components; the discriminant group
# (Z/5)^32 is the sum of F_5 G-submodules D_i of L_i^# / 5 L_i^#, so 32 = sum of dims of F_5-composition factors.
# F_5-composition factors of V_i mod 5: for each Frobenius (x -> x^5) orbit F inside the Galois orbit, dimension chi(1)|F|, mult copies.
LoadPackage("ctbllib");
Read(INF); OS := OutputTextFile(OUTF, false); SetPrintFormattingStatus(OS, false);
Orb := function(irr, k) return Set(List(PrimeResidues(Conductor(irr[k])), j -> Position(irr, GaloisCyc(irr[k], j)))); end;
names := []; tabs := [];
for e in GRIN do
  k := Position(names, e[2]);
  if k = fail then Add(names, e[2]); Add(tabs, CharacterTable(e[2])); k := Length(names); fi;
  t := tabs[k]; irr := Irr(t);
  if Size(t) mod 5 = 0 then AppendTo(OS, e[1], "|", e[2], "|div5\n"); continue; fi;
  parts := [];     # list of [dim, copies]
  for c in e[3] do
    o := Orb(irr, c[1]); seen := [];
    for i in o do
      if i in seen then continue; fi;
      F := Set(List([0..Conductor(irr[i])], j -> Position(irr, GaloisCyc(irr[i], 5^j))));
      UniteSet(seen, F); Add(parts, [Position(e[3], c), irr[i][1] * Length(F), c[2]]);
    od;
  od;
  reach := [0];
  for p in parts do reach := Set(Concatenation(List([0..p[3]], j -> reach + j * p[2]))); reach := Filtered(reach, x -> x <= 64); od;
  AppendTo(OS, e[1], "|", e[2], "|", 32 in reach, "|", parts, "\n");
od;
CloseStream(OS); QUIT;
