# SL2(81): faithful rational characters of degree 40 (Schur index 2 -> rational dimension 80); build one lattice.
Read("/home/user/e-type/gap/glattice2.g");
S := SL(2, 81);;
G := PermRep(S);;
Print("# order ", Size(G), "\n");
tbl := CharacterTable(G);; irr := Irr(tbl);; ind := Indicator(tbl, 2);;
for i in [1..Length(irr)] do
  if irr[i][1] = 40 then
    Print("# chi_", i, " deg 40 field deg ", Dimension(Field(Rationals, ValuesOfClassFunction(irr[i]))), " ind ", ind[i],
          " kernel ", Size(KernelOfCharacter(irr[i])), " values ", Set(ValuesOfClassFunction(irr[i])), "\n");
  fi;
od;
for pick in [1, 2] do
  BuildLattice(G, 40, 1, pick, Concatenation("/tmp/claude-0/s/163932664219/scratchpad/agentN/sl81/sl81_", String(pick), ".json"));
od;
QUIT;
