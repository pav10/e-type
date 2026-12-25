# r64g: base lattices for the central products SL2(5) o SL2(17): rational modules W of SL2(17) (faithful 8, field Q(sqrt17),
# Schur index 2 -> rank 32; faithful rational 16, Schur index 2 -> rank 32) and of SL2(5) (faithful 2, Q(sqrt5) -> rank 8;
# faithful rational 4 -> rank 8), via gap/glattice2.g BuildLattice.  Output: agentR/lat/base_*.json
Read("/home/user/e-type/gap/glattice2.g");
OUTD := "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/";
G17 := PermRep(SL(2, 17));; G5 := PermRep(SL(2, 5));;
BuildLattice(G17, 8, 2, 1, Concatenation(OUTD, "base17_8.json"));
BuildLattice(G17, 16, 1, 1, Concatenation(OUTD, "base17_16.json"));
BuildLattice(G5, 2, 2, 1, Concatenation(OUTD, "base5_2.json"));
BuildLattice(G5, 4, 1, 1, Concatenation(OUTD, "base5_4.json"));
QUIT;
