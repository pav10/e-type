# r64g: base lattices of 2.A6 = SL2(9): the two faithful rational characters of degree 4 (Schur index 2 -> rank 8).
Read("/home/user/e-type/gap/glattice2.g");
OUTD := "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/";
G := PermRep(SL(2, 9));;
BuildLattice(G, 4, 1, 1, Concatenation(OUTD, "base6_4a.json"));
BuildLattice(G, 4, 1, 2, Concatenation(OUTD, "base6_4b.json"));
QUIT;
