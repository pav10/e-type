# r64g: base lattices for PSL2(17) x A5 (module 16 (x) 4, rational, End Q): L2(17) rational cuspidal 16, A5 rational 4.
Read("/home/user/e-type/gap/glattice2.g");
OUTD := "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/";
G17 := PermRep(PSL(2, 17));; G5 := PermRep(AlternatingGroup(5));;
BuildLattice(G17, 16, 1, 1, Concatenation(OUTD, "base_l17_16.json"));
BuildLattice(G5, 4, 1, 1, Concatenation(OUTD, "base_a5_4.json"));
QUIT;
