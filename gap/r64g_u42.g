# r64g: U4(2) = PSp4(3), the rational character of degree 64 (Steinberg character of U4(2), End Q), via glattice2.g.
Read("/home/user/e-type/gap/glattice2.g");
OUTD := "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/";
G := PermRep(PSp(4, 3));; Print("# order ", Size(G), " U4(2): ", CheckTable(G, "U4(2)"), "\n");
BuildLattice(G, 64, 1, 1, Concatenation(OUTD, "base_u42_64.json"));
QUIT;
