# 2.U4(3) = Omega^-(6,3): the faithful rational character of degree 20 (indicator -1, Schur index 2 -> rank-40 lattice).
Read("/home/user/e-type/gap/glattice2.g");
S := Omega(-1, 6, 3);;
G := PermRep(S);;
Print("# order ", Size(G), " centre ", Size(Centre(G)), " table check 2.U4(3): ", CheckTable(G, "2.U4(3)"), "\n");
BuildLattice(G, 20, 1, 1, "/tmp/claude-0/s/163932664219/scratchpad/agentN/u43/u43_20.json");
QUIT;
