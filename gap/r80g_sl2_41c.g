# SL2(41): the faithful rational cuspidal character of degree 40 (theta'_7, indicator -1, Schur index 2): rank-80 lattice
# from the permutation module on the cosets of an odd-order subgroup (C21 has fixed space of dimension 2).
Read("/home/user/e-type/gap/glattice2.g");
S := SL(2, 41);;
G := PermRep(S);;
Print("# order ", Size(G), "\n");
BuildLattice(G, 40, 1, 1, "/tmp/claude-0/s/163932664219/scratchpad/agentN/c41/c41.json");
QUIT;
