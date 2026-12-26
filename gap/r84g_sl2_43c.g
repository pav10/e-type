# (r84g: copy of gap/r80g_sl2_41c.g for q = 43)
# SL2(43): the faithful rational cuspidal character of degree 42 (theta_11: order-4 character of the non-split torus C44,
# indicator -1, Schur index 2): rank-84 lattice from the permutation module on the cosets of C11 (fixed space of dimension 2).
Read("/home/user/e-type/gap/glattice2.g");
S := SL(2, 43);;
G := PermRep(S);;
Print("# order ", Size(G), "\n");
BuildLattice(G, 42, 1, 1, "/tmp/claude-0/s/163932664219/scratchpad/agentT/c43/c43.json");
QUIT;
