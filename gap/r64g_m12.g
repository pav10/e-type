# r64g: 2.M12, faithful rational character of degree 32 (indicator -1, Schur index 2): rank-64 lattice (End = quaternion
# algebra over Q, invariant form unique up to scale), via gap/glattice2.g.
Read("/home/user/e-type/gap/glattice2.g");
OUTD := "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/";
t := CharacterTable("2.M12");;
G := AtlasGroup("2.M12");;
if G = fail then
  # 2.M12 as a subgroup of GL(12, 3)? use the perfect group library
  G := Image(IsomorphismPermGroup(PerfectGroup(190080, 1)));;
fi;
Print("# order ", Size(G), " is 2.M12: ", CheckTable(G, "2.M12"), "\n");
BuildLattice(G, 32, 1, 1, Concatenation(OUTD, "base_2m12_32.json"));
QUIT;
