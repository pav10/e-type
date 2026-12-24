# Groups with a faithful rational representation of degree 72 that GAP can construct without the ATLAS server.
# usage: gap -q -c 'WHICH := "PGL2_17";' gap/deg72_groups.g     (writes results/glat_<name>.json)
Read("gap/glattice.g");
Idx2 := function(G, bad)        # the subgroup of index 2 of G not in the list `bad` (given by sizes of intersections)
  return First(Filtered(MaximalSubgroupClassReps(G), U -> Index(G, U) = 2), bad);
end;
J2 := function() return First(AllPrimitiveGroups(NrMovedPoints, 100), g -> Size(g) = 604800); end;
J22 := function() return First(AllPrimitiveGroups(NrMovedPoints, 100), g -> Size(g) = 1209600); end;
TASKS := rec(
  PGL2_17 := [function() return PGL(2,17); end, 18, 4],
  PGL2_19 := [function() return PGL(2,19); end, 18, 4],
  SL2_13 := [function() return Image(IsomorphismPermGroup(SL(2,13))); end, 12, 3],
  C3xL2_13 := [function() return DirectProduct(CyclicGroup(IsPermGroup, 3), PSL(2,13)); end, 12, 6],
  C3xL2_17 := [function() return DirectProduct(CyclicGroup(IsPermGroup, 3), PSL(2,17)); end, 18, 4],
  C3xL2_19 := [function() return DirectProduct(CyclicGroup(IsPermGroup, 3), PSL(2,19)); end, 18, 4],
  SL2_5xA5 := [function() return DirectProduct(Image(IsomorphismPermGroup(SL(2,5))), AlternatingGroup(5)); end, 18, 2],
  2A7 := [function() return Image(IsomorphismPermGroup(PerfectGroup(5040, 1))); end, 36, 1],
  Sp4_3 := [function() return Image(IsomorphismPermGroup(SP(4,3))); end, 36, 2],
  S10xS3 := [function() return DirectProduct(SymmetricGroup(10), SymmetricGroup(3)); end, 72, 1],
  L3_8 := [function() return PSL(3,8); end, 72, 1],
  A6xPGammaL2_8 := [function() return DirectProduct(AlternatingGroup(6), PGammaL(2,8)); end, 72, 1],
  L3_2wr2 := [function() return WreathProduct(PSL(3,2), SymmetricGroup(2)); end, 36, 2],
  S7xPGL2_7 := [function() return DirectProduct(SymmetricGroup(7), PGL(2,7)); end, 36, 2],
  S3xJ2_2 := [function() return DirectProduct(SymmetricGroup(3), J22()); end, 72, 1],
  C3xJ2_2 := [function() return DirectProduct(CyclicGroup(IsPermGroup, 3), J22()); end, 36, 2],
  A4xU4_2 := [function() return DirectProduct(AlternatingGroup(4), PSU(4,2)); end, 72, 1],
  SL2_37 := [function() return Image(IsomorphismPermGroup(SL(2,37))); end, 18, 2]
);
t := TASKS.(WHICH);
G := t[1]();
k := 1;
while BuildLattice(G, t[2], t[3], k, Concatenation("results/glat_", WHICH, "_", String(k), ".json")) = true do k := k + 1; od;
QUIT;
