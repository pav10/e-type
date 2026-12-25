# (r80g) copy of gap/r92_induce.g for PSL2(41): Ind_{D42}^{PSL2(41)} lambda of degree 820, lambda = sign of D42
# (kernel K = C21 = <r>, r of order 21 in the non-split torus).  Class sums of r and r^7 (order 3) are written.
# Original header: Monomial representation Ind_{D48}^{PSL2(47)} lambda of degree 1081 (PLAN 8.35), lambda linear with kernel K = D24
# (lambda = -1 on the rotation of order 24).  It contains every cuspidal character of degree 46 exactly once
# (gap/r92_reps.g).  Basis f_i = delta(c_i) - delta(c_i tau), c_i representatives of the tau-orbits on the 2162 cosets of
# K, tau = the deck involution (left multiplication by an element of D48 \ K).
# Output (OUT): gens := two generators as lists [ [j_1, e_1], ... ] meaning f_i -> e_i f_{j_i};
#               csum1, csum2 := the class sums of r and r^2, r of order 24, as a list of triples [i, j, value] (f_i -> sum value f_j);
#               order := Size(Group(gens)) check is done in Python.
G := PSL(2, 41);;
D := First(MaximalSubgroupClassReps(G), H -> Size(H) = 42);;
r := First(D, x -> Order(x) = 21);;
s := First(D, x -> Order(x) = 2 and not x in Subgroup(D, [r]));;
K := Subgroup(D, [r]);;
Assert(0, Size(K) = 21 and IsNormal(D, K));
cos := RightCosets(G, K);;
act := ActionHomomorphism(G, cos, OnRight);;
t := First(D, x -> not x in K);;
tau := List(cos, c -> Position(cos, RightCoset(K, t * Representative(c))));;
Assert(0, ForAll([1..Length(cos)], i -> tau[tau[i]] = i and tau[i] <> i));
reps := [];; idx := List(cos, c -> 0);; sgn := List(cos, c -> 0);;
for i in [1..Length(cos)] do
  if idx[i] = 0 then Add(reps, i); idx[i] := Length(reps); sgn[i] := 1; idx[tau[i]] := Length(reps); sgn[tau[i]] := -1; fi;
od;
# tau commutes with the action (left vs right multiplication)
mono := function(g)
  local p; p := Image(act, g);
  return List(reps, i -> [idx[i ^ p], sgn[i ^ p]]);
end;
gens := GeneratorsOfGroup(G);;
Assert(0, Length(gens) = 2);
PrintTo(OUT, "{\"gens\":", List(gens, mono));
for pw in [1, 7] do
AppendTo(OUT, ",\"csum", pw, "\":[");
cl := AsList(ConjugacyClass(G, r^pw));;
Print("class size ", Length(cl), "\n");
acc := List(reps, i -> []);;
for x in cl do
  p := Image(act, x);
  for k in [1..Length(reps)] do
    j := reps[k] ^ p;
    Add(acc[k], [idx[j], sgn[j]]);
  od;
od;
first := true;;
for k in [1..Length(reps)] do
  sums := [];
  for e in acc[k] do
    if IsBound(sums[e[1]]) then sums[e[1]] := sums[e[1]] + e[2]; else sums[e[1]] := e[2]; fi;
  od;
  for j in [1..Length(sums)] do
    if IsBound(sums[j]) and sums[j] <> 0 then
      if not first then AppendTo(OUT, ","); fi; first := false;
      AppendTo(OUT, "[", k, ",", j, ",", sums[j], "]");
    fi;
  od;
od;
AppendTo(OUT, "]");
od;
AppendTo(OUT, "}\n");
QUIT;
