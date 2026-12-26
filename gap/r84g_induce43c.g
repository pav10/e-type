# (r84g) copy of gap/r80g_induce41c.g for SL2(43): monomial representation Ind_{C22}^{SL2(43)} lambda of degree 3612,
# C22 = <r^2>, r of order 44 generating the non-split torus, lambda(r^2) = -1 (kernel K = <r^4> of order 11; lambda(-1) =
# lambda(r^22) = -1, so the module is faithful).  It contains the faithful rational cuspidal character theta_11 (degree 42,
# theta_11(r^k) = -2 cos(pi k / 2), indicator -1) exactly twice (= its Schur index), and the class sum of r^2 (1806 elements)
# acts on it by 1806 * 2 / 42 = 86, on every other constituent by a different scalar.
# Basis f_i = delta(c_i) - delta(c_i tau), tau = left multiplication by r^2 on the cosets of K.
# Output (OUT): gens := two generators as lists [[j, e], ...] (f_i -> e f_j); csum2 := class sum of r^2 as triples [i, j, value].
Read("/home/user/e-type/gap/glattice2.g");
G := PermRep(SL(2, 43));;
Assert(0, Size(G) = 79464);
r := First(G, x -> Order(x) = 44);;
D := Subgroup(G, [r^2]);;
K := Subgroup(D, [r^4]);;
Assert(0, Size(K) = 11 and IsNormal(D, K));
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
for pw in [2] do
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
