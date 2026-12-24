# containment up to conjugacy between the subgroup classes (to pick the maximal feasible pairs)
Read("/home/user/e-type/gap/g72sub_lib.g");
Cont := function(G) local cl, n, M, i, j, els;
  cl := ConjugacyClassesSubgroups(G); n := Length(cl); M := List([1 .. n], i -> List([1 .. n], j -> 0));
  for i in [1 .. n] do els := AsList(cl[i]);
    for j in [1 .. n] do
      if Size(Representative(cl[j])) mod Size(els[1]) = 0 and ForAny(els, x -> IsSubgroup(Representative(cl[j]), x)) then M[i][j] := 1; fi;
    od; od;
  return M; end;
PrintTo("/tmp/claude-0/s/163932664219/scratchpad/agentG/contain.json", "{\"L7\": ", Cont(L7), ", \"S25\": ", Cont(PL.P), "}\n");
