# 4612: all submodules of Nbar^2, Nbar = N_50/2N_50 (generators from a6_iso_4612_layers.py via g2.g).
Read("/tmp/claude-0/s/163932664219/scratchpad/a8/g2.g");
F := GF(2); M := GModuleByMats(List(G2, m -> m * One(F)), F);
Print("End dim ", Length(MTX.BasisModuleEndomorphisms(M)), "\n");
M2 := GModuleByMats(List(G2, m -> DirectSumMat(m, m) * One(F)), F);
subs := MTX.BasesSubmodules(M2);
Print("submodules of Nbar^2: ", Length(subs), "\n");
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_iso_4612_n2subs.txt", false); SetPrintFormattingStatus(OS, false);
for S in subs do AppendTo(OS, List(S, v -> List(v, IntFFE)), "\n"); od; CloseStream(OS);
QUIT;
