LoadPackage("ctbllib"); Read("/home/user/e-type/research/rank84-rank96/routeA/a7_group_a5x3.g");
G := Group(GGENS); tL := CharacterTable("2^(4+6):(A5x3):2"); tG := CharacterTable(G);
trn := TransformingPermutationsCharacterTables(tG, tL); ccG := ConjugacyClasses(tG);
ccL := List([1..NrConjugacyClasses(tL)], i -> ccG[i^(trn.columns^-1)]);
MM0 := []; for l in SplitString(StringFile("/home/user/e-type/research/rank84-rank96/routeA/a7_86/mats_a5x3.txt"), "\n") do
  if l <> "" then p := Position(l, '|'); MM0[Int(l{[1..p-1]})] := EvalString(l{[p+1..Length(l)]}); fi; od;
MM := MM0;
K := NormalClosure(G, Group(Concatenation([One(G)], List(ClassPositionsOfKernel(Irr(tL)[3]), i -> Representative(ccL[i])))));
Print("|K| = ", Size(K), "\n");
hom0 := GroupHomomorphismByImagesNC(G, Group(List(MM0[29], Inverse)), GGENS, List(MM0[29], Inverse));
K := First(MaximalSubgroupClassReps(K), U -> Size(U) = 10240); Print("using |U| = ", Size(K), "\n");
KG := SmallGeneratingSet(K); tK := CharacterTable(K); ccK := ConjugacyClasses(tK); irrK := Irr(tK);
elts := []; cls := [];
for i in [1..Length(ccK)] do for g in AsList(ccK[i]) do Add(elts, g); Add(cls, i); od; od;
SortParallel(elts, cls);
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a7_86/mats_a5x3U10240.txt", false); SetPrintFormattingStatus(OS, false);
AppendTo(OS, 1, "|", List(KG, g -> [[1]]), "\n");
for W in [29, 30, 31, 32] do
  hom := GroupHomomorphismByImagesNC(G, Group(List(MM[W], Inverse)), GGENS, List(MM[W], Inverse));   # LGModule matrices form an anti-homomorphism
  KM := List(KG, g -> Image(hom, g));
  # character of W restricted to K
  chi := List([1..Length(ccK)], i -> TraceMat(Image(hom, Representative(ccK[i]))));
  chi := ClassFunction(tK, chi);
  cons := Filtered([1..Length(irrK)], j -> ScalarProduct(chi, irrK[j]) <> 0);
  orbs := Set(List(cons, j -> Set(List(PrimeResidues(Conductor(irrK[j])), e -> Position(irrK, GaloisCyc(irrK[j], e))))));
  Print("chi", W, "|K: ", List(orbs, o -> [List(o, j -> irrK[j][1]), ScalarProduct(chi, irrK[o[1]])]), "\n");
  for o in orbs do
    psi := Sum(o, j -> irrK[j]);
    # BFS over K: w = sum_g psi(g^-1) v m_g for v = e_1, e_2 ... until nonzero
    for st in [1..60] do
      v := List([1..60], x -> 0); v[st] := 1;
      seen := [One(K)]; vecs := [v]; w := psi[cls[PositionSorted(elts, One(K))]] * v; k := 1;
      dict := NewDictionary(One(K), true); AddDictionary(dict, One(K), 1);
      while k <= Length(seen) do
        for s in [1..Length(KG)] do
          g := seen[k] * KG[s];
          if LookupDictionary(dict, g) = fail then
            Add(seen, g); Add(vecs, vecs[k] * KM[s]); AddDictionary(dict, g, Length(seen));
            w := w + psi[cls[PositionSorted(elts, g^-1)]] * vecs[Length(vecs)];
          fi;
        od;
        k := k + 1;
      od;
      if not IsZero(w) then break; fi;
    od;
    w := w / Gcd(w);
    B := HermiteNormalFormIntegerMat([w]);
    repeat rows := ShallowCopy(B); for r in B do for m in KM do Add(rows, r * m); od; od;
      new := Filtered(HermiteNormalFormIntegerMat(rows), x -> not IsZero(x)); fin := new = B; B := new; until fin;
    mats := List(KM, m -> List(B, r -> SolutionMat(B, r * m)));
    Print("  piece dim ", Length(B), "\n");
    AppendTo(OS, 1000 * W + o[1], "|", mats, "\n");
  od;
od;
QUIT;
