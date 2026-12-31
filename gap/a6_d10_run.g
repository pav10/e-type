# Route A, A6: lattice-graph bound for the 30 (D10x2.(A5xA5).2).2 survivors.
# G = index-2 part of (5:4 on Q(zeta5)) x (W(H4).<Galois twist> on the icosians), order 288000, checked = library table.
# Modules from R4, R8, index-120 coset modules and products of already-built constituents (LGModuleMat).
# Then: gzip routeA/a6_d10_lattices.jsonl; python3 -I scripts/a6_lattice_graph.py --d10
LoadPackage("ctbllib");
r5 := Sqrt(5); phi := (1 + r5) / 2;
qm := function(x, y)  # quaternion product, x = [a,b,c,d] = a + b i + c j + d k
  return [x[1]*y[1]-x[2]*y[2]-x[3]*y[3]-x[4]*y[4], x[1]*y[2]+x[2]*y[1]+x[3]*y[4]-x[4]*y[3],
          x[1]*y[3]-x[2]*y[4]+x[3]*y[1]+x[4]*y[2], x[1]*y[4]+x[2]*y[3]-x[3]*y[2]+x[4]*y[1]];
end;
qc := x -> [x[1], -x[2], -x[3], -x[4]];
sg := x -> List(x, y -> GaloisCyc(y, 2));
# Q-basis of Q(sqrt5)^4: e_i and sqrt5 e_i ; coordinates of x
toQ := x -> Concatenation(List(x, y -> (y + GaloisCyc(y, 2)) / 2), List(x, y -> (y - GaloisCyc(y, 2)) / (2 * r5)));
fromQ := v -> List([1..4], i -> v[i] + r5 * v[i+4]);
basis := IdentityMat(8);
mat := f -> List(basis, b -> toQ(f(fromQ(b))));
s := [1/2, 1/2, 1/2, 1/2]; t := [0, phi/2, (phi-1)/2, 1/2];
gensW := [mat(x -> qm(s, x)), mat(x -> qm(t, x)), mat(x -> qm(x, s)), mat(x -> qm(x, t)), mat(qc)];
sig := mat(sg);
WH4 := Group(gensW); Print("|W(H4)| = ", Size(WH4), "\n");
# D10 and 5:4 on Q(zeta5) = Q^4 (basis 1, z, z^2, z^3; z^4 = -1-z-z^2-z^3)
z := E(5); zb := [1, z, z^2, z^3];
co := function(x) local M; M := List(zb, b -> List([0..3], k -> 0)); return SolutionMat(List([0..3], k -> CoeffsCyc(z^k, 5)), CoeffsCyc(x, 5)); end;
zm := f -> List(zb, b -> co(f(b)));
mz := zm(x -> z * x); cj := zm(x -> GaloisCyc(x, -1)); g2 := zm(x -> GaloisCyc(x, 2));
blk := function(A, B) local M; M := NullMat(12, 12); M{[1..4]}{[1..4]} := A; M{[5..12]}{[5..12]} := B; return M; end;
I4 := IdentityMat(4); I8 := IdentityMat(8);
tL := CharacterTable("(D10x2.(A5xA5).2).2"); Print("library order ", Size(tL), "\n");
tau := sig * mat(x -> [x[1], x[2], x[4], x[3]]);
G := Group(Concatenation([blk(mz, I8), blk(cj, I8)], List(gensW, g -> blk(I4, g)), [blk(g2, tau)]));
iso := IsomorphismPermGroup(G); P := Image(iso); Print("perm degree ", NrMovedPoints(P), "\n");
tP := CharacterTable(P); tr := TransformingPermutationsCharacterTables(tP, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
Read("/home/user/e-type/gap/a6_lattice_graph.g");
ccP := ConjugacyClasses(tP);
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_d10chars.g");
rlin := [1, 2, 3, 4];
lamv := l -> LibOnG(l);
R4 := g -> g{[1..4]}{[1..4]}; R8 := g -> g{[5..12]}{[5..12]};
chr := f -> ClassFunction(tP, List(ccP, c -> TraceMat(f(PreImagesRepresentative(iso, Representative(c))))));
base := [["R4", R4, chr(R4)], ["R8", R8, chr(R8)]];
MakeRamb := function(fs, tw)
  return function(g) local M, f; M := [[1]]; for f in fs do M := KroneckerProduct(M, f(g)); od;
           return tw[PositionProperty(ccP, c -> Image(iso, g) in c)] * M; end;
end;
MakePM := function(hom) return g -> PermutationMat(Image(hom, Image(iso, g)), 120); end;
# coset modules of index 120
mx := MaximalSubgroupClassReps(P);
for K in mx do if Index(P, K) <= 600 then for K2 in MaximalSubgroupClassReps(K) do if Index(P, K2) = 120 then
  hom := FactorCosetAction(P, K2);
  pm := MakePM(hom);
  if ForAny([69, 70], k -> ScalarProduct(tP, ClassFunction(tP, LibOnG(k)), PermutationCharacter(P, K2)) = 1) then
    Add(base, [Concatenation("perm120_", String(Length(base))), pm, PermutationCharacter(P, K2)]); fi;
fi; od; fi; od;
Print("base reps: ", List(base, b -> [b[1], b[3][1]]), "\n");
need := Set(Concatenation(List(D10C, x -> x[2])));
mods := rec();
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_d10_lattices.jsonl", false); SetPrintFormattingStatus(OS, false);
progress := true;
while progress do
  progress := false;
  for k in need do
    if IsBound(mods.(String(k))) then continue; fi;
    psi := ClassFunction(tP, LibOnG(k)); md := fail;
    combos := Concatenation(List(base, a -> [a]), Concatenation(List([1..Length(base)], i -> List([i..Length(base)], j -> [base[i], base[j]]))));
    combos := Filtered(combos, c -> Product(List(c, x -> x[3][1])) <= 130);
    for cmb in combos do
      if md <> fail then break; fi;
      ch := Product(List(cmb, x -> x[3]));
      for l in rlin do
        if md <> fail then break; fi;
        if ScalarProduct(tP, psi, ch * ClassFunction(tP, lamv(l))) = 1 then
          md := LGModuleMat(G, iso, P, ccP, LibOnG(k), List(cmb, x -> x[2]), lamv(l));
          if md <> fail then
            Print(k, " (deg ", psi[1], ") from ", List(cmb, x -> x[1]), " twist ", l, "\n");
            Ramb := MakeRamb(List(cmb, x -> x[2]), lamv(l));
          fi;
        fi;
      od;
    od;
    if md = fail then continue; fi;
    mods.(String(k)) := md; progress := true;
    Add(base, [Concatenation("irr", String(k)), LGModRep(md, Ramb), psi]);
    locs := List([2, 3, 5], p -> PleskenLocal(md.mats, p));
    globs := GlobalLattices(locs);
    Print("   local counts ", List(locs, Length), " -> ", Length(globs), " lattices\n");
    LGExport3(OS, Concatenation("d10_", String(k)), md, globs, [2, 3, 5], [0, 1]);
  od;
od;
CloseStream(OS);
Print("missing: ", Filtered(need, k -> not IsBound(mods.(String(k)))), "\n");
Read("/home/user/e-type/gap/a3_cexp.g");
OC := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_d10_c.txt", false); SetPrintFormattingStatus(OC, false);
for x in D10C do Dd := GlueSetup(tL, x[2]);
  AppendTo(OC, x[1], "|", x[2], "|", List([1..Length(x[2])], i -> GlueExpS(Dd, List([1..Length(x[2])], j -> j = i))), "|", List(x[2], k -> Irr(tL)[k][1]), "|", x[3], "\n"); od;
CloseStream(OC);
QUIT;
