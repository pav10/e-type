# G-invariant sublattices of p-power index (Plesken's sublattice algorithm with the MeatAxe).
# Input: file defining DATA := rec(gens := [...], gram := ..., Z := ..., primes := [...], depth := d, out := "prefix")
# (row convention: a generator X maps the coordinate row v to v X).  For each prime p all lattices L with
# p^depth M <= L <= M, L not inside p M, are written as <out>_p<p>_<k>.json in the format of gap/glattice.g.
JsonMat := function(M) return ReplacedString(ReplacedString(String(M), " ", ""), "\n", ""); end;
n := Length(DATA.gram);
for p in DATA.primes do
  todo := [IdentityMat(n)]; seen := [IdentityMat(n)]; count := 0;
  while Length(todo) > 0 and Length(seen) < DATA.maxlat do
    B := Remove(todo, 1); Bi := B^-1;
    mats := List(DATA.gens, X -> B * X * Bi);
    module := GModuleByMats(List(mats, X -> X * One(GF(p))), GF(p));
    for sub in MTX.BasesMaximalSubmodules(module) do
      if Length(sub) = 0 then continue; fi;
      C := Concatenation(List(sub, r -> List(r, IntFFE)) * B, p * B);
      C := HermiteNormalFormIntegerMat(C){[1..n]};
      if ForAll(Flat(C), x -> x mod p = 0) then continue; fi;            # inside p M: a multiple of a known lattice
      if not ForAll(Flat(p^DATA.depth * C^-1), IsInt) then continue; fi;  # must contain p^depth M
      if not C in seen then Add(seen, C); Add(todo, C); fi;
    od;
  od;
  Print("# p = ", p, ": ", Length(seen) - 1, " proper sublattices (depth ", DATA.depth, ")", "\n");
  for k in [2..Length(seen)] do
    C := seen[k]; Ci := C^-1;
    PrintTo(Concatenation(DATA.out, "_p", String(p), "_", String(k - 1), ".json"), "{\"rank\":", n, ",\"index_exponent\":", LogInt(DeterminantMat(C), p),
      ",\"gram\":", JsonMat(C * DATA.gram * TransposedMat(C)), ",\"gens\":", JsonMat(List(DATA.gens, X -> C * X * Ci)), ",\"Z\":", JsonMat(C * DATA.Z * Ci), "}\n");
  od;
od;
QUIT;
