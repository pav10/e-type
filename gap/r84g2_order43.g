# r84g2: character facts used in results/r84g2_order43.md (Theorem A, step 6).
# For Q = L2(43) and Q = SL2(43): list every multiset of rational irreducible characters of total
# degree 42 (rational irreducible = m * Galois orbit sum, m in the range allowed by indicator and
# the cyclic-subgroup gcd, as in gap/r84g_deg84.g) on which an element of order 43 has no fixed vector;
# for SL2(43) only characters with -1 acting as -1 (faithful) are allowed.
LoadPackage("ctbllib");
RUN := function(nm, t)
  local irr, os, ind, done, items, z, i, c, orb, g, cy, lo, m, R, c43, it, sols, rec_;
  irr := Irr(t); os := OrdersClassRepresentatives(t);
  ind := Indicator(t, 2); done := []; items := [];
  z := First([1..Length(os)], i -> os[i] = 2 and nm = "SL2(43)" and ForAll(irr, c -> c[i] = c[1] or c[i] = -c[1]));
  for i in [1..Length(irr)] do
    if i in done then continue; fi;
    c := irr[i];
    orb := Set(List(PrimeResidues(Conductor(c)), k -> Position(irr, GaloisCyc(c, k))));
    UniteSet(done, orb);
    g := 0;
    for cy in [1..Length(os)] do g := Gcd(g, Sum([1..os[cy]], k -> c[PowerMap(t, k, cy)])/os[cy]); od;
    lo := 1; if ind[i] = -1 then lo := 2; fi;
    for m in Filtered(DivisorsInt(g), m -> m mod lo = 0) do
      R := m * Sum(orb, j -> irr[j]);
      if R[1] <= 42 then Add(items, [i, m, R]); fi;
    od;
  od;
  c43 := Filtered([1..Length(os)], i -> os[i] = 43);
  Print(nm, ": rational irreducibles of degree <= 42 (orbit rep, m, degree, fixed dims of order-43 classes",
        ", value at central involution):\n");
  for it in items do
    Print("   ", it[1], " m=", it[2], " deg ", it[3][1], " fix43 ",
          List(c43, i -> (it[3][1] + 42*it[3][i])/43),
          " central ", List(Filtered([z], x -> x <> fail), x -> it[3][x]), "\n");
  od;
  # all multisets of total degree 42 with no order-43 fixed vector (and faithful centre for 2.L2(43))
  sols := [];
  rec_ := function(k, rem, cur)
    local j;
    if rem = 0 then Add(sols, ShallowCopy(cur)); return; fi;
    for j in [k..Length(items)] do
      if items[j][3][1] <= rem then Add(cur, j); rec_(j, rem - items[j][3][1], cur); Remove(cur); fi;
    od;
  end;
  rec_(1, 42, []);
  sols := Filtered(sols, s -> ForAll(c43, i -> Sum(s, j -> items[j][3][1] + 42*items[j][3][i]) = 0)
                          and (z = fail or ForAll(s, j -> items[j][3][z] = -items[j][3][1])));
  Print(nm, ": admissible degree-42 sums: ", List(sols, s -> List(s, j -> [items[j][1], items[j][2]])), "\n");
end;
RUN("L2(43)", CharacterTable("L2(43)"));
RUN("SL2(43)", CharacterTable("SL", 2, 43));
QUIT;
