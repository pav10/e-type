# Route A, A5b: the mod-5 submodule condition.
# L extremal 5-modular (det 5^32, 5 L^# < L) and G <= Aut(L): 5L^# < L < L^#, [L^#:L] = 5^32, so L/5L^# is a G-submodule of
# dimension 32 of L^#/5L^#, the reduction mod 5 of a G-lattice in V.  Hence the 5-modular Brauer character of chi is
# beta + beta' with beta a sum of irreducible Brauer characters (over F_5-bar, with multiplicities) of degree 32.
# (If 5 does not divide |G| the Brauer characters are the ordinary ones.)  Output: M5|idx|table|ok|reason
Has32 := function(degs, mults)
  local reach, i, k, new;
  reach := [0];
  for i in [1..Length(degs)] do
    new := ShallowCopy(reach);
    for k in [1..mults[i]] do Append(new, List(reach, r -> r + k * degs[i])); od;
    reach := Set(Filtered(new, r -> r <= 32));
  od;
  return 32 in reach;
end;

Mod5Test := function(t, chi)
  local bt, dec, irr, mult, bm, degs, i;
  irr := Irr(t);
  mult := List(irr, x -> ScalarProduct(t, x, chi));
  if Size(t) mod 5 <> 0 then
    return [Has32(List(irr, x -> x[1]), mult), "5 does not divide |G|"];
  fi;
  bt := t mod 5;
  if bt = fail then return [true, "no 5-modular table"]; fi;
  dec := DecompositionMatrix(bt);
  bm := mult * dec;                                   # multiplicities of the Brauer irreducibles in chi mod 5
  degs := List(Irr(bt), x -> x[1]);
  return [Has32(degs, bm), Concatenation("Brauer degrees ", String(List(Filtered([1..Length(bm)], i -> bm[i] > 0), i -> [degs[i], bm[i]])))];
end;

# Theorem Q.  Q = L/5L^# and D = L^#/L carry nondegenerate symmetric G-invariant forms (b mod 5, 5b mod 5), dim 32 each.
# Over F_5-bar (p odd) a module with such a form has composition factors  (+type irreducibles) + U + U^*  (U maximal
# isotropic; U^perp/U anisotropic hence semisimple).  So in beta_Q and in beta_D every self-dual constituent of symplectic
# type (Brauer indicator -1) has even multiplicity and every non-self-dual one occurs as often as its dual.
# Returns [bool, info]; true = condition satisfiable (no kill).
QTest := function(t, chi)
  local bt, dec, irr, mult, bm, degs, ind, dual, frob, n, i, q, ok, rec_, found, B;
  irr := Irr(t); mult := List(irr, x -> ScalarProduct(t, x, chi));
  # (Frobenius) Q is an F_5-module: its Brauer character is invariant under x -> x^5 (GaloisCyc(., 5) on Brauer characters)
  if Size(t) mod 5 <> 0 then
    bm := mult; degs := List(irr, x -> x[1]); ind := Indicator(t, 2);
    dual := List(irr, x -> Position(irr, ComplexConjugate(x)));
    frob := List(irr, x -> Position(irr, GaloisCyc(x, 5)));
  else
    bt := t mod 5;
    if bt = fail then return [true, "no 5-modular table"]; fi;
    dec := DecompositionMatrix(bt); bm := mult * dec; B := Irr(bt);
    degs := List(B, x -> x[1]); ind := Indicator(bt, 2);
    dual := List(B, x -> Position(B, ComplexConjugate(x)));
    frob := List(B, x -> Position(B, GaloisCyc(x, 5)));
  fi;
  n := Length(bm); q := List([1..n], i -> 0); found := false;
  ok := function(v)
    return ForAll([1..n], i -> (ind[i] <> -1 or v[i] mod 2 = 0) and (dual[i] = i or v[i] = v[dual[i]]) and v[i] = v[frob[i]]);
  end;
  rec_ := function(i, rem)
    local k;
    if found then return; fi;
    if i > n then
      if rem = 0 and ok(q) and ok(bm - q) then found := true; fi;
      return;
    fi;
    for k in [0..Minimum(bm[i], QuoInt(rem, degs[i]))] do q[i] := k; rec_(i + 1, rem - k * degs[i]); od;
    q[i] := 0;
  end;
  rec_(1, 32);
  return [found, String(List(Filtered([1..n], i -> bm[i] > 0), i -> [degs[i], bm[i], ind[i]]))];
end;

# Theorem Q applied to a group H mapping to G (subgroup, or a direct product mapping onto a central product in G).
# tH: table of H with 5-modular table; maps: list of class maps H -> G (all candidates); kill only if QTest fails for all.
QAll := function(tH, t, chi, maps)
  local f, r, res;
  if maps = [] then return [true, "no class map"]; fi;
  res := [];
  for f in maps do
    r := QTest(tH, ClassFunction(tH, chi{f}));
    if r[1] then return [true, Concatenation("passes for a map: ", r[2])]; fi;
    Add(res, r[2]);
  od;
  return [false, Concatenation("fails for all ", String(Length(maps)), " maps; ", res[1])];
end;

# maps from a direct product D = T1 x ... onto the central product (factor by the diagonal centre) and into G
CPMaps := function(names, t)
  local tabs, D, zs, z, cp, fac, fus;
  tabs := List(names, CharacterTable);
  D := Iterated(tabs, CharacterTableDirectProduct);
  return D;
end;

# Theorem Q+ (type).  The genus forces Q = L/5L^# and D = L^#/L to be quadratic spaces of plus type over F_5 (computed on
# the genus member 8 x (A4 + 5 A4^-1): disc 1).  For a 5-regular g with neither eigenvalue 1 nor -1 on a module M
# (Brauer character beta), M is the orthogonal sum over <5>-orbits O of eigenvalues; an orbit closed under inversion
# ("unitary") contributes type (-1)^{mult}, the others are hyperbolic.  So prod over unitary orbits (-1)^{mult} = +1.
TypeSign := function(beta, pm, r)
  # beta: values on the classes of g^j, j = 0..r-1 (list of length r); returns 0 (undetermined) or +-1
  local mult, a, m, seen, orb, k, sign, x;
  mult := List([0..r-1], a -> Sum([0..r-1], j -> beta[j+1] * E(r)^(-a*j)) / r);
  if mult[1] <> 0 or (r mod 2 = 0 and mult[r/2+1] <> 0) then return 0; fi;
  sign := 1; seen := [];
  for a in [1..r-1] do
    if a in seen or mult[a+1] = 0 then continue; fi;
    m := r / Gcd(a, r); if m <= 2 then continue; fi;
    orb := Set([0..OrderMod(5, m)-1], k -> (a * 5^k) mod r);
    UniteSet(seen, orb);
    if (r - a) mod r in orb then sign := sign * (-1)^mult[a+1]; else UniteSet(seen, Set(orb, x -> (r - x) mod r)); fi;
  od;
  return sign;
end;

TypeOK := function(tb, vals)
  # tb: ordinary (5' group) or 5-modular table, vals: Brauer character values on its classes
  local c, r, beta;
  for c in [2..NrConjugacyClasses(tb)] do
    r := OrdersClassRepresentatives(tb)[c];
    beta := List([0..r-1], j -> vals[PowerMap(tb, j)[c]]);
    if TypeSign(beta, 0, r) = -1 then return false; fi;
  od;
  return true;
end;

QTestPlus := function(t, chi)
  local bt, dec, irr, mult, bm, degs, ind, dual, frob, n, q, ok, rec_, found, B, tb, val, cand;
  irr := Irr(t); mult := List(irr, x -> ScalarProduct(t, x, chi));
  if Size(t) mod 5 <> 0 then tb := t; B := irr; bm := mult;
  else bt := t mod 5; if bt = fail then return [true, "no 5-modular table"]; fi;
    tb := bt; B := Irr(bt); bm := mult * DecompositionMatrix(bt); fi;
  degs := List(B, x -> x[1]); ind := Indicator(tb, 2);
  dual := List(B, x -> Position(B, ComplexConjugate(x))); frob := List(B, x -> Position(B, GaloisCyc(x, 5)));
  n := Length(bm); q := List([1..n], i -> 0); found := false; cand := 0;
  ok := v -> ForAll([1..n], i -> (ind[i] <> -1 or v[i] mod 2 = 0) and (dual[i] = i or v[i] = v[dual[i]]) and v[i] = v[frob[i]]);
  val := v -> Sum([1..n], i -> v[i] * ValuesOfClassFunction(B[i]));
  rec_ := function(i, rem)
    local k;
    if found then return; fi;
    if i > n then
      if rem = 0 and ok(q) and ok(bm - q) then
        cand := cand + 1;
        if TypeOK(tb, val(q)) and TypeOK(tb, val(bm - q)) then found := true; fi;
      fi;
      return;
    fi;
    for k in [0..Minimum(bm[i], QuoInt(rem, degs[i]))] do q[i] := k; rec_(i + 1, rem - k * degs[i]); od;
    q[i] := 0;
  end;
  rec_(1, 32);
  return [found, Concatenation(String(cand), " form-admissible candidates")];
end;
