\\ MW128 (PLAN 8.15): checks of the structure theorem for Selmer class c*t points on points with poles.
\\ Run from the repository root: read("gp/mw128_ct_polecheck.gp") in PARI/GP (or via cypari2).
\\ P1 = a height-32 class-c*t point (class 5 of results/mw128_ct32_reps.json); P = P1 + phi(R) for minimal R.
read("gp/mw128.gp");
ffi(n) = sum(i = 0, 11, bittest(n, i) * g^i) + 0*g;
phiP(P) = [[P[1][1]^2, P[1][2]^2], fadd([P[2][1]^2, P[2][2]^2], [F, 1])];
mkpt(c, G) = my(x = c*'t + G^2, y = ASsolve(x^3 + F)); [[x, 1 + 0*g], [y, 1 + 0*g]];
\\ first class from the height-32 run
cl = [1,1,2433,3054,1,4];
c = ffi(cl[1])^-4;
G0 = ffi(cl[1])*'t^16 + ffi(cl[2])*'t^8 + ffi(cl[3])*'t^4 + ffi(cl[4])*'t^2 + ffi(cl[5])*'t + ffi(cl[6]);
P1 = mkpt(c, G0); print("P1 on curve: ", oncurve(P1), "  ht ", ht(P1));
\\ sqrt of a rational function that is a square: sqrt coefficients, t^(2i) -> t^i
psq(p) = { my(v = Vec(p), d = poldegree(p, 't), r = 0); for (i = 0, d, my(a = polcoef(p, i, 't)); if (a != 0, if (i % 2, return(0)); r += fsqrt(a) * 't^(i/2))); r };
Q = vector(6, i, 0);
pts = [P0, aut_scale(P0, 7), aut_shift(P0, z^5), aut_E0(P0, z^1365, 1 + 0*g), aut_shift(aut_scale(P0, 3), z^77)];
{
for (k = 1, #pts, R = phiP(pts[k]); P = add(P1, R); if (P === "O", next);
  x = P[1]; h = ht(P); N = x[1] + c*'t*x[2]; D = x[2];
  \\ x - c t = N/D must be a square: N and D squares
  sN = psq(N); sD = psq(D);
  if (sN === 0 || sD === 0, print(k, ": height ", h, "  x - ct NOT a square"); next);
  gg = fr(sN, sD);                         \\ g = sN / sD
  den = gg[2]; fa = factor(den);
  mult = vecmax(fa[, 2]); npol = poldegree(den, 't);
  \\ residue of g at each root of den, over the splitting field: check g * den' / num ... use: for simple poles, residue = num/den' at root
  ok = 1; dd = deriv(den, 't); for (i = 1, #fa~, my(p = fa[i, 1], rem = lift(Mod(gg[1], p) / Mod(dd, p))); if (rem != c^-1 + 0*'t, ok = 0));
  print(k, ": height ", h, "  poles of g: ", npol, " (max multiplicity ", mult, ")  32 + 2n = ", 32 + 2*npol, "  all residues = 1/c: ", ok,
        "  poly part additive+const: ", my(q = gg[1] \ gg[2], s = 1); for (i = 0, poldegree(q, 't), if (polcoef(q, i, 't) != 0 && i != 0 && i != 1 && i != 2 && i != 4 && i != 8 && i != 16, s = 0)); s));
}
{
R = phiP(pts[1]); P = add(P1, R); x = P[1]; N = x[1] + c*'t*x[2]; D = x[2];
gg = fr(psq(N), psq(D)); q = gg[1] \ gg[2];
print("deg q = ", poldegree(q, 't), "  support: ", select(i -> polcoef(q, i, 't) != 0, vector(poldegree(q, 't) + 1, i, i - 1)));
print("g16 of P1 vs q: ", polcoef(G0, 16, 't) == polcoef(q, 16, 't));
}
hasse2(D) = sum(k = 2, poldegree(D, 't), binomial(k, 2) * polcoef(D, k, 't) * 't^(k - 2));
{
for (k = 1, #pts, R = phiP(pts[k]); P = add(P1, R); x = P[1];
  gg = fr(psq(x[1] + c*'t*x[2]), psq(x[2])); D = gg[2] / pollead(gg[2]); p = gg[1] \ gg[2];
  Psi = p^8 + p^2 + c^4*'t^4 + c*'t + deriv(p, 't)^4 / c^4;
  print(k, ": n = ", poldegree(D, 't), "   D | (D^[2])^2 + c^2 Psi D'^2 : ", ((hasse2(D)^2 + c^2 * Psi * deriv(D, 't)^2) % D) == 0));
}
