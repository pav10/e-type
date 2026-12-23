\\ Elkies' Mordell-Weil lattice MW128 (Experimental Math. 10 (2001), arXiv:math/0011171):
\\   E : y^2 + y = x^3 + t^65 + a6   over K = k(t),  k = F_{2^12},  Tr_{k/F2}(a6) = 1,
\\   height h(x, y) = deg x (as a rational function in t), rank 128, even, disc 2^120, min 22.
\\ Points are pairs [x, y] of rational functions (t_POL / t_RFRAC with t_FFELT coefficients); 0 is the string "O".

g = ffgen(2^12, 'a);
z = ffprimroot(g);
qq = 64;
fsqrt(c) = c^(2^11);                       \\ square root in k
trk(c) = sum(m = 0, 11, c^(2^m));          \\ absolute trace k -> F_2 (as element of k)
\\ a6: any element of absolute trace 1
a6 = z; while (trk(a6) == 0, a6 *= z);
F = t^65 + a6;
\\ rational functions are pairs [N, D] (reduced; PARI's own t_RFRAC reduction fails over F_{2^k})
fr(N, D = 1) = { my(G = gcd(N, D)); if (type(G) != "t_POL" || poldegree(G, 't) <= 0, [N, D], [N \ G, D \ G]) };
fadd(r, s) = fr(r[1]*s[2] + s[1]*r[2], r[2]*s[2]);
fmul(r, s) = fr(r[1]*s[1], r[2]*s[2]);
fdiv(r, s) = fr(r[1]*s[2], r[2]*s[1]);
fsub(r, b) = [subst(r[1], 't, b), subst(r[2], 't, b)];                  \\ substitution t -> b (b linear)
fzero(r) = (r[1] == 0);
deg(r) = max(poldegree(r[1], 't), poldegree(r[2], 't));
ht(P) = if (P === "O", 0, deg(P[1]));

\\ solve y^2 + y = eta for y in k[t] (eta a polynomial); returns 0 if impossible
ASsolve(eta) =
{ my(y = 0*g, e = eta, D, c, r);
  while ((D = poldegree(e, 't)) > 0,
    if (D % 2, return(0));
    c = fsqrt(polcoef(e, D, 't));
    y += c*t^(D/2);
    e += c^2*t^D + c*t^(D/2));
  c = polcoef(e, 0, 't);
  r = factor('X^2 + 'X + c);
  if (poldegree(r[1, 1], 'X) != 1, return(0));
  y + polcoef(r[1, 1], 0, 'X) * 1;                          \\ root of X + r0 is r0 (char 2)
}
ONE = [1 + 0*g, 1 + 0*g];
oncurve(P) = (P === "O") || fzero(fadd(fadd(fmul(P[2], P[2]), P[2]), fadd(fmul(fmul(P[1], P[1]), P[1]), [F, 1])));
neg(P) = if (P === "O", P, [P[1], fadd(P[2], ONE)]);
add(P, Q) =
{ my(l, x3, d);
  if (P === "O", return(Q)); if (Q === "O", return(P));
  d = fadd(P[1], Q[1]);
  if (fzero(d),
    if (fzero(fadd(P[2], Q[2])), l = fmul(P[1], P[1]), return("O")),     \\ doubling: lambda = x^2
    l = fdiv(fadd(P[2], Q[2]), d));
  x3 = fadd(fadd(fmul(l, l), P[1]), Q[1]);
  [x3, fadd(fadd(fmul(l, fadd(P[1], x3)), P[2]), ONE)];
}
pair(P, Q) = (ht(add(P, Q)) - ht(P) - ht(Q)) / 2;

\\ automorphisms (Elkies: 48 n (q^3 + q^2) of them; we use the generating families)
\\  t -> zeta t, zeta^65 = 1
aut_scale(P, e) = { my(c = z^(63*e)); [fsub(P[1], c*t), fsub(P[2], c*t)] };
\\  t -> t + b, y -> y + g_b(t),  g_b^2 + g_b = b t^64 + b^64 t + b^65
gshift(b) = { my(G = sum(m = 1, 6, b^(2^(12 - m)) * t^(64 / 2^m)), c0 = polcoef(ASsolve(b^65 + 0*t), 0, 't)); G + c0 };
aut_shift(P, b) = { my(G = gshift(b)); [fsub(P[1], t + b), fadd(fsub(P[2], t + b), [G, 1])] };
\\  automorphisms of E0: x -> w x + s ..., realised as x -> u^2 x + s, y -> y + u s^2 x + r  (u^3 = 1, s^4 = s, r^2 + r = s^3)
aut_E0(P, u, s) =
{ my(rr = polcoef(ASsolve(s^3 + 0*g), 0, 't));
  [fadd(fmul([u^2, 1], P[1]), [s + 0*g, 1]), fadd(fadd(P[2], fmul([s^2*u^2, 1], P[1])), [rr + 0*g, 1])];
}

\\ Elkies' minimal point with a 24-element stabiliser (comment in arXiv:math/0011171), A a primitive 5th root of unity
w5 = z^(4095/5);
X0(A) = t^22+t^21+(A^8+1)*t^20+t^19+(A^8+A)*t^18+A*t^17+(A^3+A^2+A)*t^16+t^14+t^13+(A^3+1)*t^12+t^11+(A^3+A+1)*t^10+(A+1)*t^9+(A^2+A)*t^8+(A^3+A^2+A)*t^6+(A^4+1)*t^5+(A+1)*t^4+A^4*t^3+t^2+(A^2+1)*t+(A^2+A);
P0x = X0(w5); P0 = [[P0x, 1 + 0*g], [ASsolve(P0x^3 + F), 1 + 0*g]];

\\ Galois automorphism: Frobenius c -> c^2 on the constants, (x, y) -> (x^s, y^s + a6)
\\ (valid since (y^s + a6)^2 + (y^s + a6) = x^s^3 + t^65 + a6^2 + a6^2 + a6 ... ; order 24 on M, s^12 = -1)
frobc(c) = if (type(c) == "t_POL", Pol(apply(e -> e^2, Vec(c)), 't), c^2);
frobr(r) = [frobc(r[1]), frobc(r[2])];
aut_gal(P) = if (P === "O", P, [frobr(P[1]), fadd(frobr(P[2]), [a6, 1])]);
