\\ Mass of genera of positive definite Hermitian lattices of rank n over E = Q(zeta_f) (f prime or 3, 4),
\\ F = maximal real subfield, d = [F:Q]:
\\     Mass = 2^(1 - n d) * prod_{j=1..n} |L_F(1 - j, chi^j)| * prod_v lambda_v
\\ (Gan-Hanke-Yu), chi = character of E/F:  L_F(s, 1) = prod over even Dirichlet characters mod f,
\\ L_F(s, chi) = prod over odd ones, and L(1 - k, psi) = -B_{k,psi}/k  exactly.
\\ lambda_v = 1 for the genus of lattices whose TRACE lattice is unimodular (n even; at the ramified prime the
\\ residual form is alternating), lambda_q(2,2) = (q^2 - q + 1)(q^2 + 1) at an inert prime of F of norm q where
\\ the Jordan type is (unimodular rank 2) + (p-modular rank 2)   [index of parahorics U_4(q) / U_2(q)^2].

\\ prod over Dirichlet characters psi mod f (f prime) of parity e (0 even, 1 odd) of L(1-k, psi), exact rational
Lprod(f, k, e) =
{ my(g = znprimroot(f), m = f - 1, T = polcyclo(m, 'z), r = 1, B);
  forstep (a = e, m - 1, 2,                \\ psi(g^i) = z^(a i)
    if (a == 0,
      r *= -bernfrac(k)/k,                 \\ trivial character: zeta(1-k), no Euler factor removed
      B = sum(i = 0, m - 1, Mod('z, T)^(a*i) * subst(bernpol(k), 'x, lift(g^i)/f)) * f^(k-1);
      r *= -B/k));
  my(v = lift(r)); if (poldegree(v) > 0, error("not rational")); polcoeff(v, 0);
}
mass_unimodular_trace(f, n) =
{ my(d = (f - 1)/2);
  2^(1 - n*d) * abs(prod(j = 1, n, Lprod(f, j, j % 2)));
}
lam22(q) = (q^2 - q + 1)*(q^2 + 1);

{
\\ ---- validation over the Eisenstein integers (f = 3)
print("E8 over Z[w]      : mass = ", mass_unimodular_trace(3, 4), "   expected 1/155520 = 1/|G_32|");
print("D4+D4 over Z[w]   : mass = ", mass_unimodular_trace(3, 4)*lam22(2), "   expected 1/(2*72^2) = 1/10368");
print("E8 over Z[zeta_5] : mass = ", mass_unimodular_trace(5, 2), "   expected 1/600  (rank 2, group 5 x SL2(5))");
\\ ---- the target: rank 4 over Q(zeta_17), trace lattice of rank 64, det 5^32 (5 is inert in Q(zeta_17), q = 5^8)
my(M0 = mass_unimodular_trace(17, 4), M = M0*lam22(5^8));
print("rank 4 over Z[zeta_17], unimodular trace lattice (rank 64): mass = ", M0, " ~ ", M0*1.);
print("rank 4 over Z[zeta_17], trace lattice of det 5^32         : mass ~ ", M*1.);
print("  => at least ", 34*M*1., " classes (every Aut contains the 34 roots of unity)");
}

\\ Numerical variant for any cyclotomic field Q(zeta_m): base mass (all lambda_v = 1) of rank n.
Lprod_num(m, k, e) =
{ my(G = znstar(m, 1), r = 1., c);
  forvec (v = vector(#G.cyc, i, [0, G.cyc[i] - 1]),
    c = v;                                  \\ t_VEC: character given on the SNF generators G.gen
    if (zncharisodd(G, c) == e, r *= lfun(znchartoprimitive(G, c), 1 - k)));   \\ primitive character: no Euler factors missing
  abs(r);
}
mass_base(m, n) = 2.^(1 - n*eulerphi(m)/2) * prod(j = 1, n, Lprod_num(m, j, j % 2));
{
print("numerical check: ", mass_base(3, 4)*155520, " ", mass_base(5, 2)*600, " ", mass_base(17, 4)/(310093333335014400554021/751689), "  (all should be 1)");
print("base masses (lambda = 1) for trace rank 64; order of 5 mod m in brackets:");
foreach ([[17, 4], [32, 4], [40, 4], [48, 4], [60, 4], [51, 2], [64, 2], [68, 2], [80, 2], [96, 2], [120, 2]], t,
  print("  Q(zeta_", t[1], "), rank ", t[2], " [", if (gcd(t[1], 5) == 1, znorder(Mod(5, t[1])), "5 ramified"), "]: ", mass_base(t[1], t[2])));
}
