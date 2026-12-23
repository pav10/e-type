"""Lattices with an automorphism: pairs (G, Z), G integral Gram matrix, Z integer matrix with Z^T G Z = G and
Phi_m(Z) = 0, i.e. Hermitian Z[zeta_m]-lattices given by their trace form.  Kneser neighbours at degree-one
primes  P = (p, zeta - r)  (p = 1 mod m, r of order m mod p) without ever writing down the Hermitian form:

    L1 = { y in L : phi(y) = 0 },   phi : L -> F_p  with  phi(Z y) = r phi(y)      (index p, L/L1 = O/P)
    N  = { z in (1/p) L : b(z, L1) in Z }                                         (N/L1 = O/P + O/conj(P))
    L' = L1 + (Z - r) N                                                           (the O/conj(P) part)

L' is again a Z[zeta_m]-lattice in the same genus (same determinant, even), [L : L1] = [L' : L1] = p.
For rank 2 over Z[zeta_m] there are p + 1 neighbours for each of the phi(m) primes above p."""
import random
from .core import pari, lll

def is_cyc(G, Z, m):
    n = len(G)
    return pari.mattranspose(Z) * G * Z == G and pari("(Z,m)->subst(polcyclo(m), 'x, Z) == 0")(Z, m)

def deg1_primes(m, bound):
    """[(p, r)]: p prime = 1 mod m, r an element of order m mod p."""
    out = []
    for p in range(m + 1, bound, m):
        if pari.isprime(p):
            g = int(pari.znprimroot(p).lift()); r0 = pow(g, (p - 1) // m, p)
            out += [(p, pow(r0, k, p)) for k in range(1, m) if pari.gcd(k, m) == 1]
    return out

_nb = pari("""(G, Z, p, r, c) -> {
  my(n = #G, K, phi, B1, N, B);
  K = matker(Mod(mattranspose(Z) - r, p));                 \\\\ functionals phi with phi Z = r phi
  phi = lift(K * Mod(c, p));
  if (phi == 0, return(0));
  B1 = matkerint(matconcat([mattranspose(phi), Mat(p)]));  \\\\ [y; k] with phi.y + p k = 0
  B1 = mathnf(matconcat([B1[1..n, ], p * matid(n)]));
  B1 = B1[, #B1 - n + 1 .. #B1];                           \\\\ basis of L1 in L-coordinates
  N = matkerint(matconcat([mattranspose(B1) * G, p * matid(n)]));
  N = N[1..n, ];                                           \\\\ u with B1^T G u = 0 mod p ; N = L1 + u/p
  B = mathnf(matconcat([p * B1, (Z - r) * N])) / p;
  B = B[, #B - n + 1 .. #B];
  [mattranspose(B) * G * B, B^-1 * Z * B];
}""")

def neighbour(G, Z, p, r, c=None, rng=random):
    """Neighbour of (G, Z) at P = (p, zeta - r) along the functional with coordinates c (a t_COL of the
    dimension of the r-eigenspace of Z^T mod p; random if None).  Returns (G', Z') LLL-reduced, or None."""
    if c is None:
        k = len(pari.matker(pari.Mod(pari.mattranspose(Z) - r, p)))
        c = pari.matrix(k, 1, [rng.randrange(p) for _ in range(k)])
    R = _nb(G, Z, p, r, c)
    if R == 0:
        return None
    return lll(R[0], R[1])
