# Finite bounds with a cyclotomic centralizer and an order-three normalizer

Suppose the rank-84 target has a fixed-point-free \(x\) of order 43, an
element of order \(f=3\) or \(4\) commuting with \(x\), and an element \(t\)
of order three conjugating \(x\) faithfully. See groups.md for the conditions
under which these actions arise. The bounds here count ideal models before
minimum testing.

The centralizer acts on a line over \(E=\mathbf Q(\zeta_{43f})\). The
conjugation by \(t\) fixes the order-\(f\) element and induces the order-three
Galois automorphism \(\sigma\) on \(E\). Write \(S=E^{\langle\sigma\rangle}\),
of degree 28. Hilbert 90 puts \(t\) in the form \(\sigma\) on that line.
The lattice is a \(\sigma\)-stable fractional ideal \(I\) with trace
coefficient \(\alpha\) totally positive in \(S^+\).

Only the primes over 43 ramify in \(E/S\), and each has relative ramification
index three. Consequently \(I=J O_E\prod P^{a_P}\), where \(J\) is a fractional
ideal of \(S\), the product is over primes above 43, and \(0\le a_P<3\).
The integral ideal \(D=\alpha I\overline I\,\mathfrak D_E\) has norm \(3^{42}\).
When \(f=3\) there is one prime above 3, of residue degree 42. When \(f=4\)
there are two primes above 3, each of residue degree 42. Thus \(D\) has
respectively one or two possibilities.

At 43 the different exponent is 41. For \(f=3\) the two primes \(P,\bar P\)
are distinct, since 43 splits in \(\mathbf Q(\zeta_3)\), and their exponents
satisfy \(a_P+a_{\bar P}\equiv1\bmod 3\). For \(f=4\) there is one prime,
since 43 is inert in \(\mathbf Q(i)\), so \(2a_P\equiv1\bmod3\). The numbers
of residue choices are three and one.

For fixed \(D\) and residues, comparing two models shows that the norm of
\(J_2/J_1\) to \(S^+\) is principal. This follows by canceling the different
and the prescribed ramified factors, and using the injectivity of extension
on fractional ideals. The classes of \(J\) therefore lie in a coset of the
norm kernel, of size \(h^-(S)\). For the equality, the ordinary Hilbert
class field of \(S^+\) is totally real, hence disjoint from the CM extension
\(S/S^+\). Chebotarev gives a prime splitting in \(S\) in each ordinary ideal
class of \(S^+\), proving surjectivity of the norm.

For a fixed ideal class of \(J\), a change of coordinate in \(S^\times\)
fixes a representative ideal, leaving the possible coefficients \(\alpha\)
unique up to a totally positive unit. Squares of real units give equivalent
models. The signature rank is at least 13 in the degree-14 field \(S^+\).
To check this lower bound, use \(-1\) and take norms from \(E^+\) to \(S^+\)
of the real cyclotomic units

    zeta_d^((1-b)/2) (1-zeta_d^b)/(1-zeta_d)

for \(d=43\) and \(43f\), taking odd representatives \(b\).
At the embedding indexed by \(a\), the sign bit is \(\lfloor ab/d\rfloor\bmod2\)
with \(a\) represented in \(1,\ldots,d-1\). The norm adds these bits along
the order-three orbit. Binary row reduction gives rank 13. Dirichlet's
unit theorem bounds the number of positive unit square classes by two.

## Checking the class numbers

For both \(E\) and \(S\), the Hasse unit index is two. The quotient of
\(1-\zeta_{43f}\) by its conjugate is \(-\zeta_{43f}\), a nonsquare in the
roots of unity of \(E\). The norm to \(S\) of this quotient is also a
nonsquare among the roots of unity of \(S\). For \(f=3\) it is \(-1\)
in the group of order six. For \(f=4\) it is a primitive fourth root.

In the relative class number formula the odd characters trivial on the
small conductor contribute \(h^-(K)/86\) for \(E\), where
\(K=\mathbf Q(\zeta_{43})\). They contribute \(h^-(K^{C_3})/2\) for \(S\).
The small odd character with trivial 43-part contributes the reciprocal
of the number of roots of unity in \(\mathbf Q(\zeta_f)\).
For the nontrivial even 43-parts, the orders are 3, 7 and 21 for \(E\),
and only 7 for \(S\). For each order, the determinant of multiplication
by the integer Bernoulli numerator polynomial modulo the corresponding
cyclotomic polynomial computes the product. The script uses these
determinants and the relative class formula in README.md.

| Conductor | \(h^-(E)\) | \(h^-(S)\) | Upper bound on models |
|---:|---:|---:|---:|
| 129 | 37,821,539 | 203 | \(1\cdot3\cdot203\cdot2=1218\) |
| 172 | 792,653,572 | 43 | \(2\cdot1\cdot43\cdot2=172\) |

Run `python3 class_numbers.py` to check the products and unit signatures.
The counts are upper bounds. Integrality, 3-modularity and the minimum
condition can reduce the lists further.
