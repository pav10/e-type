# Exclusion of the group labeled 2.L3(2).2

Let \(L\) be a positive definite integral 3-modular lattice of rank 84 and
minimum squared length 16. Then the order-672 group in the GAP table
`2.L3(2).2` cannot act faithfully on \(L\). This proof applies
to arbitrary sums of rational irreducibles. The isoclinic table has
different Brauer types.

Use the parity and involution results in the existing certificate.
In particular \(L\) is even. If an involution has eigenspace ranks
36 and 48, the rank-36 eigenspace lattice has determinant
\(2^{36}3^{18}\). [Rank-84 involution certificate](https://github.com/pav10/e-type/blob/606add8c23bb12fb3d305a0dd06bc071052ac277/research/rank84-rank96/lattice-certificates/proofs/two84.md)

## The two forms in characteristic three

Let \(R=3L^*/3L\) and \(Q=(L/3L)/R\). Each has dimension 42. The Gram
pairing modulo three gives a nonsingular symmetric form on \(Q\). On
\(R\) use the pairing divided by three before reduction. This is also
well defined and nonsingular, by the elementary discriminant at three.
In either module, the multiplicities of simple Brauer constituents
are constant on Frobenius orbits. Each self-dual simple of alternating
type occurs an even number of times. Indeed an isotropic simple can
be removed together with its dual by passing to an orthogonal quotient.
A simple summand on which the pairing is nonsingular has symmetric
type.

## The central involution

Let \(z\) be the central involution in the named group. The negative
Brauer simples for \(z\) consist of one degree-eight simple and a
Frobenius orbit of four degree-six simples. All five are self-dual
of alternating type. The four degree-six simples would therefore
contribute at least \(2\cdot4\cdot6=48\) dimensions to either \(R\)
or \(Q\) if present. They cannot occur. The negative part of either
42-dimensional module thus has dimension in \(\{0,16,32\}\).

At three, the eigenspace decomposition for \(z\) is integral. The
negative rank on \(L\) equals the total negative dimension in \(R\)
and \(Q\), a multiple of 16. Faithfulness makes it positive. The
available involution ranks from the cited certificate force negative
rank 48 and positive rank 36. The positive lattice then has
3-discriminant exponent 18. It gives positive dimension \(36-18=18\)
in \(Q\), so the negative dimension in \(Q\) is 24. This contradicts
the possible dimensions above.

The script `cover672.py` verifies the Brauer metadata against
the saved table extraction and the integer consequences of these rank
restrictions. Regenerate the extraction with `export.g`
in GAP with CTblLib.
