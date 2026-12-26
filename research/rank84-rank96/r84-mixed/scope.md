# Scope of the order-43 searches

The conductor-172 and conductor-129 certificates concern the split
\(C_{43}:C_3\) action with an additional commuting \(C_4\) or \(C_3\),
respectively. The underlying rational representation is a line over
\(\mathbf Q(\zeta_{172})\) or \(\mathbf Q(\zeta_{129})\). These hypotheses
make ideal-class enumeration possible.

The quaternion reduction starts with every faithful split \(C_{43}:C_3\)
action on a hypothetical target. The order-43 restriction is fixed-point-free
by the prime-order certificate, so the rational space is a plane over
\(K=\mathbf Q(\zeta_{43})\). The order-three operator is semilinear for the
nontrivial order-three Galois action. Galois descent makes it the field
automorphism on a degree-two space over \(E=K^{C_3}\).

The tame descent at 43 has two exponents \(i,j\) between 0 and 2. The
43-adic determinant condition is

    -2 + 6 v_rho(det B) - 2(i+j) = 0.

Thus \(i+j=2\) and \(v_\rho(\det B)=1\). Away from 43 the extension
is unramified. The fixed space of order three has rank 28 and the
form is three times the integral trace form \(C\) of determinant
\(3^{14}\). A target requires minimum at least 6 in \(C\).
The maximal-order model for \(C\) uses its binary Hermitian form
of normalized determinant \(3\rho\). The quaternion operator
has square \(-3\) and is a norm-3 similarity. Its definition
requires no additional commuting isometry of order three or four.

Hence the two conductor certificates exclude subsets of the actions
admitted by the general descent. If the order-43 centralizer theorem
is used, any remaining faithful split action has centralizer
\(\langle x,-I\rangle\): additional central order 3 or 4 would
give one of the excluded conductors. The full quaternion genus
is a way to search this remaining case.

At commit `1773ddfc4723076432269ca9d6eaebc975186f82`, round zero is
marked done with 1,223,104 labels. Round one is at cursor 100,992 with
1,223,210 labels. These are committed snapshot values. A label is
computed from short-vector data and the traversal skips repeated
labels. To certify completeness one needs an exhaustive coverage
argument, for example the full quaternion mass matched by verified
representatives and exact stabilizer weights. A completed round by
itself supplies no such certificate. A rank-28 survivor would also
need its allowable extensions at 43 tested at rank 84.
[Committed progress](https://github.com/pav10/e-type/blob/1773ddfc4723076432269ca9d6eaebc975186f82/research/rank84-rank96/quaternion43/progress.json)

Groups with no order-43 element and mixed rational representations
are separate directions. For example, the earlier fixed ranks also
imply a short elementary restriction involving 7 and 11. An element
of order 77 would have rational cyclotomic multiplicities \(a,b,c,d\)
in degrees \(1,6,10,60\), respectively. The order-11 element in that
cyclic subgroup has fixed rank \(a+6b=4\), forcing \(b=0\) and \(a=4\).
The order-seven element then has fixed rank \(4+10c\), neither 0 nor
12. Thus order 77 is impossible.
