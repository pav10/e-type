# The modularity of the ideal models

In either conductor write the lattice as \(L=(I,\operatorname{Tr}_{K/\mathbf Q}
(\alpha\,x\overline y))\), with \(K\) the full cyclotomic field. The pairing is
positive definite by total positivity of \(\alpha\). Put
\(\mathfrak D=(\alpha) I\overline I\,\operatorname{Diff}_K\). The ideal
identities in the two proofs give an integral form of determinant \(3^{42}\)
and \(L^*=\mathfrak D^{-1}I\) in the same trace pairing. The form is even:
at 2 the quadratic extension \(K/K^+\) is unramified, so the real element
\(\alpha x\overline x\) lies locally in the inverse different of \(K^+\).
Its rational trace from \(K\) is twice its trace from \(K^+\), which is
integral at 2. In conductor 129 the full field is unramified at 2. In
conductor 172, inertia at 2 fixes \(\zeta_{43}\), whereas complex conjugation
acts nontrivially on it.

## Conductor 129

Here \(\mathfrak D=(\sqrt{-3})\). Multiplication by \(\sqrt{-3}\) maps \(L^*\)
onto \(I\) and multiplies the form by 3. This proves 3-modularity directly.

## Conductor 172

Use the notation in conductor172/conductor172.md. Write \(s=\sqrt{43}\),
\(d=13+2s\), \(\alpha=d/(2s)\) and \(I=\Pi^{-10}J^k O_K\). Here
\(\mathfrak D=(d)\). The decomposition group \(T\) of the selected prime
over 3 in \(\operatorname{Gal}(E/\mathbf Q)\) has order 14, fixes \(s\) and
acts faithfully on the cyclic norm kernel of order 43. The full Galois
group of \(E\) has order 28. Its image in the automorphism group of that
kernel has order dividing both 28 and 42, so its order is exactly 14.
The nonidentity element of the Galois action's kernel lies outside \(T\).
Denote it by \(\rho\) and extend it to \(K\). Then \(\rho(s)=-s\) and
\(\rho(J^k)\) represents the same ideal class as \(J^k\).

There is \(\gamma\in E^\times\) with
\((\gamma)\rho(J^k)=J^k\) and \(\gamma\overline\gamma=1\). To obtain one,
take a generator of the principal ratio and divide by a unit with the
same relative norm. The ratio has ideal norm one, and every totally
positive unit is a relative unit norm by the conductor-172 calculation.

Put \(\beta=2s-13=3/d\). Then \(\rho(d)=-\beta\) and
\(\alpha\beta^2=3\rho(\alpha)\). The map \(x\mapsto\beta\gamma\rho(x)\)
therefore scales the squared norm by 3. Since \(\rho\) preserves \(\Pi\)
and \((\gamma)\rho(J^k)=J^k\), this map sends \(d^{-1}I\) onto \(I\).
Thus these models are 3-modular as well.
