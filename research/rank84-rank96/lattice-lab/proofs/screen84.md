# Auditing the rank-84 character screen

The file inputs/r84g_filter84.txt comes from results/r84g_filter84.txt at pav10/e-type commit 23388cf. Each row specifies a table, a complex irreducible character χ and an integer m. The proposed rational character is m times the sum of the distinct Galois conjugates of χ. For purposes of this audit one need not assume that m is the Schur index. Whenever such a rational representation exists it is isotypic over the rationals.

The two booleans in gap/r84g_filter.g mean acceptance by the old level-3 test and acceptance by a less restrictive union over levels. The 484 rows on 99 table names with flags false,true failed the old level-3 test. The level-3 passes were the 807 rows on 229 table names with both flags true. We check all 1,442 rows on 294 table names independently of these flags. Rows may be Galois conjugates or presentations of the same image. These counts do not describe distinct lattices or a classification of all group representations.

## Results

Each row is assigned the first applicable reason. The table covers just the supplied list. In particular an action on a sum of different rational irreducibles is outside its scope.

| Reason in inputs/screen84.csv | Original level-3 passes | All rows | Obstruction |
|---|---:|---:|---|
| five | 407 | 668 | Order five |
| seven | 72 | 83 | Order divisible by 343 |
| prime | 0 | 3 | Order seven with inadmissible fixed rank |
| two | 150 | 403 | Involution with inadmissible fixed rank |
| three | 9 | 116 | Order three with inadmissible fixed rank |
| brauer | 92 | 92 | No suitable nondegenerate 42-dimensional subquotient at 3 |
| fano | 54 | 54 | Order-eight subgroup with a cyclic block permutation |
| six | 17 | 17 | Order-64 subgroup forcing the preceding configuration |
| unitary | 6 | 6 | Determinant at 2 in a degree-42 unitary-group representation |
| **Total** | **807** | **1,442** | |

The script verify_screen84.g works in the image G by computing orders modulo the character kernel and dividing class sizes in unions by the kernel size. In particular a lift of an element of prime order may have composite order. For prime order p and rational trace x the fixed dimension is (84+(p−1)x)/p. See prime-orders84.md, two84.md and three84.md. For the involution test even the weaker necessary interval [36,48] together with the central −I suffices.

## Brauer characters

For an even 3-modular lattice L the mod-3 representation on L/3L has a quotient with nonsingular symmetric form of dimension 42, obtained by factoring out the radical 3L*/3L. The radical itself has a nonsingular form obtained by dividing the pairing by three. Thus the semisimplification of the full representation, after extension to an algebraic closure, must have a 42-dimensional submultiset of composition factors stable under both Frobenius and duality. A self-dual simple of alternating type must occur with even multiplicity in that submultiset. To see this, remove a simple submodule with nondegenerate restriction by orthogonal splitting. If the restriction vanishes, remove the simple and its dual by passing to the orthogonal quotient. These steps prove the assertion by induction in characteristic three.

The restriction of the ordinary character to 3-regular classes gives the Brauer character of the full reduction for any stable lattice. When a table is available the GAP calculation decomposes it and tests the necessary condition. The stored data give degree, multiplicity, Frobenius and dual indices among the listed factors, and a flag for alternating type. Of the 92 obstructions, 61 are a single degree 84, 28 are two degree-42 factors interchanged by Frobenius, two have degrees 24 and 60, and one has two copies each of alternating simples of degrees 12 and 30.

## A normal group of order eight

See cyclic-blocks84.md for the obstruction. For a normal elementary abelian E of order eight with all seven nontrivial traces −12, the number of order-six elements whose cube belongs to E counts commuting pairs consisting of a nonidentity element of E and an order-three element. The inverse correspondence is given by taking the cube and the fourth power. If the count is strictly below seven times the number of order-three elements, some order-three element acts nontrivially on E.

## A normal group of order 64

In the 17 further rows GAP finds a normal elementary abelian group V of order 64, with 21 nonidentity elements of trace −12 and 42 of trace 4. The order of G is divisible by 9 and 7, and by neither 27 nor 49. Every order-three element has fixed dimension at least 26, hence trace at least −3. No element of order 14 has its seventh power in V, so each cyclic group P of order seven acts freely on the nonzero elements of V.

All characters of V are rational. By isotypy and Clifford theory the distinct V-weights form one G-orbit with a common multiplicity. Equivalently each orbit sum of their rational projections gives a rational invariant direct summand, and an irreducible rational constituent can use only one orbit. The sum of the squared multiplicities is

    (84² + 21·144 + 42·16)/64 = 168.

The sum of multiplicities is 84, so the real weight spaces are 42 planes. An element of order three centralizing V acts by rotations on those planes. All such elements commute and generate a normal elementary abelian subgroup M of order at most nine. The average trace on M is at least (84−8·3)/9 > 0. The fixed space is rational and G-invariant. By isotypy it is the whole space, forcing M trivial by faithfulness.

Write n₇ for the number of elements of order seven. The normalizer of P has order 6|G|/n₇, verified divisible by nine. Since Aut(P) has order six, some order-three element centralizes P and by the preceding paragraph acts nontrivially on V. As an 𝔽₂ P-module V is a sum of two irreducibles of dimension three. If they were inequivalent their centralizer would have order 49. Thus they are equivalent and we can identify V with 𝔽₈², with P acting by scalars. Its orbits on the nonzero vectors are punctured lines. The trace −12 elements constitute exactly three of these. A Sylow 3-subgroup of the normalizer has order nine, so some element of order three fixes the three lines setwise. Its action on at least one is nontrivial, since two span V. This is exactly the order-eight obstruction again.

## Last six entries

The quotient has order 36,288 or 72,576. The normal subgroup data identify a minimal normal subgroup of order 6048 within a normal subgroup H of order 12,096. The minimal one is nonabelian simple, since a minimal normal subgroup is a power of a simple group and 6048 admits no nontrivial such power. By the list of small simple groups it is PSU₃(3). Its centralizer in H is trivial, since otherwise it would be a normal subgroup of order two in G. Thus H is its full automorphism group U₃(3).2. A complementary normal subgroup of order three or six, disjoint from H, gives a direct product. The factor of order six is S₃ because there is no normal subgroup of order two.

For the four order-36,288 rows the complex character has degree 42 and conductor three. It is the tensor of a nontrivial linear character of C₃ and the unique degree-42 character of H. For the two order-72,576 rows the character has degree 84 and is the tensor with the standard two-dimensional S₃ character, by faithfulness. Restricting to C₃ × H gives the same rational representation in all six cases. The obstruction in u3.md applies. The additional GAP script check_u3groups.g lists the relevant degrees and conductors.

## Reproduction

The ordinary checker verify_screen84.py compares the row identifiers, multiplicities and orders with the source list, checks the stored arithmetic and Brauer submultisets and verifies the CSV and counts. To recompute the character table data use GAP 4.14 with CTblLib 1.3.9 as follows, from the top directory.

    gap -A -T -q -x 4096 inputs/r84all.g verify_screen84.g > screen84-new.log
    python3 verify_screen84.py screen84-new.log
    gap -A -T -q -x 4096 check_u3groups.g

The checks on group structure and decomposition use the library tables. Separate proof notes and verifiers handle the lattice conditions.
