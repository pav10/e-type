# Parity and small eigenspaces at rank 84

Use squared norms. A positive definite integral 3-modular lattice of rank 84 and minimum 16 must be even. For every involution other than −I, the smaller eigenspace has dimension 36 or a dimension from 38 through 42. If the smaller eigenspace has dimension 36 its lattice F has Gram matrix divisible by two and determinant 2³⁶ 3¹⁸. These are necessary conditions. Nothing here asserts existence in any surviving case.

The exact arithmetic is in verify_two84.py and verify_odd84.py, run from the top directory. The proof uses the theta series at all six cusps of level 12. We specify the transformations to make the sign conventions and the zero-coset case reproducible.

## The common setting

Let F be even of rank r, with determinant 2^s 3^a and discriminant group elementary at each of 2 and 3. Then r−s is even by the rank of the alternating Gram matrix modulo two. For d = 1,3,4,12 put

    T_d = √d (F* ∩ (1/d)F).

All four are even and the level of F divides 12. We have T₄ ⊂ F and T₁₂ ⊂ T₃ by localizing at 2 and 3. If s=r both inclusions are equalities.

For an involution of an even target L take the smaller of the primitive eigenspace intersections F in L, treating the negative eigenspace as fixed by the negative involution. The projection (1+g)/2 gives the assertions on the discriminant at 2 by local unimodularity. The splitting at 3 is integral, hence the assertions there and the identification of T₃ with the same eigenspace intersection in √3 L*. Thus all four minima are at least 16. Switching L and √3 L* allows a ≤ r/2. The checker first requires

    16^r ≤ γ_r^r 2^s 3^a.

It uses the exact Hermite constants through rank 8, then Blichfeldt as in fixed-spaces.md, using π > 3.14159. A second use of the common setting below will deal with odd L without assuming evenness.

## Four exact-divisor cusps

Use q = exp(2πiz) and index j for squared norm 2j. Write η_v = η(vz). Use the divisors 1,2,3,4,6,12 in this order for eta exponent vectors. Put

    X = η₂⁵/(η₁² η₄²) = ∑ q^(n²),    Y = X(3z),    b = a mod 2,
    U = (3,−7,−1,2,1,2),               V = (−1,3,3,−2,−9,6).

The theta series of F has the same multiplier as X^(r−b) Y^b by the theta transformation law. Their determinants have square ratio, including in odd rank. U and V are modular functions of trivial character by the eta quotient congruences and square products. At the six cusps, indexed by their denominators, U has a simple pole at 2 and a simple zero at 12, V likewise with pole at 6. There are no zeros or poles on the upper half-plane. X has orders 3/4 and 1/4 at 2 and 6, Y the reverse, with all other orders zero.

Suppose the orders required at both 2 and 6 are at least m, an integer. Write

    α₂ = (3r−2b)/4,       α₆ = (r+2b)/4,       h_c = floor(α_c)−m.

In the cases used both h values are nonnegative. A basis for the required forms consists of

    X^(r−b) Y^b U^i V^(j−i),   0 ≤ j ≤ h₂+h₆,   i = min(j,h₂).

Indeed these have successive initial orders j. Dividing by the X,Y product gives a meromorphic function with poles bounded by h₂,h₆ at just the two indicated cusps. Its order at infinity cannot exceed h₂+h₆ unless zero, proving spanning.

Use the matrices W_d of prime-orders84.md with N=12 for d=3,4,12. The same Poisson computation applies. At u=N/d=4 the radical in F/4F has order 2^s and the quadratic function (x,x)/2 vanishes on it modulo 4, since its representatives are in F ∩ 4F*. Consequently the absolute scalar multiplying θ_{T_d} in the normalized slash operation is

    d^(r/4) / √(product of the parts of det F at primes dividing d).

All roots of unity common to the slash operation can be removed by comparison with the reference lattice of Gram matrix diag(2,…,2,6,…,6) with b sixes. Its four theta series are the corresponding X,Y products with X and Y interchanged exactly when 3 divides d. The transform of an eta exponent vector permutes v to vd/gcd(v,d)². For U and V the additional factors at d=3,4,12 are respectively

    U     1/3      1/2      1/6
    V     −1       −1/2     1/2.

They follow by the eta transformation in prime-orders84.md. After these substitutions the multipliers to get the four actual series, in order 1,3,4,12, are

    1,   ±u,   ±v,   uv,       u = 3^((a−b)/2),     v = 2^((s−r)/2).

Both partial signs are allowed independently. The comparison has real coefficients and the actual constant term must be 1, so each missing phase can only contribute a sign. The full Fricke phase is independent of the lattice and cancels.

## The cusps of denominator 2 and 6

Take M_c = [[1,B],[c,D]] with (B,D)=(1,3) or (0,1) respectively, and cusp width w=3 or 1. Remove (cwz+D)^(r/2) from θ_F(M_c(wz)). Poisson summation modulo cF gives prefactor i^(−r/2) c^(−r/2) / √det F. The summand for y in F* has exponent w(y,y)/2 and multiplier

    e(D(y,y)/(2c)) ∑_{x ∈ F/cF} e(((x,x)/2+(x,y))/c),    e(t)=exp(2πit).

At 2 the radical R=(F ∩ 2F*)/2F carries the nonsingular pairing (x,t)/2 mod 2. This follows from the elementary 2-part. There is a unique class t in R representing x ↦ (x,x)/2 mod 2. Summing on the radical forces y to lie in t/2+F locally at 2. At 3 the sum for c=6 forces y to be integral in F, while c=2 has no restriction there. Thus the expansions are theta series of t/2+F at c=6 and √3 t/2+T₃ at c=2, up to phases and absolute factors 1 and 3^(−a/2) respectively. The absolute factors follow by squaring the finite sum, whose squared magnitude when nonzero is c^r times the order of the radical. The phase is constant on each coset by completing the square with D times the translation. At c=2 a translation z₀ in F* ∩ (1/3)F has 3z₀ in F and (D−D²)(z₀,z₀)/(2c) integral.

If t=0 then T₄ and T₁₂ have all norms divisible by four. Indeed vanishing of the parity map on R says exactly that the norms in the 2-partial sublattice are divisible by four, a condition unchanged by the operations at 3. The checker uses m=0 and requires vanishing at odd indices of these two series. Otherwise both cosets double into the corresponding lattices and exclude zero. Each has minimum at least 4, so m=2. Strictly below norm 8 there is at most one opposite pair in each. For two different pairs both sum and difference would be nonzero in the lattice and their squared norms would sum to less than 32. Thus at the first two possible indices, 2 and 3 plus the fractional part of α_c, we allow (0,0), (±2,0), (0,±2) in each coset, allowing for phases.

Here are details of the eta calculations at these cusps. For η_v set g=gcd(c,v), h=v/g and C=c/g. Choose d with hd ≡ 1 mod C, set b′=(hd−1)/C. The argument v M_c(wz) is obtained by applying [[h,b′],[C,d]] to

    gwz/h + (gB−b′)/h.

After removing the common linear factor the coefficient is h^(−1/2) times the exponential of πi times

    (h+d)/(12C) − s(d,C) − 1/4 + (gB−b′)/(12h),

with s the Dedekind sum. The argument shifts in the product expansions are integral or half-integral. Removing the phase of the X,Y reference and normalizing the absolute factors gives the following initial coefficients for the j-th basis element, with the next coefficient a multiple of the initial one.

| c | initial index | initial coefficient | multiple at next index |
|---|---|---|---|
| 2 | α₂−i | 2^r u 12^(−i) (−4)^(i−j) | 3j |
| 6 | α₆−j+i | 2^r 4^(−j) | −j |

The checker verifies these factors on X,Y,U,V. Nonzero coefficients after the reference phase is removed are real, hence a common sign suffices for each actual coset.

## Results for involutions

The equations impose constant 1 and zero coefficients at indices 1 through 7 for the four exact divisors. The checker also uses the cases at 2 and 6 just described. It requires nonnegative even integer coefficients at positive indices through 29 for all four ordinary theta series and the coefficient inequalities from the inclusions, with equality when s=r. The 214 tests including both coset cases for r ≤ 37 leave only

    (r,a,s) = (36,18,36).

If s=r, all entries of the Gram matrix are even by reduction modulo 2. Since a=r/2 in this survivor the initial interchange of the 3-parts has no effect.

## Odd rank-84 targets are impossible

Now suppose L is integral, odd and 3-modular of the requested minimum, and set F=√2 L. It is even, with (r,s,a)=(84,84,42). All four exact-divisor series agree, since T₄=F and T₃ is isometric to F. Their minimum is 32. The two remaining cosets exclude zero because F has a norm congruent to 2 mod 4. Their minimum is at least 8 and we use m=4.

There are 77 basis elements. Equality through index 33 of all four ordinary series and the initial gap through index 15 leave the two sign choices below. Write H for the denominator-six coset expansion with the reference phase removed. Its coefficients must all have the same weak sign. The following rows give the constant and the multipliers on the listed free coefficients of H, obtained by exact linear algebra in verify_odd84.py.

    signs (−,−), variables H₄,H₆,H₈,H₁₀
    H₁₂             60,918,816    −444447  −29350   −1512   −54
    41 H₁₂ + H₁₄  −130,890,720    −213879  −83936  −10472  −825

    signs (+,+), variables H₅,H₇,H₉
    H₁₁              264513759/16   −23226  −1272  −49
    35 H₁₁ + H₁₃    −312682155/2    −26685  −6121  −601

For nonpositive variables the first row is strictly positive. For nonnegative variables the second row is strictly negative. Both cases give a contradiction.
