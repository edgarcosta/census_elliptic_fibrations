# Ordinary two-descent and Sha[2]

These routines let readers compute the ordinary characteristic-2 descent and
residue pairing used to refine the F_2 census. They work over K = GF(2)(t).
Attach the repository's `spec` before calling them.

```c++
R<s, u> := PolynomialRing(GF(2), 2);
K<t> := FunctionField(GF(2));
E := EllipticCurve(aInvariantsFromKey(R, 542743809), K);
f, v, basis := OrdinaryTwoDescent(E);
B, f, v := OrdinaryResiduePairing(E);
result := Sha2Candidates(true, f, v, 1, [1, 4] : Defect := Rank(B));
assert result eq <"exact", [2], [0], [4]>;
```

`OrdinaryTwoDescent(E)` returns f, v and representatives for a basis of S_V
on the normalized curve below. It uses Magma's `TwoIsogenySelmerGroups`,
whose first group is S_V and whose second group is S_F. It checks the
order, number, and span of the generators before using their representatives.

`OrdinaryResiduePairing(E : Precision := 180, Column := 0)` returns B, f and v.
The input coefficients must be polynomials of degrees at most 2,4,6,8,12.
They need not give irreducible fibres or trivial rational torsion.
The matrix depends on the Selmer basis; its rank does not.
The default Column = 0 computes every column. When v = 2, Column = 1
or 2 computes only that column and recovers the full matrix by alternation.
This avoids solving a second global norm equation. Other dimensions reject
a single column: one column does not determine a larger alternating matrix.
For v <= 1, alternation gives the zero matrix without a local calculation.
The routine searches for small norm solutions before using `NormEquation`.
Its local point search uses Magma's current random seed and stops after
50,000 trials at a place. Failure raises an error and supplies no defect.
A caller can change the seed or increase precision and try again.

`Sha2Candidates(ordinary, f, v, rank, orders : Defect := -1)` returns
`<status, dimensions, defects, surviving orders>`.
The rank must be the established Mordell-Weil rank.
The positive integers in `orders` must contain the order of finite Sha.
For ordinary curves, f and v must come from successful descent.
The default defect -1 enumerates all feasible even defects; an explicit
defect must be the rank of a completed residue pairing.
The filter preserves the order of the supplied candidate list.

Status `exact` means the dimension list has one element, conditional on
those inputs. It does not mean the Sha order is unique.
Status `bound` means several dimensions survive.
For a supersingular generic fibre, pass `ordinary = false` and no defect.
The status is `not_applicable`, the dimension and defect lists are empty,
and the orders are unchanged. In that case f, v, and rank are unused.
The ordinary descent and pairing routines reject supersingular curves.

## The theorem used

Let E/K be ordinary, let F: E -> E' = E^(2) be Frobenius, and let
V: E' -> E be Verschiebung, so VF = [2]. Use fppf cohomology with the
actual local Kummer conditions at every place. Write

- S_F = Sel^F(E/K), of dimension f over F_2;
- S_V = Sel^V(E'/K), of dimension v over F_2;
- S_2 = Sel^2(E/K), and r = rank E(K);
- c_E = dim coker(S_2 -> S_V).

Kramer's pairing in flat-descent coordinates is an alternating pairing
B_E on S_V with radical im(S_2 -> S_V). Consequently

```text
c_E = rank B_E,
dim Sha(E/K)[2] = f + v - r - 1 - c_E,
0 <= c_E <= v, and c_E is even.
```

These statements require neither finite Sha nor irreducible fibres.
The order filter assumes finite Sha and a complete list of candidate orders.
It uses only: dimension zero implies odd order, and positive dimension d
implies divisibility by 2^d.
For example, dimension 2 permits both order 4 and order 16.
It does not determine the full 2-primary group.

Here is the coordinate form used by the implementation. For the original
coefficients a1,a2,a3,a4,a6, put

```text
R0 = a3/a1,                  U0 = (a4 + R0^2)/a1,
a = (a2 + R0)/a1^2,
d = (a6 + a4*R0 + a2*R0^2 + R0^3 + U0^2)/a1^6.
```

Substitute x_old = a1^2*x + R0 and y_old = a1^3*y + U0.
The normalized equation is y^2 + xy = x^3 + a*x^2 + d, with d != 0.
The Verschiebung Kummer class of a point is d/x^2 in K/wp(K),
where wp(z) = z^2 + z. The Frobenius Kummer map on E' has class X
in K*/K*^2 and sends its nonzero kernel point to d.

For each basis class b in S_V, choose h,z in K with
m = d*h^2 = b + wp(z). At a place w choose a local point of class b
with normalized x != 0. Choose a nonzero g with
wp(g) = m + d/x^2, and put l = x*g.
For a locally trivial class one can use the origin and a nonzero root
of wp(g) = m, taking l = g. If m = 0 one can take l = 1.
Then

```text
B_E(b', b) = sum_w Tr_{k(w)/F_2} Res_w(b' dl/l).
```

The sum includes infinity, all zeros and poles of d, all poles of a,
and all zeros and poles of each m in use. Outside this set the model
has good ordinary reduction and the symbol vanishes.
The implementation also includes zeros of a and zeros and poles of
the basis representatives. Poles of d created at good supersingular
places by normalization stay in the support.

## Proof sketch

The flat kernel sequence 0 -> E[F] -> E[2] -> E'[V] -> 0 gives
an exact sequence through S_V with left term
E'(K)[V]/F(E(K)[2]). If t2 = dim E(K)[2], that term has dimension
1 - t2. Thus dim S_2 = f + v - 1 + t2 - c_E.
Subtracting dim E(K)/2E(K) = r + t2 proves the dimension formula.

Local Frobenius and Verschiebung Kummer images are exact orthogonal
complements for the Artin-Schreier residue symbol. In particular,
b annihilates d locally. The global-to-local injection for the Brauer
group makes d a global norm from the Artin-Schreier algebra wp(eta) = b.
A norm solution d = e^2 + e*f0 + b*f0^2 gives z = e/f0 and h = 1/f0
when d is not a square. For square d, take z = b and h = b/sqrt(d).
The code checks the resulting identity in K.

Kramer's full descent group identifies H^1(L,E[2]) for L = K or K_w
with classes ((l,m)) of pairs in L^* x dL^2. The first coordinate
multiplies and the second adds. The relations include (l^2,0), (d,0),
and (g,wp(g)) for nonzero g with wp(g) in dL^2.
The maps from Frobenius descent and to
Verschiebung descent are i(l) = ((l,0)) and j((l,m)) = m.
The full Kummer class of a normalized point is ((x,d/x^2)).
Here wp(g) = d*(h^2 + 1/x^2) lies in dL^2, so the relation
(g,wp(g)) identifies its class with ((x*g,m)). When both roots are
nonzero, their ratio lies in dL^2; local orthogonality therefore allows
either root in the symbol.
Changing the local point changes the first coordinate by a local
Frobenius Kummer image. Orthogonality removes that change from the symbol.
Changing a global lift changes it by a global multiplicative class;
reciprocity removes that change from the sum. These facts also give
bilinearity and the asserted finite support.

For alternation, set c = 1/(x*h) and work in wp(eta) = m.
The norm of g + (1+c)*eta is g*c. Hence the local diagonal symbol
s_w(m,x*g) equals s_w(m,h); its global sum is zero by reciprocity.
This proves alternation, including in characteristic 2.

In the product of local multiplicative squareclasses over the support,
the annihilator of S_V has two factors. They are the local Frobenius
Kummer images and global squareclasses even outside the support.
This is the Artin-Schreier reciprocity annihilator identity on P^1;
including infinity makes the support generate Pic(P^1).
A class b is in the radical exactly when its local full descent lifts
admit one global lift satisfying every local Kummer condition.
That is im(S_2 -> S_V), proving the rank assertion.

## Precision and exactness

There is no fixed precision that guarantees success on every input.
The default 180 is a starting precision, not an error bound.
Exactness uses the following conditions, together with the theorem:

1. Magma's `TwoIsogenySelmerGroups` returns the complete S_F and S_V.
   The generator assertions check a basis of the returned S_V, not
   completeness of either Selmer group.
2. Global norm identities hold exactly in K.
3. Every local Artin-Schreier decision knows the entire negative part and
   constant coefficient: the available absolute precision is at least 1.
   Cancelling even negative exponents leaves an odd principal part and a
   constant trace. Their vanishing is equivalent to local solvability.
4. A returned root has residual valuation at least N > 0 and is retained
   with its O(pi^N) term. The exact root differs by a positive-valuation
   correction, since wp is bijective on the maximal ideal.
   Thus a successful quadratic test gives an actual local point.
5. Every nonzero lift is known beyond its leading term. The computed
   differential b' dl/l has absolute precision at least 0, so its
   coefficient at pi^-1 is determined, including propagated root errors.
6. The support is complete. The local diagonal identity holds and the
   global matrix is symmetric with zero diagonal.

The code enforces these precision checks and raises an error on loss of
required coefficients. Local matrices need not be alternating.
A place is skipped only when every basis class is locally
Artin-Schreier trivial. Comparing two precisions is a useful check.
It cannot detect a missing basis vector or an omitted off-diagonal
symbol, and does not replace these conditions.

## References and checks

The proof uses K. Kramer, *Two-descent for elliptic curves in
characteristic two*, Trans. Amer. Math. Soc. 232 (1977), 279-295:
Section 1 (especially Propositions 1.3-1.4), Theorem 3.1,
Proposition 3.3, Lemma 3.7 and Proposition 3.8.
[Article](https://doi.org/10.1090/S0002-9947-1977-0441977-X).
For flat descent and local orthogonality see G. Moehlmann,
*Computation of Mordell-Weil bases for ordinary elliptic curves in
characteristic two*, LMS J. Comput. Math. 17, Special issue A (2014),
1-13, Sections 2-3 and 5, especially Proposition 3.2.
[Article](https://doi.org/10.1112/S1461157014000175).
The group order and representative maps follow the
[Magma handbook][magma-two-descent].

[magma-two-descent]: https://docs.magma-maths.org/v2.30-1/ArithmeticGeometry/EllipticCurvesOverFunctionFields/two-descent.html

`tests/sha2.m` uses literal census rows with a settled order, a shortened
order list, and a supersingular generic fibre. It also computes residue
matrices for both defect ranks 0 and 2 and compares each single column
with the full matrix in dimension 2. A square-d case checks a zero
matrix in dimension 3. Calling the same Magma descent on the original
model checks that normalization preserves f and v. Four further curves
have Sha orders 1 and 4 established without this descent. Their implied
dimensions check the pairing ranks, including rank 2 in dimension 3;
only the two nonzero-rank controls can detect a lost off-diagonal
contribution. These small checks do not rerun the census or prove the
source ranks and candidate orders.
