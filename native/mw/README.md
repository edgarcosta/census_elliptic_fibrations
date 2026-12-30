# Mordell-Weil section search

This command finds sections and the lattice they generate on a census model
of an everywhere minimal elliptic K3 over F_2 or F_3.
Build it with the [native dependencies](../README.md):

```sh
make census-native
printf '2 4194954 1\n2 4260000 1\n2 4260002 9\n' | build/native/census-native mw
```

Each input line contains the characteristic, census key and integer bound b.
The search enumerates every nonzero section with intersection (P.O) <= b,
including torsion. Write x = A/B^2 and y = C/B^3, with B monic,
gcd(A,B) = 1, deg(B) <= b, deg(A) <= 4+2b and deg(C) <= 6+3b.
These bounds include poles at infinity. Polynomial codes use ascending
base-q digits, as in [the released tables](../../data/README.md#mordell-weil-bases).

Output is one ASCII JSON object per input, containing:

- `q`, `key`, `bound` and the analytic `rank`;
- `sections`, with all affine sections found, and `basis`, generating their
  free quotient by torsion;
- `gram` and `determinant`, using Shioda's pairing, with <P,P> = 4+2(P.O)
  minus the local corrections;
- `covering_bound`, `missing_height_bound` and `certified`.

Points use four decimal-string codes `[x_num,x_den,y_num,y_den]`.
Gram entries and determinants are reduced rational strings.
An empty Gram matrix has determinant 1.
`certified` proves generation of the full free Mordell-Weil group.
A false value leaves completeness undecided, even when the found rank is full.
The [Magma verifier](../../magma/arithmetic/mw_basis.md) independently checks
basis coordinates, heights, torsion, and saturation.

## Search and certification

Over F_2, the pole sieve supports bounds 0 through 19.
It uses the equation modulo B^2: putting u = C/A gives
A = u^2+a1*B*u modulo B^2.
The reciprocal chart imposes the corresponding constraint at infinity.
Five free coefficients remain between the two pole constraints.
Local sieving at places of degrees through 6 precedes an exact linear solve for C.
This includes supersingular generic fibres.

Over F_3, bounds 0 through 6 use local soluble x coordinates at irreducible
places of degrees through 4 to restrict A by Chinese remaindering.
The cheapest selection of places with total degree 5+2b determines A uniquely.
Remaining places sieve these candidates, and solving for C reduces to testing
whether a polynomial is a square.

The lattice builder orders sections by height and uses Hermite normal form
to enlarge their integral span. FLINT reduces the Gram matrix by LLL.
Exact ratios of leading Gram determinants give the Gram-Schmidt squared norms
d_i and the covering bound mu = sum(d_i)/4.
Let Cmax be the sum of degree-weighted maximum fibre corrections.
An unsearched section has height at least H = 6+2b-Cmax.
Suppose the found rank is the analytic rank and mu < H.
Every coset then has a representative too short to be missing from the exhaustive search.
This proves that the found lattice generates modulo the complete torsion group.

Model decoding, local data, torsion, and L-polynomials use the existing native
modules. Group operations and local heights share `models/sections.hpp` with
the torsion computation. FLINT supplies rational matrix arithmetic,
Hermite normal form, and LLL.

The search is exponential in b. The number of denominators grows as q^b;
the pole sieve can visit on the order of b*4^b numerator candidates.
All found sections and their lattice arithmetic remain in memory.
The limits keep polynomial products within 64 bits over F_3
and 128 bits over F_2.
They do not promise a short run.
L-polynomial computation can dominate at small bounds.
A single key runs on one CPU thread; independent keys can use GNU parallel.
