# Verifying a Mordell-Weil basis

`FibrationMordellWeilBasis(q, key, sections)` checks that explicit sections
of a census elliptic K3 generate its free Mordell-Weil group over F_q(t),
for q = 2 or 3. It returns a boolean and a record of the checks.

```c++
AttachSpec("spec");
valid, check := FibrationMordellWeilBasis(2, 4260000, [[84, 1, 833, 1]]);
assert valid and check`Gram eq Matrix(Rationals(), 1, 1, [6]);
```

Encode each section as `[x_num,x_den,y_num,y_den]`, with nonnegative integer
polynomial codes in ascending base-q digits and nonzero denominators.
The published JSON rows hold decimal strings; convert them with
`StringToInteger` before calling the verifier.
For example, the section above has x = t^6+t^4+t^2 and y = t^9+t^8+t^6+1.
The identity is omitted: the input is a basis for the free quotient.
The returned `TorsionPoints` contains all torsion, including the identity.

The verifier substitutes every section into the decoded equation, computes
Magma's `HeightPairingMatrix`, and checks positive definiteness and the analytic
rank from the complete L-polynomial. `TorsionSubgroup` computes the entire
rational torsion group. The record contains `Rank`, `Gram`, `TorsionFactors`,
`TorsionPoints`, `HeightDenominator` and `SaturationPrimes`.
`Reason` is empty on success and describes a failed check otherwise.
Fields for checks not reached are unassigned, except `SaturationPrimes`,
which starts empty. Malformed keys and unsupported models raise an error.
Rank zero accepts an empty list and returns the empty Gram matrix.

## Index and saturation

The structured fibre types and indices supply an integer D clearing the full
Shioda pairing.
Take the least common multiple of these denominators:

| Type | Denominator |
| --- | --- |
| I_n | n |
| I_n* | 4 |
| III, III* | 2 |
| IV, IV* | 3 |
| Other types | 1 |

If the submitted lattice has Gram matrix G and index I in the full free
group, I^2 divides the integer N = D^rank*det(G).
For every prime ell whose square divides N, the verifier checks each line
in the submitted lattice modulo ell and every rational torsion translate.
When ell is coprime to the torsion order, only the zero translate is needed.
`DivisionPoints` must return no rational ell-division point of those sections.
This includes ell equal to the characteristic. Full rank and these empty
division sets prove index 1; replacing a generator P by 2P is rejected.

The verifier uses saturation directly, so it needs no search bound or claim
that an earlier search was exhaustive.
Its cost includes local data, an L-polynomial, and exact function-field division.
For each saturation prime ell, it checks (ell^rank-1)/(ell-1) lines times
the torsion order when ell divides it. Large ranks, primes, or coordinates
can make this expensive.
