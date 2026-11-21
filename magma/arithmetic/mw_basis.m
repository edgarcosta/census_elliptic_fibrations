MW_BASIS_FORMAT := recformat<Reason, Rank, Gram, TorsionFactors, TorsionPoints,
    HeightDenominator, SaturationPrimes>;

intrinsic FibrationMordellWeilBasis(q::RngIntElt, key::RngIntElt,
    sections::SeqEnum) -> BoolElt, Rec
{Whether sections generate the free Mordell-Weil group of the elliptic K3
with census key over GF(q), followed by its heights, torsion, and index checks}
    require q in [2, 3]: "q must be 2 or 3";
    R<s, u> := PolynomialRing(GF(q), 2);
    K<t> := FunctionField(GF(q));
    E := EllipticCurve(aInvariantsFromKey(R, key), K);
    kind, minimality := FibrationProperties(aInvariantsFromKey(R, key));
    require kind eq "smooth" and minimality eq "everywhere minimal":
        "key must define an everywhere minimal elliptic K3";
    result := rec<MW_BASIS_FORMAT | Reason := "", SaturationPrimes := []>;
    P := PolynomialRing(GF(q));
    basis := [E | ];
    for c in sections do
        if #c ne 4 or not &and[IsCoercible(Integers(), n) and n ge 0 : n in c]
            or c[2] eq 0 or c[4] eq 0 then
            result`Reason := "expected four nonnegative coordinate codes with nonzero denominators";
            return false, result;
        end if;
        x := K!(P!Intseq(Integers()!c[1], q))/(P!Intseq(Integers()!c[2], q));
        y := K!(P!Intseq(Integers()!c[3], q))/(P!Intseq(Integers()!c[4], q));
        a := aInvariants(E);
        if y^2+a[1]*x*y+a[3]*y ne x^3+a[2]*x^2+a[4]*x+a[5] then
            result`Reason := "section does not satisfy the equation";
            return false, result;
        end if;
        Append(~basis, E![x, y]);
    end for;
    L := FibrationLPolynomial(E)`Polynomial;
    fibres := FibrationLocalData(E);
    data := FibrationInvariants(E, L, fibres);
    rank := data`Rank;
    result`Rank := rank;
    T, mT := TorsionSubgroup(E);
    result`TorsionFactors := Invariants(T);
    result`TorsionPoints := [E | mT(tors) : tors in T];
    if #basis ne rank then
        result`Reason := "section count differs from the analytic rank";
        return false, result;
    end if;
    G := rank eq 0 select Matrix(Rationals(), 0, 0, []) else HeightPairingMatrix(basis);
    result`Gram := G;
    if rank eq 0 then return true, result; end if;
    if not IsPositiveDefinite(G) then
        result`Reason := "sections are not independent modulo torsion";
        return false, result;
    end if;
    D := LCM([1] cat [fibre`Type eq "I" select Max(fibre`Index, 1)
        else fibre`Type eq "I*" select 4
        else fibre`Type in ["III", "III*"] select 2
        else fibre`Type in ["IV", "IV*"] select 3 else 1 : fibre in fibres]);
    result`HeightDenominator := D;
    // An index squared divides det(D*G), since D clears the full height lattice.
    N := D^rank*Determinant(G);
    require IsIntegral(N): "nonintegral scaled height determinant";
    primes := [f[1] : f in Factorization(Integers()!N) | f[2] ge 2];
    result`SaturationPrimes := primes;
    for ell in primes do
        for v in VectorSpace(GF(ell), rank) do
            if IsZero(v) then continue; end if;
            first := Min([j : j in [1..rank] | v[j] ne 0]);
            if v[first] ne 1 then continue; end if;
            point := &+[E | (Integers()!v[j])*basis[j] : j in [1..rank]];
            for tors in (IsDivisibleBy(#T, ell) select result`TorsionPoints else [E!0]) do
                if #DivisionPoints(point+tors, ell) gt 0 then
                    result`Reason := "sections are not saturated";
                    return false, result;
                end if;
            end for;
        end for;
    end for;
    return true, result;
end intrinsic;
