procedure test_certified_bases_and_sublattice()
    R<s, u> := PolynomialRing(GF(2), 2);
    K<t> := FunctionField(GF(2));
    for row in [<75497472, [[18, 1, 108, 1]], [Rationals() | 4/3]>,
                <4260000, [[84, 1, 833, 1]], [Rationals() | 6]>,
                <4194954, [[12, 1, 31, 1], [80, 1, 991, 1]], [Rationals() | 3, 0, 6]>,
                <4260002, [[5313876, 69889, 15452203751, 21315665]], [Rationals() | 22]>] do
        valid, result := FibrationMordellWeilBasis(2, row[1], row[2]);
        assert valid;
        assert [result`Gram[i, j] : j in [i..Ncols(result`Gram)], i in [1..Nrows(result`Gram)]] eq row[3];
        assert result`TorsionFactors eq (row[1] eq 75497472 select [3] else []);
        assert #result`TorsionPoints eq (row[1] eq 75497472 select 3 else 1);
        E := EllipticCurve(aInvariantsFromKey(R, row[1]), K);
        P := PolynomialRing(GF(2));
        c := row[2][1];
        point := E![K!(P!Intseq(c[1], 2))/(P!Intseq(c[2], 2)),
                     K!(P!Intseq(c[3], 2))/(P!Intseq(c[4], 2))];
        point := 2*point;
        encode := func<f | &+[Integers() | Integers()!Coefficient(f, i)*2^i : i in [0..Degree(f)]]>;
        bad := row[2];
        bad[1] := [encode(Numerator(point[1])), encode(Denominator(point[1])),
                   encode(Numerator(point[2])), encode(Denominator(point[2]))];
        valid, result := FibrationMordellWeilBasis(2, row[1], bad);
        assert not valid and result`Reason eq "sections are not saturated";
    end for;
end procedure;

procedure test_section_substitution_and_rank_zero()
    valid, result := FibrationMordellWeilBasis(2, 4260000, [[0, 1, 0, 1]]);
    assert not valid and result`Reason eq "section does not satisfy the equation";
    valid, result := FibrationMordellWeilBasis(2, 1346994688, []);
    assert valid and result`Rank eq 0 and Nrows(result`Gram) eq 0;
end procedure;

test_certified_bases_and_sublattice();
test_section_substitution_and_rank_zero();
