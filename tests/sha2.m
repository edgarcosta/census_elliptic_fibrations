import "tests/support/_support.m": expect_error;

procedure test_literal_sha2_rows()
    R<s, u> := PolynomialRing(GF(2), 2);
    K<t> := FunctionField(GF(2));
    // Dimension 2 does not distinguish orders 4 and 16.
    for row in [<541016226, 4, 0, [1, 4], [4], [0]>,
                <842431119, 3, 1, [1, 4, 16], [4, 16], [0]>,
                <1357551361, 3, 3, [1, 4], [4], [2]>] do
        E := EllipticCurve(aInvariantsFromKey(R, row[1]), K);
        f, v, basis := OrdinaryTwoDescent(E);
        assert <f, v, #basis> eq <row[2], row[3], row[3]>;
        assert Sha2Candidates(true, f, v, 1, row[4])
            eq <"exact", [2], row[6], row[5]>;
        SV, SF := TwoIsogenySelmerGroups(E);
        assert <v, f> eq <Valuation(#SV, 2), Valuation(#SF, 2)>;
        if v le 1 then
            M := OrdinaryResiduePairing(E);
            assert Nrows(M) eq v and Rank(M) eq 0;
        end if;
    end for;
    E := EllipticCurve(aInvariantsFromKey(R, 4286977), K);
    assert aInvariants(E)[1] eq 0;
    assert Sha2Candidates(false, -1, -1, 2, [1, 4])
        eq <"not_applicable", [], [], [1, 4]>;
    expect_error(func< | OrdinaryTwoDescent(E)>, "ordinary");
end procedure;

procedure test_residue_sha2_rows()
    R<s, u> := PolynomialRing(GF(2), 2);
    K<t> := FunctionField(GF(2));
    SetSeed(20261115);
    for row in [<542743809, 0, [1, 4], [4], 2>,
                <807629955, 2, [1, 4, 9], [1, 9], 0>] do
        E := EllipticCurve(aInvariantsFromKey(R, row[1]), K);
        M, f, v := OrdinaryResiduePairing(E);
        assert <f, v, Rank(M)> eq <2, 2, row[2]>;
        assert M eq Transpose(M) and M[1, 1] eq 0 and M[2, 2] eq 0;
        assert Sha2Candidates(true, f, v, 1, row[3] : Defect := Rank(M))
            eq <"exact", [row[5]], [row[2]], row[4]>;
    end for;
    E := EllipticCurve(aInvariantsFromKey(R, 542743809), K);
    expect_error(func< | OrdinaryResiduePairing(E : Precision := 2)>,
        "Insufficient local precision");
end procedure;

procedure test_independent_sha_orders()
    R<s, u> := PolynomialRing(GF(2), 2);
    K<t> := FunctionField(GF(2));
    // The Sha orders of these validation curves were proved without this descent.
    for row in [<847741059, 1, 2, 2, 2>, <808604810, 4, 2, 2, 0>,
                <3801849601, 4, 1, 3, 0>] do
        E := EllipticCurve(aInvariantsFromKey(R, row[1]), K);
        M, f, v := OrdinaryResiduePairing(E : Precision := 120);
        assert <f, v, Rank(M)> eq <row[3], row[4], row[5]>;
        dimension := f + v - 2 - Rank(M);
        assert dimension eq (IsOdd(row[2]) select 0 else 2);
    end for;
end procedure;

test_literal_sha2_rows();
test_residue_sha2_rows();
test_independent_sha_orders();
