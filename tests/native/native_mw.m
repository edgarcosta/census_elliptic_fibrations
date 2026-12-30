import "tests/support/_support.m": compare_native;

procedure write_mw_reference(path)
    Write(path, "" : Overwrite);
    for input in [<2, 4194954, 1>, <2, 4260000, 1>, <2, 75497472, 0>,
                  <2, 1346371584, 0>, <3, 1592655469513, 1>] do
        q, key, b := Explode(input);
        R<s, u> := PolynomialRing(GF(q), 2);
        K<t> := FunctionField(GF(q));
        E := EllipticCurve(aInvariantsFromKey(R, key), K);
        P := PolynomialRing(GF(q));
        A<Y> := PolynomialRing(K);
        a := aInvariants(E);
        points := [E | ];
        for d in [0..b], code in [q^d..2*q^d-1] do
            B := P!Intseq(code, q);
            for n in [0..q^(5+2*b)-1] do
                f := P!Intseq(n, q);
                if GCD(f, B) ne 1 then continue; end if;
                x := K!f/B^2;
                for root in Roots(Y^2+(a[1]*x+a[3])*Y-x^3-a[2]*x^2-a[4]*x-a[5]) do
                    Append(~points, E![x, root[1]]);
                end for;
            end for;
        end for;
        if q eq 3 then
            assert exists{pt : pt in points | Degree(Denominator(pt[1])) gt 0};
        end if;
        encode := func<f | &+[Integers() | Integers()!Coefficient(f, i)*q^i : i in [0..Degree(f)]]>;
        encoded := [[encode(Numerator(pt[1])), encode(Denominator(pt[1])),
                     encode(Numerator(pt[2])), encode(Denominator(pt[2]))] : pt in points];
        encoded_text := "[" cat Join(["[" cat Join([IntegerToString(n) : n in p], ",") cat "]" : p in encoded], ",") cat "]";
        heights := Join([Sprint(Height(pt)) : pt in points], ",");
        gram := HeightPairingMatrix(points);
        entries := Join([Sprint(gram[i, j]) : j in [1..#points], i in [1..#points]], ",");
        Write(path, Sprintf("%o|%o|%o|%o|%o|%o", q, key, b, encoded_text, heights, entries));
    end for;
end procedure;

compare_native(write_mw_reference, "tests/native/mw.py");
