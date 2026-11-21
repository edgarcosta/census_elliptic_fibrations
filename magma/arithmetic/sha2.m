function ordinary_descent_data(E)
    K := BaseRing(E);
    a1, a2, a3, a4, a6 := Explode(aInvariants(E));
    r := a3/a1;
    u := (a4 + r^2)/a1;
    a := (a2 + r)/a1^2;
    d := (a6 + a4*r + a2*r^2 + r^3 + u^2)/a1^6;
    En := EllipticCurve([K | 1, a, 0, 0, d]);
    SV, SF, mV := TwoIsogenySelmerGroups(En);
    gens := Generators(SV);
    assert #gens eq Valuation(#SV, 2);
    assert &and[Order(g) eq 2 : g in gens];
    assert sub<SV | gens> eq SV;
    basis := [K | mV(g) : g in gens];
    return Valuation(#SF, 2), #basis, basis, a, d, r;
end function;

intrinsic OrdinaryTwoDescent(E::CrvEll[FldFunRat]) -> RngIntElt, RngIntElt, SeqEnum
{The dimensions f and v of the Frobenius and Verschiebung Selmer groups
of an ordinary E over GF(2)(t), and a basis of S_V in normalized coordinates}
    require #BaseRing(BaseRing(E)) eq 2 and aInvariants(E)[1] ne 0:
        "E must be ordinary over GF(2)(t)";
    f, v, basis := ordinary_descent_data(E);
    return f, v, basis;
end intrinsic;

function artin_schreier_root(h, precision)
    original := h;
    L := Parent(h);
    s := L.1;
    k := BaseRing(L);
    error if AbsolutePrecision(h) lt 1, "Insufficient local precision";
    z := L!0;
    for n in [Min(Valuation(h), -1)..-1] do
        c := Coefficient(h, n);
        if c eq 0 then continue; end if;
        if IsOdd(n) then return false, z; end if;
        u := Sqrt(c)*s^(n div 2);
        z +:= u;
        h +:= u^2 + u;
    end for;
    error if AbsolutePrecision(h) lt 1, "Insufficient local precision";
    if Trace(Coefficient(h, 0), GF(2)) ne 0 then return false, z; end if;
    P<w> := PolynomialRing(k);
    z +:= Roots(w^2 + w + Coefficient(h, 0))[1][1];
    N := Integers()!Min(AbsolutePrecision(h), precision);
    zp := L!0;
    for n in [1..N - 1] do
        c := Coefficient(h, n);
        if IsEven(n) then c +:= Coefficient(zp, n div 2)^2; end if;
        zp +:= c*s^n;
    end for;
    z +:= zp;
    error if Valuation(z^2 + z + original) lt N,
        "Insufficient local precision for an Artin-Schreier root";
    return true, z + O(s^N);
end function;

function residue_symbol(b, l)
    error if IsWeaklyZero(l), "Insufficient local precision for a nonzero lift";
    h := b*Derivative(l)/l;
    error if AbsolutePrecision(h) lt 0, "Insufficient local precision for a residue";
    return GF(2)!Trace(Coefficient(h, -1), GF(2));
end function;

function global_norm_lift(b, d)
    K := Parent(d);
    if IsSquare(d) then
        z := b;
        h := b/Sqrt(d);
    else
        P<w> := PolynomialRing(K);
        Q := PolynomialRing(GF(2));
        found := false;
        for den in [1..7] do
            for num in [1..127] do
                c := (K!(Q!Intseq(num, 2)))/(K!(Q!Intseq(den, 2)));
                roots := Roots(w^2 + c*w + b*c^2 + d);
                if not IsEmpty(roots) then
                    z := roots[1][1]/c;
                    h := 1/c;
                    found := true;
                    break;
                end if;
            end for;
            if found then break; end if;
        end for;
        if not found then
            L<eta> := ext<K | w^2 + w + b>;
            ok, sol := NormEquation(L, d);
            error if not ok, "No global norm solution";
            c := Eltseq(L!sol[1]);
            assert c[2] ne 0;
            z := c[1]/c[2];
            h := 1/c[2];
        end if;
    end if;
    m := d*h^2;
    assert b + z^2 + z eq m;
    assert h ne 0;
    return m, h;
end function;

function local_kummer_lift(aa, r, d, m, mp, infinity, precision)
    L := Codomain(mp);
    s := L.1;
    k := BaseRing(L);
    ml := mp(m);
    ok, g := artin_schreier_root(ml, precision);
    if ok then
        if IsWeaklyZero(g) then g +:= 1; end if;
        return g;
    end if;
    av := [mp(e) : e in aa];
    if infinity then
        av := [s^(2*i)*av[j] : j -> i in [1, 2, 3, 4, 6]];
    end if;
    for trial in [1..50000] do
        v := [0, 1, 2, 3, 4, -2, -4, -6][1 + ((trial - 1) mod 8)];
        x := s^v*(&+[Random(k)*s^i : i in [0..18]]);
        if IsWeaklyZero(x) then continue; end if;
        B := av[1]*x + av[3];
        if IsWeaklyZero(B) then continue; end if;
        C := x^3 + av[2]*x^2 + av[4]*x + av[5];
        ok := artin_schreier_root(C/B^2, precision);
        if not ok then continue; end if;
        xx := infinity select x/s^4 else x;
        xx := (xx + mp(r))/mp(aa[1])^2;
        if IsWeaklyZero(xx) then continue; end if;
        ok, g := artin_schreier_root(mp(d)/xx^2 + ml, precision);
        if not ok then continue; end if;
        if IsWeaklyZero(g) then g +:= 1; end if;
        return xx*g;
    end for;
    error "No local Kummer lift found";
end function;

intrinsic OrdinaryResiduePairing(E::CrvEll[FldFunRat] : Precision := 180, Column := 0)
    -> AlgMatElt, RngIntElt, RngIntElt
{The alternating residue matrix on S_V, followed by f and v, for an ordinary
census model over GF(2)(t), with completion Precision (default 180) and
Column (default 0, all columns; 1 or 2 selects one column when v = 2)}
    require #BaseRing(BaseRing(E)) eq 2 and aInvariants(E)[1] ne 0:
        "E must be ordinary over GF(2)(t)";
    aa := aInvariants(E);
    require &and[Denominator(aa[j]) eq 1 and
        Degree(Numerator(aa[j])) le 2*i : j -> i in [1, 2, 3, 4, 6]]:
        "E must have polynomial coefficients of degrees at most 2,4,6,8,12";
    require Type(Precision) eq RngIntElt and Precision ge 2:
        "Precision must be an integer at least 2";
    require Type(Column) eq RngIntElt and Column in {0, 1, 2}:
        "Column must be 0, 1 or 2";
    f, v, basis, a, d, r := ordinary_descent_data(E);
    require Column eq 0 or v eq 2: "A single column requires v = 2";
    M := ZeroMatrix(GF(2), v, v);
    if v le 1 then return M, f, v; end if;
    columns := Column eq 0 select [1..v] else [Column];
    ms := [];
    hs := [];
    for b in [basis[j] : j in columns] do
        m, h := global_norm_lift(b, d);
        Append(~ms, m);
        Append(~hs, h);
    end for;
    K := BaseRing(E);
    P<w> := PolynomialRing(K);
    F<T> := ext<K | w - K.1>;
    places := {Poles(T)[1]};
    // Normalization can put good supersingular places among the poles of d.
    for h in [a, d] cat ms cat basis do
        if h ne 0 then places join:= Set(Zeros(F!h) cat Poles(F!h)); end if;
    end for;
    for pl in places do
        L, mpp := Completion(F, pl : Precision := Precision);
        mp := map<K -> L | q :-> mpp(F!q)>;
        bl := [mp(b) : b in basis];
        if &and[artin_schreier_root(b, Precision) : b in bl] then continue; end if;
        infinity := Valuation(F!K.1, pl) lt 0;
        local_matrix := ZeroMatrix(GF(2), v, v);
        for colidx -> j in columns do
            l := local_kummer_lift(aa, r, d, ms[colidx], mp, infinity, Precision);
            for i in [1..v] do
                local_matrix[i, j] := residue_symbol(bl[i], l);
            end for;
            assert local_matrix[j, j] eq residue_symbol(mp(ms[colidx]), mp(hs[colidx]));
        end for;
        M +:= local_matrix;
    end for;
    if Column ne 0 then M[Column, 3 - Column] := M[3 - Column, Column]; end if;
    assert M eq Transpose(M);
    assert &and[M[i, i] eq 0 : i in [1..v]];
    return M, f, v;
end intrinsic;

intrinsic Sha2Candidates(ordinary::BoolElt, f::RngIntElt, v::RngIntElt,
    rank::RngIntElt, orders::SeqEnum : Defect := -1) -> Tup
{The tuple <status, dimensions, defects, surviving orders> from ordinary
Selmer dimensions f, v, rank, and finite Sha orders; Defect defaults to -1 (unknown)}
    require not IsEmpty(orders) and
        &and[Type(n) eq RngIntElt and n gt 0 : n in orders]:
        "orders must be positive integers";
    if not ordinary then
        require Defect eq -1: "Supersingular pairing is not applicable";
        return <"not_applicable", [], [], orders>;
    end if;
    require Min([f, v, rank]) ge 0: "Invalid Selmer dimensions or rank";
    upper := f + v - rank - 1;
    require upper ge 0: "Negative Selmer upper bound";
    require Type(Defect) eq RngIntElt and
        (Defect eq -1 or (IsEven(Defect) and 0 le Defect and Defect le Min(v, upper))):
        "Defect must be -1 or an even integer between 0 and min(v, upper)";
    defects := [];
    dimensions := {};
    survivors := {};
    for c in [0..Min(v, upper) by 2] do
        if Defect ne -1 and Defect ne c then continue; end if;
        d := upper - c;
        compatible := {n : n in orders |
            d eq 0 select IsOdd(n) else Valuation(n, 2) ge d};
        if not IsEmpty(compatible) then
            Append(~defects, c);
            Include(~dimensions, d);
            survivors join:= compatible;
        end if;
    end for;
    require not IsEmpty(defects): "Empty feasible defect intersection";
    return <#dimensions eq 1 select "exact" else "bound", Sort(Setseq(dimensions)),
        defects, [n : n in orders | n in survivors]>;
end intrinsic;
