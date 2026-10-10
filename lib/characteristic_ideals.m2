-- Characteristic ideal I(d): all minors at the largest nonzero minor size.
-- This library does not create or change the coefficient ring. It retains
-- the entire determinantal ideal: no prime selection, radical, fraction
-- field, gcd, or truncation of the minors is used.
-- Return keys: rank, ideal (equivalent GB generators), minorIdeal (all minors).

-- Descend through minor sizes until the first nonzero ideal appears.
-- Dynamic is a cached cofactor algorithm: no pivot division is used.
-- Every minor at a tested size is included (no MinorLimit).
-- The Groebner basis is computed over the matrix's input coefficient ring.
-- At rank zero, use the standard convention I_0(d)=R.
-- Documentation:
-- https://macaulay2.com/doc/Macaulay2/share/doc/Macaulay2/Macaulay2Doc/html/_minors_lp..._cm__Strategy_eq_gt..._rp.html

characteristicData = (label, A) -> (
    print "";
    print label;
    print("  Matrix size: " | toString(numrows A) | " x " |
        toString(numcols A));
    coefficientRing := ring A;
    rr := min(numrows A, numcols A);
    jj := ideal(0_coefficientRing);
    while rr > 0 and jj == ideal(0_coefficientRing) do (
        print("  Computing all minors of size " | toString rr | " ...");
        jj = minors(rr,A, Strategy => Dynamic);
        if jj == ideal(0_coefficientRing) then rr = rr-1;
    );
    if rr == 0 then jj = ideal(1_coefficientRing);
    -- Keep both the full minor ideal and an equivalent GB-generated ideal.
    gbIdeal := ideal gens gb jj;
    print("  Determinantal rank: " | toString rr);
    print("  Characteristic ideal I(d) = I_" | toString rr | "(d)");
    print "  Groebner-basis generators in the input ring:";
    print gens gbIdeal;
    new HashTable from {
        "rank" => rr,
        "ideal" => gbIdeal,
        "minorIdeal" => jj
    }
    );
