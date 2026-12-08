-- FCC-specific matrices and plane ideals. No module algorithms live here.
-- C5/C8 are the n=2 blocks. At other orders their integer lifts do not
-- assert an FCC decomposition or a physical duality.
fccOrientationNames = {"x","y","z","0","1","2","3"};
fccSmallSectorColumns = {{0,1,2},{3,4,5},{6,7,8},{9},{10},{11},{12}};
fccXcubeSectorColumns = apply(7,j->{j});
fccPlaneIdeals = rr -> (
    if numgens rr != 3 then error "The FCC polynomial presentation needs three translation variables.";
    xx := rr_0; yy := rr_1; zz := rr_2;
    -- Source order (++,+-,-+,--): the in-plane translations are z*x^s, z*y^t.
    {ideal(yy-1,zz-1),ideal(zz-1,xx-1),ideal(xx-1,yy-1),
     ideal(xx*zz-1,yy*zz-1),ideal(xx*zz-1,zz-yy),
     ideal(zz-xx,yy*zz-1),ideal(zz-xx,zz-yy)}
    );
fccAugmentationIdeal = rr -> ideal apply(gens rr,tt->tt-1);
fccC5Integer = matrix(ZZ,{
    {1,0,0, 1,0,0, 1,0,0, 0,1,0,1},
    {0,1,0, 0,1,0, 0,1,0, 0,0,1,1},
    {0,0,1, 0,0,0, 0,0,0, 1,1,1,1},
    {0,0,0, 0,0,1, 0,0,0, 1,1,1,1},
    {0,0,0, 0,0,0, 0,0,1, 1,1,1,1}
    });
fccC8Integer = matrix(ZZ,{
    {1,0,0, 1,0,0, 1,0,0, 0,0,0,1},
    {0,1,0, 0,0,0, 0,0,0, 0,1,0,1},
    {0,0,1, 0,0,0, 0,0,0, 0,0,1,1},
    {0,0,0, 0,1,0, 0,0,0, 0,1,0,1},
    {0,0,0, 0,0,1, 0,0,0, 0,0,1,1},
    {0,0,0, 0,0,0, 0,1,0, 0,1,0,1},
    {0,0,0, 0,0,0, 0,0,1, 0,0,1,1},
    {0,0,0, 0,0,0, 0,0,0, 1,1,1,1}
    });
fccA7Integer = matrix(ZZ,{{1,1,1,1,1,1,1}});
fccB7Integer = id_(ZZ^6) | matrix(ZZ,apply(6,j->{1}));

fccReducedConstraintData = () -> (
    ii := id_(ZZ^4);
    zz := 0*ii;
    zzcol := map(ZZ^4,ZZ^1,0);
    ff := matrix {
        {1,-1,-1,-1}, {-1,1,-1,-1},
        {-1,-1,1,-1}, {-1,-1,-1,1}
        };
    ee := ff-ii;
    cols := apply(4, a -> map(ZZ^4,ZZ^1,(r,c) -> if r == a then 1 else 0));
    mm := apply(cols, e -> zzcol | e | (ff*e) | zzcol);
    dd := apply(cols, e -> zzcol | zzcol | (ee*e) | (ff*e));
    hh := apply(cols, e -> e | (-ee*e) | zzcol | zzcol);
    allM := mm#0 | mm#1 | mm#2 | mm#3;
    allD := dd#0 | dd#1 | dd#2 | dd#3;
    allH := hh#0 | hh#1 | hh#2 | hh#3;
    omega :=
        (ii | zz | zz | zz | zz | zz | allM) ||
        (zz | zz | ii | zz | zz | zz | allM) ||
        (zz | zz | zz | zz | ii | zz | allM) ||
        (zz | ii | zz | ii | zz | ii | allD) ||
        (zz | zz | zz | zz | zz | zz | allH);
    blocks := {
        toList(0..7), toList(8..15), toList(16..23),
        toList(24..27), toList(28..31), toList(32..35), toList(36..39)
        };
    assert(numrows omega == 20 and numcols omega == 40);
    new HashTable from {"matrix" => omega,"sectorColumns" => blocks}
    );
