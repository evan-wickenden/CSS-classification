-- Actual FCC model at fusion order four, using its reduced constraint map.
--     M2 --script weighted_qss_FCC_n4.m2
-- Keep weighted_qss.m2 in the same directory.
-- This is the integral FCC matrix, not a lift of the n=2 C5/C8 summands.
-- The omitted free planon summands do not affect any weighted quotient.

load(currentFileDirectory | "weighted_qss.m2");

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

fccInput = fccReducedConstraintData();
qssFCC4 = weightedQSS(4,fccInput#"matrix",fccInput#"sectorColumns");
printWeightedQSS("FCC direct sector",qssFCC4);

-- Published full FCC result, divided into its two identical CSS sectors:
-- Table 3 and Eq. (91), https://arxiv.org/html/2412.14320v2
expectedDirectFCC4 = {
    toList(20:4), {2,2,2,4,4,4,4,4}, {4,4,4,4,4},
    {2,2,2,4}, {2}, {2}, {}
    };
assert(qssFCC4#"factors" == expectedDirectFCC4);
qssFCC4Full = new HashTable from {
    "fusionOrder" => 4,
    "factors" => apply(qssFCC4#"factors", ff -> sort(ff | ff)),
    "intrinsicWeights" => qssFCC4#"intrinsicWeights"
    };
printWeightedQSS("Full self-dual FCC (both CSS sectors)",qssFCC4Full);

-- Independent direct computation over the requested polynomial ring.
R = (ZZ/4)[x,y,z];
planeIdeals = {
    ideal(y-1,z-1), ideal(z-1,x-1), ideal(x-1,y-1),
    ideal(z-x,z-y), ideal(z-x,y*z-1),
    ideal(x*z-1,z-y), ideal(x*z-1,y*z-1)
    };
planeRanks = {8,8,8,4,4,4,4};
planeModules = apply(7, a -> directSum apply(planeRanks#a,
    j -> coker gens(planeIdeals#a)));
Q = directSum planeModules;
augmentationIdeal = ideal(x-1,y-1,z-1);
C = directSum apply(20, j -> coker gens augmentationIdeal);
omegaFCC4 = map(C,Q,sub(fccInput#"matrix",R));
print "Checking all supported kernels directly over (ZZ/4)[x,y,z] ...";
polynomialFCC4 = weightedQSSModules(omegaFCC4,apply(7, a -> Q_[a]));
assert(apply(polynomialFCC4#"quotients", ww -> qssAugmentationFactors(ww,4))
    == qssFCC4#"factors");
print "PASS: polynomial modules, integer computation, and published FCC sequence agree.";

-- Additional use, after loading this script:
--   weightedQSS(8,fccInput#"matrix",fccInput#"sectorColumns")
--   (polynomialFCC4#"quotients")#3  -- W_4 as an R-module
