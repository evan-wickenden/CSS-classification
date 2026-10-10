-- Weighted QSS of S(5) = ker C_5 over R = F_2[x,y,z].
-- Keep this file beside kernel_C5.m2, and run in a fresh session:
--     M2 --script weighted_qss_C5.m2
-- or load "weighted_qss_C5.m2" to retain the computed modules.
-- The companion first prints its kernel calculation; the QSS table follows.
--
-- Weight counts nonzero ORIENTATION BLOCKS, not individual coordinates.
-- S^(w) = sum_{|A| <= w} ker(omega5 restricted to Q_A), embedded in Q.
-- W_w = S(5)/S^(w), for w=1,...,7.
-- Definition: Planon-modular fracton orders, Sec. III, Eqs. (10)-(11):
-- https://arxiv.org/html/2412.14320v2#S3
-- This computes the C_5 sector only, not its hyperbolic/paired theory.

load (currentFileDirectory | "kernel_C5.m2");

orientationNames = {"x","y","z","0","1","2","3"};
orientationColumns = {{0,1,2},{3,4,5},{6,7,8},{9},{10},{11},{12}};
orientations = toList(0..6);
columnsFor = aa -> flatten apply(aa, a -> orientationColumns#a);

-- Compute each restricted kernel over the polynomial ring, then include it
-- into Q. The target C always retains the trivial translation action.
supportedKernel = aa -> (
    cc := columnsFor aa;
    QA := directSum apply(cc, j -> coker gens(sectorIdeals#j));
    embedding := map(Q,QA,(id_(R^13))_cc);
    restricted := map(C,QA,C5_cc);
    assert isWellDefined embedding;
    assert isWellDefined restricted;
    KA := kernel restricted;
    image(embedding * inducedMap(QA,KA))
    );

-- Independent finite-field calculation. All seven column blocks are
-- injective over F_2, so quotienting out single-orientation kernels amounts
-- to evaluating the translation parameter at 1 in each sector. Thereafter
-- W_w = ker(C5 over F_2) / sum_{|A|<=w} ker(C5_A over F_2).
-- Each restricted finite kernel must be embedded in the SAME F_2^13.
kk = coefficientRing R;
C5overF2 = sub(C5,kk);
finiteKernel = kernel C5overF2;
scan(orientationColumns, cc -> assert(rank(C5overF2_cc) == #cc));
finiteSupportedKernel = aa -> (
    cc := columnsFor aa;
    image((id_(kk^13))_cc * gens kernel(C5overF2_cc))
    );

SbyWeight = new MutableHashTable;
WbyWeight = new MutableHashTable;
finiteWbyWeight = new MutableHashTable;
weightedDimensions = new MutableHashTable;
lowWeight = image map(Q,R^0,0);
finiteLowWeight = image map(kk^13,kk^0,0);

print "";
print "Weighted QSS for the C_5 sector: W_w = S(5)/S^(w)";
print "w   dim_F2(W_w)   abelian group";
scan(1..7, ww -> (
    scan(subsets(orientations,ww), aa -> (
        lowWeight = lowWeight + supportedKernel aa;
        finiteLowWeight = finiteLowWeight + finiteSupportedKernel aa;
        ));
    SbyWeight#ww = lowWeight;
    WbyWeight#ww = prune(K5/lowWeight);
    finiteWbyWeight#ww = prune(finiteKernel/finiteLowWeight);
    wwModule := WbyWeight#ww;
    -- Certify that the quotients are finite and translations act trivially.
    scan({x-1,y-1,z-1}, tt -> assert(tt * id_wwModule == 0));
    dd := numcols basis wwModule;
    weightedDimensions#ww = dd;
    assert(dd == numcols basis(finiteWbyWeight#ww));
    if ww > 1 then assert(dd <= weightedDimensions#(ww-1));
    print(toString ww | "   " | toString dd | "            " |
        (if dd == 0 then "0" else "(Z/2)^" | toString dd));
    ));
assert(SbyWeight#7 == K5);
assert(WbyWeight#7 == 0);

weightedQSS = apply(1..7, ww -> WbyWeight#ww);
weightedQSSDimensions = apply(1..7, ww -> weightedDimensions#ww);
intrinsicWeights = select(toList(2..7), ww ->
    weightedDimensions#(ww-1) > weightedDimensions#ww);
print("Dimension sequence: " | toString weightedQSSDimensions);
print("Intrinsic weights (excluding planons): " | toString intrinsicWeights);
print "All polynomial-module and independent finite-field checks passed.";

-- Interactive results (weight-indexed tables use indices 1,...,7):
--     WbyWeight#2             -- W_2 as an R-module
--     SbyWeight#3             -- S^(3) as a submodule of Q
--     presentation(WbyWeight#2)
--     basis(WbyWeight#2)      -- an F_2 basis
--     weightedQSSDimensions  -- dimensions in order w=1,...,7
--     intrinsicWeights
