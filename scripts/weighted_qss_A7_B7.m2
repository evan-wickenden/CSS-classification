-- Order-two seven-planar X-cube, with one plane-charge coordinate per
-- orientation in each CSS sector.
load(currentFileDirectory | "../lib/weighted_qss.m2");
load(currentFileDirectory | "../models/fcc.m2");
R = (ZZ/2)[x,y,z];

checkSector = (mat, expectedDimensions, expectedWeights) -> (
    finite := weightedQSS(2,mat,fccXcubeSectorColumns);
    data := augmentationConstraintData(mat,fccPlaneIdeals R,
        fccXcubeSectorColumns,fccAugmentationIdeal R);
    polynomial := weightedQSSModules(data#"omega",data#"sectorInclusions");
    assert(apply(polynomial#"quotients",q -> qssAugmentationFactors(q,2)) == finite#"factors");
    assert(apply(finite#"factors",length) == expectedDimensions);
    assert(finite#"intrinsicWeights" == expectedWeights);
    finite
    );

qssA7 = checkSector(fccA7Integer,{6,0,0,0,0,0,0},{2});
qssB7 = checkSector(fccB7Integer,{1,1,1,1,1,1,0},{7});

-- In the full code, coordinates from both sectors in the same orientation
-- count only once toward the weight.
fullColumns = apply(fccXcubeSectorColumns, cc ->
    cc | apply(cc,j -> numcols(fccA7Integer)+j));
qss7Xc = weightedQSS(2,fccA7Integer ++ fccB7Integer,fullColumns);
assert(qss7Xc#"factors" == apply(qssA7#"factors",qssB7#"factors",(a,b) -> sort(a|b)));
assert(apply(qss7Xc#"factors",length) == {7,1,1,1,1,1,0});
assert(qss7Xc#"intrinsicWeights" == {2,7});

printWeightedQSS("7Xc X sector (S_A)",qssA7);
printWeightedQSS("7Xc Z sector (S_B)",qssB7);
printWeightedQSS("Full 7Xc",qss7Xc);
print "PASS: sector and full-code weighted QSS for the order-two seven-planar X-cube.";
