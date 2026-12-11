-- C5/C8 are the n=2 FCC blocks; their integer lifts at other orders make no
-- assertion about physical duality or an FCC decomposition at those orders.
load(currentFileDirectory | "../lib/weighted_qss.m2");
load(currentFileDirectory | "../models/fcc.m2");
fusionOrder = 2;
R = (ZZ/fusionOrder)[x,y,z];
c5Data = augmentationConstraintData(fccC5Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
c8Data = augmentationConstraintData(fccC8Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
qssC5 = weightedQSS(fusionOrder,fccC5Integer,fccSmallSectorColumns);
qssC8 = weightedQSS(fusionOrder,fccC8Integer,fccSmallSectorColumns);
polynomialC5 = weightedQSSModules(c5Data#"omega",c5Data#"sectorInclusions");
polynomialC8 = weightedQSSModules(c8Data#"omega",c8Data#"sectorInclusions");
assert(apply(polynomialC5#"quotients",ww -> qssAugmentationFactors(ww,fusionOrder)) == qssC5#"factors");
assert(apply(polynomialC8#"quotients",ww -> qssAugmentationFactors(ww,fusionOrder)) == qssC8#"factors");
if fusionOrder == 2 then (
    assert(apply(qssC5#"factors",length) == {8,4,1,0,0,0,0});
    assert(apply(qssC8#"factors",length) == {5,3,3,3,0,0,0});
    );
printWeightedQSS("7PT X sector (S5)",qssC5);
printWeightedQSS("7PT Z sector (S8)",qssC8);
print "PASS: both polynomial-module calculations agree with finite abelian calculations.";
