-- C5 polynomial weighted quotients, checked against the finite exact method.
load(currentFileDirectory | "../lib/weighted_qss.m2");
load(currentFileDirectory | "../models/fcc.m2");
R = (ZZ/2)[x,y,z];
c5Data = augmentationConstraintData(fccC5Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
polynomialC5 = weightedQSSModules(c5Data#"omega",c5Data#"sectorInclusions");
qssC5 = weightedQSS(2,fccC5Integer,fccSmallSectorColumns);
assert(apply(polynomialC5#"quotients",ww -> qssAugmentationFactors(ww,2)) == qssC5#"factors");
weightedQSSDimensions = apply(qssC5#"factors",length);
assert(weightedQSSDimensions == {8,4,1,0,0,0,0});
printWeightedQSS("C5 direct sector",qssC5);
print "PASS: polynomial and finite weighted quotients agree.";
