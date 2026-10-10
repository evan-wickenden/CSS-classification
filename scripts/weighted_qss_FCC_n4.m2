-- Actual FCC at order four: full reduced integer map, not lifted n=2 blocks.
load(currentFileDirectory | "../lib/weighted_qss.m2");
load(currentFileDirectory | "../models/fcc.m2");
fccInput = fccReducedConstraintData();
qssFCC4 = weightedQSS(4,fccInput#"matrix",fccInput#"sectorColumns");
expectedDirectFCC4 = {toList(20:4),{2,2,2,4,4,4,4,4},{4,4,4,4,4},{2,2,2,4},{2},{2},{}};
assert(qssFCC4#"factors" == expectedDirectFCC4);
R = (ZZ/4)[x,y,z];
fccData = augmentationConstraintData(fccInput#"matrix",fccPlaneIdeals R,
    fccInput#"sectorColumns",fccAugmentationIdeal R);
polynomialFCC4 = weightedQSSModules(fccData#"omega",fccData#"sectorInclusions");
assert(apply(polynomialFCC4#"quotients",ww -> qssAugmentationFactors(ww,4)) == qssFCC4#"factors");
qssFCC4Full = new HashTable from {
    "fusionOrder" => 4,
    "factors" => apply(qssFCC4#"factors",ff -> sort(ff|ff)),
    "intrinsicWeights" => qssFCC4#"intrinsicWeights"
    };
printWeightedQSS("FCC direct sector",qssFCC4);
printWeightedQSS("Full self-dual FCC (both CSS sectors)",qssFCC4Full);
print "PASS: polynomial modules and finite calculation agree with the published FCC sequence.";
-- Expected sequence: Table 3/Eq.91, https://arxiv.org/html/2412.14320v2
