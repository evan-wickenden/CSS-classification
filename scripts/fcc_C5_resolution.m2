load(currentFileDirectory | "../lib/constraint_modules.m2");
load(currentFileDirectory | "../lib/dual_homology.m2");
load(currentFileDirectory | "../models/fcc.m2");
R = (ZZ/2)[x,y,z];
c5Data = augmentationConstraintData(fccC5Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
S5 = c5Data#"fusionModule";
resolution5 = fusionResolutionData S5;
F5 = resolution5#"rawResolution";
assert(resolution5#"resolutionRanks" == {9,17,8});
assert(Ext^3(S5,R) == 0);
print "PASS: polynomial resolution ranks (degrees 0,1,2): {9,17,8}.";
print "After localization and shifting to fusion degrees -1,0,1: R^8 -> R^17 -> R^9.";
print "The hyperbolic presentation has 17 qubits and 17 stabilizer generators per cell.";
-- scripts/fcc_duality.m2 independently verifies the explicit C5/C8 duality.
