-- Model-specific direct dual-complex certificates; see lib/dual_homology.m2.
-- Loading this file retains C8duality/B7duality with maps, inverses and complexes.
load(currentFileDirectory | "../lib/constraint_modules.m2");
load(currentFileDirectory | "../lib/dual_homology.m2");
load(currentFileDirectory | "../models/fcc.m2");
R = (ZZ/2)[x,y,z];
c5Data = augmentationConstraintData(fccC5Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
c8Data = augmentationConstraintData(fccC8Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
a7Data = augmentationConstraintData(fccA7Integer,fccPlaneIdeals R,
    fccXcubeSectorColumns,fccAugmentationIdeal R);
b7Data = augmentationConstraintData(fccB7Integer,fccPlaneIdeals R,
    fccXcubeSectorColumns,fccAugmentationIdeal R);
-- The polynomial resolutions are localized flatly to the exact Laurent ring.
-- Explicit inverse variables make the antipode visible in every differential.
L = R[X,Y,Z]/ideal(x*X-1,y*Y-1,z*Z-1);
anti = map(L,R,{X,Y,Z});
assert(anti x * sub(x,L) == 1 and anti y * sub(y,L) == 1 and anti z * sub(z,L) == 1);
S5Laurent = coker sub(presentation(c5Data#"fusionModule"),L);
SA7Laurent = coker sub(presentation(a7Data#"fusionModule"),L);
C8duality = certifyExplicitDuality(c8Data#"fusionModule",S5Laurent,anti);
-- Appendix B.2 gives the ranks of this particular polynomial resolution.
assert(C8duality#"resolutionRanks" == {8,18,10});
B7duality = certifyExplicitDuality(b7Data#"fusionModule",SA7Laurent,anti);
printDualityCertificate("C8 -> C5",C8duality);
printDualityCertificate("B7 -> A7",B7duality);
print "PASS: both explicit n=2 FCC dual-complex certificates.";
