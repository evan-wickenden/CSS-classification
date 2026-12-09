-- Model-specific direct dual-complex certificates; see lib/dual_homology.m2.
-- Each certificate retains the polynomial resolution, its twisted Laurent dual,
-- the homology isomorphism and its inverse. FA and F5 are the localized sources.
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
localizeToL = map(L,R,apply(gens R,v -> sub(v,L)));
SA7Laurent = coker sub(presentation(a7Data#"fusionModule"),L);
SB7Laurent = coker sub(presentation(b7Data#"fusionModule"),L);
S5Laurent = coker sub(presentation(c5Data#"fusionModule"),L);
S8Laurent = coker sub(presentation(c8Data#"fusionModule"),L);

-- Start from the two resolutions used in the manuscript's code definitions.
A7duality = certifyExplicitDuality(a7Data#"fusionModule",SB7Laurent,anti);
C5duality = certifyExplicitDuality(c5Data#"fusionModule",S8Laurent,anti);
FA = localizeToL(A7duality#"fusionResolution");
F5 = localizeToL(C5duality#"fusionResolution");
assert(C5duality#"resolutionRanks" == {9,17,8});
printDualityCertificate("A7 -> B7",A7duality);
printDualityCertificate("C5 -> C8",C5duality);

-- Independently verify the reverse directions on their own polynomial resolutions.
C8duality = certifyExplicitDuality(c8Data#"fusionModule",S5Laurent,anti);
-- Appendix B.2 gives the ranks of this particular polynomial resolution.
assert(C8duality#"resolutionRanks" == {8,18,10});
B7duality = certifyExplicitDuality(b7Data#"fusionModule",SA7Laurent,anti);
printDualityCertificate("C8 -> C5",C8duality);
printDualityCertificate("B7 -> A7",B7duality);
print "PASS: all four n=2 FCC dual-complex certificates.";
