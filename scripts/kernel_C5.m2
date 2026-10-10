-- Polynomial C5 fusion kernel; no translation variable is inverted.
load(currentFileDirectory | "../lib/constraint_modules.m2");
load(currentFileDirectory | "../models/fcc.m2");
R = (ZZ/2)[x,y,z];
c5Data = augmentationConstraintData(fccC5Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
Q = c5Data#"planeChargeModule";
C = c5Data#"constraintModule";
omega5 = c5Data#"omega";
K5 = c5Data#"fusionKernel";
S5 = c5Data#"fusionModule";
inclusion5 = c5Data#"fusionInclusion";
kernelGenerators = matrix inclusion5;
kernelPresentation = presentation S5;
assert isSurjective omega5;
assert(dim S5 == 1 and numgens S5 == 9);
-- Independent generation check: lift finite constant relations and the
-- single-sector augmentation kernels. This checks this kernel only.
constantRelations = gens kernel sub(fccC5Integer,ZZ/2);
translations = diagonalMatrix{x-1,x-1,x-1,y-1,y-1,y-1,z-1,z-1,z-1,z-1,z-1,z-1,z-1};
expected = sub(constantRelations,R) | translations;
assert(K5 == image map(Q,R^(numcols expected),expected));
print "R=F_2[x,y,z]; C is the constraint target, S5=ker(omega5) is the fusion module.";
print "C5 kernel generators in the plane-charge coordinates:";
print kernelGenerators;
print "S5 presentation (columns are relations):";
print kernelPresentation;
print "PASS: polynomial kernel, embedding, and independent generating-set checks.";
