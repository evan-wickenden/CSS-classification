load(currentFileDirectory | "../lib/constraint_modules.m2");
load(currentFileDirectory | "../lib/weighted_qss.m2");
load(currentFileDirectory | "../models/fcc.m2");
-- Hand-computable constraint: (Z/4)^2 / <(2,2)> = Z/2 + Z/4.
Qtest = directSum{coker matrix{{4}},coker matrix{{4}}};
Stest = image map(Qtest,ZZ^1,matrix{{2},{2}});
chargeTest = inducedMap(Qtest,Stest);
fromCharge = constraintFromChargeMap(chargeTest,apply(2,a -> Qtest_[a]));
assert(qssCyclicFactors(fromCharge#"constraintModule") == {2,4});
assert(fromCharge#"invisibleFusion" == 0);
assert(qssCyclicFactors(fromCharge#"fusionModule") == {2});
-- Invisible source sectors are recorded rather than silently discarded.
sourceWithInvisible = directSum{Stest,coker matrix{{2}}};
noninjectiveCharge = chargeTest * sourceWithInvisible^[0];
withInvisible = constraintFromChargeMap(noninjectiveCharge,apply(2,a -> Qtest_[a]));
assert(qssCyclicFactors(withInvisible#"invisibleFusion") == {2});
assert(qssCyclicFactors(withInvisible#"constraintModule") == {2,4});
-- Two identity plane-charge quotients give a diagonal Z/4 in (Z/4)^2.
Sdiagonal = coker matrix{{4}};
fromQuotients = constraintFromPlaneChargeMaps{id_Sdiagonal,id_Sdiagonal};
assert(qssCyclicFactors(fromQuotients#"constraintModule") == {4});
fromKernels = constraintFromFusionKernels(Sdiagonal,{kernel id_Sdiagonal,kernel id_Sdiagonal});
assert(qssCyclicFactors(fromKernels#"constraintModule") == {4});
R = (ZZ/2)[x,y,z];
-- In source order (z+,x+,y+,3), Eq. (79) specifies the transverse actions
-- of x,y,z on each diagonal charge. Their kernels are the four plane ideals.
T = (ZZ/2)[t,u]/ideal(t*u-1);
diagonalActions = {{t,t,u},{u,t,t},{t,u,t},{u,u,u}};
assert(apply(diagonalActions,images -> kernel map(T,R,images)) == drop(fccPlaneIdeals R,3));
-- Recover the actual C5 constraint from its polynomial fusion module and
-- sector quotient maps; this checks C and S are not interchanged in the API.
c5Data = augmentationConstraintData(fccC5Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
Q5 = c5Data#"planeChargeModule";
planeMaps5 = apply(7,a -> Q5^[a] * c5Data#"fusionInclusion");
recovered5 = constraintFromPlaneChargeMaps planeMaps5;
assert(recovered5#"invisibleFusion" == 0);
assert(qssAugmentationFactors(recovered5#"constraintModule",2) == {2,2,2,2,2});
print "PASS: supplied charge maps/annihilator kernels recover the constraint cokernel, including invisible-source handling.";
