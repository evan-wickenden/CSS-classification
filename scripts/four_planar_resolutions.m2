-- Integral Laurent-ring certificates for both four-planar presentations.
load(currentFileDirectory | "../lib/constraint_modules.m2");
load(currentFileDirectory | "../models/four_planar.m2");
fp = fourPlanarModel();
R = fp#"ring";
use R;
planeIdeals = {ideal(1-y,1-z), ideal(1-z,1-x), ideal(1-x,1-y), ideal(x-z,y-z)};
constraintData = augmentationConstraintData(
    matrix(ZZ,{{-1,1,0,0},{-1,0,1,0},{-1,0,0,1}}),
    planeIdeals, {{0},{1},{2},{3}}, ideal(1-x,1-y,1-z));
omega = constraintData#"omega";
assert(isSurjective omega);

-- Charge maps from the revised Appendix B, in x, y, z, diagonal row order.
-- Compared with the earlier normalization, the diagonal rows are multiplied
-- by z^(-2) and z^(-3), respectively. These units augment to one, so the
-- change of basis on the diagonal summand of Q preserves omega.
planeParameters = {1_R,1_R,1_R,zb};
chargeMatrices = new HashTable from {
    "I"  => matrix apply(planeParameters,t -> {t^2,t,1_R}),
    "II" => matrix apply(planeParameters,t -> {t^3,-t^2,t,-1_R})
    };
fourPlanarFusionModules = new HashTable from apply({"I","II"}, label -> (
    d0 := fp#("d0" | label);
    d1 := fp#("d1" | label);
    assert(d0*d1 == 0);
    assert(kernel d1 == 0);
    assert(kernel d0 == image d1);
    pi := map(source omega,target d0,chargeMatrices#label);
    assert(pi*d0 == 0 and omega*pi == 0);
    assert(kernel pi == image d0);
    assert(image pi == constraintData#"fusionKernel");
    fusionModule := coker d0;
    chargeMap := map(source omega,fusionModule,chargeMatrices#label);
    assert(isWellDefined chargeMap);
    assert(isInjective chargeMap);
    assert(image chargeMap == constraintData#"fusionKernel");
    print("PASS variant " | label | ": the integral sequence 0 -> F1 -> F0 -> F-1 -> Q -> C -> 0 is exact; coker(d0) maps isomorphically onto ker(omega).");
    label => fusionModule
    ));
