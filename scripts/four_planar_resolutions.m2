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

-- Rows give the charges in the x, y, z and diagonal plane quotients.
-- In the diagonal quotient x=y=z; all four rows agree at augmentation.
planeParameters = {1_R,1_R,1_R,z};
chargeMatrices = new HashTable from {
    "I"  => matrix apply(planeParameters,t -> {1_R,t,t^2}),
    "II" => matrix apply(planeParameters,t -> {1_R,-t,t^2,-t^3})
    };
fourPlanarFusionModules = new HashTable from apply({"I","II"}, label -> (
    d0 := fp#("d0" | label);
    d1 := fp#("d1" | label);
    assert(d0*d1 == 0);
    assert(kernel d1 == 0);
    assert(kernel d0 == image d1);
    fusionModule := coker d0;
    chargeMap := map(source omega,fusionModule,chargeMatrices#label);
    assert(isWellDefined chargeMap);
    assert(isInjective chargeMap);
    assert(image chargeMap == constraintData#"fusionKernel");
    print("PASS variant " | label | ": exact in degrees 1 and 0; the plane-charge map identifies coker(d0) with ker(omega) over the integral Laurent ring.");
    label => fusionModule
    ));
