-- Focused regression checks for integral coefficients and rank-zero convention.
-- M2 --script /path/to/this/test.m2
load(currentFileDirectory | "../lib/characteristic_ideals.m2");
T = ZZ[u];

-- This ideal is neither its gcd (1) nor its rational-coefficient extension.
-- The test detects inadvertently discarding minors or inverting integers.
allMinors = characteristicData("Integral nonprincipal ideal",matrix{{2_T,u}});
assert(allMinors#"rank" == 1);
assert(allMinors#"ideal" == ideal(2_T,u));
assert(allMinors#"minorIdeal" == ideal(2_T,u));
assert(allMinors#"ideal" != ideal(1_T));

-- A rectangular zero map uses I_0=the whole coefficient ring.
zeroMap = characteristicData("Rank-zero convention",map(T^2,T^3,0));
assert(zeroMap#"rank" == 0);
assert(zeroMap#"ideal" == ideal(1_T));

-- The routine must descend past vanishing maximal minors.
deficient = characteristicData("Rank-deficient integral map",matrix{{2_T,0_T},{0_T,0_T}});
assert(deficient#"rank" == 1);
assert(deficient#"ideal" == ideal(2_T));
print "All characteristic-ideal regression tests passed.";
