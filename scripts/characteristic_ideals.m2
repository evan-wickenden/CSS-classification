-- Claim: the two four-planar X-cube complexes have the same characteristic
-- ideal for all four differentials, over the integral Laurent ring.
-- Works from any current directory: M2 --script /path/to/this/script.m2
load(currentFileDirectory | "../lib/characteristic_ideals.m2");
load(currentFileDirectory | "../models/four_planar.m2");

fourPlanar = fourPlanarModel();
assert(fourPlanar#"d0I" * fourPlanar#"d1I" == 0);
assert(fourPlanar#"d0II" * fourPlanar#"d1II" == 0);


-- Regression against the archived variant-i sign error: the verified repair
-- changes only f_x,f_y,f_z signs and leaves all minor ideals and coker(M_x)
-- unchanged. Reconstruct the archived matrix by the same involutive sign map.
fourPlanarRing = fourPlanar#"ring";
correctionSigns = diagonalMatrix {1_fourPlanarRing,-1_fourPlanarRing,
    1_fourPlanarRing,-1_fourPlanarRing,1_fourPlanarRing,-1_fourPlanarRing};
archivedMxI = fourPlanar#"MxI" * correctionSigns;
archivedD1I = fourPlanar#"dagger" archivedMxI;
assert(image archivedMxI == image(fourPlanar#"MxI"));
scan(1..3,j -> assert(
    minors(j,archivedD1I,Strategy=>Dynamic) ==
    minors(j,fourPlanar#"d1I",Strategy=>Dynamic)));

print "Base ring: ZZ[x^{+/-1},y^{+/-1},z^{+/-1}]";
print "Inverse-coordinate notation: xb=x^-1, yb=y^-1, zb=z^-1.";
latestZ = characteristicData("4XC-ii: d_0 = M_z", fourPlanar#"d0II");
latestXdagger = characteristicData("4XC-ii: d_1 = M_x^dagger", fourPlanar#"d1II");
earlierZ = characteristicData("4XC-i: d_0 = M_z", fourPlanar#"d0I");
earlierXdagger = characteristicData("4XC-i: d_1 = M_x^dagger", fourPlanar#"d1I");

-- Keep the original interactive result names available after loading.
ILatestZ = latestZ#"ideal";
ILatestXdagger = latestXdagger#"ideal";
IEarlierZ = earlierZ#"ideal";
IEarlierXdagger = earlierXdagger#"ideal";
assert(latestZ#"rank" == 4);
assert(latestXdagger#"rank" == 8);
assert(earlierZ#"rank" == 3);
assert(earlierXdagger#"rank" == 3);
assert(ILatestZ == ILatestXdagger);
assert(ILatestZ == IEarlierZ);
assert(ILatestZ == IEarlierXdagger);
print "";
print "Verified: ranks (4,8,3,3); all four characteristic ideals are equal.";
print "Both chain conditions and sign-correction invariance checks passed.";
print("Common Groebner-basis generator count: " | toString numgens ILatestZ);
print "Ideals: ILatestZ, ILatestXdagger, IEarlierZ, IEarlierXdagger.";
print "Pruned cokernel of M_x for variant ii:";
print prune cokernel fourPlanar#"MxII";
print "Pruned cokernel of M_x for variant i:";
print prune cokernel fourPlanar#"MxI";
