-- Codex, 2026-12-08. Replay exported certificate without res or Hom search.
load(currentFileDirectory | "../lib/constraint_modules.m2");
load(currentFileDirectory | "../models/fcc.m2");
inputPath = getenv "FCC_PRESENTATION_INPUT";
if inputPath == "" then inputPath = currentFileDirectory | "../certificates/presentation-data.m2";
load inputPath;
plain = m -> map(L^(numrows m),L^(numcols m),m);
a=plain a; b=plain b; d0G=plain d0G; d1G=plain d1G;
sigmaX=plain sigmaX; sigmaZ=plain sigmaZ;
antiL = map(L,L,{x,y,z,X,Y,Z});
assert(antiL x == X and antiL y == Y and antiL z == Z);
assert(antiL X == x and antiL Y == y and antiL Z == z);
dagger = aa -> transpose(antiL aa);
assert(numrows a == 9 and numcols a == 17);
assert(numrows b == 17 and numcols b == 8);
assert(a*b == 0);
assert(d0G == dagger b and d1G == dagger a);
assert(d0G*d1G == 0);
assert(sigmaX == dagger a and sigmaZ == b);
assert(numrows sigmaX == 17 and numcols sigmaX == 9);
assert(numrows sigmaZ == 17 and numcols sigmaZ == 8);
assert(dagger(sigmaX)*sigmaZ == 0);
assert(kernel dagger(sigmaX) == image sigmaZ);
assert(kernel dagger(sigmaZ) == image sigmaX);
assert(kernel sigmaX == 0 and kernel sigmaZ == 0);
-- The X checks label the generators of S5. Compare relations in that basis.
c5Data = augmentationConstraintData(fccC5Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
s5Relations = plain sub(presentation(c5Data#"fusionModule"),L);
assert(numrows s5Relations == numcols sigmaX);
assert(image dagger(sigmaX) == image s5Relations);
-- The Z-sector certificate identifies coker(b-dagger) with S8.
c8Data = augmentationConstraintData(fccC8Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
S8 = coker sub(presentation(c8Data#"fusionModule"),L);
assert(entries matrix presentation S8 == entries targetRelations);
H = coker dagger(sigmaZ);
phi = map(S8,H,phiMatrix);
psi = map(H,S8,inverseMatrix);
assert(isWellDefined phi and isWellDefined psi);
assert(phi*psi == id_S8 and psi*phi == id_H);
assert(kernel phi == 0 and coker phi == 0);
print "PASS: X-sector coker(a) = S5; Z-sector coker(b-dagger) is isomorphic to S8 by the exported inverse maps.";
print "PASS: 17 qubits, 9 X + 8 Z stabilizers, commutation and both Lagrangian equalities verified.";
