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
assert(sigmaX == dagger d0G and sigmaZ == d1G);
assert(numrows sigmaX == 17 and numcols sigmaX == 8);
assert(numrows sigmaZ == 17 and numcols sigmaZ == 9);
assert(dagger(sigmaX)*sigmaZ == 0);
assert(kernel a == image b);
assert(kernel d0G == image d1G);
assert(kernel b == 0 and kernel d1G == 0);
-- Rebuild the named target from its 8-by-13 constraint presentation.
c8Data = augmentationConstraintData(fccC8Integer,fccPlaneIdeals R,
    fccSmallSectorColumns,fccAugmentationIdeal R);
S8 = coker sub(presentation(c8Data#"fusionModule"),L);
assert(entries matrix presentation S8 == entries targetRelations);
H = coker d0G;
phi = map(S8,H,phiMatrix);
psi = map(H,S8,inverseMatrix);
assert(isWellDefined phi and isWellDefined psi);
assert(phi*psi == id_S8 and psi*phi == id_H);
assert(kernel phi == 0 and coker phi == 0);
print "PASS: exported complex has only H_-1 = S8; explicit mutually inverse maps verified.";
print "PASS: 17 qubits, 8 X + 9 Z stabilizers, commutation and Lagrangian equality verified.";
