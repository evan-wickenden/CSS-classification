-- Direct, model-specific homological-duality certificates for the n=2 FCC blocks.
-- Run in a fresh Macaulay2 1.26.06 session:
--     M2 --script fcc_duality.m2
-- The script is self-contained and works directly with free resolutions.
-- It computes polynomial free resolutions, explicitly dualizes their
-- differentials, applies the Laurent antipode, and computes their homology.
-- It then constructs module maps and inverses, checking both compositions.
--
-- Polynomial ring R is used only to obtain bounded resolutions efficiently.
-- L = R[X,Y,Z]/(xX-1,yY-1,zZ-1) is exactly F_2[x^+-1,y^+-1,z^+-1].
-- anti:R->L sends (x,y,z) to their inverses (X,Y,Z). Thus anti dual F
-- is the antipode-twisted dual of the localization of F. Flat localization
-- preserves the computed free resolutions. No resolution over L is needed.
--
-- Output includes explicit isomorphism matrices and their inverses. All
-- modules, presentations, resolutions and maps remain available when loaded:
--     load "fcc_duality.m2"
--     C8duality#"isomorphism"
--     C8duality#"inverse"
--     C8duality#"homology"
--     C8duality#"twistedDual"
-- The parallel X-cube certificate is B7duality.

needsPackage "Complexes";
R = (ZZ/2)[x,y,z];
px = ideal(y-1,z-1);
py = ideal(z-1,x-1);
pz = ideal(x-1,y-1);
p0 = ideal(z-x,z-y);
p1 = ideal(z-x,y*z-1);
p2 = ideal(x*z-1,z-y);
p3 = ideal(x*z-1,y*z-1);
sectorIdeals = {px,py,pz,p0,p1,p2,p3};
m = ideal(x-1,y-1,z-1);

C5 = matrix(R, {
 {1,0,0,1,0,0,1,0,0,0,1,0,1},
 {0,1,0,0,1,0,0,1,0,0,0,1,1},
 {0,0,1,0,0,0,0,0,0,1,1,1,1},
 {0,0,0,0,0,1,0,0,0,1,1,1,1},
 {0,0,0,0,0,0,0,0,1,1,1,1,1}
 });
C8 = matrix(R, {
 {1,0,0,1,0,0,1,0,0,0,0,0,1},
 {0,1,0,0,0,0,0,0,0,0,1,0,1},
 {0,0,1,0,0,0,0,0,0,0,0,1,1},
 {0,0,0,0,1,0,0,0,0,0,1,0,1},
 {0,0,0,0,0,1,0,0,0,0,0,1,1},
 {0,0,0,0,0,0,0,1,0,0,1,0,1},
 {0,0,0,0,0,0,0,0,1,0,0,1,1},
 {0,0,0,0,0,0,0,0,0,1,1,1,1}
 });
A7 = matrix(R, {{1,1,1,1,1,1,1}});
B7 = id_(R^6) | matrix(R,apply(6,i->{1}));

-- The columns are generators of quotient modules, not free R-modules.
Q13 = directSum apply({px,px,px,py,py,py,pz,pz,pz,p0,p1,p2,p3},
 pp -> coker gens pp);
Q7 = directSum apply(sectorIdeals,pp -> coker gens pp);
constraintModule = r -> directSum apply(r,j -> coker gens m);
omega5 = map(constraintModule 5,Q13,C5);
omega8 = map(constraintModule 8,Q13,C8);
omegaA = map(constraintModule 1,Q7,A7);
omegaB = map(constraintModule 6,Q7,B7);
scan({omega5,omega8,omegaA,omegaB}, f -> (
 assert isWellDefined f;
 assert isSurjective f;
 ));
S5 = prune kernel omega5;
S8 = prune kernel omega8;
SA7 = prune kernel omegaA;
SB7 = prune kernel omegaB;

L = R[X,Y,Z]/ideal(x*X-1,y*Y-1,z*Z-1);
anti = map(L,R,{X,Y,Z});
assert(anti x * sub(x,L) == 1);
assert(anti y * sub(y,L) == 1);
assert(anti z * sub(z,L) == 1);

-- Deterministically search the actual Hom module for an isomorphism.
-- This is a finite model-specific computation, not a general isomorphism
-- algorithm. It fails loudly if no generator is invertible; no rank,
-- dimension, Hilbert-series, or local-stalk check is substituted for an iso.
findCertifiedIsomorphism = (sourceModule,targetModule) -> (
 homModule := Hom(sourceModule,targetModule);
 result := null;
 scan(toList(0..numgens homModule-1), j -> if result === null then (
  candidate := homomorphism homModule_{j};
  assert isWellDefined candidate;
  if isSurjective candidate and isInjective candidate then (
   inverseCandidate := id_targetModule // candidate;
   assert isWellDefined inverseCandidate;
   assert(kernel candidate == 0);
   assert(coker candidate == 0);
   assert(inverseCandidate * candidate == id_sourceModule);
   assert(candidate * inverseCandidate == id_targetModule);
   result = new HashTable from {
    "isomorphism" => candidate,
    "inverse" => inverseCandidate,
    "HomGeneratorIndex" => j,
    "HomGeneratorCount" => numgens homModule
    };
   );
  ));
 if result === null then error "No invertible Hom generator found";
 result
 );

checkExplicitDuality = (label,sourcePolynomial,targetPolynomial) -> (
 rawResolution := res sourcePolynomial;
 assert(HH_0 rawResolution == sourcePolynomial);
 scan(toList(1..length rawResolution),j -> assert(HH_j rawResolution == 0));
 -- Macaulay2's [1] shifts a resolution with H_0=S to H_{-1}=S.
 fusionResolution := rawResolution[1];
 assert(HH_(-1) fusionResolution == sourcePolynomial);
 twistedDual := anti(dual fusionResolution);
 -- This applies transpose/signs by `dual` and x->X,y->Y,z->Z by `anti`.
 -- In characteristic two the dual differential signs are immaterial.
 assert isWellDefined twistedDual;
 homologyIndices := toList(1-length rawResolution..1);
 scan(homologyIndices,j -> if j != -1 then assert(HH_j twistedDual == 0));
 dualHomology := prune HH_(-1) twistedDual;
 assert(dualHomology != 0);
 targetLaurent := coker sub(presentation targetPolynomial,L);
 isoData := findCertifiedIsomorphism(dualHomology,targetLaurent);
 certificate := merge(isoData,new HashTable from {
   "rawResolution" => rawResolution,
   "fusionResolution" => fusionResolution,
   "twistedDual" => twistedDual,
   "homology" => dualHomology,
   "targetModule" => targetLaurent,
   "checkedHomologyDegrees" => homologyIndices
   }, (a,b)->a);
 print(label | ": all other twisted-dual homology groups vanish.");
 print(label | ": explicit module isomorphism and inverse verified.");
 print("Polynomial resolution ranks (degrees 0 upward): " |
  toString apply(toList(0..length rawResolution),j -> rank(rawResolution_j)));
 print("Chosen Hom generator: " | toString isoData#"HomGeneratorIndex" |
  " of " | toString isoData#"HomGeneratorCount" | " (zero-based)");
 print "Isomorphism matrix (computed homology -> stated kernel module):";
 print matrix isoData#"isomorphism";
 print "Inverse matrix:";
 print matrix isoData#"inverse";
 certificate
 );

C8duality = checkExplicitDuality("C8 -> C5",S8,S5);
B7duality = checkExplicitDuality("B7 -> A7",SB7,SA7);
print "All explicit n=2 FCC duality certificates passed.";
