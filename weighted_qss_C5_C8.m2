-- Applications of the reusable computer to C_5 and C_8.
--     M2 --script weighted_qss_C5_C8.m2
-- Keep weighted_qss.m2 in the same directory.
-- Results: qssC5, qssC8; polynomial results: polynomialC5, polynomialC8.
-- Lists in result hash tables use index w-1 for weight w.
--
-- These two matrices are the manuscript's n=2 summands. Changing fusionOrder
-- defines their displayed 0/1 INTEGER LIFTS at that order; it does not assert
-- an FCC decomposition or a physical duality between them at that order.

load(currentFileDirectory | "weighted_qss.m2");
fusionOrder = 2;
sectorColumns = {{0,1,2},{3,4,5},{6,7,8},{9},{10},{11},{12}};

C5integer = matrix(ZZ,{
    {1,0,0, 1,0,0, 1,0,0, 0,1,0,1},
    {0,1,0, 0,1,0, 0,1,0, 0,0,1,1},
    {0,0,1, 0,0,0, 0,0,0, 1,1,1,1},
    {0,0,0, 0,0,1, 0,0,0, 1,1,1,1},
    {0,0,0, 0,0,0, 0,0,1, 1,1,1,1}
    });
C8integer = matrix(ZZ,{
    {1,0,0, 1,0,0, 1,0,0, 0,0,0,1},
    {0,1,0, 0,0,0, 0,0,0, 0,1,0,1},
    {0,0,1, 0,0,0, 0,0,0, 0,0,1,1},
    {0,0,0, 0,1,0, 0,0,0, 0,1,0,1},
    {0,0,0, 0,0,1, 0,0,0, 0,0,1,1},
    {0,0,0, 0,0,0, 0,1,0, 0,1,0,1},
    {0,0,0, 0,0,0, 0,0,1, 0,0,1,1},
    {0,0,0, 0,0,0, 0,0,0, 1,1,1,1}
    });
qssC5 = weightedQSS(fusionOrder,C5integer,sectorColumns);
qssC8 = weightedQSS(fusionOrder,C8integer,sectorColumns);
printWeightedQSS("C5 sector",qssC5);
printWeightedQSS("C8 sector",qssC8);

-- Independent calculation with the actual polynomial plane-charge modules.
-- No Laurent variables are introduced or globally inverted.
R = (ZZ/fusionOrder)[x,y,z];
planeIdeals = {
    ideal(y-1,z-1), ideal(z-1,x-1), ideal(x-1,y-1),
    ideal(z-x,z-y), ideal(z-x,y*z-1),
    ideal(x*z-1,z-y), ideal(x*z-1,y*z-1)
    };
planeModules = apply(7, a -> directSum apply(#(sectorColumns#a),
    j -> coker gens(planeIdeals#a)));
Q = directSum planeModules;
planeInclusions = apply(7, a -> Q_[a]);
augmentationIdeal = ideal(x-1,y-1,z-1);
constraintTarget = rr -> directSum apply(rr, j -> coker gens augmentationIdeal);
omega5 = map(constraintTarget 5,Q,sub(C5integer,R));
omega8 = map(constraintTarget 8,Q,sub(C8integer,R));
polynomialC5 = weightedQSSModules(omega5,planeInclusions);
polynomialC8 = weightedQSSModules(omega8,planeInclusions);
assert(apply(polynomialC5#"quotients", ww ->
    qssAugmentationFactors(ww,fusionOrder)) == qssC5#"factors");
assert(apply(polynomialC8#"quotients", ww ->
    qssAugmentationFactors(ww,fusionOrder)) == qssC8#"factors");
if fusionOrder == 2 then (
    assert(qssC5#"factors" == {{2,2,2,2,2,2,2,2},{2,2,2,2},{2},{},{},{},{}});
    assert(qssC8#"factors" == {{2,2,2,2,2},{2,2,2},{2,2,2},{2,2,2},{},{},{}});
    );
print "Polynomial-module calculations agree with the finite abelian calculations.";

-- Reuse examples:
--     weightedQSS(4,C5integer,sectorColumns)
--     qssC8#"factors"                  -- cyclic factors, weights 1,...,7
--     (polynomialC8#"quotients")#1     -- W_2 as a polynomial R-module
--     (polynomialC8#"filtration")#2    -- S^(3) inside Q
