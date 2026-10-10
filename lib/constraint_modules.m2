-- Plane-charge/constraint presentations and their fusion kernels.
-- All routines preserve the distinction S -> Q -> C:
--   S = fusion module, Q = direct sum of plane-charge sectors,
--   C = constraint module, omega:Q->C, S = ker omega when S embeds in Q.
-- Loading this library performs no model calculation.

constraintColumnOrder = (mat,blocks) -> (
    if #blocks == 0 or any(blocks,aa -> #aa == 0) then
        error "Supply nonempty plane-orientation column blocks.";
    order := flatten blocks;
    if sort order != toList(0..numcols mat-1) then
        error "Column blocks must partition all zero-based column indices.";
    order
    );

joinSectorInclusions = (inclusions,indices) -> (
    if #indices == 0 then error "Supply a nonempty subset of sectors.";
    result := inclusions#(first indices);
    scan(drop(indices,1),a -> result = result | inclusions#a);
    result
    );

validatePlaneChargeMap = (omega,inclusions) -> (
    qq := source omega;
    if #inclusions == 0 then error "Supply at least one orientation sector.";
    if not isWellDefined omega then error "Constraint map is not well defined.";
    scan(inclusions,jj -> (
        if target jj =!= qq then error "Sector inclusion has the wrong target.";
        if not isWellDefined jj then error "Sector inclusion is not well defined.";
        ));
    if not isIsomorphism(joinSectorInclusions(inclusions,toList(0..#inclusions-1))) then
        error "Sector inclusions must give a direct-sum decomposition of Q.";
    true
    );

constraintKernelData = (omega,inclusions) -> (
    validatePlaneChargeMap(omega,inclusions);
    qq := source omega;
    kk := kernel omega;
    ss := prune kk;
    embedding := inducedMap(qq,kk) * ss.cache.pruningMap;
    assert isWellDefined embedding;
    assert isInjective embedding;
    assert(omega * embedding == 0);
    new HashTable from {
        "constraintModule" => target omega,
        "planeChargeModule" => qq,
        "sectorInclusions" => inclusions,
        "omega" => omega,
        "fusionKernel" => kk,
        "fusionModule" => ss,
        "fusionInclusion" => embedding
        }
    );

-- Construct a constant augmentation constraint presentation over an explicit
-- polynomial ring. No variable is inverted. Ideals specify the sector rings;
-- augmentationIdeal specifies the trivial-translation target ring.
-- The input columns are reordered to flatten blocks, recorded in columnOrder.
augmentationConstraintData = (mat,planeIdeals,blocks,augmentationIdeal) -> (
    order := constraintColumnOrder(mat,blocks);
    rr := ring augmentationIdeal;
    if #planeIdeals != #blocks then error "One plane ideal is required per sector.";
    if any(planeIdeals,pp -> ring pp =!= rr) then error "Plane ideals must share the target ring.";
    sectors := apply(#blocks,a -> directSum apply(#(blocks#a),j ->
        coker gens(planeIdeals#a)));
    qq := directSum sectors;
    cc := directSum apply(numrows mat,j -> coker gens augmentationIdeal);
    omega := map(cc,qq,sub(mat_order,rr));
    data := constraintKernelData(omega,apply(#sectors,a -> qq_[a]));
    merge(data,new HashTable from {
        "sectorModules" => sectors,
        "planeIdeals" => planeIdeals,
        "augmentationIdeal" => augmentationIdeal,
        "sectorColumns" => blocks,
        "columnOrder" => order
        },(a,b)->a)
    );

-- General presentation API: compute the constraint module C=coker(pi)
-- from a supplied fusion-to-plane-charge map pi:S->Q. No planon detection
-- or braiding reconstruction is inferred from the fusion presentation alone.
constraintFromChargeMap = (chargeMap,inclusions) -> (
    if not isWellDefined chargeMap then error "Charge map is not well defined.";
    qq := target chargeMap;
    cc := coker chargeMap;
    omega := inducedMap(cc,qq);
    data := constraintKernelData(omega,inclusions);
    assert(kernel omega == image chargeMap);
    merge(data,new HashTable from {
        "originalFusionModule" => source chargeMap,
        "combinedPlaneChargeMap" => chargeMap,
        "invisibleFusion" => kernel chargeMap
        },(a,b)->a)
    );

-- Recover C from a fusion presentation and its plane-charge quotient maps.
-- Each supplied pi_a:S->Q_a must be surjective. Their direct sum pi:S->Q
-- need not be injective; invisibleFusion records ker pi instead of silently
-- identifying S with its image. The returned fusionKernel is im pi=ker omega.
-- A fusion module alone does not specify the braiding annihilators K_a.
constraintFromPlaneChargeMaps = planeMaps -> (
    if #planeMaps == 0 then error "Supply at least one plane-charge quotient map.";
    ss := source(first planeMaps);
    scan(planeMaps,ff -> (
        if source ff =!= ss then error "All plane-charge maps must have the same fusion source.";
        if not isWellDefined ff or not isSurjective ff then
            error "Each plane-charge map must be a well-defined quotient map.";
        ));
    qq := directSum apply(planeMaps,target);
    stacked := matrix first planeMaps;
    scan(drop(planeMaps,1),ff -> stacked = stacked || matrix ff);
    combined := map(qq,ss,stacked);
    data := constraintFromChargeMap(combined,apply(#planeMaps,a -> qq_[a]));
    merge(data,new HashTable from {"planeChargeMaps" => planeMaps},(a,b)->a)
    );

-- Convenience API when the braiding-annihilator submodules K_a <= S are
-- already supplied: Q_a=S/K_a. These K_a are NOT the planon submodules S_a.
-- Determining K_a from braiding data is outside this library's input format.
constraintFromFusionKernels = (ss,kernels) -> (
    maps := apply(kernels,kk -> (
        inclusion := inducedMap(ss,kk);
        if not isWellDefined inclusion or not isInjective inclusion then
            error "Each K_a must be supplied as a submodule of S.";
        inducedMap(coker inclusion,ss)
        ));
    constraintFromPlaneChargeMaps maps
    );
