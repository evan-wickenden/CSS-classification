-- Explicit free-resolution and antipode-twisted dual-complex calculations.
-- No model matrices or plane-charge duality formulas are used here.
needsPackage "Complexes";

fusionResolutionData = ss -> (
    raw := res ss;
    assert(HH_0 raw == ss);
    scan(toList(1..length raw),j -> assert(HH_j raw == 0));
    -- M2 [1] moves H_0 to H_{-1}; it is the manuscript's fusion grading.
    fusion := raw[1];
    assert(HH_(-1) fusion == ss);
    new HashTable from {
        "rawResolution" => raw,
        "fusionResolution" => fusion,
        "resolutionRanks" => apply(toList(0..length raw),j -> rank(raw_j))
        }
    );

-- anti must be the specified coefficient/antipode map R->L. The caller is
-- responsible for supplying a flat localization as its underlying ring map.
-- This constructs and checks the actual complex, and returns every homology
-- group in its finite range, without presupposing concentration in degree -1.
twistedDualHomologyData = (ss,anti) -> (
    data := fusionResolutionData ss;
    twisted := anti(dual(data#"fusionResolution"));
    assert isWellDefined twisted;
    indices := toList(1-length(data#"rawResolution")..1);
    groups := new HashTable from apply(indices,j -> j => prune HH_j twisted);
    merge(data,new HashTable from {
        "twistedDual" => twisted,
        "homologyByDegree" => groups,
        "checkedHomologyDegrees" => indices
        },(a,b)->a)
    );

-- Finite deterministic search among generators of the actual Hom module.
-- This is not a general module-isomorphism algorithm: fail loudly if this
-- search has no invertible generator. Every returned map has an explicit
-- inverse, both identities are checked, and kernel/cokernel are checked zero.
findInvertibleHomGenerator = (sourceModule,targetModule) -> (
    homModule := Hom(sourceModule,targetModule);
    result := null;
    scan(toList(0..numgens homModule-1),j -> if result === null then (
        candidate := homomorphism homModule_{j};
        assert isWellDefined candidate;
        if isSurjective candidate and isInjective candidate then (
            inverseCandidate := id_targetModule // candidate;
            assert isWellDefined inverseCandidate;
            assert(kernel candidate == 0 and coker candidate == 0);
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
    if result === null then error "No invertible Hom generator found.";
    result
    );

-- Certify H_{-1}(F^sharp)=target and all other homology zero. targetModule
-- is already over the localized ring; sourcePolynomial is over the original
-- polynomial ring. No numerical rank/Hilbert-series comparison replaces maps.
certifyExplicitDuality = (sourcePolynomial,targetModule,anti) -> (
    data := twistedDualHomologyData(sourcePolynomial,anti);
    groups := data#"homologyByDegree";
    scan(data#"checkedHomologyDegrees",j -> if j != -1 then assert(groups#j == 0));
    dualHomology := groups#(-1);
    assert(dualHomology != 0);
    isoData := findInvertibleHomGenerator(dualHomology,targetModule);
    merge(merge(data,isoData,(a,b)->a),new HashTable from {
        "homology" => dualHomology,
        "targetModule" => targetModule
        },(a,b)->a)
    );

printDualityCertificate = (label,data) -> (
    print(label | ": all other twisted-dual homology groups vanish.");
    print(label | ": explicit module isomorphism and inverse verified.");
    print("Polynomial resolution ranks (degrees 0 upward): " | toString(data#"resolutionRanks"));
    print("Chosen Hom generator: " | toString(data#"HomGeneratorIndex") |
        " of " | toString(data#"HomGeneratorCount") | " (zero-based)");
    print "Isomorphism matrix (computed homology -> stated fusion kernel):";
    print matrix(data#"isomorphism");
    print "Inverse matrix:";
    print matrix(data#"inverse");
    );
