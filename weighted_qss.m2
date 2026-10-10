-- Reusable weighted quotient-superselection-sector computations.
-- Load this file; it performs no example calculation on loading.
--
-- FAST API (arbitrary integer fusion order n >= 2):
--   ans = weightedQSS(n, integerMatrix, sectorColumns)
--   printWeightedQSS("model", ans)
-- sectorColumns is a partition of the ZERO-BASED matrix column indices,
-- with one list per plane orientation. A sector can contain many columns.
-- ans#"factors" is a list of lists: {2,4} means Z/2 + Z/4; {} means zero.
-- ans#"quotients" and ans#"filtration" retain the actual ZZ-modules.
-- All result lists use index w-1 for weight w. The finite source is ordered
-- by flatten sectorColumns; ans#"columnOrder" records that ordering.
-- The routine examines 2^(number of orientations)-1 nonempty subsets.
--
-- SCOPE of the fast API: the constraint matrix is constant, the constraint
-- target is (Z/n)^r with trivial translation action, and the sector modules
-- have their usual evaluation-at-1 augmentations to (Z/n)^(sector size).
-- The method does NOT require injective sector blocks or a surjective map.
-- Before using it for nontrivial translation action, coarse-grain and supply
-- the resulting constraint matrix, or use the module API below.
--
-- Why finite arithmetic is exact: the kernels of the sector augmentations
-- lie in S^(1). After factoring them out, S is ker(M:(Z/n)^N -> (Z/n)^r).
-- The image of each supported kernel is exactly the corresponding finite
-- submatrix kernel (constant representatives lift with the same support).
-- This works equally for prime and composite n. Computations use ZZ-modules
-- with explicit n-relations, never vector-space ranks over a composite ring.
--
-- GENERAL MODULE API:
--   ans = weightedQSSModules(omega, sectorInclusions)
-- omega : Q -> C is a module map; sectorInclusions contains Q_a -> Q.
-- Their direct sum must be an isomorphism onto Q. This directly computes
-- S^(w) and W_w over the input ring, without assumptions on translations.
-- It does not assume that the resulting quotients are finite.
-- qssAugmentationFactors(M,n) extracts the cyclic factors of a polynomial
-- quotient after certifying that translations act trivially and n*M=0.
--
-- Definition: Planon-modular fracton orders, Sec. III, Eqs. (10)-(11).
-- https://arxiv.org/html/2412.14320v2#S3

weightedQSSModules = (omega, sectorInclusions) -> (
    qq := source omega;
    rr := ring qq;
    kk := #sectorInclusions;
    if kk == 0 then error "Supply at least one plane-orientation sector.";
    if not isWellDefined omega then error "Constraint map is not well defined.";
    scan(sectorInclusions, jj -> (
        if target jj =!= qq then error "Sector inclusion has the wrong target.";
        if not isWellDefined jj then error "Sector inclusion is not well defined.";
        ));
    joinInclusions := aa -> (
        jj := sectorInclusions#(first aa);
        scan(drop(aa,1), a -> jj = jj | sectorInclusions#a);
        jj
        );
    if not isIsomorphism(joinInclusions toList(0..kk-1)) then
        error "Sector inclusions do not give a direct-sum decomposition of Q.";
    ss := kernel omega;
    low := image map(qq,rr^0,0);
    filtration := new MutableHashTable;
    quotients := new MutableHashTable;
    scan(1..kk, ww -> (
        scan(subsets(toList(0..kk-1),ww), aa -> (
            jj := joinInclusions aa;
            ka := kernel(omega * jj);
            low = low + image(jj * inducedMap(source jj,ka));
            ));
        filtration#ww = low;
        quotients#ww = prune(ss/low);
        ));
    assert(low == ss);
    assert(quotients#kk == 0);
    new HashTable from {
        "kernel" => ss,
        "filtration" => apply(toList(1..kk), ww -> filtration#ww),
        "quotients" => apply(toList(1..kk), ww -> quotients#ww),
        "omega" => omega,
        "sectorInclusions" => sectorInclusions
        }
    );

-- Invariant factors of a FINITE ZZ-module. Normalize the diagonal explicitly
-- so the output is a divisibility chain even with older M2 versions.
qssCyclicFactors = mm -> (
    if ring mm =!= ZZ then error "qssCyclicFactors expects a ZZ-module.";
    pp := presentation mm;
    dd := smithNormalForm(pp,ChangeMatrix=>{false,false});
    rr := numrows dd;
    if rr > numcols dd then error "The abelian group has a free summand.";
    ff := new MutableList from apply(rr, j -> abs lift(dd_(j,j),ZZ));
    if any(toList ff, a -> a == 0) then
        error "The abelian group has a free summand.";
    scan(rr, i -> scan(drop(toList(0..rr-1),i+1), j -> (
        gg := gcd(ff#i,ff#j);
        ll := (ff#i * ff#j) // gg;
        ff#i = gg;
        ff#j = ll;
        )));
    select(toList ff, a -> a > 1)
    );

weightedQSS = (nn, mat, sectorColumns) -> (
    if class nn =!= ZZ or nn < 2 then error "Fusion order must be an integer >= 2.";
    if ring mat =!= ZZ then error "Supply an integer matrix over ZZ.";
    if #sectorColumns == 0 or any(sectorColumns, aa -> #aa == 0) then
        error "Supply a nonempty list of nonempty column blocks.";
    order := flatten sectorColumns;
    if sort order != toList(0..numcols mat-1) then
        error "Column blocks must partition 0,...,numcols(matrix)-1.";
    sectors := apply(sectorColumns, aa -> coker(nn * id_(ZZ^(#aa))));
    qq := directSum sectors;
    cc := coker(nn * id_(ZZ^(numrows mat)));
    omega := map(cc,qq,mat_order);
    data := weightedQSSModules(omega,apply(#sectors, a -> qq_[a]));
    factors := apply(data#"quotients", qssCyclicFactors);
    scan(factors, ff -> scan(ff, a -> assert(nn % a == 0)));
    new HashTable from (apply(keys data, key -> key => data#key) | {
        "fusionOrder" => nn,
        "factors" => factors,
        "sectorColumns" => sectorColumns,
        "columnOrder" => order,
        "intrinsicWeights" => select(toList(2..#sectors), ww ->
            factors#(ww-2) != factors#(ww-1))
        })
    );

-- Recover the underlying finite abelian group of an n-torsion polynomial
-- module over ZZ or ZZ/n WHEN all variables act as 1. The checks prevent silently computing
-- coinvariants of a module with nontrivial translation action.
qssAugmentationFactors = (mm,nn) -> (
    rr := ring mm;
    scan(gens rr, tt -> if (tt-1)*id_mm != 0 then
        error "Translations are not trivial: augmentation would lose data.");
    if nn*id_mm != 0 then error "Fusion order does not annihilate this module.";
    bb := ZZ/nn;
    aug := map(bb,rr,apply(numgens rr, j -> 1_bb));
    pp := presentation(aug ** mm);
    -- The characteristic-n relations must be restored after lifting to ZZ.
    qssCyclicFactors coker(lift(pp,ZZ) | nn * id_(ZZ^(numrows pp)))
    );

qssGroupString = ff -> (
    if #ff == 0 then return "0";
    terms := apply(unique ff, dd -> (
        count := #select(ff, a -> a == dd);
        if count == 1 then "Z/" | toString dd else
            "(Z/" | toString dd | ")^" | toString count
        ));
    concatenate between(" + ",terms)
    );

printWeightedQSS = (label,data) -> (
    print(label | " (fusion order " | toString(data#"fusionOrder") | ")");
    scan(#(data#"factors"), j -> print("  W_" | toString(j+1) | " = " |
        qssGroupString((data#"factors")#j)));
    print("  Intrinsic weights: " | toString(data#"intrinsicWeights"));
    );
