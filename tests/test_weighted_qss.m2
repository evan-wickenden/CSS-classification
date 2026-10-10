-- Regression tests for the reusable routine, including composite orders.
load(currentFileDirectory | "../lib/weighted_qss.m2");

-- Noninjective sector block: the answer is Z/2, not a free Z/4-module.
test4 = weightedQSS(4,matrix{{2,1}},{{0},{1}});
assert(test4#"factors" == {{2},{}});
printWeightedQSS("Composite noninjective-block test",test4);

-- A one-sector model has no nontrivial weighted quotient.
testOne = weightedQSS(6,matrix{{2}},{{0}});
assert(testOne#"factors" == {{}});

-- Smith factors of Z/4 + Z/6 must be Z/2 + Z/12.
assert(qssCyclicFactors(coker diagonalMatrix{4,6}) == {2,12});

-- Fracton-sector X-cube presentation, at prime and composite fusion orders.
scan({2,3,4,6,8,9,12}, nn -> (
    ans := weightedQSS(nn,matrix{{1,0,1},{0,1,1}},{{0},{1},{2}});
    assert(ans#"factors" == {{nn},{nn},{}});
    ));

-- Reordering columns within/between the supplied sector blocks is harmless.
testPermutation = weightedQSS(4,matrix{{1,0,1},{0,1,1}},{{2},{0},{1}});
assert(testPermutation#"factors" == {{4},{4},{}});

-- No surjectivity assumption: appending a zero target row changes nothing.
testNonsurjective = weightedQSS(4,matrix{{2,1},{0,0}},{{0},{1}});
assert(testNonsurjective#"factors" == {{2},{}});
-- Augmentation must reject nontrivial translations instead of returning
-- misleading coinvariants. This finite module has x of order three.
Rtest = (ZZ/2)[u];
nontrivialTranslations = coker matrix{{u^2+u+1}};
assert((try qssAugmentationFactors(nontrivialTranslations,2) else null) === null);
print "Reusable weighted-QSS regression tests passed.";
