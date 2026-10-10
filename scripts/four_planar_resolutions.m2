-- Exactness of the two Appendix B free complexes over the INTEGRAL Laurent
-- ring. This verifies the resolution claim directly by kernels and images;
-- no specialization to a field or comparison of ranks is used.
load(currentFileDirectory | "../models/four_planar.m2");
fp = fourPlanarModel();
R = fp#"ring";
fourPlanarFusionModules = new HashTable from apply({"I","II"}, label -> (
    d0 := fp#("d0" | label);
    d1 := fp#("d1" | label);
    assert(d0*d1 == 0);
    assert(kernel d1 == 0);
    assert(kernel d0 == image d1);
    print("PASS variant " | label | ": d0*d1=0, ker(d1)=0, im(d1)=ker(d0) over the integral Laurent ring.");
    label => coker d0
    ));
-- The central free module is in degree zero, so coker(d0) is H_{-1}.
-- No assertion about reduction modulo n follows from exactness alone;
-- integral torsion-freeness of H_{-1} is the additional UCT hypothesis.
