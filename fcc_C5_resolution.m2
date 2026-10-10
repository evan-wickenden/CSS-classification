-- Run from this directory: M2 --script fcc_C5_resolution.m2
-- Uses the existing polynomial-ring kernel computation for C5.
load "kernel_C5.m2";
F5 = res S5;
resolutionRanks = apply(toList(0..length F5),j -> rank(F5_j));
assert(resolutionRanks == {9,17,8});
assert(HH_0 F5 == S5);
assert all(toList(1..length F5),j -> HH_j F5 == 0);
assert(Ext^3(S5,R) == 0);
print("PASS resolution ranks (degrees 0,1,2): " | toString resolutionRanks);
print "After localization and shifting to fusion degrees -1,0,1: R^8 -> R^17 -> R^9.";
print "The hyperbolic CSS presentation has 17 qubits and 17 stabilizer generators per unit cell.";
-- Homological/Gale duality in the appendix identifies the shifted dual
-- resolution with the C8 module. Thus the dual presentation also uses 17 qubits.
