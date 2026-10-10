-- Run in a fresh Macaulay2 session:
--     M2 --script characteristic_ideals.m2
-- or: load "characteristic_ideals.m2"
--
-- Computes I(d) = I_r(d), where r is the largest size of a nonzero
-- minor, for both differentials of each of our two corrected complexes.
-- Computations are over ZZ[x^{+/-1},y^{+/-1},z^{+/-1}].
-- No integer is inverted, no prime is selected, and no radical or
-- gcd of minors is taken: the entire determinantal ideal is retained.

S = ZZ[x,y,z,xb,yb,zb, Degrees => {0,0,0,0,0,0}];
R = S/ideal(x*xb-1, y*yb-1, z*zb-1);
antipodeV2 = map(R,R,{xb,yb,zb,x,y,z});
dagger = A -> transpose(antipodeV2 A);

dx = 1-x; dy = 1-y; dz = 1-z;
fx = y-z; fy = z-x; fz = x-y;

-- Latest pair. Common x/z column order:
-- (x00,x01,x10,x11,y00,y01,y10,y11,z00,z01,z10,z11).
-- Magnetic rows: (m_xy,m_xz,m_yx,m_yz,m_zx,m_zy,m_3x,m_3y).
-- Relations already imposed:
-- m_x3=-m_xy-m_xz; m_y3=-m_yx-m_yz;
-- m_z3=-m_zx-m_zy; m_3z=-m_3x-m_3y.

MxLatest = matrix {
    {-1,0,-1,0,  0,0,0,0,    0,1,0,y},
    {-1,0,-1,0,  0,1,0,z,    0,0,0,0},
    {0,0,0,0,    -1,0,-1,0,  0,1,0,x},
    {0,1,0,z,    -1,0,-1,0,  0,0,0,0},
    {0,0,0,0,    0,1,0,x,    -1,0,-1,0},
    {0,1,0,y,    0,0,0,0,    -1,0,-1,0},
    {1,0,x,0,    0,0,0,0,    -1,0,-z,0},
    {0,0,0,0,    1,0,y,0,    -1,0,-z,0}
    };

-- Electric rows: (e_-,E_-,E_+,e_+).
MzLatest = matrix {
    {1,1,0,0,               1,1,0,0,               1,1,0,0},
    {yb+zb,1+xb,1,1,        zb+xb,1+yb,1,1,        xb+yb,1+zb,1,1},
    {yb*zb,xb,yb+zb,1+xb,   zb*xb,yb,zb+xb,1+yb,   xb*yb,zb,xb+yb,1+zb},
    {0,0,yb*zb,xb,          0,0,zb*xb,yb,          0,0,xb*yb,zb}
    };

-- Earlier pair. Common x/z column order: (x0,x1,y0,y1,z0,z1).
-- Magnetic rows: (m_x,m_y,m_z).
-- Electric rows: (e_-1,e_0,e_1).
MxEarlier = matrix {
    {0,fx,-dy,0,dz,0},
    {dx,0,0,fy,-dz,0},
    {-dx,0,dy,0,0,fz}
    };
MzEarlier = matrix {
    {1,1,1,1,1,1},
    {-(yb+zb),-(1+xb),-(zb+xb),-(1+yb),-(xb+yb),-(1+zb)},
    {yb*zb,xb,zb*xb,yb,xb*yb,zb}
    };

DLatest = dagger MxLatest;
DEarlier = dagger MxEarlier;

-- Descend through minor sizes until the first nonzero ideal appears.
-- Dynamic is a cached cofactor algorithm: no pivot division is used.
-- Every minor at a tested size is included (no MinorLimit).
-- The Groebner basis is computed over the integral quotient ring R.
-- At rank zero, use the standard convention I_0(d)=R.
-- Documentation:
-- https://macaulay2.com/doc/Macaulay2/share/doc/Macaulay2/Macaulay2Doc/html/_minors_lp..._cm__Strategy_eq_gt..._rp.html

characteristicData = (label, A) -> (
    print "";
    print label;
    print("  Matrix size: " | toString(numrows A) | " x " |
        toString(numcols A));
    rr := min(numrows A, numcols A);
    jj := ideal(0_R);
    while rr > 0 and jj == ideal(0_R) do (
        print("  Computing all minors of size " | toString rr | " ...");
        jj = minors(rr,A, Strategy => Dynamic);
        if jj == ideal(0_R) then rr = rr-1;
    );
    if rr == 0 then jj = ideal(1_R);
    -- Keep both the full minor ideal and an equivalent GB-generated ideal.
    gbIdeal := ideal gens gb jj;
    print("  Determinantal rank: " | toString rr);
    print("  Characteristic ideal I(d) = I_" | toString rr | "(d)");
    print "  Groebner-basis generators in R (xb=x^-1, yb=y^-1, zb=z^-1):";
    print gens gbIdeal;
    new HashTable from {
        "rank" => rr,
        "ideal" => gbIdeal,
        "minorIdeal" => jj
    }
    );

print "Base ring: ZZ[x^{+/-1},y^{+/-1},z^{+/-1}]";
latestZ = characteristicData("Latest: d1 = M_z", MzLatest);
latestXdagger = characteristicData("Latest: d2 = M_x^dagger", DLatest);
earlierZ = characteristicData("Earlier: d1 = M_z", MzEarlier);
earlierXdagger = characteristicData("Earlier: d2 = M_x^dagger", DEarlier);

-- Convenient names for subsequent ideal computations.
ILatestZ = latestZ#"ideal";
ILatestXdagger = latestXdagger#"ideal";
IEarlierZ = earlierZ#"ideal";
IEarlierXdagger = earlierXdagger#"ideal";

print "";
print "Done. Ideals: ILatestZ, ILatestXdagger, IEarlierZ, IEarlierXdagger.";

print prune cokernel MxLatest
print prune cokernel MxEarlier
