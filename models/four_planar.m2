-- Integral Laurent-ring matrices for Appendix B, "Comparison of four-planar X-cubes".
-- The source script's Earlier/Latest labels are manuscript variants i/ii.
-- Paper convention: d_1 = M_x^dagger and d_0 = M_z, with the middle
-- free module placed in homological degree zero.
-- Entries follow the imported characteristic_ideals.m2, except the three f_mu
-- signs in variant i are corrected so d_0*d_1=0 over ZZ.
-- No specialization or integer localization is performed.
-- The correction is MxI -> MxI*diag(1,-1,1,-1,1,-1); it preserves
-- every determinantal ideal and the magnetic cokernel. The original
-- matrices are preserved in the initial Git import commit.

fourPlanarModel = () -> (
S := ZZ[x,y,z,xb,yb,zb, Degrees => {0,0,0,0,0,0}];
R := S/ideal(x*xb-1, y*yb-1, z*zb-1);
fourPlanarAntipode := map(R,R,{xb,yb,zb,x,y,z});
dagger := A -> transpose(fourPlanarAntipode A);

dx := 1-x; dy := 1-y; dz := 1-z;
fx := y-z; fy := z-x; fz := x-y;

-- Four-planar X-cube variant ii (12 qubits per unit cell). Common x/z column order:
-- (x00,x01,x10,x11,y00,y01,y10,y11,z00,z01,z10,z11).
-- Magnetic rows: (m_xy,m_xz,m_yx,m_yz,m_zx,m_zy,m_3x,m_3y).
-- Relations already imposed:
-- m_x3=-m_xy-m_xz; m_y3=-m_yx-m_yz;
-- m_z3=-m_zx-m_zy; m_3z=-m_3x-m_3y.

MxII := matrix(R, {
    {-1,0,-1,0,  0,0,0,0,    0,1,0,y},
    {-1,0,-1,0,  0,1,0,z,    0,0,0,0},
    {0,0,0,0,    -1,0,-1,0,  0,1,0,x},
    {0,1,0,z,    -1,0,-1,0,  0,0,0,0},
    {0,0,0,0,    0,1,0,x,    -1,0,-1,0},
    {0,1,0,y,    0,0,0,0,    -1,0,-1,0},
    {1,0,x,0,    0,0,0,0,    -1,0,-z,0},
    {0,0,0,0,    1,0,y,0,    -1,0,-z,0}
    });

-- Electric rows: (e_-,E_-,E_+,e_+).
MzII := matrix(R, {
    {1,1,0,0,               1,1,0,0,               1,1,0,0},
    {yb+zb,1+xb,1,1,        zb+xb,1+yb,1,1,        xb+yb,1+zb,1,1},
    {yb*zb,xb,yb+zb,1+xb,   zb*xb,yb,zb+xb,1+yb,   xb*yb,zb,xb+yb,1+zb},
    {0,0,yb*zb,xb,          0,0,zb*xb,yb,          0,0,xb*yb,zb}
    });

-- Four-planar X-cube variant i (6 qubits per unit cell). Common x/z column order: (x0,x1,y0,y1,z0,z1).
-- Magnetic rows: (m_x,m_y,m_z).
-- Electric rows: (e_-1,e_0,e_1).
MxI := matrix(R, {
    {0,-fx,-dy,0,dz,0},
    {dx,0,0,-fy,-dz,0},
    {-dx,0,dy,0,0,-fz}
    });
MzI := matrix(R, {
    {1,1,1,1,1,1},
    {-(yb+zb),-(1+xb),-(zb+xb),-(1+yb),-(xb+yb),-(1+zb)},
    {yb*zb,xb,zb*xb,yb,xb*yb,zb}
    });

d1II := dagger MxII;
d1I := dagger MxI;

new HashTable from {
    "ring" => R,
    "antipode" => fourPlanarAntipode,
    "dagger" => dagger,
    "MxI" => MxI, "MzI" => MzI,
    "MxII" => MxII, "MzII" => MzII,
    "d0I" => MzI, "d1I" => d1I,
    "d0II" => MzII, "d1II" => d1II
    }
);
