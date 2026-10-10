#!/usr/bin/env python3
"""Exact basis certificates for the reduced direct-sector FCC constraint map.

Python 3.10+; standard library only. Run from any working directory:
    python3 /path/to/repo/scripts/fcc_decompositions.py
    python3 /path/to/repo/scripts/fcc_decompositions.py --check-products
    python3 /path/to/repo/scripts/fcc_decompositions.py --json fcc-decompositions.json

The integral 20 x 40 matrix omega_prime is constructed from the explicit
global block formula in the "FCC decompositions" appendix of the manuscript.
Its column sectors are (x,y,z,0,1,2,3), of widths (8,8,8,4,4,4,4).

Checks performed:
  * Over Z[1/2], the explicit rational L and sector-preserving R satisfy
        (L omega_prime R)[row_order, column_order] = A^5 direct-sum B^5.
    Explicit inverses also have entries in Z[1/2]. Thus the same certificate
    specializes to every odd modulus, including composite moduli.
  * Over F_2, explicit invertible L and sector-preserving R satisfy
        (L omega_prime R)[:, column_order] = A7 + B7 + C5 + C8
    where + denotes block direct sum, and all blocks are those in the draft.
  * Sector-preserving endomorphism algebras of A7 and B7 are F_2, and
    those of C5 and C8 have basis I,a1,...,a4 with every ai*aj=0.
    --check-products additionally verifies the full multiplication tables.

JSON includes omega_prime, the target blocks, L, R, their inverses, and
zero-based permutations. Rational entries are integers or strings 'a/b'.
An order list means selecting old rows/columns in that order; it is not
the inverse permutation. All asserted identities are evaluated exactly.

Scope: these are certificates for the displayed reduced constant matrices.
The script does not derive omega_prime from the microscopic FCC model,
compute polynomial free resolutions or homological duality, or prove
physical/foliated indecomposability. The companion fcc_duality.m2 checks
the specific dual homology used in the manuscript.
"""

import sys
from pathlib import Path

# Locate sibling library/model packages, independently of the working directory.
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

import argparse
import json
from fractions import Fraction
from lib.exact import (identity, zeros, scale, block_matrix, block_diagonal,
    inverse, matmul, is_dyadic, support_components, subcolumns, unpack, json_value)
from lib.sector_algebra import (binary_intertwiner_space, combine_binary_basis,
    endomorphism_certificate)
from models.fcc import (SECTORS, WIDTHS, STARTS, ODD_ORIENTATIONS, omega_prime,
    column_sector, binary_target, COMPONENT_NAMES, COMPONENT_WIDTHS)

def odd_certificate(W):
    I, Z = identity(4), zeros(4, 4)
    F = [[1 if i == j else -1 for j in range(4)] for i in range(4)]
    E = [[F[i][j]-I[i][j] for j in range(4)] for i in range(4)]
    q, h = Fraction(1, 4), Fraction(1, 2)
    T = [[0, 0, 0, 1], [1, 0, 0, -1], [0, 1, 0, -1], [0, 0, 1, -1]]
    L = block_matrix([
        [scale(q,F), Z, Z, Z, scale(q,I)],
        [Z, scale(q,F), Z, Z, scale(q,I)],
        [Z, Z, scale(q,F), Z, scale(q,I)],
        [scale(-q,E), Z, Z, scale(q,F), scale(-q,I)],
        [Z, Z, Z, Z, T],
    ])
    S = [[1,1,0,0], [1,0,0,0], [-h,-q,1,0], [q,q,0,1]]
    S3 = [[1,0,0,0], [1,1,0,0], [-h,-q,1,0], [q,0,0,1]]
    R_blocks = [block_matrix([[F,Z],[E,F]]),
                block_matrix([[F,Z],[Z,F]]),
                block_matrix([[F,Z],[Z,F]]), S, S, S, S3]
    R = block_diagonal(R_blocks)
    Li = inverse(L)
    Ri_blocks = [inverse(B) for B in R_blocks]
    Ri = block_diagonal(Ri_blocks)
    assert matmul(R, Ri) == identity(40)
    assert matmul(Ri, R) == identity(40)
    assert all(is_dyadic(x) for A in [L,Li,R,Ri] for row in A for x in row)
    V = matmul(matmul(L,W),R)
    components = support_components(V)
    assert len(components) == 10
    row_order, column_order, labels = [], [], []
    for kind, rows_count in [("A",1),("B",3)]:
        for orientations in ODD_ORIENTATIONS:
            matches = [(rr,cc) for rr,cc in components
                       if len(rr) == rows_count and
                       tuple(sorted(column_sector(j) for j in cc)) == orientations]
            assert len(matches) == 1
            rr,cc = matches[0]
            cc = sorted(cc, key=column_sector)
            if kind == "B":
                rr = [next(i for i in rr if V[i][j] == 1) for j in cc[:3]]
                assert len(set(rr)) == 3
            row_order.extend(rr)
            column_order.extend(cc)
            labels.append({"block":kind,"sectors":[SECTORS[i] for i in orientations]})
    assert sorted(row_order) == list(range(20))
    assert sorted(column_order) == list(range(40))
    A = [[1,1,1,1]]
    B = [[1,0,0,1], [0,1,0,1], [0,0,1,1]]
    target = block_diagonal([A]*5 + [B]*5)
    assert [[V[i][j] for j in column_order] for i in row_order] == target
    return {
        "coefficient_ring":"Z[1/2]", "identity":"(L omega_prime R)[row_order,column_order] = target",
        "L":L, "L_inverse":Li, "R":R, "R_inverse":Ri,
        "R_sector_blocks":R_blocks, "R_sector_blocks_inverse":Ri_blocks,
        "row_order":row_order, "column_order":column_order,
        "A":A, "B":B, "target":target, "block_labels":labels,
    }


def binary_certificate(W):
    blocks,target,V,column_order = binary_target()
    W = [[x % 2 for x in row] for row in W]
    basis, sector_left_inverses = binary_intertwiner_space(W,V,WIDTHS)
    assert len(basis) == 57
    # Fixed exact witness, originally found by a deterministic search. Bit i
    # selects basis[i]; the pivot and basis orders above are fixed. No random
    # search, probabilistic rank test, or floating-point arithmetic is used.
    coefficients = 128501841999201919
    assert coefficients < (1 << len(basis))
    L = unpack(combine_binary_basis(basis,coefficients),20)
    Li = inverse(L,2)
    U_blocks, R_blocks = [], []
    for start,width,left_inverse in zip(STARTS,WIDTHS,sector_left_inverses):
        source, dest = subcolumns(W,start,width), subcolumns(V,start,width)
        U = matmul(matmul(left_inverse,L,2),source,2)
        assert matmul(L,source,2) == matmul(dest,U,2)
        U_blocks.append(U)
        R_blocks.append(inverse(U,2))
    R, Ri = block_diagonal(R_blocks), block_diagonal(U_blocks)
    assert matmul(R,Ri,2) == identity(40)
    assert matmul(Ri,R,2) == identity(40)
    product = matmul(matmul(L,W,2),R,2)
    assert product == V
    assert [[row[j] for j in column_order] for row in product] == target
    return {
        "coefficient_ring":"F_2", "identity":"(L omega_prime R)[:,column_order] = target modulo 2",
        "L":L,"L_inverse":Li,"R":R,"R_inverse":Ri,
        "R_sector_blocks":R_blocks,"R_sector_blocks_inverse":U_blocks,
        "row_order":list(range(20)),"column_order":column_order,
        "A7":blocks[0],"B7":blocks[1],"C5":blocks[2],"C8":blocks[3],
        "target":target,"partitioned_target":V,
        "block_order":COMPONENT_NAMES,
        "block_sector_widths":COMPONENT_WIDTHS,
        "intertwiner_dimension":len(basis),"coefficient_selector":coefficients,
    }


def compute(check_products=False):
    W = omega_prime()
    odd,binary = odd_certificate(W),binary_certificate(W)
    names = COMPONENT_NAMES
    widths = COMPONENT_WIDTHS
    return {
        "schema":"fcc-decomposition-certificates-v2",
        "sector_order":SECTORS,"sector_widths":WIDTHS,
        "omega_prime":W,"odd":odd,"binary":binary,
        "endomorphism_algebras":{
            name:endomorphism_certificate(binary[name],w,d,check_products)
            for name,w,d in zip(names,widths,[1,1,5,5])},
        "scope":"Reduced constant-matrix decompositions and endomorphism algebras. Specific dual homology is checked separately by fcc_duality.m2; physical indecomposability requires the manuscript argument.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--json",metavar="PATH",help="export complete exact basis certificates")
    parser.add_argument("--check-products",action="store_true",
                        help="also verify complete multiplication tables of all four component endomorphism algebras")
    args = parser.parse_args()
    result = compute(check_products=args.check_products)
    print("Integral omega_prime: 20 x 40; sector widths 8,8,8,4,4,4,4.")
    print("PASS odd order: exact L omega_prime R, followed by explicit permutations, is A^5 direct-sum B^5.")
    print("PASS odd inverses: L, R and their verified inverses all lie in Z[1/2]; valid for every odd modulus.")
    print("Odd sector sets for each A and B: xyz0, xyz1, xyz2, xyz3, 0123.")
    print("PASS n=2: explicit invertible row and sector-column maps give A7 direct-sum B7 direct-sum C5 direct-sum C8.")
    print("Binary intertwiner space: dimension %d; fixed exact witness and all basis inverses verified."
          % result["binary"]["intertwiner_dimension"])
    print("PASS endomorphism algebras: E(A7)=E(B7)=F2; E(C5), E(C8) have dimension 5 and a four-dimensional square-zero radical.")
    print("PASS all four component endomorphism algebras have only the idempotents 0 and I.")
    if args.check_products:
        print("PASS all four complete multiplication tables agree with the stated scalar-plus-square-zero-radical formulas.")
    print("Scope: constant diagrams; specific dual homology is checked separately by fcc_duality.m2.")
    print("Physical indecomposability requires the manuscript argument.")
    if args.json:
        with open(args.json,"w",encoding="utf-8") as handle:
            json.dump(json_value(result),handle,indent=2)
            handle.write("\n")
        print("Wrote",args.json)


if __name__ == "__main__":
    main()
