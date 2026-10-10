#!/usr/bin/env python3
"""Exact basis certificates for the reduced direct-sector FCC constraint map.

Python 3.10+; standard library only. Usage:
    python3 fcc_decompositions.py
    python3 fcc_decompositions.py --check-products
    python3 fcc_decompositions.py --json fcc-decompositions.json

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

import argparse
from fractions import Fraction
import json


SECTORS = ["x", "y", "z", "0", "1", "2", "3"]
WIDTHS = [8, 8, 8, 4, 4, 4, 4]
STARTS = [0, 8, 16, 24, 28, 32, 36]
ODD_ORIENTATIONS = [(0, 1, 2, a) for a in range(3, 7)] + [(3, 4, 5, 6)]


def zeros(m, n):
    return [[0] * n for _ in range(m)]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(A):
    return [list(row) for row in zip(*A)]


def matmul(A, B, modulus=None):
    assert len(A[0]) == len(B)
    BT = transpose(B)
    C = [[sum(a * b for a, b in zip(row, col)) for col in BT] for row in A]
    return C if modulus is None else [[x % modulus for x in row] for row in C]


def scale(a, A):
    return [[a * x for x in row] for row in A]


def block_matrix(blocks):
    return [sum((B[i] for B in block_row), [])
            for block_row in blocks for i in range(len(block_row[0]))]


def block_diagonal(blocks):
    C = zeros(sum(map(len, blocks)), sum(len(B[0]) for B in blocks))
    i = j = 0
    for B in blocks:
        for k, row in enumerate(B):
            C[i+k][j:j+len(row)] = row
        i += len(B)
        j += len(B[0])
    return C


def subcolumns(A, start, width):
    return [row[start:start+width] for row in A]


def inverse(A, modulus=None):
    """Exact Gaussian inversion over Q or the prime field F_modulus."""
    n = len(A)
    assert n and all(len(row) == n for row in A)
    cast = Fraction if modulus is None else lambda x: x % modulus
    B = [[cast(x) for x in row] + identity(n)[i] for i, row in enumerate(A)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if B[i][j]), None)
        if pivot is None:
            raise ValueError("matrix is singular")
        B[j], B[pivot] = B[pivot], B[j]
        factor = 1 / B[j][j] if modulus is None else pow(B[j][j], -1, modulus)
        B[j] = [cast(x * factor) for x in B[j]]
        for i in range(n):
            if i != j and B[i][j]:
                factor = B[i][j]
                B[i] = [cast(x - factor*y) for x, y in zip(B[i], B[j])]
    result = [row[n:] for row in B]
    assert matmul(A, result, modulus) == identity(n)
    assert matmul(result, A, modulus) == identity(n)
    return result


def is_dyadic(x):
    d = Fraction(x).denominator
    return d & (d-1) == 0


def omega_prime():
    """The manuscript's integral global block formula, with I = I_4."""
    I, Z = identity(4), zeros(4, 4)
    F = [[1 if i == j else -1 for j in range(4)] for i in range(4)]
    E = [[F[i][j] - I[i][j] for j in range(4)] for i in range(4)]
    M = [[[0, I[r][a], F[r][a], 0] for r in range(4)] for a in range(4)]
    D = [[[0, 0, E[r][a], F[r][a]] for r in range(4)] for a in range(4)]
    H = [[[I[r][a], -E[r][a], 0, 0] for r in range(4)] for a in range(4)]
    W = block_matrix([
        [I, Z, Z, Z, Z, Z] + M,
        [Z, Z, I, Z, Z, Z] + M,
        [Z, Z, Z, Z, I, Z] + M,
        [Z, I, Z, I, Z, I] + D,
        [Z, Z, Z, Z, Z, Z] + H,
    ])
    assert len(W) == 20 and len(W[0]) == 40
    return W


def column_sector(j):
    return next(a for a, (s, w) in enumerate(zip(STARTS, WIDTHS)) if s <= j < s+w)


def support_components(A):
    m, n = len(A), len(A[0])
    neighbors = [set() for _ in range(m+n)]
    for i, row in enumerate(A):
        for j, x in enumerate(row):
            if x:
                neighbors[i].add(m+j)
                neighbors[m+j].add(i)
    visited, components = set(), []
    for first in range(m+n):
        if first in visited:
            continue
        pending, found = [first], set()
        while pending:
            a = pending.pop()
            if a not in found:
                found.add(a)
                pending.extend(neighbors[a] - found)
        visited.update(found)
        components.append((sorted(i for i in found if i < m),
                           sorted(i-m for i in found if i >= m)))
    return components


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


def binary_nullspace(rows, n):
    """Packed-bit nullspace, with fixed deterministic pivot and basis order."""
    pivots = {}
    for row in rows:
        while row:
            p = row.bit_length()-1
            if p in pivots:
                row ^= pivots[p]
            else:
                pivots[p] = row
                break
    result = []
    for free in range(n):
        if free in pivots:
            continue
        v = 1 << free
        for p in sorted(pivots):
            if (pivots[p] & v).bit_count() % 2:
                v |= 1 << p
        result.append(v)
    assert all((row & v).bit_count() % 2 == 0 for row in rows for v in result)
    return result


def pack(row):
    return sum((int(x) % 2) << i for i,x in enumerate(row))


def unpack(v, size):
    return [[(v >> (size*i+j)) & 1 for j in range(size)] for i in range(size)]


def binary_left_inverse(A):
    """Select independent rows of a full-column-rank binary matrix."""
    pivots, selected = {}, []
    for i,row in enumerate(A):
        v = pack(row)
        while v:
            p = v.bit_length()-1
            if p in pivots:
                v ^= pivots[p]
            else:
                pivots[p] = v
                selected.append(i)
                break
    width = len(A[0])
    assert len(selected) == width
    B_inverse = inverse([A[i] for i in selected],2)
    L = zeros(width,len(A))
    for i in range(width):
        for j,k in enumerate(selected):
            L[i][k] = B_inverse[i][j]
    assert matmul(L,A,2) == identity(width)
    return L


def binary_target():
    A7 = [[1]*7]
    B7 = [row+[1] for row in identity(6)]
    C5 = [
        [1,0,0,1,0,0,1,0,0,0,1,0,1],
        [0,1,0,0,1,0,0,1,0,0,0,1,1],
        [0,0,1,0,0,0,0,0,0,1,1,1,1],
        [0,0,0,0,0,1,0,0,0,1,1,1,1],
        [0,0,0,0,0,0,0,0,1,1,1,1,1],
    ]
    C8 = [
        [1,0,0,1,0,0,1,0,0,0,0,0,1],
        [0,1,0,0,0,0,0,0,0,0,1,0,1],
        [0,0,1,0,0,0,0,0,0,0,0,1,1],
        [0,0,0,0,1,0,0,0,0,0,1,0,1],
        [0,0,0,0,0,1,0,0,0,0,0,1,1],
        [0,0,0,0,0,0,0,1,0,0,1,0,1],
        [0,0,0,0,0,0,0,0,1,0,0,1,1],
        [0,0,0,0,0,0,0,0,0,1,1,1,1],
    ]
    blocks = [A7,B7,C5,C8]
    block_sectors = [list(range(7)),list(range(7)),
                     [0]*3+[1]*3+[2]*3+[3,4,5,6],
                     [0]*3+[1]*3+[2]*3+[3,4,5,6]]
    target = block_diagonal(blocks)
    sectors = sum(block_sectors,[])
    sector_order = sorted(range(40), key=lambda i:sectors[i])
    partitioned = [[row[i] for i in sector_order] for row in target]
    inverse_order = [sector_order.index(i) for i in range(40)]
    assert [[row[i] for i in inverse_order] for row in partitioned] == target
    return blocks, target, partitioned, inverse_order


def binary_intertwiner_space(W, V, widths):
    """All L such that L sends source sector images into target images."""
    r = len(W)
    assert len(V) == r and len(W[0]) == len(V[0]) == sum(widths)
    # Solve w^t L K_i = 0 for each annihilator w of the target sector.
    # This gives all row intertwiners from the source to the target diagram.
    equations, sector_left_inverses = [], []
    start = 0
    for width in widths:
        source = subcolumns(W,start,width)
        dest = subcolumns(V,start,width)
        binary_left_inverse(source)  # certify injectivity of source sectors
        sector_left_inverses.append(binary_left_inverse(dest))
        annihilators = binary_nullspace([pack(col) for col in transpose(dest)],r)
        for col in transpose(source):
            v = pack(col)
            for w in annihilators:
                equations.append(sum(v << (r*i) for i in range(r) if (w>>i)&1))
        start += width
    return binary_nullspace(equations,r*r), sector_left_inverses


def combine_binary_basis(basis, coefficients):
    packed = 0
    for i,b in enumerate(basis):
        if (coefficients>>i)&1:
            packed ^= b
    return packed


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
        "block_order":["A7","B7","C5","C8"],
        "block_sector_widths":[[1]*7,[1]*7,[3,3,3,1,1,1,1],[3,3,3,1,1,1,1]],
        "intertwiner_dimension":len(basis),"coefficient_selector":coefficients,
    }


def binary_span_basis(vectors):
    pivots = {}
    for row in vectors:
        v = row
        while v:
            p = v.bit_length()-1
            if p in pivots:
                v ^= pivots[p]
            else:
                pivots[p] = v
                break
    return list(pivots.values())


def endomorphism_certificate(K, widths, expected_dimension, check_products=False):
    """Verify the claimed complete algebra, not just its vector dimension."""
    r = len(K)
    space,_ = binary_intertwiner_space(K,K,widths)
    assert len(space) == expected_dimension
    elements = [unpack(combine_binary_basis(space,j),r) for j in range(1<<len(space))]
    I = identity(r)
    assert I in elements
    idempotents = [T for T in elements if matmul(T,T,2) == T]
    assert idempotents == [zeros(r,r),I] or idempotents == [I,zeros(r,r)]
    radical_elements = [T for T in elements if matmul(T,T,2) == zeros(r,r)]
    radical = binary_span_basis([pack(sum(T,[])) for T in radical_elements])
    assert len(radical) == expected_dimension-1
    assert len(radical_elements) == (1 << len(radical))
    assert len(binary_span_basis([pack(sum(I,[]))]+radical)) == expected_dimension
    generators = [unpack(v,r) for v in radical]
    for a in generators:
        for b in generators:
            assert matmul(a,b,2) == zeros(r,r)
    if check_products:
        algebra_basis = [pack(sum(I,[]))]+radical
        ordered = [unpack(combine_binary_basis(algebra_basis,j),r)
                   for j in range(1 << expected_dimension)]
        for a,A in enumerate(ordered):
            for b,B in enumerate(ordered):
                product = (a&1)*(b&1)
                for j in range(1,expected_dimension):
                    coefficient = ((a&1)*((b>>j)&1)) ^ ((b&1)*((a>>j)&1))
                    product |= coefficient << j
                assert matmul(A,B,2) == ordered[product]
    return {
        "coefficient_ring":"F_2","dimension":len(space),
        "basis":[I]+generators,"radical_basis":generators,
        "radical_dimension":len(radical),"radical_square_zero":True,
        "multiplication":"basis[0] is I; every product of two remaining basis elements is zero",
        "idempotents":[zeros(r,r),I],"sector_widths":widths,
        "full_multiplication_table_checked":check_products,
    }


def compute(check_products=False):
    W = omega_prime()
    odd,binary = odd_certificate(W),binary_certificate(W)
    names = ["A7","B7","C5","C8"]
    widths = [[1]*7,[1]*7,[3,3,3,1,1,1,1],[3,3,3,1,1,1,1]]
    return {
        "schema":"fcc-decomposition-certificates-v2",
        "sector_order":SECTORS,"sector_widths":WIDTHS,
        "omega_prime":W,"odd":odd,"binary":binary,
        "endomorphism_algebras":{
            name:endomorphism_certificate(binary[name],w,d,check_products)
            for name,w,d in zip(names,widths,[1,1,5,5])},
        "scope":"Reduced constant-matrix decompositions and endomorphism algebras. Specific dual homology is checked separately by fcc_duality.m2; physical indecomposability requires the manuscript argument.",
    }


def json_value(x):
    if isinstance(x,Fraction):
        return x.numerator if x.denominator == 1 else str(x)
    if isinstance(x,list):
        return [json_value(y) for y in x]
    if isinstance(x,dict):
        return {key:json_value(value) for key,value in x.items()}
    return x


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
