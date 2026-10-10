#!/usr/bin/env python3
"""Exact linear algebra for the FCC partitioned 20 x 40 constraint matrix.

Python 3.10+; standard library only. Run:
    python3 fcc_operator_algebra.py
    python3 fcc_operator_algebra.py --json operators.json
    python3 fcc_operator_algebra.py --check-products

The starting matrix is omega' with the C_mu blocks already equal to I_4.
Row blocks: (q_x, q_y, q_z, d, s), each of size 4.
Column sectors: (Q_x, Q_y, Q_z, Q_0, Q_1, Q_2, Q_3), widths 8,8,8,4,4,4,4.

For each sector B_i choose an INTEGRAL left inverse L_i. Then
    T B_i = B_i X_i  <=>  (I - B_i L_i) T B_i = 0,
and X_i = L_i T B_i. Stacking these equations gives A vec(T) = 0,
where vec(T) is ROW-MAJOR: (T_00, T_01, ..., T_19,19).

The script returns:
  E2_basis: an F_2-basis of all endomorphisms modulo 2;
  image_basis: an F_2-basis of im(E4 -> E2), i.e. liftable endomorphisms;
  E4_order4_generators, E4_order2_generators: an additive direct-sum basis
      of E4, with coefficients respectively in Z/4 and {0,1}.
E4 is a Z/4-module, NOT an F_2-vector space. These are additive generators,
not a presentation of its multiplication. --check-products additionally
computes powers of the radical of the image algebra over F_2.

Import example:
    from fcc_operator_algebra import compute
    data = compute(check_products=True)
    print(data['E2_basis'][0])       # a 20 x 20 matrix of integers 0,1
    print(data['E4_order4_generators'][0])  # entries in 0,1,2,3

The generic solve_mod2_mod4(A) function also accepts any nonempty rectangular
integer coefficient matrix A, without assumptions about the FCC example.
All computations are exact; no floating point or division by a nonunit.
"""

import argparse
import json


# F_2 vectors are stored internally as integers: bit j is coordinate j.
def pack(values):
    return sum((int(x) % 2) << j for j, x in enumerate(values))


def bits(v, length):
    return [(v >> j) & 1 for j in range(length)]


def echelon(vectors):
    """A dictionary pivot -> vector spanning the same F_2-space."""
    pivots = {}
    for v in vectors:
        while v:
            p = v.bit_length() - 1
            if p in pivots:
                v ^= pivots[p]
            else:
                pivots[p] = v
                break
    return pivots


def reduce_vector(v, pivots):
    for p in sorted(pivots, reverse=True):
        if (v >> p) & 1:
            v ^= pivots[p]
    return v


def span_basis(vectors):
    return list(echelon(vectors).values())


def nullspace(rows, ncols):
    """Nullspace basis of a binary matrix supplied as packed rows."""
    pivots = echelon(rows)
    out = []
    for free in range(ncols):
        if free in pivots:
            continue
        v = 1 << free
        for p in sorted(pivots):
            if (pivots[p] & v).bit_count() % 2:
                v |= 1 << p
        out.append(v)
    return out


def combine(vectors, coefficients):
    result = 0
    for j, v in enumerate(vectors):
        if (coefficients >> j) & 1:
            result ^= v
    return result


class ColumnSolver:
    """Reduce right-hand sides modulo im(A), keeping preimages under A."""
    def __init__(self, columns):
        self.pivots = {}
        for j, col in enumerate(columns):
            v, preimage = col, 1 << j
            while v:
                p = v.bit_length() - 1
                if p in self.pivots:
                    w, lift = self.pivots[p]
                    v ^= w
                    preimage ^= lift
                else:
                    self.pivots[p] = (v, preimage)
                    break

    def reduce(self, rhs):
        """Return (residual, x), with rhs = residual + A*x over F_2."""
        x = 0
        for p in sorted(self.pivots, reverse=True):
            if (rhs >> p) & 1:
                col, preimage = self.pivots[p]
                rhs ^= col
                x ^= preimage
        return rhs, x


def solve_mod2_mod4(A):
    """Solve A*x=0 modulo 2 and 4; return complete additive bases.

    For v in ker(A mod 2), let vhat have entries 0,1. It lifts modulo 4 iff
        (A*vhat)/2 lies in im(A mod 2).
    Indeed A*(vhat+2*w)=0 mod 4 iff A*w=-(A*vhat)/2 mod 2.
    The obstruction is linear as a map ker(A mod 2) -> coker(A mod 2).
    It need not be linear before taking the cokernel, so each actual lift
    is recomputed from its own 0,1 representative below.
    """
    if not A or not A[0] or any(len(row) != len(A[0]) for row in A):
        raise ValueError('A must be a nonempty rectangular integer matrix')
    m, n = len(A), len(A[0])
    A2 = [pack(row) for row in A]
    E2 = nullspace(A2, n)
    columns = [pack((row >> j) & 1 for row in A2) for j in range(n)]
    solver = ColumnSolver(columns)

    def half_image(v):
        support = [j for j in range(n) if (v >> j) & 1]
        values = [sum(row[j] for j in support) for row in A]
        if any(x % 2 for x in values):
            raise ValueError('half_image needs a vector in ker(A mod 2)')
        return pack(x // 2 for x in values)

    obstruction_columns = [solver.reduce(half_image(v))[0] for v in E2]
    obstruction_rows = [
        pack((v >> i) & 1 for v in obstruction_columns) for i in range(m)
    ]
    liftable_coefficients = nullspace(obstruction_rows, len(E2))
    image = [combine(E2, v) for v in liftable_coefficients]

    order4 = []
    for v in image:
        residual, w = solver.reduce(half_image(v))
        assert residual == 0
        order4.append([a + 2*b for a, b in zip(bits(v, n), bits(w, n))])

    # Extend a basis of image to a basis of E2. Twice these extra vectors
    # give the independent order-two generators, rather than twice ALL E2.
    current = echelon(image)
    complement = []
    for v in E2:
        remainder = reduce_vector(v, current)
        if remainder:
            complement.append(v)
            current[remainder.bit_length() - 1] = remainder
    order2 = [[2*x for x in bits(v, n)] for v in complement]

    # Completeness: reducing modulo 2 determines the order4 coefficients
    # modulo 2; the remaining even solution is twice an arbitrary E2 vector.
    assert len(current) == len(E2)
    for modulus, generators in [(2, [bits(v, n) for v in E2]),
                                (4, order4 + order2)]:
        for v in generators:
            assert all(sum(a*x for a, x in zip(row, v)) % modulus == 0
                       for row in A)
    return {
        'E2_basis': [bits(v, n) for v in E2],
        'image_basis': [bits(v, n) for v in image],
        'E4_order4_generators': order4,
        'E4_order2_generators': order2,
        'equation_rank_mod2': n - len(E2),
        'lifting_obstruction_rank': len(E2) - len(image),
    }


def multiply(A, B):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*B)]
            for row in A]


def put(A, B, row, col):
    for i, values in enumerate(B):
        A[row+i][col:col+len(values)] = values


def fcc_equations():
    """Return omega', integer coefficient matrix A, and sector data."""
    omega = [[0]*40 for _ in range(20)]
    I = [[int(i == j) for j in range(4)] for i in range(4)]
    for mu in range(3):
        put(omega, I, 4*mu, 8*mu)
        put(omega, I, 12, 8*mu+4)
    for a in range(4):
        # M_a=(0,e_a,F e_a,0), D_a=(0,0,E e_a,F e_a),
        # H_a=(e_a,-E e_a,0,0), with F=2I-11^t and E=I-11^t.
        M = [[0, int(i == a), 1 if i == a else -1, 0] for i in range(4)]
        D = [[0, 0, 0 if i == a else -1, 1 if i == a else -1]
             for i in range(4)]
        H = [[int(i == a), int(i != a), 0, 0] for i in range(4)]
        for mu in range(3):
            put(omega, M, 4*mu, 24+4*a)
        put(omega, D, 12, 24+4*a)
        put(omega, H, 16, 24+4*a)

    A, sectors, start = [], [], 0
    for sector, width in enumerate([8, 8, 8, 4, 4, 4, 4]):
        B = [row[start:start+width] for row in omega]
        if sector < 3:
            pivot_rows = list(range(4*sector, 4*sector+4)) + list(range(12, 16))
            L = [[int(j == pivot_rows[i]) for j in range(20)]
                 for i in range(width)]
        else:
            a = sector - 3
            j = (a + 1) % 4
            pivot_rows = [16+a, a, j, 12+j]
            L = [[0]*20 for _ in range(4)]
            L[0][16+a] = 1
            L[1][a] = L[1][j] = 1
            L[2][j] = -1
            L[3][j], L[3][12+j] = 1, -1
        assert multiply(L, B) == [[int(i == j) for j in range(width)]
                                  for i in range(width)]
        BL = multiply(B, L)
        N = [[int(i == j) - BL[i][j] for j in range(20)] for i in range(20)]
        # The selected pivot rows of N are identically zero; omit them.
        assert all(not any(N[i]) for i in pivot_rows)
        for i in range(20):
            if i in pivot_rows:
                continue
            for j in range(width):
                # Coefficient of T[a,b] in (N T B)[i,j] is N[i,a] B[b,j].
                A.append([N[i][a]*B[b][j] for a in range(20) for b in range(20)])
        sectors.append({'B': B, 'left_inverse': L})
        start += width
    return omega, A, sectors


def reshape(v, size=20):
    return [v[i*size:(i+1)*size] for i in range(size)]


def radical_check(image_matrices):
    """Check the image algebra and compute powers of its nilpotent ideal."""
    r = len(image_matrices[0])
    def packed_matrix(v):
        return [(v >> (r*i)) & ((1 << r)-1) for i in range(r)]
    def matrix_product(v, w):
        B = packed_matrix(w)
        return sum(combine(B, row) << (r*i)
                   for i, row in enumerate(packed_matrix(v)))
    def act(v, x):
        return pack((row & x).bit_count() % 2 for row in packed_matrix(v))

    image = [pack(x for row in T for x in row) for T in image_matrices]
    image_space = echelon(image)
    identity = sum(1 << (r*i+i) for i in range(r))
    assert reduce_vector(identity, image_space) == 0
    for a in image:
        for b in image:
            assert reduce_vector(matrix_product(a, b), image_space) == 0

    # The common line of all seven sector images is spanned by u in
    # the d block: v=(0,0,0,(1,1,1,1),0). Restriction defines a character.
    v = 15 << 12
    candidates = []
    for a in image:
        av = act(a, v)
        assert av in (0, v)
        candidates.append(a ^ (identity if av == v else 0))
    J = span_basis(candidates)
    assert len(J) == len(image) - 1
    J_space = echelon(J)
    for a in image:
        for b in J:
            assert reduce_vector(matrix_product(a, b), J_space) == 0
            assert reduce_vector(matrix_product(b, a), J_space) == 0

    power, dimensions = J, []
    for _ in range(r*r + 1):
        dimensions.append(len(power))
        if not power:
            break
        next_power = span_basis(matrix_product(a, b) for a in J for b in power)
        if len(next_power) >= len(power):
            raise AssertionError('Powers did not strictly decrease to zero')
        power = next_power
    return {
        'J_basis': [reshape(bits(v, r*r), r) for v in J],
        'J_power_dimensions': dimensions,
        'J_nilpotency_index': len(dimensions),
    }


def compute(check_products=False):
    omega, A, sectors = fcc_equations()
    result = solve_mod2_mod4(A)
    keys = ['E2_basis', 'image_basis', 'E4_order4_generators', 'E4_order2_generators']
    for key in keys:
        result[key] = [reshape(v) for v in result[key]]
    # Verify the original equations with X_i = L_i T B_i as well.
    for key in keys:
        modulus = 4 if key.startswith('E4_') else 2
        for T in result[key]:
            for sector in sectors:
                B, L = sector['B'], sector['left_inverse']
                TB = multiply(T, B)
                BX = multiply(B, multiply(L, TB))
                assert all((a-b) % modulus == 0
                           for row, other in zip(TB, BX) for a, b in zip(row, other))
    result.update({
        'omega': omega,
        'sector_order': ['Q_x', 'Q_y', 'Q_z', 'Q_0', 'Q_1', 'Q_2', 'Q_3'],
        'sector_widths': [8, 8, 8, 4, 4, 4, 4],
        'equation_shape': [len(A), len(A[0])],
        'E2_dimension': len(result['E2_basis']),
        'image_dimension': len(result['image_basis']),
        'E4_Z4_rank': len(result['E4_order4_generators']),
        'E4_Z2_rank': len(result['E4_order2_generators']),
    })
    if check_products:
        result.update(radical_check(result['image_basis']))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--json', metavar='PATH', help='write all basis/generator matrices as JSON')
    parser.add_argument('--check-products', action='store_true',
                        help='also verify image algebra closure and compute powers of J')
    args = parser.parse_args()
    data = compute(check_products=args.check_products)
    print('Integer preservation equations: %d x %d' % tuple(data['equation_shape']))
    print('rank(A mod 2) =', data['equation_rank_mod2'])
    print('dim_F2 E2 =', data['E2_dimension'])
    print('Lifting obstruction rank =', data['lifting_obstruction_rank'])
    print('dim_F2 im(E4 -> E2) =', data['image_dimension'])
    print('E4 as an additive module: (Z/4)^%d + (Z/2)^%d' %
          (data['E4_Z4_rank'], data['E4_Z2_rank']))
    print('Verified every generator in the original equations T B_i = B_i X_i.')
    if args.check_products:
        print('dim J^1, J^2, ... =', data['J_power_dimensions'])
        print('J nilpotency index =', data['J_nilpotency_index'])
    if args.json:
        with open(args.json, 'w', encoding='utf-8') as f:
            json.dump(data, f, indent=2)
            f.write('\n')
        print('Wrote', args.json)


if __name__ == '__main__':
    main()
