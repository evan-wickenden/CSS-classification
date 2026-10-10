"""Exact linear algebra using only the Python 3.10+ standard library.

Matrices are row-major lists. Binary vectors are integers with coordinate j
in bit j. `inverse` uses rational arithmetic or a caller-specified prime
field. `solve_mod2_mod4` accepts arbitrary rectangular integer systems and
returns complete additive solution generators, including lifting obstructions.
No floating-point arithmetic is used.
"""
from fractions import Fraction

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


def json_value(x):
    if isinstance(x,Fraction):
        return x.numerator if x.denominator == 1 else str(x)
    if isinstance(x,list):
        return [json_value(y) for y in x]
    if isinstance(x,dict):
        return {key:json_value(value) for key,value in x.items()}
    return x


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
    """Compatibility name for the checked packed-binary nullspace routine."""
    return binary_nullspace(rows,ncols)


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



def reshape(values, size):
    """Reshape a row-major vector into a square size x size matrix."""
    if len(values) != size*size:
        raise ValueError("matrix vector must have size squared entries")
    return [values[i*size:(i+1)*size] for i in range(size)]
