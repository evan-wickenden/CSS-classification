"""Sector-preserving diagram morphisms and exact endomorphism algebras.

A partitioned matrix K has one column block per plane orientation. Row
endomorphisms preserve each block image; column changes may act within a
sector. The APIs concern these specified algebraic diagrams. They do not
by themselves assert physical or foliated circuit equivalence.

binary_intertwiner_space(source,target,widths)
    Packed basis of row maps between reduced diagrams with the same row
    count and sector widths; every source and target block must be injective.
binary_endomorphism_basis(K,widths)
    Matrix basis of the complete endomorphism algebra over F_2 for a
    reduced diagram with individually injective column blocks.
sector_preservation_equations(blocks,left_inverses)
    Integral equations (I-B_i L_i) T B_i=0; requires integral split injections.
endomorphisms_mod2_mod4(K,widths,left_inverses)
    Complete mod-2 algebra basis and additive mod-4 solution generators.
endomorphism_certificate(K,widths,expected_dimension=None,check_products=False)
    Verify an algebra of the particular form F_2 I plus a square-zero ideal.
verify_binary_character_radical(image_matrices,vector)
    Verify closure and a common-line character, then compute nilpotent
    powers of its kernel. Raises if the stated hypotheses or nilpotency fail.
"""
from lib.exact import (
    identity, zeros, matmul, transpose, subcolumns, inverse,
    pack, bits, unpack, reshape, binary_nullspace, binary_left_inverse,
    echelon, reduce_vector, span_basis, combine, solve_mod2_mod4,
)

def binary_intertwiner_space(W, V, widths):
    """All L sending the source sector images into the target images over F_2.

    W and V must have the same row count and the same ordered sector widths.
    Each column block of both matrices must be injective. This reduced-diagram
    API does not handle arbitrary noninjective sector presentations.
    """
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


# Stable public names used by the deterministic certificate constructors.
combine_binary_basis = combine
binary_span_basis = span_basis


def endomorphism_certificate(K, widths, expected_dimension=None, check_products=False):
    """Verify the claimed complete algebra, not just its vector dimension."""
    r = len(K)
    space,_ = binary_intertwiner_space(K,K,widths)
    if expected_dimension is None:
        expected_dimension = len(space)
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



def binary_endomorphism_basis(K, widths):
    """Return the complete matrix basis over F_2 for a reduced sector diagram.

    Every column block must be injective; no assumption that the resulting
    algebra is local is imposed. Uses binary_intertwiner_space(K,K,widths),
    whose source and target share row count and ordered sector widths.
    """
    basis,_ = binary_intertwiner_space(K,K,widths)
    return [unpack(v,len(K)) for v in basis]


def sector_preservation_equations(blocks, left_inverses):
    """Integer coefficient matrix on row-major vec(T), omitting zero rows.

    An integral left inverse certifies injectivity over every coefficient
    ring. Thus this one equation system specializes validly modulo 2 and 4.
    """
    if not blocks or len(blocks) != len(left_inverses):
        raise ValueError("provide one left inverse for every nonempty sector")
    r = len(blocks[0])
    equations = []
    for B,L in zip(blocks,left_inverses):
        if len(B) != r or not B[0] or any(len(row) != len(B[0]) for row in B):
            raise ValueError("sector matrices must have a common row count")
        width = len(B[0])
        assert matmul(L,B) == identity(width)
        BL = matmul(B,L)
        N = [[int(i==j)-BL[i][j] for j in range(r)] for i in range(r)]
        for i in range(r):
            if not any(N[i]):
                continue
            for j in range(width):
                equations.append([N[i][a]*B[b][j] for a in range(r) for b in range(r)])
    # An unconstrained matrix space is represented by one zero equation.
    return equations or [[0]*(r*r)]


def endomorphisms_mod2_mod4(K, widths, left_inverses):
    """Compute and verify all mod-2 and mod-4 sector-preserving endomorphisms."""
    if sum(widths) != len(K[0]) or len(widths) != len(left_inverses):
        raise ValueError("widths and left inverses must describe all columns")
    blocks, start = [], 0
    for width in widths:
        blocks.append(subcolumns(K,start,width))
        start += width
    A = sector_preservation_equations(blocks,left_inverses)
    result = solve_mod2_mod4(A)
    keys = ['E2_basis','image_basis','E4_order4_generators','E4_order2_generators']
    for key in keys:
        result[key] = [reshape(v,len(K)) for v in result[key]]
        modulus = 4 if key.startswith('E4_') else 2
        for T in result[key]:
            for B,L in zip(blocks,left_inverses):
                TB = matmul(T,B,modulus)
                BX = matmul(B,matmul(L,TB,modulus),modulus)
                assert TB == BX
    result.update({
        'equation_shape':[len(A),len(A[0])],
        'E2_dimension':len(result['E2_basis']),
        'image_dimension':len(result['image_basis']),
        'E4_Z4_rank':len(result['E4_order4_generators']),
        'E4_Z2_rank':len(result['E4_order2_generators']),
    })
    return result

def verify_binary_character_radical(image_matrices, vector):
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

    if len(vector) != r or not any(vector):
        raise ValueError("provide a nonzero common-line vector of the correct size")
    v = pack(vector)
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
