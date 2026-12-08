"""Common FCC reduced constraint matrices and labelled plane sectors.

The integral omega_prime construction is the global block formula in the
manuscript's FCC appendix. Binary component matrices are kept here once,
so both executable computations and future model checks share the same data.
Every function returns fresh matrix lists.
"""
from lib.exact import identity, zeros, block_matrix, block_diagonal

SECTORS = ["x", "y", "z", "0", "1", "2", "3"]
WIDTHS = [8,8,8,4,4,4,4]
STARTS = [0,8,16,24,28,32,36]
ODD_ORIENTATIONS = [(0,1,2,a) for a in range(3,7)]+[(3,4,5,6)]
COMPONENT_WIDTHS = [[1]*7,[1]*7,[3,3,3,1,1,1,1],[3,3,3,1,1,1,1]]
COMPONENT_NAMES = ['A7','B7','C5','C8']

def omega_prime():
    """The manuscript's integral global block formula, with I = I_4.

    Diagonal labels 0, 1, 2, 3 have plane generators zx^sigma, zy^tau
    with (sigma, tau) ordered (++,+-,-+,--). Let t denote the transverse
    shift in each orientation. In each {100}
    sector, the first four columns correspond to the four retained generators
    q, and the next four to (t-1)q, with the differences signed and ordered
    to give the identity in the fourth block row. In each {111} sector,
    the columns correspond, in order, to s, t s, (1+t)^2 s, and
    (t-1)(1+t)^2 s for the plane charge generator s.
    """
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


def binary_components():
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
    return {"A7":A7,"B7":B7,"C5":C5,"C8":C8}


def binary_target():
    """Targets in block order and orientation-sector order, with permutation."""
    components = binary_components()
    A7,B7,C5,C8 = [components[name] for name in COMPONENT_NAMES]
    blocks = [A7,B7,C5,C8]
    block_sectors = [[a for a,width in enumerate(widths) for _ in range(width)]
                     for widths in COMPONENT_WIDTHS]
    target = block_diagonal(blocks)
    sectors = sum(block_sectors,[])
    sector_order = sorted(range(40), key=lambda i:sectors[i])
    partitioned = [[row[i] for i in sector_order] for row in target]
    inverse_order = [sector_order.index(i) for i in range(40)]
    assert [[row[i] for i in inverse_order] for row in partitioned] == target
    return blocks, target, partitioned, inverse_order
