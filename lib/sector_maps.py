"""Orientation-preserving row maps between reduced binary constraint diagrams."""
from lib.exact import binary_left_inverse, binary_nullspace, pack, subcolumns, transpose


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
