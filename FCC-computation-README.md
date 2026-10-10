# FCC computation certificates

Run with Python 3.10 or newer; no external Python packages are needed:

```sh
python3 fcc_decompositions.py --check-products --json fcc-decompositions.json
```

This checks the reduced FCC matrix in the manuscript's appendix titled
“FCC decompositions.” It verifies:

- The odd-order decomposition into five copies each of A and B, with the
  five orientation sets xyz0, xyz1, xyz2, xyz3, and 0123. All matrix entries,
  basis changes, and inverse basis changes lie in Z[1/2], so this is one
  exact certificate for every odd fusion order, including composite orders.
- The order-two decomposition A7 + B7 + C5 + C8 using invertible row maps
  and column maps within the seven orientation sectors.
- The complete endomorphism algebras of the four binary components,
  including their square-zero radicals and absence of nontrivial idempotents.
  The `--check-products` option also verifies every entry of their full
  multiplication tables.

The JSON contains the full integer 20 × 40 matrix, all decomposition
basis-change matrices and their inverses, permutations, orientation labels,
and endomorphism-algebra bases. Rationals are encoded as integers or
strings such as "1/4". Permutations are zero-based selection lists:
`M[row_order, column_order]`.

For the separate obstruction at fusion orders 2^k with k ≥ 2, run:

```sh
python3 fcc_operator_algebra.py --check-products
```

The Python programs check exact constant-matrix statements. They start
from the displayed reduced matrix and do not derive it anew from the
microscopic FCC Hamiltonian. The manuscript supplies the interpretation
as excitation theories and circuit equivalences.

For the specific dual-homology computation used in the manuscript, run
Macaulay2 from this directory:

```sh
M2 --script fcc_duality.m2
```

This self-contained companion computes polynomial free resolutions,
localizes to the Laurent ring, and applies the antipode to the dual
differentials. It verifies H_-1(F8^sharp) ≅ S5 and the analogous
seven-planar X-cube identity, with every other homology group zero.
For both identifications it prints explicit module maps and inverses,
checking their two compositions and the vanishing of kernel and cokernel.
The full computed certificates remain available as `C8duality` and
`B7duality` when the file is loaded in an interactive Macaulay2 session.
These are direct computations for the particular modules in the draft.

The supporting check

```sh
M2 --script fcc_C5_resolution.m2
```

loads `kernel_C5.m2` and verifies the polynomial free resolution with
ranks (9, 17, 8). After localization and the manuscript's degree shift,
this supplies the stated 17-qubit, 17-stabilizer presentation. The direct
homology calculation in `fcc_duality.m2` checks the dual-sector
identification used for the companion presentation.
