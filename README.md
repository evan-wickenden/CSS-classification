# CSS classification: supporting computations

Exact computations supporting the FCC decompositions, weighted quotient
superselection sectors (QSS), and four-planar examples in
*CSS code classification*. The manuscript's script names are retained under
[`scripts/`](scripts/); reusable routines are in [`lib/`](lib/) and model data
in [`models/`](models/).

## Run everything

Requirements:

- Python **3.10 or newer**, using only the standard library;
- [Macaulay2](https://macaulay2.com/) (verified with **1.26.06**), including its
  bundled `Complexes` package;
- Bash.

```sh
git clone https://github.com/evan-wickenden/CSS-classification.git
cd CSS-classification
./run_all.sh
```

The runner works from any working directory. It checks prerequisites, runs all
claim scripts and regression tests, and stops with a nonzero exit status at the
first failure. Detailed output goes into `build/*.log`; `build/summary.tsv`
records the result and elapsed seconds of each check, and `build/versions.txt`
records the interpreter versions. The two Python programs also export JSON
certificates into `build/`. Generated files are ignored by Git.

To select installed interpreters or another output directory:

```sh
PYTHON=/path/to/python3 M2=/path/to/M2 ./run_all.sh /path/to/results
```

Do not run the Python checks with `-O`: assertions are part of the certificates.
The runner clears `PYTHONOPTIMIZE` automatically. Each Macaulay2 check runs in a
fresh process; scripts can also be loaded interactively to inspect their named
modules and maps.

## Programs and expected results

From the repository root, run any Python program as
`python3 scripts/NAME.py` or any Macaulay2 program as
`M2 --script scripts/NAME.m2`. No change of working directory is needed inside
the scripts.

| Program | Verified result |
| --- | --- |
| [`fcc_decompositions.py`](scripts/fcc_decompositions.py) | The reduced integral FCC matrix is 20 × 40, with sector widths (8,8,8,4,4,4,4). Exact basis changes over Z[1/2] give five copies each of A and B for every odd fusion order. Over F₂ it splits as A₇ ⊕ B₇ ⊕ C₅ ⊕ C₈. All inverse matrices and sector restrictions are checked. |
| [`fcc_operator_algebra.py`](scripts/fcc_operator_algebra.py) | The reduced FCC sector-preserving endomorphisms have dim E₂ = 57, dim im(E₄ → E₂) = 50, and E₄ ≅ Z₄⁵⁰ ⊕ Z₂⁷ additively. With `--check-products`, the image algebra has radical powers of dimensions 49,41,26,10,2,0 and quotient F₂. |
| [`kernel_C5.m2`](scripts/kernel_C5.m2) | Computes S(5) = ker C₅ over **F₂[x,y,z]**. The pruned presentation has 9 generators and 17 relations. Checks the embedding into the 13 plane-charge coordinates and an independent generating set. |
| [`fcc_C5_resolution.m2`](scripts/fcc_C5_resolution.m2) | Verifies a free resolution of S(5) with ranks (9,17,8), homology S(5) in degree zero and zero otherwise. After the fusion-degree shift this gives the manuscript's 17-qubit, 17-stabilizer presentation. No minimality assertion is needed. |
| [`fcc_duality.m2`](scripts/fcc_duality.m2) | Computes H₋₁(F(8)♯) ≅ S(5), and the analogous B₇ → A₇ identity, with all other homology zero. Localizes polynomial resolutions, applies the antipode to the dual, and prints explicit isomorphisms and inverses with both compositions checked. |
| [`weighted_qss_C5_C8.m2`](scripts/weighted_qss_C5_C8.m2) | Computes the two n = 2 weighted-QSS sequences below, independently as finite abelian groups and as polynomial modules, and checks agreement. |
| [`weighted_qss_C5.m2`](scripts/weighted_qss_C5.m2) | Retains the original C₅ entry point using the shared implementation. |
| [`weighted_qss_FCC_n4.m2`](scripts/weighted_qss_FCC_n4.m2) | Computes the reduced FCC sequence at n = 4, independently by the finite and polynomial methods. Checks the expected one-sector sequence below; the full FCC sequence is its termwise double by self-duality. |
| [`four_planar_resolutions.m2`](scripts/four_planar_resolutions.m2) | Checks both integral Laurent complexes directly: d₀d₁ = 0, ker d₁ = 0, and im d₁ = ker d₀. |
| [`characteristic_ideals.m2`](scripts/characteristic_ideals.m2) | Computes the characteristic ideals for the two four-planar presentations over the integral Laurent ring, using all minors at the largest nonzero minor size. See the exact outputs below. |

### Decomposition and endomorphism certificates

```sh
python3 scripts/fcc_decompositions.py --check-products --json build/fcc-decompositions.json
python3 scripts/fcc_operator_algebra.py --check-products --json build/fcc-operators.json
```

The odd-order A and B factors each occur on the five orientation sets
`xyz0`, `xyz1`, `xyz2`, `xyz3`, and `0123`. The rational matrices and their
inverses have only powers of two in their denominators, so the same identities
specialize to every odd modulus, including composite moduli.

For the four binary components, the code checks

- E(A₇) = E(B₇) = F₂;
- E(C₅) and E(C₈) each have dimension 5, with a four-dimensional radical
  whose square is zero;
- each algebra has precisely the idempotents 0 and I.

`--check-products` checks the full multiplication tables of these small
algebras. For the larger FCC operator algebra it checks closure and the stated
radical powers of im(E₄ → E₂). The integer preservation system has 544 rows
and 400 unknowns, rank 343 modulo two, and lifting obstruction rank 7.

The decomposition JSON contains the full integer matrix, orientation labels,
basis changes and their inverses, permutations, and endomorphism bases.
Rationals are encoded as integers or strings such as `"1/4"`; permutations
are zero-based selection lists. A reference certificate is included in
[`certificates/`](certificates/). The operator JSON includes additive bases
modulo two and four; order-four generators have coefficients in Z₄, and
order-two generators have coefficients in {0,1}.

### Four-planar characteristic ideals and sign correction

For variant ii, the determinantal ranks of d₀ and d₁ are 4 and 8; for
variant i they are 3 and 3. All four largest-nonzero-minor ideals are equal.
With the supplied ring order, the common Gröbner basis has 16 generators;
the full polynomials and pruned cokernels are printed in the program's log.
Both pairs of differentials satisfy d₀d₁ = 0 over the integral Laurent ring.
`four_planar_resolutions.m2` also verifies exactness away from coker d₀
by computing kernels and images. Descent to other fusion orders additionally
uses the integral torsion-freeness argument in the manuscript.

During refactoring, the integral chain check exposed three missing minus
signs in the original variant-i matrix. The entries of d₁ at positions
(2,1), (4,2), and (6,3), using one-based indices, are
**−f̄ₓ, −f̄ᵧ, −f̄_z**. The matching display in the draft was corrected as well.
In Mₓ notation the repair is multiplication on the right by
`diag(1,-1,1,-1,1,-1)`. All determinantal ideals and coker Mₓ are unchanged;
the correction matters for the integral chain condition and is invisible
modulo two. The original files remain available in the import commit.

### Weighted QSS

For the binary summands, the dimensions over F₂ are:

| Fusion module / theory | W₁ | W₂ | W₃ | W₄ | W₅ | W₆ | W₇ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| S(5) = ker C₅ | 8 | 4 | 1 | 0 | 0 | 0 | 0 |
| S(8) = ker C₈ | 5 | 3 | 3 | 3 | 0 | 0 | 0 |
| Full seven-planar theory | 13 | 7 | 4 | 3 | 0 | 0 | 0 |

The intrinsic weights above one are {2,3,4}, {2,5}, and {2,3,4,5},
respectively. The full theory combines the two sectors using the duality
verified by `fcc_duality.m2`.

For the FCC model at fusion order four:

| Weight | One CSS sector | Full FCC |
| ---: | --- | --- |
| 1 | Z₄²⁰ | Z₄⁴⁰ |
| 2 | Z₂³ ⊕ Z₄⁵ | Z₂⁶ ⊕ Z₄¹⁰ |
| 3 | Z₄⁵ | Z₄¹⁰ |
| 4 | Z₂³ ⊕ Z₄ | Z₂⁶ ⊕ Z₄² |
| 5 | Z₂ | Z₂² |
| 6 | Z₂ | Z₂² |
| 7 | 0 | 0 |

These agree with the FCC weighted-QSS sequence in the
[planon-modularity paper](https://arxiv.org/abs/2412.14320).
The computation at order four uses the integral FCC matrix itself. C₅ and C₈
are binary decomposition factors: evaluating their integer lifts at another
fusion order does not assert an FCC decomposition there.

## Reusing the routines

The shared libraries separate the algebra from the matrices for these
particular models. Their docstrings and comments specify argument and return
formats; the claim scripts provide worked examples.

### Constraint modules and fusion kernels (Macaulay2)

[`lib/constraint_modules.m2`](lib/constraint_modules.m2) distinguishes the
fusion module S, plane-charge module Q, and constraint module C.

- `constraintFromChargeMap(pi, inclusions)` computes **C = coker pi** from
  a supplied charge map pi:S→Q and sector inclusions Qₐ→Q. It returns the
  quotient map omega:Q→C, its kernel and embedding, and `invisibleFusion =
  ker pi` if the supplied charge map is not injective.
- `constraintFromPlaneChargeMaps(maps)` accepts the individual surjections
  S→Qₐ; `constraintFromFusionKernels(S, kernels)` accepts their kernels Kₐ.
  The latter are the supplied braiding-annihilator submodules, not the
  planon submodules. These APIs do not infer braiding or detect planes from
  a fusion presentation alone.
- `augmentationConstraintData(matrix, planeIdeals, blocks, augmentationIdeal)`
  constructs a constant constraint map over a specified polynomial ring and
  computes its fusion kernel. It returns `constraintModule`,
  `planeChargeModule`, `omega`, `sectorInclusions`, `fusionModule`, and
  `fusionInclusion`, among other data. No translation variable is inverted.
- `constraintKernelData(omega, inclusions)` handles an already constructed
  module map and preserves its specified constraint target, even if the map
  is not surjective.

### Weighted QSS (Macaulay2)

[`lib/weighted_qss.m2`](lib/weighted_qss.m2) provides:

- `weightedQSS(n, integerMatrix, sectorColumns)` for **every integer n ≥ 2**.
  The column lists partition the zero-based matrix columns by orientation.
  The result's `"factors"` entry lists the cyclic invariant factors of W₁,
  W₂, …: `{2,4}` denotes Z₂ ⊕ Z₄ and `{}` denotes zero. Integer
  presentations retain n-relations, so composite-order torsion is preserved.
- `weightedQSSModules(omega, inclusions)` directly computes supported kernels
  and their successive sums over the supplied module ring.
- `qssCyclicFactors(M)` extracts invariant factors of a finite ZZ-module;
  `qssAugmentationFactors(M,n)` first verifies that translations act as one
  and n annihilates a polynomial module, then extracts its finite factors.

For example, from the repository root in a fresh Macaulay2 session:

```m2
load "lib/weighted_qss.m2";
xc = matrix(ZZ,{{1,0,1},{0,1,1}});
answer = weightedQSS(4,xc,{{0},{1},{2}});
assert(answer#"factors" == {{4},{4},{}});
printWeightedQSS("X-cube",answer);
```

The finite API applies to constant constraint matrices with trivial
translation action on C and ordinary sector augmentations. It permits
noninjective column blocks and nonsurjective maps. Use the module API when
that reduction is unavailable; it does not assume the resulting quotients
are finite. Both methods examine all nonempty orientation subsets, so the
cost grows exponentially in the number of orientations.

### Sector-preserving endomorphisms (Python)

[`lib/sector_algebra.py`](lib/sector_algebra.py) supplies the algebraic
endomorphism calculations used for the foliated-decomposition arguments:

- `binary_endomorphism_basis(K, widths)` returns the complete F₂ basis of
  row endomorphisms preserving each sector image. The blocks must be
  individually injective, as in the reduced diagrams used here.
- `sector_preservation_equations(blocks, left_inverses)` forms integral
  equations (I − BₐLₐ)TBₐ = 0 from supplied integral left inverses.
- `endomorphisms_mod2_mod4(K, widths, left_inverses)` returns the binary
  algebra basis, the image of reduction from order four, and complete
  additive order-four and order-two generators.
- `endomorphism_certificate(...)` certifies the special small-algebra form
  F₂I plus a square-zero radical; `verify_binary_character_radical(...)`
  checks algebra closure and powers of the kernel of a supplied common-line
  character. These helpers check their hypotheses rather than assuming that
  every endomorphism algebra has this form.

For example, from the repository root:

```python
from lib.sector_algebra import binary_endomorphism_basis

K = [[1, 0, 1], [0, 1, 1]]
basis = binary_endomorphism_basis(K, [1, 1, 1])
assert len(basis) == 1  # only scalar endomorphisms preserve all three lines
```

[`lib/exact.py`](lib/exact.py) contains exact rational matrix arithmetic,
packed binary linear algebra, and `solve_mod2_mod4(A)` for arbitrary
nonempty rectangular integer equation systems. The latter returns complete
additive solution generators, including obstructions to lifting mod-two
solutions, without dividing by a nonunit.

### Dual homology and characteristic ideals (Macaulay2)

[`lib/dual_homology.m2`](lib/dual_homology.m2) contains free-resolution and
antipode-twisted dual-complex routines. `twistedDualHomologyData(S, anti)`
returns all homology groups in the finite complex range;
`certifyExplicitDuality(S, target, anti)` checks concentration in degree −1
and certifies an isomorphism to `target` using actual maps and inverses.
The caller supplies the appropriate flat localization and antipode map.

[`lib/characteristic_ideals.m2`](lib/characteristic_ideals.m2) exposes
`characteristicData(label, A)`. It returns `"rank"`, `"minorIdeal"` (all
minors at the largest nonzero size), and `"ideal"` (equivalent Gröbner-basis
generators). The rank-zero convention is I₀ = R. It preserves the input
coefficient ring and the whole ideal, without taking a radical, gcd,
fraction field, or limited sample of minors.

[`models/fcc.py`](models/fcc.py) and [`models/fcc.m2`](models/fcc.m2) hold the
FCC matrices and sector data used by all examples in their respective
languages. A regression test compares the full integral matrix, all four
binary components, and orientation partitions between the two versions.
[`models/four_planar.m2`](models/four_planar.m2) holds the two four-planar
presentations.

## Scope

The Python programs start from the displayed reduced constraint matrix
omega-prime; they do not derive it from the microscopic FCC Hamiltonian.
“Endomorphism algebra” here means the algebra of row endomorphisms preserving
the specified orientation sectors. The code verifies the constant-diagram
claims modulo two and four; the manuscript supplies the lifting argument for
higher powers of two and the interpretation in terms of excitation theories,
foliated phases, and circuit equivalence.

The C₅ kernel, its resolution, and polynomial weighted-QSS checks use polynomial
rings without globally inverting x, y, z. The dual-homology calculation
explicitly localizes to the Laurent ring. Its isomorphisms are certified for
the two particular pairs of modules in the script; the search for a suitable
map is not a general module-isomorphism decision procedure.

The tests include composite-order torsion, noninjective sector blocks,
nonsurjective constraint maps, invariance under column reordering, and small
independently enumerable algebra problems. Successful execution of the runner
is the criterion for reproducing the listed computational results.
