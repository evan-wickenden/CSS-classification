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
records the interpreter versions. The runner compares both regenerated FCC JSON files
with the published certificates. It replays the published 17-qubit presentation,
reconstructs it in the output directory, and replays the reconstructed data.
The integration was tested with Python 3.14.7 and Macaulay2 1.26.06.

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

### Section 7 calculations

| Claim | Input | Script or argument | Result |
| --- | --- | --- | --- |
| FCC plane charges | The FCC model with simple-cubic translations | [Wickenden et al., Sec. V.F](https://arxiv.org/html/2412.14320v2#S5.SS6) | The plane-charge sequence and translation action used as input below. |
| Coarse FCC reduction | The published charge formulas, blocked by 2n | [Derivation](docs/fcc-reduction.md) and [integral check](scripts/verify_fcc_reduction.py) | Extracts 8n−8 layers per {100} orientation and 2n−4 per {111} orientation. The retained matrix agrees entrywise with the decomposition input. [Certificate](certificates/fcc-reduction.json) |
| Residual FCC decomposition | The reduced 20 × 40 integral matrix in one CSS sector | [Orientation-preserving basis changes](scripts/fcc_decompositions.py) | Five A and five B blocks over ℤ[1/2], or A₇, B₇, C₅ and C₈ over F₂, with explicit inverses. [Certificate](certificates/fcc-decompositions.json) |
| Binary dualities | The four plane-charge constraint maps | [Dual homology](scripts/fcc_duality.m2) | The duals of the resolutions of ker A₇ and ker C₅ have homology only in degree −1, isomorphic to ker B₇ and ker C₈, respectively. Explicit Laurent-module maps and their inverses certify both comparisons. The reverse dualities are checked independently. |
| 17-qubit presentation | The short resolution of ker C₅ and its dual | [Construction](scripts/certify_presentation.m2) and [independent replay](scripts/replay_certificate.m2) | The [export](certificates/presentation-data.m2) has 9 X and 8 Z generators per cell. Replay checks commutation, both Lagrangian equalities, and the X- and Z-sector identifications with ker C₅ and ker C₈, respectively. |
| Four-planar comparison | Both integral Laurent complexes and their charge maps in Appendix B | [Extended exact sequences](scripts/four_planar_resolutions.m2) | The two cokernels map isomorphically onto the same four-planar constraint kernel. The manuscript's universal coefficient argument gives the result for every n ≥ 2. |
| Stable circuit equivalence | The decompositions and sector dualities above | Section 7 of the manuscript applies the sector-module circuit criterion | The ten odd-order blocks give ten four-planar X-cube codes. At order two, sector exchange gives two algebraic seven-planar X-cube codes and two copies of the new code, in addition to the extracted layers. |

The decomposition uses blocking by 2n. The self-similar FCC renormalization step uses 2n+1.
The [presentation notes](docs/seven-planar-presentation.md) identify the stabilizer
matrices and explain how to replay the exported certificate.

### Additional programs

| Program | Verified result |
| --- | --- |
| [`kernel_C5.m2`](scripts/kernel_C5.m2) | Computes S(5) = ker C₅ over **F₂[x,y,z]**. The pruned presentation has 9 generators and 17 relations. Checks the embedding into the 13 plane-charge coordinates and an independent generating set. |
| [`fcc_C5_resolution.m2`](scripts/fcc_C5_resolution.m2) | Verifies a free resolution of S(5) with ranks (9,17,8), homology S(5) in degree zero and zero otherwise. |
| [`weighted_qss_C5_C8.m2`](scripts/weighted_qss_C5_C8.m2) | Computes the order-two weighted QSS of ker C₅ and ker C₈, independently as finite abelian groups and as polynomial modules, and checks agreement. |
| [`weighted_qss_A7_B7.m2`](scripts/weighted_qss_A7_B7.m2) | Computes the order-two weighted QSS of ker A₇ and ker B₇ by the same two methods and verifies the full seven-planar X-cube sequence and its intrinsic weights. |
| [`weighted_qss_C5.m2`](scripts/weighted_qss_C5.m2) | Retains the original C₅ entry point using the shared implementation. |
| [`weighted_qss_FCC_n4.m2`](scripts/weighted_qss_FCC_n4.m2) | Computes the reduced FCC sequence at n = 4, independently by the finite and polynomial methods. Checks the expected one-sector sequence below; the full FCC sequence is its termwise double by self-duality. |
| [`characteristic_ideals.m2`](scripts/characteristic_ideals.m2) | Computes the characteristic ideals for the two four-planar presentations over the integral Laurent ring, using all minors at the largest nonzero minor size. See the exact outputs below. |

### FCC decomposition certificate

```sh
python3 scripts/fcc_decompositions.py --json build/fcc-decompositions.json
```

The odd-order A and B factors each occur on the five orientation sets
`xyz0`, `xyz1`, `xyz2`, `xyz3`, and `0123`. The rational matrices and their
inverses have only powers of two in their denominators, so the same identities
specialize to every odd modulus, including composite moduli.

The decomposition JSON contains the full integer matrix, orientation labels,
basis changes and their inverses, and permutations. Rationals are encoded
as integers or strings such as `"1/4"`. Permutations are zero-based selection
lists. The [reference certificate](certificates/fcc-decompositions.json)
records both the odd-order and binary decompositions.

### Four-planar characteristic ideals and sign correction

For variant ii, the determinantal ranks of d₀ and d₁ are 4 and 8; for
variant i they are 3 and 3. All four largest-nonzero-minor ideals are equal.
With the supplied ring order, the common Gröbner basis has 16 generators;
the full polynomials and pruned cokernels are printed in the program's log.
Both pairs of differentials satisfy d₀d₁ = 0 over the integral Laurent ring.
`four_planar_resolutions.m2` verifies that each plane-charge map from coker d₀
is injective and has image equal to the kernel of the same surjective constraint
map. This identifies the common integral fusion module used in the manuscript's
universal coefficient argument.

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
| 7PT X sector, $Q_0(5)$ = ker C₅ | 8 | 4 | 1 | 0 | 0 | 0 | 0 |
| 7PT Z sector, $Q_0(8)$ = ker C₈ | 5 | 3 | 3 | 3 | 0 | 0 | 0 |
| 7PT | 13 | 7 | 4 | 3 | 0 | 0 | 0 |
| S_A = ker A₇ | 6 | 0 | 0 | 0 | 0 | 0 | 0 |
| S_B = ker B₇ | 1 | 1 | 1 | 1 | 1 | 1 | 0 |
| Seven-planar X-cube | 7 | 1 | 1 | 1 | 1 | 1 | 0 |

The intrinsic weights above one are {2,3,4} for $Q_0(5)$, {2,5} for $Q_0(8)$,
{2,3,4,5} for 7PT, and {2,7} for the seven-planar X-cube.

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

### Exact matrix arithmetic (Python)

[`lib/exact.py`](lib/exact.py) contains exact rational matrix arithmetic
and packed binary linear algebra. Its `solve_mod2_mod4(A)` routine returns
complete additive solution generators modulo two and four for a nonempty
rectangular integer matrix, including the obstruction to lifting solutions
from modulo two to modulo four.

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

The FCC reduction uses the diagonal labels of the published plane-charge sequence.
Labels $0,1,2,3$ correspond to $(++,+-,-+,--)$. For signs $\sigma,\tau$, the translations
$zx^\sigma$ and $zy^\tau$ act trivially on the corresponding plane charges.
The retained basis is documented in [the derivation](docs/fcc-reduction.md).
The seven-planar X-cube factors in Section 7 are defined by their algebraic sector data.
The physical circuit-existence claim follows from the manuscript's characterization theorem.

The C₅ kernel, its resolution, and polynomial weighted-QSS checks use polynomial
rings without globally inverting x, y, z. The dual-homology calculation
explicitly localizes to the Laurent ring. Its isomorphisms are certified for
the two particular pairs of modules in the script; the search for a suitable
map is not a general module-isomorphism decision procedure.

The tests include composite-order torsion, noninjective sector blocks,
nonsurjective constraint maps, and invariance under column reordering. Successful execution of the runner
is the criterion for reproducing the listed computational results.
