# A 17-qubit presentation of the seven-planar code

The exported matrices give the manuscript's CSS realization `C(F5)`, with 17
qubits per unit cell. Here `F5` resolves $Q_0(5)=\ker C_5$, called `S5`
in the code. The dual resolves $Q_0(8)=\ker C_8$, called `S8`.

| Sector | Stabilizer matrix | Generators per cell | Sector module |
| --- | --- | ---: | --- |
| X | `sigmaX = a†` | 9 | `coker(a) ≅ S5` |
| Z | `sigmaZ = b` | 8 | `coker(b†) ≅ S8` |

## Replay or regenerate

Run these commands from the repository root with Macaulay2 1.26.06:

```sh
M2 --script scripts/replay_certificate.m2
M2 --script scripts/certify_presentation.m2
cmp certificates/presentation-data.m2 build/presentation-data.m2
FCC_PRESENTATION_INPUT="$PWD/build/presentation-data.m2" M2 --script scripts/replay_certificate.m2
```

The first command replays the [supplied matrices](../certificates/presentation-data.m2).
The construction writes a fresh export to `build/presentation-data.m2`.
To select another output path, set `FCC_PRESENTATION_OUTPUT` to the full path
of a file in an existing directory.

## Construction and checks

The [construction](../scripts/certify_presentation.m2) computes a free
resolution `F5` of `S5` over the polynomial ring over F₂. Its ranks in fusion
degrees −1, 0, 1 are 9, 17, 8. After inverting the three translations, write
its differentials as `a` (9 × 17) and `b` (17 × 8). The dual complex
`G = D(F5)` has differentials `b†` and `a†`, where the dagger transposes and
inverts translations. Its homology is `S8` in degree −1 and zero elsewhere.
Thus `G` is a choice of `F8`. The [duality script](../scripts/fcc_duality.m2)
also resolves `S8` independently over the polynomial ring. That resolution
has ranks 8, 18, 10 in fusion degrees −1, 0, 1, while `G` has ranks
8, 17, 9. Both resolve `S8` over the Laurent ring.

The [replay](../scripts/replay_certificate.m2) verifies the stabilizer
matrices, their commutation and injectivity, and both Lagrangian kernel/image
equalities. It reconstructs `S5` and `S8` from their defining constraints.
For the X-sector it checks that the columns of `a` generate the relations
of `S5`. For the Z-sector it checks both compositions of the exported
inverse maps between `coker(b†)` and `S8`.

The construction searches the generators of the Laurent-module Hom from the
dual homology to `S8` and finds one that is an isomorphism. It computes an
inverse and checks both compositions. The export expresses these maps on the
actual cokernel of `b†`, so the replay can check them directly.

Codex produced the original construction, export, and replay at Mike's
request for the Section 7 revision in December 2026.
