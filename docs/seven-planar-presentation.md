# A 17-qubit presentation of the seven-planar code

Let `F5` be the resolution of `S5 = ker C5` constructed below and put
`S8 = ker C8`. The manuscript uses the CSS realization `C(F5)`. The exported
certificate uses its dual presentation, related by a Hadamard on every qubit.
Both have 17 qubits per unit cell.

| Presentation | X sector | Z sector | X stabilizer matrix | Z stabilizer matrix |
| --- | --- | --- | --- | --- |
| Manuscript, `C(F5)` | `S5` | `S8` | `a†` (9 generators) | `b` (8 generators) |
| Export, `C(D(F5))` | `S8` | `S5` | `b` (8 generators) | `a†` (9 generators) |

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
matrices `sigmaX = b` and `sigmaZ = a†`, their commutation and injectivity,
and both Lagrangian kernel/image equalities. It reconstructs the target
`S8` from its defining constraints and verifies the two inverse identities
for the exported maps between `coker(b†)` and `S8`.

The construction searches the generators of the Laurent-module Hom from the
dual homology to `S8` and finds one that is an isomorphism. It computes an
inverse and checks both compositions. The export expresses these maps on the
actual cokernel of `b†`, so the replay can check them directly.

Codex produced the original construction, export, and replay at Mike's
request for the Section 7 revision in December 2026.
