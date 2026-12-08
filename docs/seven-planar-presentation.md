# A 17-qubit presentation of the seven-planar code

The certificate gives a CSS presentation with 17 qubits per unit cell, eight X
stabilizer generators, and nine Z stabilizer generators. For the fusion modules
`S5 = ker C5` and `S8 = ker C8` of the binary FCC model, this presentation has
X sector `S8` and Z sector `S5`. An on-site Hadamard exchanges them. The counts
refer to this choice of presentation.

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
Thus `G` is a choice of `F8`. The separate [C8 duality check](../scripts/fcc_duality.m2)
uses the raw polynomial resolution of `S8`, with ranks 8, 18, 11, 1.

The [replay](../scripts/replay_certificate.m2) verifies the stabilizer
matrices `sigmaX = b` and `sigmaZ = a†`, their commutation and injectivity,
and both Lagrangian kernel/image equalities. It reconstructs the target
`S8` from its defining constraints and verifies the two inverse identities
for the exported maps between `coker(b†)` and `S8`.

The construction uses a recorded sum of Hom generators to obtain the
isomorphism. The helper `findInvertibleHomGenerator` examines individual
generators, so it can miss an isomorphism of this form. The generator indices
depend on Macaulay2's basis choices. The export incorporates the change from
the pruned homology presentation back to the actual cokernel, which lets
the replay check the maps directly, independently of the resolution and
Hom-generator search.

Codex produced the original construction, export, and replay at Mike's
request for the Section 7 revision in December 2026.
