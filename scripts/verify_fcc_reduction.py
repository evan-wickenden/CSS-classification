#!/usr/bin/env python3
"""Derive the FCC decomposition input from the plane-charge translation laws.

Adapted from the Section 7 certificate written by Codex at Mike's request.
The source and derivation for arbitrary fusion order are in docs/fcc-reduction.md.
"""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.exact import identity, inverse, matmul, transpose, zeros
from models.fcc import SECTORS, WIDTHS, omega_prime


# Coordinates in the source paper's basis for the constraint module.
UNIT = identity(20)
Q = [UNIT[4 * mu:4 * mu + 4] for mu in range(3)]
D = UNIT[12:16]
S = UNIT[16:20]


def add(*vectors):
    return [sum(entries) for entries in zip(*vectors)]


def scale(coefficient, vector):
    return [coefficient * entry for entry in vector]


Q_ALPHA = [add(*(Q[mu][alpha] for mu in range(3))) for alpha in range(4)]
Q_SUM, D_SUM, S_SUM = add(*Q_ALPHA), add(*D), add(*S)

# The source orders alpha as (z+, x+, y+, 3) and mu as (x, y, z).
MU_PLUS = (1, 2, 0)


def epsilon(mu, alpha):
    return -1 if alpha in (MU_PLUS[mu], 3) else 1


def partner(mu, alpha):
    """Apply the source permutation (mu+ 3)(nu+ rho+) to alpha."""
    first = MU_PLUS[mu]
    if alpha == first:
        return 3
    if alpha == 3:
        return first
    return next(label for label in range(3) if label not in (alpha, first))


def omega_q(mu, alpha, k):
    return add(Q[mu][alpha], scale(-k * epsilon(mu, alpha), D[partner(mu, alpha)]))


def omega_s(alpha, k):
    r, parity = divmod(k, 2)
    if parity == 0:
        return add(S[alpha], scale(-k, S_SUM),
                   scale(-r, add(Q_SUM, D_SUM, scale(-1, D[alpha]))))
    return add(scale(-1, S[alpha]), scale(k, S_SUM),
               Q_ALPHA[alpha], scale(r, add(Q_SUM, D[alpha])))


def affine_coefficients(image):
    """Constant and linear coefficients of an affine vector-valued function."""
    constant = image(0)
    return [constant, add(image(1), scale(-1, constant))]


def verify_translations():
    translations = []
    for axis in range(3):
        columns = [omega_q(mu, a, int(mu == axis)) for mu in range(3) for a in range(4)]
        columns.extend(D)
        columns.extend(omega_s(a, epsilon(axis, a)) for a in range(4))
        action = transpose(columns)
        translations.append(action)
        square = matmul(action, action)
        nil = [add(row, scale(-1, unit)) for row, unit in zip(square, UNIT)]
        assert matmul(nil, nil) == zeros(20, 20)
        inverse_action = matmul(action, [add(unit, scale(-1, row)) for unit, row in zip(UNIT, nil)])
        assert matmul(action, inverse_action) == matmul(inverse_action, action) == UNIT

        # Equivariance on the constant and linear coefficients covers all k,
        # treating the two parities separately for the diagonal orientations.
        for a in range(4):
            for mu in range(3):
                source = affine_coefficients(lambda k: omega_q(mu, a, k))
                target = affine_coefficients(lambda k: omega_q(mu, a, k + int(mu == axis)))
                assert matmul(action, transpose(source)) == transpose(target)
            for parity in (0, 1):
                source = affine_coefficients(lambda r: omega_s(a, 2*r + parity))
                target = affine_coefficients(lambda r: omega_s(a, 2*r + parity + epsilon(axis, a)))
                assert matmul(action, transpose(source)) == transpose(target)
    for left in translations:
        for right in translations:
            assert matmul(left, right) == matmul(right, left)
    return translations


def verify_planon_translates(image, coefficients, period):
    """Check the planon polynomial and all its translates over the integers."""
    # Monicity recovers each replaced translate from earlier ones.
    assert coefficients[0] == coefficients[-1] == 1
    # On each congruence class the constraint image is affine in the number
    # of periods, so its first two values determine all translates.
    for shift in range(2 * period):
        terms = [scale(c, image(shift + j)) for j, c in enumerate(coefficients) if c]
        assert add(*terms) == [0] * 20


def compute():
    translations = verify_translations()
    # zx^sigma and zy^tau have zero transverse displacement on diagonal a.
    diagonal_signs = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    for a, (sigma, tau) in enumerate(diagonal_signs):
        assert epsilon(2, a) + sigma * epsilon(0, a) == 0
        assert epsilon(2, a) + tau * epsilon(1, a) == 0
    # Coefficients in ascending powers of t. For a monic polynomial of
    # degree d we retain the first d translates and replace t^k by t^(k-d) f.
    cartesian_planon = [1, -2, 1]
    diagonal_planon = [1, 0, -2, 0, 1]
    columns = []
    for mu in range(3):
        for a in range(4):
            verify_planon_translates(lambda k: omega_q(mu, a, k), cartesian_planon, period=1)
        columns.extend(omega_q(mu, a, k) for k in range(len(cartesian_planon)-1) for a in range(4))
    for a in range(4):
        verify_planon_translates(lambda k: omega_s(a, k), diagonal_planon, period=2)
        columns.extend(omega_s(a, k) for k in range(len(diagonal_planon)-1))
    retained = transpose(columns)

    # Each {100} block retains q and epsilon*(1-t)q with the partner index.
    change = identity(40)
    for mu in range(3):
        for a in range(4):
            column = 8*mu + 4 + a
            change[column][column] = 0
            b = 8*mu + partner(mu, a)
            change[b][column] = epsilon(mu, a)
            change[b+4][column] = -epsilon(mu, a)

    # Each {111} block retains 1, t, (1+t)^2, (t-1)(1+t)^2.
    diagonal_change = [[1, 0, 1, -1], [0, 1, 2, -1], [0, 0, 1, 1], [0, 0, 0, 1]]
    for start in range(24, 40, 4):
        for i, row in enumerate(diagonal_change):
            change[start+i][start:start+4] = row
    inverse_change = inverse(change)
    assert all(entry.denominator == 1 for row in inverse_change for entry in row)
    integral_inverse = [[int(entry) for entry in row] for row in inverse_change]

    reduced = matmul(retained, change)
    assert SECTORS == ["x", "y", "z", "0", "1", "2", "3"] and WIDTHS == [8, 8, 8, 4, 4, 4, 4]
    assert reduced == omega_prime()
    return {
        "authorship": "Codex, 2026-12-08; agent-generated exact certificate at Mike's request.",
        "source": "arXiv:2412.14320v2 Eqs. (81)--(88)",
        "constraint_basis": "q_x[0:4],q_y[0:4],q_z[0:4],d[0:4],s[0:4]",
        "source_alpha": "(z+,x+,y+,3)",
        "diagonal_plane_signs": diagonal_signs,
        "planon_polynomials": {"{100}": cartesian_planon, "{111}": diagonal_planon},
        "translation_matrices": translations,
        "retained_monomial_matrix": retained,
        "retained_basis_change": change,
        "retained_basis_change_inverse": integral_inverse,
        "reduced_matrix": reduced,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, metavar="PATH", help="write the integral reduction certificate")
    args = parser.parse_args()
    certificate = compute()
    print("PASS: commuting translations, (U^2-I)^2=0, equivariance and planon finite differences over the integers.")
    print("PASS: the diagonal plane signs and reduced matrix agree with the source labels in order.")
    if args.json:
        args.json.write_text(json.dumps(certificate, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote {args.json}")


if __name__ == "__main__":
    main()
