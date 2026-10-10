#!/usr/bin/env python3
"""FCC endomorphism algebra modulo 2 and 4, using the reusable algebra library.

Python 3.10+; standard library only. Run from any working directory:
    python3 /path/to/repo/scripts/fcc_operator_algebra.py --check-products
    python3 /path/to/repo/scripts/fcc_operator_algebra.py --json operators.json

models.fcc supplies the explicit integral omega_prime and sector left inverses.
lib.sector_algebra constructs preservation equations and verifies all output
endomorphisms. lib.exact solves arbitrary integer equations modulo 2 and 4.
--check-products verifies algebra closure and the nilpotent character kernel.
All original matrix certificates and additive mod-4 generator conventions are
preserved. E4 is a Z/4-module, not an F2-vector space.
"""

import sys
from pathlib import Path

# Locate sibling library/model packages, independently of the working directory.
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

import argparse
import json
from lib.sector_algebra import endomorphisms_mod2_mod4, verify_binary_character_radical
from models.fcc import SECTORS, WIDTHS, omega_prime, integral_sector_data, characteristic_vector


def compute(check_products=False):
    omega = omega_prime()
    sectors = integral_sector_data()
    result = endomorphisms_mod2_mod4(omega,WIDTHS,[s['left_inverse'] for s in sectors])
    result.update({
        'omega':omega,
        'sector_order':['Q_'+a for a in SECTORS],
        'sector_widths':WIDTHS,
    })
    if check_products:
        result.update(verify_binary_character_radical(result['image_basis'],characteristic_vector()))
    return result

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--json', metavar='PATH', help='write all basis/generator matrices as JSON')
    parser.add_argument('--check-products', action='store_true',
                        help='also verify image algebra closure and compute powers of J')
    args = parser.parse_args()
    data = compute(check_products=args.check_products)
    print('Integer preservation equations: %d x %d' % tuple(data['equation_shape']))
    print('rank(A mod 2) =', data['equation_rank_mod2'])
    print('dim_F2 E2 =', data['E2_dimension'])
    print('Lifting obstruction rank =', data['lifting_obstruction_rank'])
    print('dim_F2 im(E4 -> E2) =', data['image_dimension'])
    print('E4 as an additive module: (Z/4)^%d + (Z/2)^%d' %
          (data['E4_Z4_rank'], data['E4_Z2_rank']))
    print('Verified every generator in the original equations T B_i = B_i X_i.')
    if args.check_products:
        print('dim J^1, J^2, ... =', data['J_power_dimensions'])
        print('J nilpotency index =', data['J_nilpotency_index'])
    if args.json:
        with open(args.json, 'w', encoding='utf-8') as f:
            json.dump(data, f, indent=2)
            f.write('\n')
        print('Wrote', args.json)


if __name__ == '__main__':
    main()
