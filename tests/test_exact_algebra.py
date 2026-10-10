"""Small generic checks independent of the FCC dimensions and model answers."""
import itertools
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

from lib.exact import identity, inverse, matmul, solve_mod2_mod4
from lib.sector_algebra import (
    binary_endomorphism_basis, endomorphism_certificate,
    endomorphisms_mod2_mod4, verify_binary_character_radical,
)


def brute_solutions(A, modulus):
    return {v for v in itertools.product(range(modulus),repeat=len(A[0]))
            if all(sum(a*x for a,x in zip(row,v)) % modulus == 0 for row in A)}


def additive_span(generators, orders, modulus, dimension):
    return {tuple(sum(c*g[i] for c,g in zip(coefficients,generators)) % modulus
                  for i in range(dimension))
            for coefficients in itertools.product(*(range(n) for n in orders))}


class ExactAlgebraTests(unittest.TestCase):
    def test_mod2_mod4_solutions_match_exhaustive_enumeration(self):
        systems = [
            [[0]], [[2]], [[1,1,1]], [[2,0],[0,1]],
            [[2,2,0],[0,2,2]], [[1,-1,2],[2,0,2]],
            [[3,2,-1],[2,2,0],[0,2,2]], [[4,-2,6],[-1,3,1]],
        ]
        for A in systems:
            with self.subTest(system=A):
                data = solve_mod2_mod4(A)
                n = len(A[0])
                binary = data['E2_basis']
                self.assertEqual(additive_span(binary,[2]*len(binary),2,n),
                                 brute_solutions(A,2))
                order4,order2 = data['E4_order4_generators'],data['E4_order2_generators']
                generated = additive_span(order4+order2,[4]*len(order4)+[2]*len(order2),4,n)
                self.assertEqual(generated,brute_solutions(A,4))
                self.assertEqual(len(generated),4**len(order4)*2**len(order2))
                reductions = {tuple(x%2 for x in v) for v in generated}
                image = data['image_basis']
                self.assertEqual(additive_span(image,[2]*len(image),2,n),reductions)

    def test_exact_inverse_and_singular_failure(self):
        A = [[1,1],[1,-1]]
        B = inverse(A)
        self.assertEqual(B[0][0].denominator,2)
        self.assertEqual(matmul(A,B),identity(2))
        self.assertEqual(matmul(B,A),identity(2))
        with self.assertRaises(ValueError):
            inverse([[1,1],[1,1]],2)

    def test_binary_diagrams_distinguish_scalar_and_split_algebras(self):
        triangle = [[1,0,1],[0,1,1]]
        self.assertEqual(binary_endomorphism_basis(triangle,[1,1,1]),[identity(2)])
        certificate = endomorphism_certificate(triangle,[1,1,1],check_products=True)
        self.assertEqual(certificate['dimension'],1)
        self.assertEqual(certificate['radical_dimension'],0)
        diagonal = binary_endomorphism_basis(identity(2),[1,1])
        self.assertEqual(len(diagonal),2)
        # The split algebra has nontrivial idempotents and must not be
        # misidentified as a scalar-plus-square-zero local algebra.
        with self.assertRaises(AssertionError):
            endomorphism_certificate(identity(2),[1,1])

    def test_integral_sector_equations_and_mod4_lifts(self):
        triangle = [[1,0,1],[0,1,1]]
        left_inverses = [[[1,0]],[[0,1]],[[1,0]]]
        result = endomorphisms_mod2_mod4(triangle,[1,1,1],left_inverses)
        self.assertEqual(result['E2_dimension'],1)
        self.assertEqual(result['image_dimension'],1)
        self.assertEqual(result['E4_Z4_rank'],1)
        self.assertEqual(result['E4_Z2_rank'],0)
        self.assertEqual(result['E4_order4_generators'],[identity(2)])
        # A single full sector imposes no constraints, including modulo four.
        full = endomorphisms_mod2_mod4(identity(2),[2],[identity(2)])
        self.assertEqual(full['E4_Z4_rank'],4)
        self.assertEqual(full['E4_Z2_rank'],0)

    def test_character_kernel_radical_powers(self):
        I,N = identity(2),[[0,1],[0,0]]
        certificate = verify_binary_character_radical([I,N],[1,0])
        self.assertEqual(certificate['J_power_dimensions'],[1,0])
        self.assertEqual(certificate['J_nilpotency_index'],2)
        with self.assertRaises(ValueError):
            verify_binary_character_radical([I,N],[0,0])


if __name__ == '__main__':
    unittest.main()
