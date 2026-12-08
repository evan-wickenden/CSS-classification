"""Small generic checks independent of the FCC dimensions and model answers."""
import itertools
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

from lib.exact import identity, inverse, matmul, solve_mod2_mod4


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


if __name__ == '__main__':
    unittest.main()
