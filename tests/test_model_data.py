"""Check that the Python and Macaulay2 examples use identical FCC data."""
import ast
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from models.fcc import (  # noqa: E402
    COMPONENT_WIDTHS, SECTORS, STARTS, WIDTHS, binary_components, omega_prime,
)


class ModelDataTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        model_path = json.dumps(str(ROOT / 'models' / 'fcc.m2'))
        source = f'load {model_path};\n'
        expressions = {
            'omega': 'entries((fccReducedConstraintData())#"matrix")',
            'blocks': '(fccReducedConstraintData())#"sectorColumns"',
            'small_blocks': 'fccSmallSectorColumns',
            'xcube_blocks': 'fccXcubeSectorColumns',
            'orientations': 'fccOrientationNames',
            **{name: f'entries fcc{name}Integer' for name in ('A7', 'B7', 'C5', 'C8')},
        }
        for name, expression in expressions.items():
            source += f'print("DATA:{name}=" | toString({expression}));\n'
        with tempfile.TemporaryDirectory() as directory:
            script = Path(directory) / 'export.m2'
            script.write_text(source)
            run = subprocess.run(
                [os.environ.get('M2', 'M2'), '--script', str(script)],
                cwd=directory, text=True, capture_output=True, check=True,
            )
        cls.data = {}
        for line in run.stdout.splitlines():
            if line.startswith('DATA:'):
                name, value = line[5:].split('=', 1)
                # toString lists contain braces; scalar entries here are only
                # integers or the seven known orientation names.
                if name == 'orientations':
                    cls.data[name] = [s.strip(' \"') for s in value.strip('{}').split(',')]
                else:
                    cls.data[name] = ast.literal_eval(value.replace('{', '[').replace('}', ']'))
        if set(cls.data) != set(expressions):
            raise AssertionError(f'Incomplete Macaulay2 model export: {run.stdout}')

    def test_full_integral_matrix(self):
        self.assertEqual(self.data['omega'], omega_prime())

    def test_binary_components(self):
        for name, matrix in binary_components().items():
            with self.subTest(component=name):
                self.assertEqual(self.data[name], matrix)

    def test_orientation_partitions(self):
        self.assertEqual(self.data['orientations'], SECTORS)
        self.assertEqual(self.data['blocks'], [list(range(s, s+w)) for s, w in zip(STARTS, WIDTHS)])
        self.assertEqual([len(block) for block in self.data['small_blocks']], COMPONENT_WIDTHS[2])
        self.assertEqual(self.data['small_blocks'], [[0,1,2],[3,4,5],[6,7,8],[9],[10],[11],[12]])
        self.assertEqual(self.data['xcube_blocks'], [[i] for i in range(7)])


if __name__ == '__main__':
    unittest.main()
