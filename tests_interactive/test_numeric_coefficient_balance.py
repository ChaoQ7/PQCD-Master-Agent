"""Preserve finite integrands and failed artifacts at numerical handoff."""
from pathlib import Path
from types import SimpleNamespace
import json
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import sympy as sp

from tools.numeric_evaluate import numeric_evaluate
from tools.numeric_evaluate.cpp_program import cpp
from tools.numeric_evaluate.engine import compile_expression
from tools.numeric_evaluate.special_functions import numeric_bind


class NumericCoefficientBalanceTests(unittest.TestCase):
    def test_compensating_extreme_coefficients_are_folded_before_python_and_cpp(self):
        x=sp.Symbol('x')
        giant=sp.Float('1e400',30);tiny=sp.Float('1e-400',30)
        polynomial=sp.Add(giant,sp.Mul(giant,x,evaluate=False),evaluate=False)
        expression=sp.Mul(tiny,polynomial,evaluate=False)
        result=numeric_bind(expression,{})
        function=compile_expression(expression,[x],{'symbols':{}},{})
        self.assertAlmostEqual(float(function(np.array([.25]))[0]),1.25)
        temporary,reduced=sp.cse(result)
        source='\n'.join(cpp(v) for _,v in temporary)+cpp(reduced[0])
        self.assertNotIn('inf',source)
        self.assertAlmostEqual(float(result.subs(x,.25)),1.25)

    def test_real_out_of_range_coefficient_is_an_error_not_inf_source(self):
        with self.assertRaisesRegex(ValueError,'binary64'):
            cpp(sp.Float('1e400'))
        with self.assertRaisesRegex(ValueError,'binary64'):
            numeric_bind(sp.Float('1e-400'),{})

    def test_float_zero_is_a_valid_parameter_not_an_underflow(self):
        self.assertEqual(cpp(sp.Float(0.0)),'0.0')
        self.assertTrue(numeric_bind(sp.Float(0.0),{}).is_zero)
        x=sp.Symbol('x')
        self.assertTrue(numeric_bind(x,{'x':0.0}).is_zero)

    def test_retry_preserves_old_program_and_builds_a_fresh_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);source=root/'sudakov.py';source.write_text('# frozen input\n')
            previous=root/'numerical_program';previous.mkdir()
            (previous/'failure.txt').write_text('original compiler output')
            def worker(*args):
                self.assertFalse(previous.exists())
                previous.mkdir();(root/'numeric.json').write_text('{}')
                return SimpleNamespace(returncode=0,stdout='',stderr='')
            with patch('tools.common.SANDBOX',root.resolve()), \
                    patch('tools.numeric_evaluate.run_worker',side_effect=worker):
                result=json.loads(numeric_evaluate(str(source),output=str(root/'numeric.json')))
            self.assertEqual(result['status'],'ok')
            self.assertEqual((root/'numerical_program.previous-1/failure.txt').read_text(),'original compiler output')
            self.assertEqual(source.read_text(),'# frozen input\n')


if __name__=='__main__':unittest.main()
