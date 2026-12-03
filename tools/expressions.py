"""Restricted SymPy interchange; no eval or arbitrary attributes."""
import ast
import sympy as sp
import sys
from .common import PQCD


def read_expression(text, names=None):
    if str(PQCD / 'src') not in sys.path:
        sys.path.insert(0, str(PQCD / 'src'))
    from pqcd_algebra_PY.lorentz import LorentzProduct
    def portable_function(name):
        # Native stage files encode these nodes as named functions. Restore
        # their mathematical meaning before numerical compilation.
        return {'Integral': sp.Integral, 'IntegrationLimit': sp.Tuple,
                'BesselI': sp.besseli, 'BesselK': sp.besselk,
                'BesselJ': sp.besselj, 'BesselY': sp.bessely,
                'Hankel1': sp.hankel1, 'Hankel2': sp.hankel2,
                'Heaviside': sp.Heaviside}.get(name, sp.Function(name))
    allowed = {name: getattr(sp, name) for name in (
        'Symbol', 'Integer', 'Rational', 'Float', 'Add', 'Mul', 'Pow',
        'ImmutableDenseMatrix', 'MutableDenseMatrix', 'Tuple', 'Integral',
        'Function', 'exp', 'log', 'sqrt', 'sin', 'cos', 'Abs', 'Max', 'Min',
        'Heaviside', 'besseli', 'besselk', 'besselj', 'bessely', 'hankel1', 'hankel2',
        'gamma', 'conjugate', 're', 'im')}
    allowed.update({'I': sp.I, 'pi': sp.pi, 'oo': sp.oo, 'E': sp.E,
                    'true': True, 'false': False, 'LorentzProduct': LorentzProduct})
    allowed['Function'] = portable_function
    allowed.update(names or {})

    def visit(node):
        if isinstance(node, ast.Constant) and isinstance(node.value, (str, int, float, bool)):
            return node.value
        if isinstance(node, ast.Name) and node.id in allowed:
            return allowed[node.id]
        if isinstance(node, (ast.List, ast.Tuple)):
            return [visit(x) for x in node.elts]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            value = visit(node.operand)
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.BinOp):
            a, b = visit(node.left), visit(node.right)
            if isinstance(node.op, ast.Add): return a + b
            if isinstance(node.op, ast.Sub): return a - b
            if isinstance(node.op, ast.Mult): return a * b
            if isinstance(node.op, ast.Div):
                # Native Complex interchange prints rational arithmetic such
                # as 1/3*I. Keep it exact before either engine sees the result.
                if type(a) is int and type(b) is int:return allowed['Rational'](a,b)
                return a / b
            if isinstance(node.op, ast.Pow): return a ** b
        if isinstance(node, ast.Call):
            fn = visit(node.func)
            function_constructor = (isinstance(node.func, ast.Call)
                                    and isinstance(node.func.func, ast.Name)
                                    and node.func.func.id == 'Function')
            if fn not in allowed.values() and not isinstance(fn, sp.FunctionClass) and not function_constructor:
                raise ValueError('Unregistered symbolic constructor')
            if any(k.arg is None for k in node.keywords):
                raise ValueError('Keyword expansion is not supported')
            return fn(*[visit(x) for x in node.args], **{k.arg: visit(k.value) for k in node.keywords})
        raise ValueError('Unsupported expression syntax: ' + ast.dump(node))

    if not isinstance(text, str) or len(text) > 5_000_000:
        raise ValueError('Expression must be a bounded string')
    return visit(ast.parse(text, mode='eval').body)
