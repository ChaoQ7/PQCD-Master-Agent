"""Export explicit coordinates/ranges and input database records."""
import sympy as sp

DATABASE='01数据库'
FORMULAS='02符号公式'
CONVERTERS='03转换工具'
PROGRAM='04数值程序'


def describe(graph_id, component, variables, bounds, expression):
    return {'graph_id':graph_id,'component':component,
            'integration_coordinates':[v.name for v in variables],
            'effective_bounds':bounds,
            'remaining_constants':sorted(s.name for s in expression.free_symbols-set(variables)),
            'functions':sorted({str(f.func) for f in expression.atoms(sp.core.function.AppliedUndef)})}
