"""Importable stage-four expressions and their numerical conversion handoff.

The generated module needs only SymPy. Both calculation engines export the
same portable expression objects; importing the file never evaluates integrals.
"""
import ast
from pathlib import Path
import sympy as sp

from .python_artifact import _write_source, _verified_source

FORMAT = 'pqcd.convolutions.python.v1'


def expression_value(value, display_objects=None):
    """Accept a direct numerical expression or an internal reporting record."""
    if isinstance(value, (sp.Basic, sp.MatrixBase)):
        return value
    if isinstance(value, dict) and 'srepr' in value:
        from .expressions import read_expression
        original=(display_objects or {}).get(id(value))
        if isinstance(original,(sp.Basic,sp.MatrixBase)):
            return original
        if original is not None and len(value['srepr'])>5_000_000:
            # Large coherent sums are already available as generated objects.
            # Convert their children independently, without feeding the entire
            # repeated sum through the bounded external-expression reader.
            # The same restricted reader still handles each scalar leaf.
            from symbolic.engine_api import scalar as engine
            def portable(node):
                constructors=[('is_Add',sp.Add),('is_Mul',sp.Mul),('is_Pow',sp.Pow)]
                for flag,constructor in constructors:
                    if getattr(node,flag,False):
                        return constructor(*(portable(arg) for arg in node.args))
                return read_expression(engine.srepr(node))
            return portable(original)
        return read_expression(value['srepr'])
    raise TypeError('Expected a symbolic convolution expression')


def write_convolution_artifact(path, result, display_objects=None):
    """Export actual expressions, with no serialized formula payload or JSON."""
    expressions, definitions, reporting_sources = {}, [], {}

    class Constructors(ast.NodeTransformer):
        def visit_Name(self, node):
            return ast.Attribute(ast.Name('sp', ast.Load()), node.id, ast.Load())

    def render(value):
        reporting_source=None
        if isinstance(value, dict) and {'srepr', 'latex', 'plain'} <= value.keys():
            reporting_source=value['srepr']
            if reporting_source in reporting_sources:
                return reporting_sources[reporting_source]
            value = expression_value(value,display_objects)
        if isinstance(value, (sp.Basic, sp.MatrixBase)):
            # The expression has already been computed. Reordering a large
            # coherent sum for display can trigger costly integral sorting;
            # preserve the exact existing argument order when serializing it.
            constructor = sp.srepr(value,order='none')
            if constructor not in expressions:
                name = '_expr_' + str(len(expressions))
                tree = Constructors().visit(ast.parse(constructor, mode='eval'))
                definitions.append(name + ' = ' + ast.unparse(ast.fix_missing_locations(tree)))
                expressions[constructor] = name
            if reporting_source is not None:
                reporting_sources[reporting_source]=expressions[constructor]
            return expressions[constructor]
        if isinstance(value, dict):
            return '{' + ', '.join(repr(k) + ': ' + render(v) for k, v in value.items()) + '}'
        if isinstance(value, (list, tuple)):
            body = ', '.join(render(v) for v in value)
            return '[' + body + ']' if isinstance(value, list) else '(' + body + (',' if len(value) == 1 else '') + ')'
        if value is None or isinstance(value, (str, int, float, bool)):
            return repr(value)
        raise TypeError('Unsupported convolution metadata: ' + type(value).__name__)

    graphs = {entry['graph_id']: {k: v for k, v in entry.items() if k != 'graph_id'}
              for entry in result['amplitudes']}
    if len(graphs) != len(result['amplitudes']):
        raise ValueError('Duplicate convolution graph IDs')
    fields = dict(
        CALCULATION={k: v for k, v in result.items() if k not in ('amplitudes', 'totals', 'numerical')},
        NUMERICAL=result.get('numerical', {}), GRAPH_RECORDS=graphs,
        TOTALS=result.get('totals', {}))
    assignments = [key + ' = ' + render(value) for key, value in fields.items()]
    source = '\n'.join([
        '# Generated impact-space convolutions. Do not edit.',
        '# Import with ordinary Python; only SymPy is required.',
        '# All integrals remain unevaluated. Normalization is already included.',
        'import sympy as sp', 'FORMAT = ' + repr(FORMAT),
        *definitions, *assignments,
        'CONVOLUTIONS = {gid: dict(zip(row.get("component_names", []), row.get("components", []))) for gid, row in GRAPH_RECORDS.items()}',
        'LCDA_COMPONENTS = {gid: row.get("lcda_projections", {}) for gid, row in GRAPH_RECORDS.items()}',
        'FOURIER_KERNELS = {gid: row["kernel"] for gid, row in GRAPH_RECORDS.items() if "kernel" in row}',
        'HARD_SCALES = {gid: row["hard_scale"] for gid, row in GRAPH_RECORDS.items() if "hard_scale" in row}',
        'EVOLUTION_FACTORS = {gid: row["evolution"] for gid, row in GRAPH_RECORDS.items() if "evolution" in row}',
        'INTEGRATION_LIMITS = {gid: row.get("integration_limits", []) for gid, row in GRAPH_RECORDS.items()}',
        'NUMERIC_READY = CALCULATION.get("numeric_ready", False)', '',
    ])
    _write_source(path, source)


def convolution_record(namespace):
    """Adapt the direct exports in memory for the numerical compiler."""
    if namespace.get('FORMAT') != FORMAT:
        raise ValueError('Unrecognized stage-four Python format')
    graphs, convolutions = namespace['GRAPH_RECORDS'], namespace['CONVOLUTIONS']
    if set(graphs) != set(convolutions):
        raise ValueError('Convolution and graph IDs differ')
    entries = []
    for gid, graph in graphs.items():
        names = graph.get('component_names', [])
        if list(convolutions[gid]) != names:
            raise ValueError('Convolution coefficient names differ: ' + gid)
        entries.append(dict(graph, graph_id=gid, components=list(convolutions[gid].values())))
    return dict(namespace['CALCULATION'], numerical=namespace['NUMERICAL'],
                amplitudes=entries, totals=namespace['TOTALS'])


def load_convolution_artifact(path):
    """Load the registered stage-four Python, without upstream recalculation."""
    path = Path(path)
    if path.suffix != '.py':
        raise ValueError('Stage five requires the stage-four sudakov.py file')
    path, source = _verified_source(path)
    namespace = {'__file__': str(path), '__name__': '__pqcd_convolutions__'}
    exec(compile(source, str(path), 'exec'), namespace)
    return convolution_record(namespace)
