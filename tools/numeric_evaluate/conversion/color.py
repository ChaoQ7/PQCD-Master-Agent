"""Report upstream SU(3) contractions; normalization is already in the numerator."""
import sympy as sp


def render(graph, entry, reader, printer):
    record=entry.get('normalization',{}).get('color_trace')
    if record is None:
        return ('// '+graph+': color is already included upstream; no separate trace supplied.\n',
                {'graph_id':entry['graph_id'],'status':'included_upstream_unreported'})
    value=reader(record)
    is_zero=sp.simplify(value)==0
    source=('// '+entry['graph_id']+': supplied value for reference, ALREADY INCLUDED in numerator.\n'
            +'static double '+graph+'_color_trace() {\n    return '+printer(value)+';\n}')
    return source,{'graph_id':entry['graph_id'],'srepr':sp.srepr(value),
                   'nonzero':not is_zero,'applied_at':'upstream amplitude; never multiply again'}
