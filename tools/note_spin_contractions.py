"""Presentation-only regrouping of symbolic spin indices into traces/bilinears.

The computation keeps its original finite tensor network. Here each symbolic
three-spinor projector is split into its paired M, E and external spinor for
one formal term label per state. Following degree-two index connections fixes
matrix order and ordinary transposes. No Dirac algebra, Fierz rearrangement,
complex conjugation or spin sum is performed.
"""
from collections import defaultdict


def projector_layout(projector):
    tree = projector['matrix']
    if tree.get('op') != 'BaryonLCDA' or tree.get('stage') != 'symbolic':
        raise ValueError('Spin display requires symbolic baryon projectors')
    terms = tree['terms']
    if not terms:
        raise ValueError('Empty symbolic baryon projector')
    first = terms[0]
    layout = (tuple(first['pair_order']), first['row_spinor'])
    if any((tuple(t['pair_order']), t['row_spinor']) != layout for t in terms):
        raise ValueError('Mixed CQ component layouts require separate display sums')
    return first


def regroup(network):
    """Build a read-only display plan for the graph's exact spin contraction.

    Edges keep (row,column) endpoints and refer to original matrix factor IDs.
    Each baryon contributes two new matrix edges and one spinor endpoint. All
    remaining components are either cycles (traces) or spinor-to-spinor paths.
    """
    edges = {}; vectors = {}; sums = []
    states={f['bindings']['projector'] for f in network['factors'] if f['rule_id']=='baryon_projector'}
    ordered=[s['state'] for s in network.get('metadata',{}).get('external_kinematics',{}).get('states',[]) if s['state'] in states]
    ordered += sorted(states-set(ordered),key=lambda key:(key!='initial',key))
    labels={state:'r_'+str(i+1) for i,state in enumerate(ordered)}
    used = set(network['indices'])
    def fresh(stem):
        result = stem
        while result in used: result += '_'
        used.add(result)
        return result
    def edge(key, row, col, **data):
        if key in edges: raise ValueError('Duplicate display matrix')
        edges[key] = dict(id=key, row=row, col=col, **data)
    for f in network['factors']:
        ix = f['indices']
        if 'so' in ix and 'si' in ix:
            edge(f['id'], ix['so'], ix['si'], kind='hard', factor=f['id'])
        elif f['rule_id'] == 'baryon_projector':
            p = f['projector']; t = projector_layout(p)
            sid = f['bindings']['projector']; slot = dict(zip(('alpha','beta','gamma'),('s0','s1','s2')))
            ext = fresh(f['id']+'__external_spinor'); label = labels[sid]
            sums.append(dict(state=sid, label=label, count=len(p['matrix']['terms']),
                             auxiliary_ranks=[t['auxiliary_rank'] for t in p['matrix']['terms']]))
            edge(f['id']+'__M', *(ix[slot[s]] for s in t['pair_order']),
                 kind='M', state=sid, label=label)
            row, col = (ext, ix['s2']) if t['row_spinor'] else (ix['s2'], ext)
            edge(f['id']+'__E', row, col, kind='E', state=sid, label=label)
            vectors[ext] = dict(state=sid, label=label, row=t['row_spinor'],
                                spinors=[term['external_spinor'] for term in p['matrix']['terms']],
                                index=ext)
    adjacency = defaultdict(list)
    for key, e in edges.items():
        adjacency[e['row']].append(key); adjacency[e['col']].append(key)
    for index, entries in adjacency.items():
        if len(entries) != (1 if index in vectors else 2):
            raise ValueError('Unpaired or multiply connected display spin index: '+index)
    if not set(vectors) <= set(adjacency):
        raise ValueError('Missing external spinor in display network')
    unused = set(edges); cycles = []; chains = []; endpoints = set(vectors)
    def walk(start, first=None):
        current = start; steps = []
        while True:
            candidates = sorted(set(adjacency[current]) & unused)
            if not candidates: break
            key = first if first in candidates else candidates[0]
            first = None; e = edges[key]
            transposed = current != e['row']
            unused.remove(key); steps.append(dict(edge=key, transpose=transposed))
            current = e['row'] if transposed else e['col']
            if current == start or current in vectors: break
        return steps, current
    # Start a physical bar-U ... U chain at a row spinor whenever possible.
    while endpoints:
        start = min(endpoints, key=lambda x:(not vectors[x]['row'], x))
        steps, end = walk(start)
        if end not in endpoints or end == start:
            raise ValueError('Display chain does not terminate at a distinct external spinor')
        endpoints.remove(start); endpoints.remove(end)
        chains.append(dict(left=vectors[start], right=vectors[end], steps=steps))
    while unused:
        # A hard edge provides a stable normal orientation; no flavour names or
        # expected baryon topology decide transposes or the number of traces.
        key = min(unused, key=lambda k:(edges[k]['kind']!='hard', k))
        steps, end = walk(edges[key]['row'], key)
        if end != edges[key]['row']:
            raise ValueError('Display spin cycle did not close')
        cycles.append(steps)
    if sum(len(x) for x in cycles)+sum(len(c['steps']) for c in chains) != len(edges):
        raise ValueError('Display contraction lost a spin factor')
    sums.sort(key=lambda s:ordered.index(s['state']))
    return dict(edges=edges, sums=sums, cycles=cycles, chains=chains)


def term_label(number):
    return ('i','j','k','l')[number-1] if number<=4 else 'i_{'+str(number)+'}'


def render(plan, hard_matrix, suffixes):
    """Render one scoped paired sum, without expanding CQ Dirac structures."""
    def label(value):return term_label(int(value.split('_')[-1]))
    def matrix(e):
        if e['kind'] == 'hard': return hard_matrix(e['factor'])
        value=e['kind']+'_{'+suffixes[e['state']]+','+label(e['label'])+'}'
        if any(next(s['auxiliary_ranks'] for s in plan['sums'] if s['state']==e['state'])):
            value+='^{\\lambda_{'+label(e['label'])+'}}'
        return value
    def product(steps):
        # Keep one continuous mathematical product per trace. A transposed
        # hard run is (A B ...)^T with the correctly reversed internal order.
        out = []; i = 0
        while i < len(steps):
            s = steps[i]; e = plan['edges'][s['edge']]
            if s['transpose'] and e['kind']=='hard':
                group = []
                while i<len(steps) and steps[i]['transpose'] and plan['edges'][steps[i]['edge']]['kind']=='hard':
                    group.append(matrix(plan['edges'][steps[i]['edge']])); i+=1
                out.append(r'\bigl('+r'\,'.join(reversed(group))+r'\bigr)^T')
                continue
            value = matrix(e)
            out.append(r'\bigl('+value+r'\bigr)^T' if s['transpose'] and '^' in value else value+'^{T}' if s['transpose'] else value); i+=1
        return r'\,'.join(out) or r'\mathbf 1'
    def spinor(v, left):
        names = v['spinors']; anti = all(name.startswith(('v_', 'vbar_')) for name in names)
        base = 'V' if anti else 'U'
        value = (r'\bar '+base if v['row'] else base)+'_{'+suffixes[v['state']]
        # Projected plus/minus spinors really vary with the paired term. The
        # row/column itself carries no additional polarization sum.
        value += (','+label(v['label']) if len(set(names))>1 else '')+'}'
        if v['row'] != left: value=r'\bigl('+value+r'\bigr)^T'
        return value
    factors = [r'\operatorname{Tr}\!\bigl['+product(c)+r'\bigr]' for c in plan['cycles']]
    factors += [spinor(c['left'],True)+r'\,'+product(c['steps'])+r'\,'+spinor(c['right'],False)
                for c in plan['chains']]
    sums = []
    for s in plan['sums']:
        r = label(s['label']); sums.append(r'\sum_{'+r+'=1}^{'+str(s['count'])+'}')
        if any(s['auxiliary_ranks']):sums.append(r'\sum_{\lambda_{'+r+'}}')
    # A single scoped sum prevents E_r and M_r in different factors from being
    # mistaken for independently summed objects. Fit whole factors, never split
    # a trace into apparently independent trace rows.
    rows = [r'&'+(r'\times ' if i else '')+r'\pqcdspinfit{'+f+'}' for i,f in enumerate(factors)]
    body = (r'\left\{\begin{aligned}'+r'\\'.join(rows)+r'\end{aligned}\right\}') if len(factors)>1 else r'\pqcdspinfit{'+factors[0]+'}'
    return ''.join(sums)+r'\,'+body
