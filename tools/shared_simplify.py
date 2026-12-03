"""Stage-three streaming sink; no changes to the Dirac contraction child."""
from pathlib import Path

from symbolic.engine_api import NAME, scalar as sp
from .shared_amplitudes import SharedWriter
from .stage_note import Note, note_path, _normalization_note


class SharedStage:
    def __init__(self, target, source, payload):
        self.target = Path(target)
        self.note_target = note_path(target)
        self.note_temporary = self.note_target.with_name(self.note_target.name + '.incomplete')
        if self.note_target.exists() or self.note_temporary.exists():
            raise ValueError('Stage-three note already exists: ' + str(self.note_target))
        self.writer = SharedWriter(target, dict(ALGEBRA_BACKEND=payload['algebra_backend'],
            SYMBOL_ENGINE=NAME, SOURCE=str(source), SOURCE_HASHES=payload['input_hashes'],
            MATRIX_ELEMENT=payload.get('matrix_element'), PQCD_REDUCTION=payload.get('pqcd_reduction')))
        self.note = Note('Stage 3: shared contracted amplitudes', target, stream=self.note_temporary)
        self.note.detail('Algebra', dict(engine=NAME, mode=payload['algebra_backend']))
        self.note.detail('Declared matrix element', payload.get('matrix_element'))
        self.note.section('Shared kernels and graph reconstruction')
        self.note.paragraph(r'Each independent ordered tensor is stored and displayed once as '
            r'$H_{\kappa,r}$. The original CQ combinations retain the same index $r$. '
            r'For a graph $g$, $C_{g,r}=\sum_b W_{g,b}H_{\kappa(g,b),r}$ and '
            r'$I_g=\sum_r w_{g,r}C_{g,r}$. Here $w_{g,r}$ is the original DA product; '
            r'$W_{g,b}$ is this graph branch colour, Wick sign and weak scalar weight. '
            r'The independent kernels contain the remaining rule phases, LCDA normalization '
            r'and propagator denominators. These factors are not multiplied twice. '
            r'Colour and Lorentz branches stay paired. A zero-colour branch contributes zero. '
            r'Physical-basis projection, Fourier transformation and evolution belong to stage four.')
        self.kernel_numbers = {}
        self.graph_ids = []

    def kernel(self, family):
        # Simplification belongs to this stage, but is done on each independent
        # coefficient once rather than on every weighted operator copy.
        if NAME == 'sympy':
            for obj, record in family['result'].values():
                value = obj['expression']
                obj['expression'] = value.applyfunc(sp.factor_terms) if isinstance(value, sp.MatrixBase) else sp.factor_terms(value)
                obj['open_spinor_coefficients'] = {name: matrix.applyfunc(sp.factor_terms)
                    for name, matrix in obj['open_spinor_coefficients'].items()}
        self.writer.kernel(family)
        number = len(self.kernel_numbers) + 1
        self.kernel_numbers[family['id']] = number
        note = self.note
        note.section('Independent hard tensor ' + str(number))
        note.detail('Kernel identifier', family['id'])
        note.detail('Representative graph and branch', dict(graph=family['graph_id'], branch=family['branch_id']))
        note.paragraph('Graph-specific colour, Wick and weak scalar weights have been removed. '
                       'LCDA normalization, paired Dirac structures and denominators remain included.')
        expansion = family['expansion']
        for p in expansion.projectors:
            note.section('CQ structures: ' + p['projector'], 'subsection')
            for t in p['choices']:
                note.detail(t['label'], dict(twist=t['twist'], DA_names=t['distribution_names'], source=t['source']))
        for r, (key, (obj, record)) in enumerate(family['result'].items(), 1):
            suffix = str(number) + ',' + str(r)
            note.section('CQ combination ' + str(r), 'subsection')
            note.detail('Structure labels', [p['projector'] + ': ' + t['label']
                for p, t in zip(expansion.projectors, expansion.inventory[key])])
            zero = all(x == 0 for x in obj['expression']) if isinstance(obj['expression'], sp.MatrixBase) else obj['expression'] == 0
            note.detail('Zero coefficient', zero)
            chains = obj['open_spinor_coefficients']
            # When the saved expression is exactly the linear spinor pairing,
            # display that relation and its matrix once, without reprinting
            # all sixteen entries inside a scalar component expansion too.
            pairing = sp.zeros(*obj['expression'].shape) if isinstance(obj['expression'], sp.MatrixBase) else sp.S.Zero
            formulas = {}
            for c, (name, matrix) in enumerate(chains.items(), 1):
                d = record['open_spinor_chains'][name]
                left = [sp.Symbol(s) for s in record['external_spinors'][d['left']['name']]['components']]
                right = [sp.Symbol(s) for s in record['external_spinors'][d['right']['name']]['components']]
                term = sum(left[i] * matrix[i, j] * right[j] for i in range(4) for j in range(4))
                index = tuple(d['free_component'])
                if isinstance(pairing, sp.MatrixBase):
                    position = 0
                    for component in index:
                        position = position * 4 + component
                    pairing[position] += term
                else:
                    pairing += term
                label = 'K_{' + suffix + ',' + str(c) + '}'
                formulas.setdefault(index, []).append(r'\sum_{a,b=0}^{3}(L_{' + suffix + ',' + str(c) +
                    r'})_a\left(' + label + r'\right)_{ab}(R_{' + suffix + ',' + str(c) + r'})_b')
            if chains and pairing == obj['expression']:
                for index, terms in formulas.items():
                    component = ('^{[' + ','.join(map(str, index)) + ']}') if index else ''
                    note.equation('H_{' + suffix + '}' + component, '+'.join(terms))
                note.paragraph('The L and R components are the labelled external spinors recorded below; '
                    'they are not spin summed. Unlisted free-index components are zero.')
            else:
                note.value('H_{' + suffix + '}', obj['expression'])
            for c, (name, matrix) in enumerate(chains.items(), 1):
                d = record['open_spinor_chains'][name]
                note.detail('L/R endpoints ' + str(c), dict(left=d['left'], right=d['right'],
                    free_component=d['free_component']))
                note.value('K_{' + suffix + ',' + str(c) + '}', matrix)
        note.clear_expression_cache()
        note.lines.handle.flush()

    def load_kernel(self, kid):
        return self.writer.load_kernel(kid)

    def graph(self, gid, record, obj, job):
        g = len(self.graph_ids) + 1
        self.graph_ids.append(gid)
        record = dict(record, changed=True, simplified=record['expression'])
        self.writer.graph(gid, record, obj, job)
        note = self.note
        note.section('Graph ' + str(g) + ': ' + gid)
        metadata = job['network']['metadata']
        note.detail('Operator and topology', {k: metadata.get(k) for k in ('operator', 'current', 'topology')})
        for key in ('spectator_projection', 'flavor_component', 'pqcd_reduction', 'internal_momenta', 'reduction_conventions'):
            note.detail(key, record.get(key))
        terms = []
        for branch in job['branches']:
            b = str(branch['number'])
            note.value('W_{' + str(g) + ',' + b + '}', branch['weight'])
            family = branch['family']
            if family:
                k = self.kernel_numbers[family['id']]
                note.detail('Branch ' + b + ' references kernel', dict(number=k, kernel=family['id']))
                terms.append('W_{' + str(g) + ',' + b + '}H_{' + str(k) + ',r}')
            else:
                note.paragraph('Branch ' + b + ' has zero colour coefficient.')
        note.equation('C_{' + str(g) + ',r}', '+'.join(terms) or '0')
        count = len(obj['lcda_components'])
        note.equation('I_{' + str(g) + '}', r'\sum_{r=1}^{' + str(count) + '}w_{' + str(g) + ',r}C_{' + str(g) + ',r}')
        # Factorized DA inventory exactly specifies every Cartesian-product row
        # while keeping all equal, vanishing and cancelling source labels.
        factors = []
        for a, p in enumerate(job['expansion'].projectors, 1):
            factors.append('D_{' + str(g) + ',' + str(a) + ',r_' + str(a) + '}')
            note.detail('DA projector ' + str(a), dict(projector=p['projector'],
                order='Original CQ choice order; r enumerates the Cartesian product with the last choice varying fastest'))
            for t, choice in enumerate(p['choices'], 1):
                note.detail('DA choice ' + str(t), dict(label=choice['label'], twist=choice['twist']))
                value = sp.prod(job['lcda_context'].read(name) for name in choice['distribution_names'])
                note.value('D_{' + str(g) + ',' + str(a) + ',' + str(t) + '}', value)
        note.equation('w_{' + str(g) + ',r}', r'\,'.join(factors) or '1')
        note.detail('DA arguments', record['lcda_decomposition']['distribution_arguments'])
        note.detail('Zero CQ combinations', [key for key, value in record['lcda_decomposition']['components'].items() if value['zero']])
        _normalization_note(note, record.get('normalization'), g)
        note.detail('LCDA reconstruction method', record['lcda_decomposition']['reconstruction_method'])
        note.clear_expression_cache()
        note.lines.handle.flush()

    def finish(self, summary):
        self.note.section('Complete inventory')
        self.note.detail('Hard tensor reuse', summary)
        self.note.write(self.note_temporary)
        self.writer.finish(summary)
        self.note_temporary.rename(self.note_target)

    def close(self):
        self.writer.close()
        if not self.note.lines.handle.closed:
            self.note.lines.handle.close()

    def abort(self):
        self.close()
        for path in (self.writer.temporary, self.note_temporary):
            if path.exists():
                attempt = 1
                backup = path.with_name(path.name + '.failed-' + str(attempt))
                while backup.exists():
                    attempt += 1
                    backup = path.with_name(path.name + '.failed-' + str(attempt))
                path.rename(backup)


def simplify_shared(plan, source, target, payload, objects, progress):
    from .tensor_reduction import reduce_artifact
    stage = SharedStage(target, source, payload)
    try:
        reduced, _ = reduce_artifact(plan, payload, objects, progress=progress, sink=stage)
        summary = reduced['hard_tensor_reuse']
        stage.finish(summary)
        return dict(status='ok', tool='simplify_amplitudes', output=str(target),
            artifacts=dict(simplified=str(target), note_tex=str(stage.note_target), simplified_note_tex=str(stage.note_target)),
            n_amplitudes=len(stage.graph_ids), n_changed=len(stage.graph_ids), graph_ids=stage.graph_ids,
            hard_tensor_reuse=summary, storage='shared_kernels_streamed_python', errors=[])
    except Exception:
        stage.abort()
        raise
    finally:
        stage.close()
