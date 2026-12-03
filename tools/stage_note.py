"""Editable stage-three/four TeX drafts rendered from computed results only.

No contraction, projection, simplification or TeX compiler is called here.
The calling AI reviews and compiles the note when the task stops at that stage.
"""
from pathlib import Path

from .amplitude_note import escape


def note_path(output):
    output = Path(output)
    return output.with_name(output.stem + '.note.tex')


class _StreamLines:
    def __init__(self, path, initial):
        self.path = Path(path)
        self.handle = self.path.open('x', encoding='utf-8')
        for line in initial:
            self.append(line)

    def append(self, line):
        self.handle.write(line + '\n')


class Note:
    def __init__(self, title, output, display_objects=None, *, stream=None):
        self.display_objects = display_objects or {}
        self.notation = {}
        self.tex_cache = {}
        self.size_cache = {}
        self.abbreviations, self.definitions, self.printed = {}, [], 0
        self.abbreviation_serial = 0
        self.lines = [r'\documentclass[11pt,a4paper]{article}',
            r'\usepackage[margin=20mm]{geometry}',
            r'\usepackage[T1]{fontenc}',
            r'\usepackage{amsmath,amssymb,mathtools,graphicx,longtable,hyperref}',
            r'\allowdisplaybreaks', r'\setlength{\parindent}{0pt}',
            r'\setlength{\parskip}{5pt}', r'\setlength{\emergencystretch}{3em}',
            # Fit individual equations rather than cut off a long formula.
            # The AI can introduce notation and improve line breaks at delivery.
            r'\newcommand{\pqcdeq}[2]{\par\begingroup\sbox0{$\displaystyle #1=#2$}% ',
            r'\ifdim\wd0>\linewidth\noindent\resizebox{\linewidth}{!}{\usebox0}%',
            r'\else\noindent\makebox[\linewidth]{\usebox0}\fi\par\endgroup}',
            r'\begin{document}', r'\title{' + escape(title) + r'}\author{}\date{}\maketitle',
            'Editable draft generated from the computed stage result. '
            'Review notation, conventions and layout before delivery.',
            'Calculation artifact: ' + self.text(Path(output).name) + '.',
            r'Display abbreviations $\mathcal X_n$ below denote their full defining '
            'expressions, including dependence on integration variables; they remain '
            'functions inside integrals. They do not change calculation data.']
        if stream is not None:
            self.lines = _StreamLines(stream, self.lines)

    @staticmethod
    def text(value):
        # Permit breaks in long identifiers without executing TeX from inputs.
        return r'\texttt{' + ''.join(escape(c)+(r'\allowbreak{}' if c in '_*/=,;|' else '')
                                      for c in str(value)) + '}'

    def paragraph(self, text):
        self.lines.append('\n'+text+'\n')

    def section(self, title, level='section'):
        self.lines.append('\\' + level + '{' + escape(title) + '}')

    def detail(self, name, value):
        if value in (None, {}, []):
            return
        if isinstance(value, dict):
            self.paragraph(r'\textbf{' + escape(name) + '}')
            for key, entry in value.items():
                self.detail(str(key), entry)
        elif isinstance(value, (list, tuple)):
            self.paragraph(r'\textbf{' + escape(name) + '}')
            for index, entry in enumerate(value, 1):
                if isinstance(entry, (dict, list)):
                    self.detail('Entry '+str(index), entry)
                else:
                    self.paragraph(self.text(str(entry)))
        else:
            self.paragraph(escape(name) + ': ' + self.text(str(value)) + '.')

    def equation(self, label, latex):
        if not isinstance(latex, str) or not latex.strip():
            raise ValueError('Missing computed LaTeX expression for '+label)
        for original,short in sorted(self.notation.items(),key=lambda item:-len(item[0])):
            latex=latex.replace(original,short)
            label=label.replace(original,short)
        self.lines.append(r'\pqcdeq{' + label + '}{' + latex + '}')

    def saved(self, label, record):
        if id(record) in self.display_objects:
            self.value(label, self.display_objects[id(record)])
        else:
            self.equation(label, record['latex'])

    def tex(self,value):
        from symbolic.engine_api import scalar as sp
        key=(value,tuple(self.notation.items())) if isinstance(value,sp.Basic) else None
        if key is not None and key in self.tex_cache:
            return self.tex_cache[key]
        text=sp.latex(value)
        for original,short in sorted(self.notation.items(),key=lambda item:-len(item[0])):
            text=text.replace(original,short)
        if key is not None:
            self.tex_cache[key]=text
        return text

    def short(self, value):
        from symbolic.engine_api import scalar as sp
        if value in self.abbreviations:
            return self.abbreviations[value]
        if self.display_size(value) <= 100:
            text = self.tex(value)
            if len(text) <= 100:
                return text
        if value not in self.abbreviations:
            self.abbreviation_serial += 1
            label = r'\mathcal X_{'+str(self.abbreviation_serial)+'}'
            self.abbreviations[value] = label
            self.definitions.append((label, self.scalar(value)))
        return self.abbreviations[value]

    def display_size(self, value):
        """Bound display work before expanding a shared expression as text."""
        if value in self.size_cache:
            return self.size_cache[value]
        size = 4
        if not value.args:
            size = len(str(value))
        else:
            for arg in value.args:
                size += self.display_size(arg)+4
                if size > 180:
                    break
        self.size_cache[value] = min(size, 181)
        return self.size_cache[value]

    @staticmethod
    def rows(terms, operator):
        lines, line = [], ''
        for term in terms:
            if line and len(line)+len(term) > 160:
                lines.append(line)
                line = '{}'+operator+term
            else:
                line += (operator if line else '')+term
        lines.append(line)
        # A group per alignment cell also protects optional-argument macros
        # such as sqrt from expanding across an alignment boundary in TeX.
        return r'\begin{aligned}&{'+r'}\\&{'.join(lines)+r'}\end{aligned}' if len(lines)>1 else lines[0]

    def scalar(self, value):
        """Break only at arithmetic nodes; introduce exact display definitions."""
        from symbolic.engine_api import scalar as sp
        if self.display_size(value) <= 180:
            text = self.tex(value)
            if len(text) <= 180:
                return text
        if isinstance(value, sp.Add):
            return self.rows([self.short(term) for term in value.args], '+')
        if isinstance(value, sp.Mul):
            return self.rows([r'\left('+self.short(term)+r'\right)' for term in value.args], r'\,\times\,')
        if isinstance(value, sp.Pow):
            return r'\left('+self.short(value.args[0])+r'\right)^{'+self.short(value.args[1])+'}'
        native_integral = getattr(value, 'get_name', lambda: None)() == 'Integral'
        if getattr(value, 'is_Integral', False) or native_integral:
            body, limits = (value.args[0], [tuple(limit.args) for limit in value.args[1:]]) if native_integral else (value.function, value.limits)
            return ''.join(r'\int_{'+sp.latex(lo)+'}^{'+sp.latex(hi)+'}' for var,lo,hi in limits)+r'\left('+self.short(body)+r'\right)'+''.join(r'\,d'+sp.latex(var) for var,lo,hi in limits)
        # Long function arguments can use the same definitions without asking
        # another algebra engine to parse, evaluate or simplify the expression.
        text = self.tex(value)
        replacements = [(self.tex(arg), self.short(arg)) for arg in value.args if len(self.tex(arg))>100]
        for original, short in sorted(replacements, key=lambda pair: -len(pair[0])):
            text = text.replace(original, short)
        return text

    def value(self, label, value):
        from symbolic.engine_api import scalar as sp
        if isinstance(value, sp.MatrixBase):
            self.paragraph('Matrix shape: ' + str(value.rows) + ' by ' + str(value.cols) +
                           '. Indices below start at zero; all unlisted entries are zero.')
            entries = [(i, j, value[i, j]) for i in range(value.rows) for j in range(value.cols) if value[i, j] != 0]
            if not entries:
                self.equation(label, r'\mathbf{0}_{' + str(value.rows) + r'\times ' + str(value.cols) + '}')
            for i, j, entry in entries:
                self.value(r'\left(' + label + r'\right)_{' + str(i) + ',' + str(j) + '}', entry)
        else:
            text = self.scalar(value)
            while self.printed < len(self.definitions):
                self.equation(*self.definitions[self.printed])
                self.printed += 1
            self.equation(label, text)

    def write(self, target):
        target = Path(target)
        if isinstance(self.lines, _StreamLines):
            if target != self.lines.path:
                raise ValueError('Streamed note target differs')
            self.lines.append(r'\end{document}')
            self.lines.handle.close()
            return str(target.resolve())
        if target.exists():
            raise ValueError('Editable note already exists; refusing to overwrite: '+str(target))
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text('\n'.join(self.lines + [r'\end{document}'])+'\n', encoding='utf-8')
        return str(target.resolve())

    def clear_expression_cache(self):
        self.tex_cache.clear()
        self.size_cache.clear()
        self.abbreviations.clear()
        self.definitions.clear()
        self.printed = 0


def _records(note, title, records, prefix):
    if not records:
        return
    note.section(title, 'subsection')
    if not isinstance(records, dict):
        note.detail(title, records)
        return
    for index, (name, value) in enumerate(records.items(), 1):
        label = prefix + '_{' + str(index) + '}'
        note.paragraph('$' + label + '$ corresponds to ' + note.text(name) + '.')
        if isinstance(value, dict) and 'latex' in value:
            note.saved(label, value)
        else:
            note.detail(name, value)


def _normalization_note(note, record, graph):
    """Display factors recorded in stage three, without performing any algebra."""
    if not isinstance(record, dict) or record.get('schema') != 'pqcd.normalization.v1':
        _records(note, 'Normalization ledger', record, 'N^{('+str(graph)+')}')
        return
    note.section('Colour, phases and normalization', 'subsection')
    note.paragraph(r'All factors listed here are already included in $I_g$ and its '
        r'LCDA coefficients $C_{g,r}$. Do not multiply them into the result again. '
        r'DA products are listed separately in the LCDA decomposition.')
    note.saved(r's^{\rm Wick}_{'+str(graph)+'}', record['ordered_fermion_contraction'])
    note.saved(r'G_{'+str(graph)+'}', record['graph_prefactor'])
    note.paragraph(r'$s^{\rm Wick}_g$ is the supplied ordered-fermion contraction sign; '
        r'$G_g$ is the supplied graph prefactor. Neither is recomputed for this note.')
    for index, entry in enumerate(record['projector_factors'], 1):
        suffix = str(graph)+','+str(index)
        note.paragraph('External projector '+str(index)+': '+note.text(entry['factor_id'])+'.')
        note.detail('State', entry.get('state'))
        note.saved(r'L^{\rm CQ}_{'+suffix+'}', entry['lcda_normalization'])
        note.saved(r'A^{\rm ext}_{'+suffix+'}', entry['external_scalar'])
        note.saved(r'R^{\rm colour}_{'+suffix+'}', entry['color_restoration'])
        note.saved(r'P_{'+suffix+'}', entry['product'])
        note.paragraph(r'$P_{g,\ell}=L^{\rm CQ}_{g,\ell}A^{\rm ext}_{g,\ell}'
            r'R^{\rm colour}_{g,\ell}$ is the scalar factor used for this projector.')
        if entry.get('color_convention'):
            note.paragraph(r'\textbf{Colour restoration convention}')
            note.paragraph(note.text(entry['color_convention'])+'.')
    for index, entry in enumerate(record['rule_factors'], 1):
        weak = entry['role'] == 'weak_coefficient'
        note.paragraph(('Declared insertion coefficient' if weak
                        else 'Vertex or propagator scalar prefactor')+': '+note.text(entry['factor_id'])+'.')
        note.detail('Saved rule', entry['rule_id'])
        note.saved(('W' if weak else 'R')+'_{'+str(graph)+','+str(index)+'}', entry['value'])
        if weak:
            if record.get('matrix_element'):
                note.detail('Matrix element and insertion convention',record['matrix_element'])
                note.paragraph(r'The declared insertion factor and selected library coefficients '
                    r'are already contained in this $W$. Intrinsic operator factors remain in the operator.')
            else:
                note.paragraph(r'The adopted weak insertion is $-iH_{\rm eff}$; '
                    r'its phase and the weak coefficients are already contained in this $W$.')
    note.paragraph('The listed rule prefactors are the common scalar factors outside '
        'the Dirac, momentum and Lorentz tensors. Intrinsic tensor factors retain their '
        'original definitions, including the sigma and dipole conventions.')
    branches = record['color_branches']
    if len(branches) > 1:
        note.paragraph('Each colour coefficient below multiplies its own selected rule term. '
            'Colour and Lorentz terms remain paired; these colour coefficients must not '
            'be summed into one overall factor independently of their tensors.')
    for entry in branches:
        suffix = str(graph)+','+str(entry['branch_id'])
        note.saved(r'\mathcal C_{'+suffix+'}', entry['color_factor'])
        note.detail('Selected rule terms', {key: value['term'] for key, value in entry['rule_terms'].items()})
        note.detail('Zero colour coefficient', entry['zero'])


def write_simplified_note(record, objects, output):
    """Document exactly stage three, including every source row and zero row."""
    from symbolic.engine_api import NAME
    note = Note('Stage 3: contracted and simplified amplitudes', output)
    note.detail('Declared matrix element',record.get('matrix_element'))
    note.detail('Algebra', dict(engine=NAME, mode=record['algebra_backend']))
    note.paragraph('This stage records tensor contractions, Dirac and colour algebra, '
        'and the separate original LCDA structure combinations. '
        'Physical-basis extraction, Fourier transformation and evolution belong to stage four.')
    note.paragraph(r'The imaginary unit is printed as $j$ by the native engine and as $i$ by SymPy.')
    if record.get('hard_tensor_reuse'):
        note.detail('Independent hard-tensor inventory',record['hard_tensor_reuse'])
        note.paragraph('The parent first groups exact ordered tensors and contracts each '
            'independent tensor once per original LCDA combination. Each graph retains its '
            'own Wick sign, colour and weak scalar weight. Additive colour and Lorentz '
            'branches stay paired. No Fierz or endpoint-reflection identity is assumed.')
    note.section('Notation and reconstruction')
    note.paragraph(r'Each $g$ is mapped to its original graph identifier below. '
        r'The complete integrand is $I_g=\sum_r w_{g,r}C_{g,r}$. '
        r'Here $w_{g,r}$ is the DA product and $C_{g,r}$ includes normalization, '
        r'weak coefficients, phases and propagator denominators exactly as computed. '
        r'The displayed denominators must not be multiplied into $C_{g,r}$ again. '
        r'The external convolution remains unevaluated.')
    for g, entry in enumerate(record['amplitudes'], 1):
        gid = entry['graph_id']
        obj = objects[gid]
        note.section('Graph '+str(g)+': '+gid)
        network = entry.get('tensor_contraction', {})
        note.detail('Graph assignment', {key: network.get('metadata', {}).get(key)
            for key in ('operator', 'current', 'operator_name', 'topology')})
        note.detail('External flavor component (weight already included)',entry.get('flavor_component'))
        note.detail('Reduction conventions', entry.get('reduction_conventions'))
        note.detail('Selected pQCD standard-topology reuse and physical-role bindings',entry.get('pqcd_reduction'))
        projection=entry.get('spectator_projection')
        if projection:
            note.detail('Spectator light-cone projection',projection)
            if projection['applied']:
                note.paragraph('At the recorded initial-light vertex, the retained plus/minus '
                    'component was exchanged before contraction. This is not momentum negation. '
                    'Only hard-kernel momenta change: transverse components, final momenta and '
                    'all LCDA matrices, functions, arguments and auxiliary directions remain fixed. '
                    'The heavy momentum is the initial hadron momentum minus all initial light '
                    'hard momenta. Hard slash numerators and denominators use the same adjustment.')
        note.detail('Formal four-vector components', entry.get('formal_vector_components'))
        note.detail('Internal momenta', entry.get('internal_momenta'))
        for index, denominator in enumerate(obj['denominators'], 1):
            note.value('D_{'+str(g)+','+str(index)+'}', denominator)
        _normalization_note(note, entry.get('normalization'), g)
        chains = entry.get('open_spinor_chains', {})
        for name, chain in chains.items():
            note.detail('Open chain '+name, dict(left=chain['left'], right=chain['right']))
        note.paragraph('External spinor components remain independent. CQ spinor labels '
            'and ordinary transposes retain their recorded meaning; no spin sum or on-shell '
            'identification is added by this note.' if chains else 'The result retains its computed scalar or Lorentz-component shape.')
        parts = obj.get('lcda_components', {})
        decomposition = entry.get('lcda_decomposition', {})
        if not parts:
            note.value('I_{'+str(g)+'}', obj['expression'])
        else:
            note.equation('I_{'+str(g)+'}', r'\sum_{r=1}^{'+str(len(parts))+'}w_{'+str(g)+',r}C_{'+str(g)+',r}')
            note.detail('DA arguments', decomposition.get('distribution_arguments'))
            for r, (key, part) in enumerate(parts.items(), 1):
                note.section('LCDA combination '+str(r), 'subsection')
                meta = decomposition.get('components', {}).get(key, {})
                for selection in meta.get('selections', []):
                    note.detail('Original source', selection)
                note.detail('Zero coefficient', meta.get('zero'))
                suffix = str(g)+','+str(r)
                note.value('w_{'+suffix+'}', part['distribution_product'])
                note.value('C_{'+suffix+'}', part['coefficient'])
                for c, (name, matrix) in enumerate(part['open_spinor_coefficients'].items(), 1):
                    note.paragraph('Open-chain matrix ' + note.text(name) + ':')
                    note.value('K_{'+suffix+','+str(c)+'}', matrix)
        note.section('Recorded checks', 'subsection')
        note.detail('Hard tensor reuse', entry.get('hard_tensor_reuse'))
        note.detail('LCDA computation method', decomposition.get('computation_method'))
        note.detail('LCDA reconstruction checked', decomposition.get('reconstruction_checked'))
        note.detail('LCDA reconstruction method', decomposition.get('reconstruction_method'))
        if decomposition.get('reconstruction_residual'):
            note.saved(r'\Delta_{'+str(g)+'}', decomposition['reconstruction_residual'])
        note.detail('Physical basis projected', decomposition.get('physical_basis_projected', False))
        note.detail('Momentum-routing residuals', entry.get('routing_residuals'))
    return {'note_tex': note.write(note_path(output))}


def write_convolution_note(result, output, display_objects=None):
    """Render the saved stage-four projection and convolution expressions."""
    note = Note('Stage 4: projection and impact-space convolutions', output, display_objects)
    note.detail('Algebra', dict(engine=result.get('symbol_engine'), mode=result['algebra_backend']))
    note.detail('Result representation', result['mode'])
    note.detail('Declared matrix element',result.get('matrix_element'))
    note.detail('Evolution scheme', result['scheme'])
    note.paragraph('This note records the projection, approximations, Fourier kernels and '
        'evolution factors actually used in the assembled result. '
        'Integrals displayed here remain unevaluated. It does not report numerical integration.')
    note.section('Conventions and actual operations')
    note.detail('Fourier convention', result['fourier_convention'])
    note.detail('Radial variables', result['radial_variables'])
    note.section('Transverse-momentum prescription', 'subsection')
    note.paragraph(r'The hard numerator is evaluated in the collinear approximation: '
        r'$\boldsymbol{k}_{iT}=0$ in the numerator. '
        r'The propagator denominators retain their full transverse-momentum dependence, '
        r'including mixed terms between different transverse momenta.')
    note.equation(r'N_g^{\rm coll}', r'\left.N_g\right|_{\boldsymbol{k}_{iT}=0}')
    note.paragraph(r'Thus a factor such as $|\boldsymbol{k}_{iT}-\boldsymbol{k}_{jT}|^2$ '
        r'is retained in a denominator, including its cross term. '
        r'This prescription concerns transverse momenta; mass and other substitutions '
        r'are specified by the actual operations below.')
    approximations = result.get('approximations') or {}
    note.detail('Applied numerator substitutions', approximations.get('numerator', 'Not recorded') or 'None')
    note.detail('Applied denominator substitutions', approximations.get('denominator', 'Not recorded') or 'None')
    note.detail('Coupling substitutions', result.get('coupling_substitutions'))
    if result.get('convolution_measure'):
        note.saved(r'\mu_{\rm conv}', result['convolution_measure'])
        note.paragraph('The measure factor is already present in every convolution below.')
    for i, limit in enumerate(result.get('integration_limits', []), 1):
        note.saved('z_{'+str(i)+'}', limit['variable'])
        lower, upper = limit['lower']['latex'], limit['upper']['latex']
        note.equation(r'\mathcal R_{'+str(i)+'}', ('(' if r'\infty' in lower else '[')+lower+','+
                      upper+(')' if r'\infty' in upper else ']'))
    if result['mode']=='decomposed':
        from .strategy import definitions
        note.section('Requested projection definitions')
        for entry in definitions(result['strategy']):
            note.detail('Definition', entry)
        note.detail('Extraction methods', result['strategy']['extraction_method'])
    else:
        note.paragraph('No decomposition was requested; retain the supplied matrix element components.')
    for g, entry in enumerate(result['amplitudes'], 1):
        note.section('Graph '+str(g)+': '+entry['graph_id'])
        note.detail('Current', entry['current'])
        note.detail('Diagram topology',entry.get('topology_id'))
        _records(note, 'Longitudinal virtualities', entry['longitudinal_virtualities'], 'v^{('+str(g)+')}')
        note.saved('t_{'+str(g)+'}', entry['hard_scale'])
        note.saved('h_{'+str(g)+'}', entry['kernel'])
        details=entry.get('evolution_details') or {}
        if details.get('source'):
            note.section('Evolution assembled from external states and graph routing','subsection')
            note.detail('Evolution profile',details['source'])
            note.detail('Light valence parton counts',details.get('light_parton_counts'))
            if details.get('alpha_s_power'):
                note.saved(r'n_{\alpha_s}^{('+str(g)+')}',details['alpha_s_power'])
            for i,term in enumerate(details.get('sudakov_terms',[]),1):
                note.paragraph(escape('Sudakov term '+str(i)+': '+term['state']+' '+term['role']+
                    ' '+('anti-' if term.get('antiparticle') else '')+term['flavor']+
                    ', light-cone axis '+str(term['light_cone_axis'])+'.'))
                note.saved(r'Q_{'+str(i)+r'}^{('+str(g)+')}',term['scale'])
                note.saved(r'b_{'+str(i)+r'}^{('+str(g)+')}',term['impact_parameter'])
                note.saved(r's_{'+str(i)+r'}^{('+str(g)+')}',term['factor'])
            if details.get('double_log_sum'):
                note.saved(r'S_{\rm double}^{('+str(g)+')}',details['double_log_sum'])
                note.saved(r'E_{\rm double}^{('+str(g)+')}',details['capped_double_log'])
            for i,term in enumerate(details.get('rg_terms',[]),1):
                note.paragraph(escape('RG term '+str(i)+': '+term['state']+
                    ' state, configured weight ')+ '$'+term['weight']['latex']+'$.')
                note.detail('Valence content',term.get('valence_content'))
                note.detail('RG convention source',term.get('reference'))
                note.saved(r'R_{'+str(i)+r'}^{('+str(g)+')}',term['factor'])
            if details.get('rg_exponential'):
                note.saved(r'E_{\rm RG}^{('+str(g)+')}',details['rg_exponential'])
            jet=details.get('jet_function') or {}
            note.detail('Jet-function topology',jet.get('topology'))
            note.detail('Jet-function reason',jet.get('reason'))
            note.detail('Jet-function reference',jet.get('reference'))
            if jet.get('included') and jet.get('factor'):
                note.detail('Threshold model parameter c',jet.get('threshold_c'))
                note.saved(r'J^{('+str(g)+')}',jet['factor'])
                note.detail('Jet-function routed internal line',jet.get('fourier_route'))
            elif jet.get('reason'):
                note.paragraph(escape('No jet function included: '+str(jet['reason'])+'.'))
            note.paragraph('Sudakov terms are summed over the light valence quarks declared in the initial and final external states. The jet function follows this graph topology and its internal-quark Fourier route; a baryonic external state disables it.')
        note.saved('E_{'+str(g)+'}', entry['evolution'])
        _records(note, 'Projection basis', entry.get('projection_basis'), 'B^{('+str(g)+')}')
        _records(note, 'Basis coefficients', entry.get('basis_coefficients'), 'a^{('+str(g)+')}')
        _records(note, 'Projected numerators', entry.get('projected_numerators'), 'n^{('+str(g)+')}')
        _records(note, 'Momentum-space coefficients', entry.get('observables'), 'C^{('+str(g)+')}')
        if 'reconstruction' in entry:
            _projection_check_note(note,entry['reconstruction'],str(g),entry.get('comparison_conditions'))
        elif 'reconstruction_residual' in entry:
            note.section('Projection reconstruction residual', 'subsection')
            for i, residual in enumerate(entry['reconstruction_residual']):
                note.saved(r'\Delta^{('+str(g)+')}_{'+str(i)+'}', residual)
        note.section('Assembled convolutions', 'subsection')
        note.detail('Component shape', entry['shape'])
        for i, component in enumerate(entry['components'], 1):
            if entry.get('component_names'):
                note.paragraph('Component '+str(i)+': '+note.text(entry['component_names'][i-1])+'.')
            note.saved(r'\mathcal A^{('+str(g)+')}_{'+str(i)+'}', component)
    return {'note_tex': note.write(note_path(output))}


def _projection_check_note(note, check, label, conditions=None):
    note.section('Physical-basis reconstruction', 'subsection')
    note.paragraph(r'The coefficients are substituted back into the declared basis: '
        r'$\Delta=\mathcal A_{\rm compared}-\sum_i F_i\mathcal B_{i,\rm compared}$. '
        r'Both sides use the same stated conditions. This tests stage-four coefficient '
        r'extraction using the supplied amplitude; it does not recompute earlier stages.')
    note.detail('Comparison conditions',conditions)
    note.detail('Comparison representation',check['comparison'])
    note.detail('Component shape',check['shape'] or 'scalar')
    note.detail('Reconstruction checked',check['checked'])
    note.detail('Reconstruction passed',check['passed'])
    note.saved(r'\mathcal A^{('+label+r')}_{\rm compared}',check['target'])
    note.saved(r'\mathcal A^{('+label+r')}_{\rm restored}',check['reconstructed'])
    note.saved(r'\Delta^{('+label+')}',check['residual'])
    for name in ('left_projector','right_projector'):
        if check.get(name):note.saved(('L' if name=='left_projector' else 'R')+'^{('+label+')}',check[name])
    if check.get('nonzero_pivots'):
        note.paragraph('The extraction requires each elimination pivot below to be nonzero. '
            'At exceptional kinematic points the basis must be reconsidered; '
            'these conditions are not numerical tests.')
        for i,value in enumerate(check['nonzero_pivots'],1):note.saved('p_{'+label+','+str(i)+'}',value)


def write_projection_note(result, output, display_objects=None):
    """Generic stage-four projection only, without claiming a convolution."""
    note=Note('Stage 4: physical coefficients and reconstruction',output,display_objects)
    note.detail('Calculation status',result['status'])
    note.detail('Algebra',dict(engine=result['symbol_engine'],mode=result['algebra_backend']))
    note.paragraph('This calculation extracts physical-basis coefficients from the saved '
        'stage-three expressions and checks all components by back substitution. '
        'Fourier transformation, Sudakov evolution and numerical integration have not been performed.')
    from .strategy import definitions
    note.detail('Declared matrix element',result.get('matrix_element'))
    note.detail('Assembly scope',result.get('assembly_scope'))
    note.detail('Strategy definitions',definitions(result['strategy']))
    note.detail('Extraction methods',result['strategy']['extraction_method'])
    for g,entry in enumerate(result['amplitudes'],1):
        note.section('Graph '+str(g)+': '+entry['graph_id'])
        note.detail('Interaction',entry['interaction'])
        note.detail('Representation',entry['current'])
        jet=entry.get('jet_function') or {}
        if jet:
            note.section('Threshold jet prescription','subsection')
            note.detail('Resolution status',jet.get('status'))
            note.detail('Connectivity topology',jet.get('topology'))
            note.detail('Decision reason',jet.get('reason'))
            note.detail('Source',jet.get('reference'))
            if jet.get('included'):
                note.detail('Endpoint state and parton',dict(state=jet.get('endpoint_state'),parton=jet.get('endpoint_parton')))
                note.detail('Longitudinal routing',jet.get('route'))
                note.detail('Threshold model parameter c',jet.get('threshold_c'))
                note.saved(r'J^{('+str(g)+')}_{\rm prescribed}',jet['factor'])
                note.paragraph('This is the resolved jet prescription. It has not been multiplied into these momentum-space coefficients; the multistate Fourier/Sudakov convolution is not assembled in this run.')
            elif jet.get('included') is False:
                note.equation(r'J^{('+str(g)+')}', '1')
            else:
                note.paragraph('No jet multiplier is assigned for this unsupported topology. Coefficient extraction alone does not require a jet prescription.')
        for name,chain in entry.get('open_spinor_chains',{}).items():
            note.detail('Open chain '+name,dict(left=chain['left'],right=chain['right']))
        _records(note,'Declared basis',entry['projection_basis'],'B^{('+str(g)+')}')
        def display(projections,label):
            for number,(chain,record) in enumerate(projections.items(),1):
                note.detail('Projection target',chain)
                _records(note,'Basis coefficients',record['basis_coefficients'],'f^{('+label+','+str(number)+')}')
                _records(note,'Physical coefficients',record.get('observables'),'C^{('+label+','+str(number)+')}')
                _projection_check_note(note,record['reconstruction'],label+','+str(number),entry['comparison_conditions'])
        display(entry['projections'],str(g))
        for r,(name,row) in enumerate(entry['lcda_projections'].items(),1):
            note.section('LCDA combination '+str(r)+': '+name,'subsection')
            note.saved('w_{'+str(g)+','+str(r)+'}',row['distribution_product'])
            display(row['projections'],str(g)+','+str(r))
    return {'note_tex':note.write(note_path(output))}


def write_bspace_note(result, output, display_objects=None):
    """RDLambda second-note organization, from the unified result only."""
    note=Note('Per-graph, per-LCDA impact-space results',output,display_objects)
    from symbolic.engine_api import scalar as sp
    import re
    symbols={symbol for value in (display_objects or {}).values()
             for symbol in getattr(value,'free_symbols',set())}
    impacts=sorted((symbol for symbol in symbols if str(symbol).startswith('b_')),key=str)
    for j,symbol in enumerate(impacts,1):
        note.notation[sp.latex(symbol)]=r'b_{'+str(j)+'}'
    for source,target in result.get('wavefunction_names',{}).items():
        note.notation[target]=r'\widehat\Phi_{'+re.search(r'\d+$',target).group()+'}'
    note.notation.update({'AlphaS':r'\alpha_s','SudakovS':'s','QuarkRG':'R','Threshold':r'S_t'})
    note.lines.insert(note.lines.index(r'\begin{document}'),r'\hypersetup{hidelinks}')
    note.lines.insert(note.lines.index(r'\begin{document}'),r'\setcounter{tocdepth}{2}')
    note.paragraph('Hard numerators, complete weights, Fourier kernels and evolution inputs. '
        'Every LCDA combination is retained, including zero rows. Integrals remain unevaluated.')
    note.lines.extend([r'\tableofcontents',r'\clearpage'])
    note.section('Final assembly of each contribution')
    note.equation(r'\mathcal A',r'\sum_g\sum_r\sum_a\mathcal B_a\,\mathcal C_{g,r,a}')
    note.equation(r'\mathcal C_{g,r,a}',r'\int_{\Omega_g}[dx]\,[d b]_g\;'
        r'\mathcal W_g\,\widehat\Phi_{g,r}\,H_{g,r,a}')
    note.equation(r'\mathcal W_g',r'P_g\,h_g\,E_g')
    note.paragraph(r'$P_g$ is the exact common factor extracted from the supplied collinear '
        r'numerators. $H_{g,r,a}$ contains the remaining factors, including any row-dependent '
        r'normalization. Their product is the full numerator; no factor is multiplied twice. '
        r'$h_g$ includes the Fourier normalization. $E_g$ contains the running strong coupling, '
        r'parton Sudakov factors, RG factors and the selected jet. All quantities depending on '
        r'$x$ or $b$, including weak coefficients supplied as running functions, stay inside the integral.')
    note.detail('Declared matrix element',result.get('matrix_element'))
    note.detail('Physical decomposition',result['strategy']['matrix_element_definitions'])
    if result['strategy']['matrix_element_definitions'] is None:
        note.paragraph('No decomposition was requested; the supplied matrix element components are retained.')
    note.paragraph(r'For open chains, $\mathcal B_a$ is understood between the saved external '
        r'spinors, whose endpoints are given per graph below. A coefficient extracted from a '
        r'weak matrix element retains its declared weak factors. It is not automatically an '
        r'isolated-current form factor.')
    note.section('Evolution and nonperturbative inputs')
    note.equation('E_g',r'\alpha_s(t_g)^{n_g/2}\exp[\min(-\sum_{h,j\in {\rm light}}s(Q_{hj},b_h),0)]'
        r'\exp[\sum_h R(b_h,t_g;w_h)]\,J_g')
    note.equation(r'J_g',r'1\quad\hbox{or}\quad S_t(\xi_g)')
    note.equation(r'S_t(x)',r'\frac{2^{1+2c}\Gamma(3/2+c)}{\sqrt{\pi}\Gamma(1+c)}[x(1-x)]^c')
    profile=result['sudakov_profile'];p=profile['evolution']
    note.detail('Actual evolution profile',dict(profile=profile['profile'],**p))
    note.paragraph(r'The adopted profile uses $\beta_1=(33-2n_f)/12$, '
        r'$A_1=4/3$, $A_2=67/9-\pi^2/3-10n_f/27+'
        r'(8\beta_1/3)(\gamma_E-\ln2)$. Write $B=\ln(1/(b\Lambda))$, '
        r'$L=\ln(\mu/\Lambda)$, $H=\max(\ln(\max(Q,\Lambda)/\Lambda),B)$.')
    note.equation(r'\alpha_s(\mu)',r'\frac{\pi}{2\beta_1 L}-\frac{\pi\beta_2\ln(2L)}{4\beta_1^3L^2}')
    if p['scheme']=='nll':
        note.equation(r's(Q,b)',r'\begin{aligned}&{\frac{A_1}{2\beta_1}[H\ln(H/B)-H+B]'
            r'+\frac{A_2}{4\beta_1^2}(H/B-1)}\\&{}{-'
            r'\left[\frac{A_2}{4\beta_1^2}-\frac{A_1}{4\beta_1}\ln\frac{e^{2\gamma_E-1}}2\right]\ln(H/B)'
            r'+\frac{A_1\beta_2H}{4\beta_1^3}\left[\frac{\ln(2H)+1}{H}-\frac{\ln(2B)+1}{B}\right]'
            r'}\\&{}{+\frac{A_1\beta_2}{8\beta_1^3}[\ln^2(2H)-\ln^2(2B)]}\end{aligned}')
    else:note.equation('s(Q,b)',r'\frac{A_1}{2\beta_1}[H\ln(H/B)-H+B]')
    note.equation(r'R(b,t;w)',r'w\left\{\frac{\ln(T/B)}{2\beta_1}+\frac{\beta_2}{4\beta_1^3}'
        r'\left[\frac{\ln(2T)+1}{T}-\frac{\ln(2B)+1}{B}\right]\right\},\quad T=\max(B,\ln(t/\Lambda))')
    note.paragraph(r'These functions use $0<b<1/\Lambda$, with any configured infrared scale '
        r'cut recorded above. A local distance fixed to zero by the Fourier delta has no TMD '
        r'evolution ($s=R=0$); it contributes no $1/b$ to the hard scale. Heavy valence quarks '
        r'do not get a light-parton double logarithm, and elementary photons have no LCDA or '
        r'quark Sudakov term. Baryon distances are the maximum of the independent distances '
        r'and their pairwise separations. Every baryon process uses $J_g=1$.')
    note.paragraph(r'The Sudakov scale $Q_i$ is the parton momentum component along '
        r'the light-cone reference selected by its LCDA fraction coordinates. A massive '
        r'external state may retain a nonzero component on the conjugate ray. '
        r'That component remains in the saved hard momenta and propagators. '
        r'A two-parton two-meson LCDA contributes two light-parton terms, using '
        r'the common state impact distance supplied by this graph.')
    note.paragraph(r'The numerical support uses the same distance domain in every coordinate '
        r'chart: for a transverse vector, $b_x^2+b_y^2<1/\Lambda^2$ is a disk. '
        r'For the saved correlated state distances, impose the bound on those distances '
        r'themselves. Points outside the support are excluded before evaluating the '
        r'perturbative functions. The upper endpoint follows the active $\Lambda$; '
        r'a configured smaller cutoff and numerical endpoint offsets are recorded '
        r'by the numerical tool. Formal Fourier coordinate limits below do not extend '
        r'the perturbative numerical support beyond this domain.')
    note.detail('RG conventions by valence content',profile['valence_rg_rules'])
    note.detail('Source of the evolution and jet prescriptions',profile['reference'])
    note.paragraph(r'The functions $\widehat\Phi_{g,r}$ are the Fourier-transformed external '
        r'LCDA products. Their exact arguments are specified per row. Undeclared transverse '
        r'shape parameters, Wilson running and mass running are not invented. The formulas '
        r'accept replacement nonperturbative inputs with the same normalization.')
    note.detail('Wavefunction notation: source DA to hatted function',result.get('wavefunction_names'))
    if impacts:
        note.paragraph(r'\textbf{Short impact coordinates.} The following are components of transverse vectors; both components remain independent unless constrained per graph.')
        for j,symbol in enumerate(impacts,1):
            note.paragraph('$b_{'+str(j)+'}$ = '+note.text(str(symbol))+'.')
    note.section('Integration, Fourier convention and approximations')
    if 'p_wave_angular_reduction' in result:
        note.paragraph(r'The longitudinal P-wave coefficients are divided by $\cos\theta$. '
            r'The transverse covariants cancel the transverse angular factor using the same '
            r'square-root branch as the LCDA. Both use the algebraic point $\zeta=0$. '
            r'The reduced coefficient is constant in the angle and $\int_{-1}^{1} d\cos\theta/2=1$.')
    note.equation(r'\widehat\Phi(b)',r'\int d^2k\,e^{-i k\cdot b}\Phi(k)')
    note.equation(r'\Phi(k)',r'\int\frac{d^2b}{(2\pi)^2}e^{+i k\cdot b}\widehat\Phi(b)')
    note.equation(r'h_g(b)',r'\int\prod_j\frac{d^2k_j}{(2\pi)^2}\,'
        r'\frac{e^{+i\sum_jk_j\cdot b_j}}{\prod_\ell D_{g\ell}(k)}')
    note.paragraph(r'The Cartesian $b$ measure carries no extra $2\pi$; these factors are '
        r'already in $h_g$. For evaluated angular integrals, the radial measure and angular '
        r'normalization are recorded per graph. Feynman parameters obey the explicit simplex '
        r'limits below; dependent upper bounds are evaluated from outer to inner. '
        r'Saved $D=\ell^2-m^2+i0$ means $Q=-D$ has $-i0$. Square roots and $K_\nu$ '
        r'follow this continuation also for timelike virtualities. Coincident denominators '
        r'are represented by the same parameter integral, with no artificial difference-quotient pole.')
    from .convolution_measure import independent_charts
    for state in result['external_lcda_measure']['states']:
        note.paragraph(r'\textbf{External state: }'+note.text(state['state'])+'.')
        for chart in independent_charts(state):
            note.paragraph('Independent parton '+note.text(chart['independent_parton'])+
                '; fraction '+note.text(chart['fraction'])+'; transverse components '+
                note.text(', '.join(chart['transverse_components']))+'.')
        if state.get('dependent_parton'):
            note.paragraph('Dependent momentum '+note.text(state['dependent_parton'])+
                r' is the hadron momentum minus the independent parton momenta.')
        chart=state['kinematics']
        if chart['kind']=='null_projection':
            note.paragraph(r'$p=P-P^2\eta/(2P\cdot\eta)$, '
                r'$k_j=x_jp+k_{jx}e_1+k_{jy}e_2$; $\eta^2=0$, $P\cdot\eta\ne0$, '
                r'$e_i\cdot P=e_i\cdot\eta=0$, $e_i\cdot e_j=-\delta_{ij}$. '
                r'The symbol $\eta$ is the declared conjugate null reference; its normalization '
                r'also defines $Q_j=|x_jp\cdot\eta|$ in the Sudakov arguments.')
        elif chart['kind']=='declared_components':
            for part in chart['partons']:
                note.paragraph(note.text(part['momentum'])+': '+note.text(str(part['components']))+
                    r' in $(+,-,x,y)$ coordinates.')
    for state in result['external_lcda_measure'].get('elementary_states',[]):
        note.paragraph('Elementary external state '+note.text(state['state'])+
            ' ('+note.text(state['kind'])+'): no LCDA integration.')
    note.section('Transverse-momentum prescription','subsection')
    note.paragraph('External charts above are the original planning declarations. Any graph-local '
        'spectator light-cone projection listed below was already applied in stage three. '
        'This stage uses the already-adjusted hard expression and denominators without repeating '
        'that decision. The physical basis, LCDA chart and its evolution retain the original '
        'definitions; the saved overrides apply only inside the hard kernel.')
    note.equation(r'N_g^{\rm coll}',r'\left.N_g\right|_{k_{jT}=0}')
    note.paragraph('Only hard numerators use the collinear prescription. Denominators retain '
        'the complete transverse dependence, including mixed terms. The following additional '
        'substitutions are the operations actually used in this calculation.')
    note.detail('Actual approximations',result['approximations'])
    note.detail('Coupling normalization',result['coupling_substitutions'])
    note.section('Per-graph and per-LCDA results')
    for g,entry in enumerate(result['amplitudes'],1):
        note.section('Graph '+str(g)+': '+entry['graph_id'],'subsection')
        note.detail('External flavor component (weight already included)',entry.get('flavor_component'))
        note.detail('Diagram topology',entry.get('topology_id'))
        note.detail('Saved spectator light-cone projection',entry.get('spectator_projection'))
        note.detail('Selected pQCD standard-topology reuse and physical-role bindings',entry.get('pqcd_reduction'))
        note.detail('Fourier method',entry['fourier']['method'])
        if not entry['fourier']['closed_transverse_transform']:
            note.paragraph('This kernel remains an explicit transverse Fourier integral: '+escape(entry['fourier'].get('reason',''))+'.')
        note.saved('P_{'+str(g)+'}',entry['common_prefactor'])
        note.saved('h_{'+str(g)+'}',entry['kernel'])
        note.saved('t_{'+str(g)+'}',entry['hard_scale'])
        graph_notation=dict(note.notation)
        note.notation[entry['hard_scale']['latex']]='t_{'+str(g)+'}'
        wilson=entry.get('wilson_coefficients',{})
        if wilson.get('applied'):
            note.paragraph('The existing Hamiltonian Wilson weights are evaluated at this graph hard scale; '
                'GF, CKM and Wilson factors are included exactly once. WilsonC(i,t) denotes C_i(t).')
            note.detail('Wilson evolution profile',wilson['profile'])
            for name,value in wilson['substitutions'].items():
                note.saved(name+r'\longmapsto',value)
        note.saved('E_{'+str(g)+'}',entry['evolution'])
        note.saved(r'\mathcal W_{'+str(g)+'}',entry['complete_weight'])
        _records(note,'Longitudinal virtualities',entry['longitudinal_virtualities'],'v^{('+str(g)+')}')
        _records(note,'Eliminated impact coordinates',entry['fourier']['impact_substitutions'],r'\left(b^{('+str(g)+r')}_{\rm dep}\right)')
        _records(note,'State impact distances',entry['fourier']['state_impact_parameters'],r'\left(b^{('+str(g)+r')}_{h}\right)')
        note.saved(r'\mu_{'+str(g)+'}',entry['convolution_measure'])
        note.paragraph(r'$[d b]_g$ uses this density; multiply it only once.')
        for category,limits in [('External integration limits',entry['integration_limits']),('Feynman parameter limits',entry['fourier']['parameter_limits'])]:
            note.paragraph(r'\textbf{'+category+'}')
            for lim in limits:
                note.equation(lim['variable']['latex']+r'\in', '['+lim['lower']['latex']+','+lim['upper']['latex']+']')
        details=entry['evolution_details']
        for index,term in enumerate(details['sudakov_terms'],1):
            note.paragraph('Light parton '+str(index)+': '+note.text(term['state']+'/'+term['role']+' ('+term['flavor']+')')+'.')
            note.paragraph('LCDA light-cone axis: '+note.text(str(term['light_cone_axis']))+
                ' (0=plus, 1=minus; named axes denote an explicit light-front reference).')
            note.saved('Q_{'+str(g)+','+str(index)+'}',term['scale'])
            note.saved('s_{'+str(g)+','+str(index)+'}',term['factor'])
        for index,term in enumerate(details['rg_terms'],1):
            note.paragraph('RG state '+note.text(term['state'])+'; '+note.text(term['reference'])+'.')
            note.saved('R_{'+str(g)+','+str(index)+'}',term['factor'])
        jet=details['jet_function'];note.detail('Jet prescription', {k:jet.get(k) for k in ('included','applied','topology','reason','threshold_c')})
        note.saved('J_{'+str(g)+'}',jet['factor'])
        if jet.get('argument'):note.saved(r'\xi_{'+str(g)+'}',jet['argument'])
        binding=jet.get('argument_binding')
        if binding:
            note.paragraph('The selected two-meson LCDA prescription binds this threshold '
                'argument to the same saved quark propagator used by the Fourier transform. '
                'For the affine longitudinal virtuality, $V=C(x-x_0)$ and '
                r'$\xi=|V/C|$; a zero shift keeps the original nonnegative endpoint. '
                'The signed denominator, its boundary prescription and the LCDA are unchanged.')
            note.detail('Threshold argument binding', {k:binding[k] for k in
                ('prescription','source','two_meson_lcda_states','edge_id','denominator_index','domain')})
            for key,label in (('endpoint','x'),('virtuality_with_i0',r'V_{\rm bc}'),
                              ('virtuality','V'),('C','C'),('x0','x_0')):
                note.saved(label+'^{('+str(g)+')}',binding[key])
        for chain,ends in entry.get('open_spinor_chains',{}).items():
            note.detail('Open-chain endpoints '+chain,dict(left=ends['left'],right=ends['right']))
        for name,basis in entry.get('projection_basis',{}).items():note.saved(r'\mathcal B_{'+str(g)+','+escape(name)+'}',basis)
        for r,(name,row) in enumerate(entry['lcda_projections'].items(),1):
            note.paragraph(r'\textbf{LCDA row '+str(r)+'}: '+note.text(name)+'.')
            for selection in row.get('labels',{}).get('selections',[]):
                note.paragraph(note.text(selection.get('state',selection.get('projector',''))+': '+selection['label'])+'.')
            note.saved(r'\widehat\Phi_{'+str(g)+','+str(r)+'}',row['wavefunction_product'])
            for a,(label,value) in enumerate(row['hard_numerators'].items(),1):
                note.paragraph('Coefficient '+note.text(label)+'.')
                note.saved('H_{'+str(g)+','+str(r)+','+str(a)+'}',value)
            note.paragraph(r'This row uses the assembly formula in Section 1 with the exact '
                r'weight, measure and bounds given above. Zero entries are retained explicitly.')
        checks=[x.get('reconstruction') for x in entry['projections'].values()]
        checks += [x.get('reconstruction') for row in entry['lcda_projections'].values() for x in row['projections'].values()]
        note.detail('Stage-four basis reconstruction', 'all supplied components reconstructed' if all(c is None or c['passed'] for c in checks) else 'failed')
        ledger=entry.get('normalization') or {}
        if ledger.get('schema')=='pqcd.normalization.v1':
            note.paragraph(r'\textbf{Included normalization factors.} These are already in '
                r'$P_gH_{g,r,a}$; do not multiply them again.')
            note.saved('s^{\rm Wick}_{'+str(g)+'}',ledger['ordered_fermion_contraction'])
            note.saved('G_{'+str(g)+'}',ledger['graph_prefactor'])
            for j,factor in enumerate(ledger['projector_factors'],1):
                note.paragraph('Projector '+note.text(factor['factor_id'])+'.')
                note.saved('L_{'+str(g)+','+str(j)+'}',factor['product'])
            for j,factor in enumerate(ledger['rule_factors'],1):
                note.paragraph(note.text(factor['factor_id'])+' ('+note.text(factor['role'])+').')
                note.saved('R_{'+str(g)+','+str(j)+'}',factor['value'])
        note.notation=graph_notation
    note.section('Coherent totals and scope')
    for a,(name,value) in enumerate(result['totals'].items(),1):
        note.paragraph('Total coefficient '+note.text(name)+'.')
        # The total is defined by the computed grouping; displaying every
        # expanded integral again adds no information to the row formulas.
        note.equation(r'\mathcal C_{'+str(a)+'}',r'\sum_{g,r}\mathcal C_{g,r,'+str(a)+'}')
    note.paragraph('The calculation artifact stores the explicit summed integrals and every '
        'per-row convolution. The sums are coherent complex sums, with no per-graph absolute value.')
    readiness=result.get('numeric_ready')
    note.detail('Numerical compilation', 'Checked by stage five from the actual expressions and numerical inputs' if readiness is None else readiness)
    if readiness is False:note.detail('Numerical boundary',result['numeric_limitation'])
    note.paragraph('Physical angular or helicity projections require their own implemented '
        'integral/projector definitions. No external spin sum or new on-shell approximation '
        'has been imposed. This note does not repeat upstream tensor or colour calculations.')
    return {'note_tex':note.write(note_path(output))}
