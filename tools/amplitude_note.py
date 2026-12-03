"""Render the symbolic-LCDA stage as an editable, graph-by-graph TeX note.

This renderer reads only the raw networks. It cannot insert CQ matrices or
evaluate a trace. All displayed hard factors come from the stored rule tensors.
"""
import ast
from collections import Counter
from fractions import Fraction
from pathlib import Path
import shutil
import re


def escape(text):
    replacements = {'\\': r'\textbackslash{}', '_': r'\_', '%': r'\%', '&': r'\&',
                    '#': r'\#', '$': r'\$', '{': r'\{', '}': r'\}',
                    '~': r'\textasciitilde{}', '^': r'\textasciicircum{}'}
    return ''.join(replacements.get(c, c) for c in str(text))


def symbol(name):
    known = {'I': 'i', 'Pi': r'\pi', 'pi': r'\pi', 'GF': 'G_F', 'gs': 'g_s',
             'epsilon': r'\varepsilon', 'pB': 'p_B', 'p_plus': 'p_+', 'p_minus': 'p_-',
             'mb':'m_b','C7gamma':r'C_{7\gamma}','C8G':r'C_{8g}'}
    if name in known:
        return known[name]
    if name.startswith('V') and len(name) == 3:
        return 'V_{' + escape(name[1:]) + '}'
    if name.startswith('C') and name[1:].isdigit():
        return 'C_{' + name[1:] + '}'
    if '_' in name:
        a, b = name.split('_', 1)
        if a == 'M': return r'M_{\mathrm{' + escape(b) + '}}'
        if a == 'm': return 'm_{' + escape(b) + '}'
        return r'\mathrm{' + escape(a) + r'}_{\mathrm{' + escape(b) + '}}'
    return name if len(name) == 1 else r'\mathrm{' + escape(name) + '}'


def scalar(value):
    if isinstance(value, dict):
        op = value['op']
        if op == 'Symbol':
            return symbol(value['name'])
        args = [scalar(a) for a in value.get('args', [])]
        if op == 'Times':
            return r'\,'.join(r'\left(' + a + r'\right)' for a in args)
        if op == 'Plus':
            return '+'.join(args)
        if op == 'Power':
            return r'\left(' + args[0] + r'\right)^{' + args[1] + '}'
        if op in ('Sqrt', 'sqrt'):
            return r'\sqrt{' + args[0] + '}'
        raise ValueError('Unsupported scalar AST in raw note: ' + op)
    if isinstance(value, (int, float)):
        return str(value)
    def read(n):
        if isinstance(n, ast.Constant) and type(n.value) in (int, float):
            return str(n.value)
        if isinstance(n, ast.Name):
            return symbol(n.id)
        if isinstance(n, ast.UnaryOp):
            return ('-' if isinstance(n.op, ast.USub) else '') + read(n.operand)
        if isinstance(n, ast.BinOp):
            a, b = read(n.left), read(n.right)
            if isinstance(n.op, ast.Add): return a + '+' + b
            if isinstance(n.op, ast.Sub): return a + '-' + b
            if isinstance(n.op, ast.Mult):
                if isinstance(n.left, ast.BinOp) and isinstance(n.left.op, (ast.Add, ast.Sub)): a = r'\left(' + a + r'\right)'
                if b.startswith('-') or (isinstance(n.right, ast.BinOp) and isinstance(n.right.op, (ast.Add, ast.Sub))):
                    b = r'\left(' + b + r'\right)'
                return a + r'\,' + b
            if isinstance(n.op, ast.Div): return r'\frac{' + a + '}{' + b + '}'
            if isinstance(n.op, ast.Pow): return r'\left(' + a + r'\right)^{' + b + '}'
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and len(n.args) == 1:
            a = read(n.args[0])
            if n.func.id in ('sqrt', 'Sqrt'): return r'\sqrt{' + a + '}'
            if n.func.id == 'conjugate': return r'\left(' + a + r'\right)^*'
        raise ValueError('Unsupported scalar in raw note')
    return read(ast.parse(str(value), mode='eval').body)


def vector(binding, *, slashed=False, aliases=None):
    values = binding.get('vector', binding)
    terms = []
    for name, coefficient in values.items():
        c = Fraction(coefficient)
        if not c: continue
        a = abs(c)
        scale = '' if a == 1 else (str(a.numerator) if a.denominator == 1 else r'\frac{' + str(a.numerator) + '}{' + str(a.denominator) + '}')
        if aliases and name in aliases:
            momentum = aliases[name]
            if slashed: momentum = r'\slashed{' + momentum + '}'
        elif name.startswith(('k', 'p')):
            base, suffix = name[0], name[1:].lstrip('_')
            momentum = (r'\slashed{' + base + '}' if slashed else base) + (r'_{\mathrm{' + escape(suffix) + '}}' if suffix else '')
        else:
            momentum = (r'\slashed{q}_{\mathrm{' + escape(name) + '}}') if slashed else symbol(name)
        terms.append(('-' if c < 0 else '+' if terms else '') + scale + momentum)
    return ''.join(terms) or '0'


def particle(name):
    if name=='photon':return r'\gamma'
    return (r'\bar{' + escape(name[5:]) + '}') if name.startswith('anti_') else escape(name)


def operator(name):
    if name in ('O7gamma','O7gamma_hc','O8g','O8g_hc'):
        return (r'O_{7\gamma}' if name.startswith('O7') else r'O_{8g}')+(r'^{\dagger}' if name.endswith('_hc') else '')
    match = re.fullmatch(r'O(\d+)([a-z]*)(_hc)?', name)
    if match:
        number, flavor, hc = match.groups()
        return 'O_{' + number + '}' + ('^{' + flavor + (r'\dagger' if hc else '') + '}' if flavor or hc else '')
    return r'\text{' + escape(name) + '}'


class NoteNotation:
    """Display aliases only; all machine momenta and projector slots stay intact."""
    def __init__(self, networks):
        self.states = networks[0]['metadata'].get('external_kinematics', {}).get('states', [])
        self.projectors = {}
        for n in networks:
            for f in n['factors']:
                if f['rule_id'] in ('external_projector','baryon_projector'):
                    tree=f['projector']['matrix']
                    if not (tree.get('op')=='LCDAPlaceholder' or tree.get('op')=='BaryonLCDA' and tree.get('stage')=='symbolic'):
                        raise ValueError('A raw note must not contain an expanded LCDA matrix')
                    self.projectors[f['bindings']['projector']] = f['projector']
        self.suffixes = {}; self.aliases = {}; self.matrices = {}
        used = set()
        for i, (key, p) in enumerate(self.projectors.items(), 1):
            state = next((s for s in self.states if s['state'] == key), {})
            constituents = sorted(a['constituent'] for a in state.get('partons', []))
            suffix = ('+' if constituents == ['anti_d', 'u'] else
                      '-' if constituents == ['anti_u', 'd'] else p.get('lcda', key))
            if not re.fullmatch(r'[A-Za-z+\-]', suffix) or suffix in used:
                suffix = str(i)
            used.add(suffix)
            self.suffixes[key] = suffix
            self.suffixes.setdefault(p.get('state',key),suffix)
            if p.get('kind')!='baryon':self.matrices[p['matrix']['name']] = 'M_{' + suffix + '}'
            if state.get('momentum'):
                self.aliases[state['momentum']] = 'P_{' + suffix + '}'
        for state in self.states:
            if state['momentum'] not in self.aliases:
                self.aliases[state['momentum']]=r'q_{\gamma}' if len(state.get('partons',[]))==1 and state['partons'][0]['constituent']=='photon' else symbol(state['momentum'])
            for p in state.get('partons', []):
                if p['momentum'] not in self.aliases:
                    count = 1 + sum(a.startswith('k_{') for a in self.aliases.values())
                    self.aliases[p['momentum']] = 'k_{' + str(count) + '}'

    def norm(self, key):
        return 'N_{' + self.suffixes[key] + '}'

    def matrix(self, name):
        return self.matrices[name]

    def momentum(self, binding):
        return vector(binding, aliases=self.aliases)


class GraphFormula:
    def __init__(self, network, notation=None):
        self.n = network
        self.notation = notation or NoteNotation([network])
        self.internal = {}
        for rule, prefix in (('quark_propagator', 'r'), ('gluon_propagator', r'\ell'),('photon_propagator','h')):
            factors = [f for f in network['factors'] if f['rule_id'] == rule]
            for i, f in enumerate(factors, 1):
                self.internal[f['id']] = prefix + ('_{' + str(i) + '}' if len(factors) > 1 else '')
        self.labels = {}
        for kind, prefix in (('fundamental', 'i'), ('adjoint', 'a'), ('lorentz', r'\mu'), ('spinor',r'\alpha')):
            keys = [k for k, v in network['indices'].items() if v == kind]
            self.labels.update({k: prefix + '_{' + str(i + 1) + '}' for i, k in enumerate(keys)})

    def index(self, f, slot):
        return self.labels[f['indices'][slot]]

    def matrix(self, f):
        rule = f['rule_id']
        if rule == 'external_projector':
            tree = f['projector']['matrix']
            if tree.get('op') != 'LCDAPlaceholder':
                raise ValueError('A raw note must not contain an expanded LCDA matrix')
            return self.notation.matrix(tree['name'])
        if rule == 'quark_propagator':
            mass = scalar(f['bindings']['mass'])
            return r'\bigl(' + r'\slashed{' + self.internal[f['id']] + '}' + ('+' + mass if mass != '0' else '') + r'\bigr)'
        if rule in ('quark_gluon', 'vector_current', 'quark_photon'):
            return r'\gamma^{' + self.index(f, 'mu') + '}'
        if rule == 'tensor_current':
            return r'\sigma^{' + self.index(f, 'mu') + self.index(f, 'nu') + '}'
        if rule == 'pseudotensor_current':
            return r'\sigma^{' + self.index(f, 'mu') + self.index(f, 'nu') + r'}\gamma_5'
        if rule == 'axial_current': return r'\gamma^{' + self.index(f, 'mu') + r'}\gamma_5'
        if rule == 'scalar_current': return r'\mathbf 1'
        if rule == 'pseudoscalar_current': return r'\gamma_5'
        if rule in ('dipole_derivative','dipole_contact'):
            chi=int(f['bindings']['chirality']);chiral=r'(1'+('+' if chi==1 else '-')+r'\gamma_5)'
            if rule=='dipole_contact':return r'\sigma^{'+self.index(f,'mu')+self.index(f,'nu')+'}'+chiral
            p=self.bound_momentum(f['bindings']['momentum'])
            return r'\bigl[-2i\,\sigma^{\lambda '+self.index(f,'mu')+r'}\,\bigl('+p+r'\bigr)_{\lambda}'+chiral+r'\bigr]'
        tree = f['expression']
        if tree.get('op') == 'ChiralGamma':
            chi, lower = tree['args'][3:5]
            return (r'\gamma_{' if lower else r'\gamma^{') + self.index(f, 'mu') + r'}(1' + ('+' if chi == 1 else '-') + r'\gamma_5)'
        raise ValueError('No raw matrix renderer for ' + rule)

    def bound_momentum(self,binding):
        from fractions import Fraction
        v=binding['vector']
        candidates=[(self.internal[f['id']],f['bindings']['momentum']['vector']) for f in self.n['factors'] if f['id'] in self.internal]
        candidates += [(self.notation.aliases[k],r) for k,r in self.n['metadata'].get('external_momentum_relation',{}).items()]
        for name,r in candidates:
            for sign in (1,-1):
                if {k:Fraction(x) for k,x in v.items() if Fraction(x)}=={k:sign*Fraction(x) for k,x in r.items() if Fraction(x)}:
                    return ('-' if sign<0 else '')+name
        return self.notation.momentum(binding)

    def color_terms(self, f):
        if f['rule_id'] in ('three_gluon','four_gluon'):return []
        result = []
        def walk(n):
            if not isinstance(n, dict): return
            op = n.get('op')
            if op in ('ColorDelta', 'AdjointDelta', 'Generator','StructureConstant'):
                a = [self.index(f, x['index']) for x in n['args']]
                result.append((r'(T^{' + a[0] + '})_{' + a[1] + a[2] + '}') if op == 'Generator'
                              else 'f^{'+''.join(a)+'}' if op=='StructureConstant' else r'\delta_{' + a[0] + a[1] + '}')
            for a in n.get('args', []): walk(a)
        walk(f['expression'])
        if f['rule_id'] == 'external_projector':
            result.append(r'\delta_{' + self.index(f, 'co') + self.index(f, 'ci') + '}')
        if f['rule_id']=='baryon_projector':
            result.append(r'\epsilon_{'+''.join(self.index(f,'c'+str(i)) for i in range(3))+'}')
        return result

    def bosonic_tensor(self,f):
        """Render the full rule, keeping sums of colour/Lorentz terms paired."""
        def read(n):
            if isinstance(n,(int,float)):return str(n)
            if 'index' in n:return self.index(f,n['index'])
            if 'binding' in n:return self.bound_momentum(f['bindings'][n['binding']])
            op=n['op']
            if op=='Symbol':return scalar(n)
            args=[read(x) for x in n.get('args',[])]
            if op=='Times':return r'\,'.join(args)
            if op=='Plus':return r'\bigl('+ '+'.join(args)+r'\bigr)'
            if op=='Metric':return 'g_{'+''.join(args)+'}'
            if op=='StructureConstant':return 'f^{'+''.join(args)+'}'
            if op=='MomentumComponent':return r'\bigl('+args[0]+r'\bigr)^{'+args[1]+'}'
            raise ValueError('Missing tensor note renderer: '+op)
        return read(f['expression'])

    def lines(self):
        from .tensor_amplitude import spin_contractions
        factors = self.n['factors']; by_id = {f['id']: f for f in factors}
        phases = []; colors = []; metrics = []; denominators = []; norms = [];bosons=[]
        for f in factors:
            rule = f['rule_id']
            colors.extend(self.color_terms(f))
            if rule == 'quark_gluon': phases.append(r'i g_s')
            elif rule=='quark_photon':phases.append(r'i e\,\bigl('+scalar(f['bindings']['charge'])+r'\bigr)')
            elif rule == 'quark_propagator': phases.append('i')
            elif rule in ('gluon_propagator','photon_propagator'):
                phases.append('-i')
                metrics.append(r'g_{' + self.index(f, 'mu') + self.index(f, 'nu') + '}')
            elif rule in ('external_projector','baryon_projector'): norms.append(self.notation.norm(f['bindings']['projector']))
            elif rule == 'hamiltonian_tensor' and f['id'] == 'weak_coefficient': phases.append(scalar(f['bindings']['value']))
            elif rule in ('three_gluon','four_gluon'):bosons.append(self.bosonic_tensor(f))
            elif f['expression'].get('op')=='ExternalPolarization':
                bosons.append(r'\varepsilon_{'+self.index(f,'mu')+'}'+('^{*}' if f['expression']['args'][2] else ''))
            elif rule not in ('hamiltonian_tensor', 'vector_current', 'tensor_current', 'pseudotensor_current', 'axial_current', 'scalar_current', 'pseudoscalar_current','dipole_derivative','dipole_contact'):
                raise ValueError('No raw-note decomposition for ' + rule)
            if rule.endswith('_propagator'):
                b = f['bindings']; mass = scalar(b.get('mass', 0))
                d = self.internal[f['id']] + '^2'
                if mass != '0': d += '-{' + mass + '}^2'
                denominators.append(r'\frac{1}{' + d + '+i0}')
        phase = [(r'\left(' + v + r'\right)' + ('^{' + str(n) + '}' if n > 1 else '')) for v, n in Counter(phases).items()]
        prefactor = self.n['sign']
        graph_factor = self.n['metadata'].get('graph_prefactor', '1')
        lines = [str(prefactor) if str(graph_factor) == '1' else str(prefactor) + r'\,\left(' + scalar(graph_factor) + r'\right)']
        for i in range(0, len(phase), 2): lines.append(r'\,'.join(phase[i:i+2]))
        if norms: lines.append(r'\,'.join(norms))
        for terms, size in ((colors, 4), (metrics, 3), (denominators, 2)):
            for start in range(0, len(terms), size): lines.append(r'\,'.join(terms[start:start+size]))
        lines += [r'\pqcdspinfit{'+x+'}' for x in bosons]
        if any(f['rule_id']=='baryon_projector' for f in factors):
            from .note_spin_contractions import regroup,render
            lines.append(render(regroup(self.n),lambda key:self.matrix(by_id[key]),self.notation.suffixes))
            return lines
        contractions=spin_contractions(self.n)
        for cycle in contractions['cycles']:
            matrices = [self.matrix(by_id[x]) for x in cycle]
            # One uninterrupted product per cycle; independent cycles remain separate traces.
            lines.append(r'\operatorname{Tr}\!\bigl[' + r'\,'.join(matrices) + r'\bigr]')
        for chain in contractions['open_chains']:
            matrices=[self.matrix(by_id[x]) for x in chain['matrices']]
            lines.append(r'\bigl['+r'\,'.join(matrices)+r'\bigr]_{'+self.labels[chain['start']]+self.labels[chain['end']]+'}')
        for b in contractions['baryon_projectors']:
            f=by_id[b['factor']];suffix=self.notation.suffixes[f['bindings']['projector']]
            lines.append('Y_{'+suffix+'}{}_{'+''.join(self.index(f,'s'+str(i)) for i in range(3))+'}')
        return lines


def measure_note(measure, notation):
    """Print the same integration contract exported to the Python artifact."""
    states = measure['states']
    if any('independents' in s for s in states):return baryon_measure_note(measure,notation)
    labels = {s['projector']: notation.suffixes[s['projector']] for s in states}
    xs = ['x_{' + labels[s['projector']] + '}' for s in states]
    ks = [r'\boldsymbol\kappa_{' + labels[s['projector']] + '}' for s in states]
    n = len(states)
    lines = [r'\paragraph{External LCDA convolution and integration measure.}',
        'The amplitude of each graph is an unevaluated convolution of the displayed integrand. '
        'The external hadron momenta are fixed; they are not phase-space integration variables. '
        'The overall momentum-conserving delta distribution has been stripped. '
        'There is one independent longitudinal fraction and one transverse two-vector per two-parton meson:',
        r'\[\int[d\Pi]\equiv\int_{[0,1]^{' + str(n) + '}}' + r'\,'.join('d'+x for x in xs) +
        r'\int_{\mathbb R^{' + str(2*n) + '}}' + r'\,'.join('d^2'+k for k in ks) + r'.\]',
        r'\begin{center}\begin{tabular}{llll}',
        r'LCDA matrix & Independent parton & Fraction key & Transverse keys\\\hline']
    for s, x, kt in zip(states, xs, ks):
        independent = notation.aliases.get(s['independent_parton'], symbol(s['independent_parton']))
        lines.append('$M_{'+labels[s['projector']]+'}('+x+','+kt+')$ & $'+independent+
            r'$ & \texttt{'+escape(s['fraction'])+r'} & \texttt{'+escape(', '.join(s['transverse_components']))+r'}\\')
    lines += [r'\end{tabular}\end{center}',
        'All scalar DA functions in a given matrix have these same state arguments; '
        'the matrix arguments are suppressed in the trace chains only to shorten notation. '
        'The independent parton of a heavy initial meson is its light spectator. '
        'For the other states it is the first declared parton. '
        'The partner fraction is $1-x_s$ and its relative transverse momentum is '
        r'$-\boldsymbol\kappa_s$; neither is integrated again. '
        'Fractions and transverse momenta are independent between different hadrons.']
    if any(s['kinematics']['kind'] == 'null_projection' for s in states):
        lines += [r'\paragraph{Light-front projection for unspecified parton components.}',
            'When the plan names four-momenta without giving components, this tool declares the '
            'following reduced two-parton light-front chart. For each state choose a null conjugate '
            r'direction $\eta_s$ with $P_s\cdot\eta_s\ne0$ and transverse vectors '
            r'$e_{sa}\cdot P_s=e_{sa}\cdot\eta_s=0$, $e_{sa}\cdot e_{sb}=-\delta_{ab}$:',
            r'\[\widehat P_s=P_s-\frac{P_s^2}{2P_s\cdot\eta_s}\eta_s,\quad '
            r'k_s=x_s\widehat P_s+\kappa_{sx}e_{s1}+\kappa_{sy}e_{s2},\quad '
            r'k_{s,\mathrm{partner}}=P_s-k_s.\]',
            r'Thus $\widehat P_s^2=0$ and $x_s=k_s\cdot\eta_s/(P_s\cdot\eta_s)$. '
            'The small light-front component of the independent parton is integrated into the reduced LCDA '
            r'and set to zero in this hard-kernel prescription ($k_s\cdot\widehat P_s=0$). '
            'This is a declared factorization projection, not a quark on-shell condition. '
            'No further mass or transverse-momentum replacement is made in hard numerators or denominators. '
            'The physical hadron momentum is conserved exactly because the partner is its remainder. '
            'The null directions/bases remain symbolic until a frame is supplied; numerical evaluation '
            'requires them and compatible LCDA models.', r'\begin{align*}']
        for s,x,kt in zip(states,xs,ks):
            if s['kinematics']['kind'] != 'null_projection': continue
            suffix=labels[s['projector']]
            ind=notation.aliases.get(s['independent_parton'],symbol(s['independent_parton']))
            dep=notation.aliases.get(s['dependent_parton'],symbol(s['dependent_parton']))
            P=notation.aliases.get(s['momentum'],symbol(s['momentum']))
            lines.append(ind+' &= '+x+r'\widehat P_{'+suffix+r'}+\kappa_{'+suffix+r'x}e_{'+suffix+r'1}+\kappa_{'+suffix+r'y}e_{'+suffix+r'2},\qquad '+dep+'='+P+'-'+ind+r',\\')
        lines += [r'\end{align*}']
    for s in states:
        k=s['kinematics']
        if k['kind'] == 'null_projection': continue
        lines += ['For $M_{'+labels[s['projector']]+'}$ the declared components are retained:',r'\begin{align*}']
        if k['kind']=='backend_vectors':
            records=[v for v in k['vectors'] if v['id'] in (s['momentum'],s['independent_parton'])]
        else:
            records=[dict(p,id=p['momentum']) for p in k['partons']]
        for v in records:
            name=notation.aliases.get(v['id'],symbol(v['id']))
            lines.append(name+r' &= \bigl('+','.join(scalar(str(c)) for c in v['components'])+r'\bigr)_{(+,-,x,y)},\\')
        lines += [r'\end{align*}']
    lines += [r'\paragraph{Fourier normalization and $(2\pi)$ factors.}',
        'The measure above uses the existing plugin convention for each state:',
        r'\begin{align*}M_s(x,b)&=\int d^2\boldsymbol\kappa\,'
        r'e^{-i\boldsymbol\kappa\cdot\boldsymbol b}M_s(x,\boldsymbol\kappa),\\'
        r'M_s(x,\boldsymbol\kappa)&=\int\frac{d^2\boldsymbol b}{(2\pi)^2}\,'
        r'e^{i\boldsymbol\kappa\cdot\boldsymbol b}M_s(x,b).\end{align*}',
        r'Therefore $M_s(x,b=0)=\int d^2\boldsymbol\kappa\,M_s(x,\boldsymbol\kappa)$; '
        r'no transverse $(2\pi)^{-2}$ accompanies a matrix in this convention. '
        'The longitudinal Fourier factors and Jacobian are already in the reduced LCDA definition, '
        r'so the longitudinal measure is $dx_s$, not $dk_s^+/(2\pi)$. '
        'An equivalent convention, useful when comparing with a note that uses normalized transverse measures, is',
        r'\[\int[d\Pi]_{\mathrm{norm}}\equiv\int[d\Pi]\,(2\pi)^{-'+str(2*n)+r'},\qquad '
        r'\widetilde M_s=(2\pi)^2M_s.\]',
        r'With all $'+str(n)+r'$ external matrices replaced by $\widetilde M_s$, '
        r'$\int[d\Pi]_{\mathrm{norm}}\widetilde{\mathcal I}_g=\int[d\Pi]\mathcal I_g$. '
        'Changing only the measure would change the amplitude normalization. '
        'The library Dirac structures do not alone define a transverse DA model; '
        'the equations here fix its normalization and argument convention. '
        r'The LCDA constants $N_s$, decay constants, weak coefficients, rule phases and Wick sign '
        'remain in the integrand exactly once. They are not extra measure factors. '
        'No decay-rate phase space, loop integration, Fourier transformation or Sudakov factor is evaluated here.']
    return lines


def write_note(networks, target, *, diagram_pdf=None, measure=None):
    """Write editable raw-stage TeX. Compilation/review belongs to the calling AI."""
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    if not networks: raise ValueError('No raw amplitudes for note')
    for n in networks:
        if n['metadata'].get('lcda_stage') != 'symbolic':
            raise ValueError('Note input must be the symbolic LCDA stage')
    notation = NoteNotation(networks)
    flavor_terms={n['metadata']['flavor_component']['id']:n['metadata']['flavor_component']
                  for n in networks if n['metadata'].get('flavor_component')}
    lines = [r'\documentclass[11pt,a4paper]{article}', r'\usepackage[margin=18mm]{geometry}',
             r'\usepackage{amsmath,amssymb,mathtools,slashed,pdfpages,hyperref,graphicx}',
             r'\newsavebox{\pqcdspinbox}',
             r'\newcommand{\pqcdspinfit}[1]{\sbox{\pqcdspinbox}{$\displaystyle #1$}'
             r'\ifdim\wd\pqcdspinbox>.78\linewidth\resizebox{.78\linewidth}{!}{\usebox{\pqcdspinbox}}'
             r'\else\usebox{\pqcdspinbox}\fi}',
             r'\hypersetup{hidelinks}', r'\allowdisplaybreaks[1]', r'\setcounter{tocdepth}{1}',
             r'\numberwithin{equation}{section}', r'\title{Raw momentum-space amplitudes}',
             r'\author{PQCD Master: graph-derived symbolic LCDA stage}', r'\date{}',
             r'\begin{document}\maketitle', r'\begin{abstract}',
             'Each supplied graph is translated into an ordered momentum-space expression. '
             'LCDA matrices remain symbolic. All hard vertices, propagator numerators, '
             'denominators, colour indices and rule phases are displayed explicitly. '
             'Concrete twist structures are substituted only in the companion Python artifact. '
             'No Dirac trace is evaluated in either internal stage.', r'\end{abstract}',
             r'\tableofcontents', r'\section{Scope and conventions}',
             r'The expressions $\mathcal I_g$ below are projected momentum-space integrands. ' +
             ('Their external LCDA convolution measure is defined below. ' if measure else 'No external measure was supplied to this renderer. ') +
             'Repeated spinor, colour and Lorentz indices are summed. '
             r'The metric is $g=(1,-1,-1,-1)$, the gauge is Feynman, '
             r'$\sigma^{\mu\nu}=i[\gamma^\mu,\gamma^\nu]/2$, and propagators retain $+i0$. '
             'The declared matrix element fixes whether library weak coefficients and an insertion '
             'phase are present; the decomposition does not change those choices. '
             'Products inside a trace retain their graph-derived order. '
             r'Each $\operatorname{Tr}$ is a single ordered product; a product of separate traces '
             'is written only when the symbolic spin-index connections form separate cycles. '
             r'The QCD vertex is $ig_s\gamma^\mu T^a$, the quark propagator is '
             r'$i(\slashed r+m)/(r^2-m^2+i0)$, and the gluon propagator is '
             r'$-ig_{\mu\nu}\delta^{ab}/(\ell^2+i0)$. '
             'Their phases, the Wick sign, and the external normalizations are each retained once.',
             r'\paragraph{Declared matrix element.}',
             escape(str(networks[0]['metadata'].get('matrix_element', 'legacy declared current or -i H insertion'))),
             *([r'\paragraph{External flavor sum.}',
                'Each graph belongs to the displayed flavor component. The coefficient is included '
                'once in its integrand; the physical amplitude is their coherent sum. '
                'Outgoing bra coefficients are the conjugates of the declared ket coefficients.',
                escape(str(flavor_terms))] if flavor_terms else []),
             r'\paragraph{External-state and momentum dictionary.}',
             'The short symbols below are display aliases for the original diagram/YAML labels. '
             'They do not rename any quantity in the companion Python file. '
             'External parton momenta are physical incoming or outgoing momenta, while an internal '
             'fermion momentum follows its stored fermion arrow. The explicit signed routing '
             'in each graph fixes this distinction.']
    if notation.states:
        lines += [r'\begin{center}\begin{tabular}{llll}',
                  r'State key & Hadron momentum & Parton & Parton momentum\\\hline']
        for state in notation.states:
            for p in state.get('partons', []):
                lines.append(r'\texttt{' + escape(state['state']) + '} & $' +
                    notation.aliases[state['momentum']] + r'$ & $' + particle(p['constituent']) +
                    '$ & $' + notation.aliases[p['momentum']] + r'$ (\texttt{' + escape(p['momentum']) + r'})\\')
        lines += [r'\end{tabular}\end{center}', 'Hadron momentum labels in the diagram file:']
        for state in notation.states:
            lines.append(r'$' + notation.aliases[state['momentum']] + r'\equiv\texttt{' + escape(state['momentum']) + r'}$; ')
        lines += [r'\begin{gather*}']
        for state in notation.states:
            parts = '+'.join(notation.aliases[p['momentum']] for p in state.get('partons', []))
            lines.append(notation.aliases[state['momentum']] + '=' + parts + r',\\')
        initial = next((s for s in notation.states if s['state'] == 'initial'), None)
        finals = [s for s in notation.states if s['state'] != 'initial']
        if initial and finals:
            lines.append(notation.aliases[initial['momentum']] + '=' + '+'.join(notation.aliases[s['momentum']] for s in finals) + '.')
        lines += [r'\end{gather*}']
    lines += [r'\section{Symbolic LCDA projectors}',
             r'For each meson state $s$ we write $\Phi_s=N_sM_s$. '
             'The matrix symbol includes the retained DA functions and their Dirac structures, '
             'including any scalar external wave-function factor. Its definition is not expanded here. '
             r'At the original projector ports, '
             r'$\Phi_s^{c_o c_i}{}_{\alpha_o\alpha_i}=N_s\delta_{c_o c_i}(M_s)_{\alpha_o\alpha_i}$. '
             'The row and column follow the graph ports; incoming and outgoing states retain their '
             'own library phases. No additional transpose or conjugation is implied by the shorter name. '
             'This two-index formula applies to mesons; three-quark projectors are defined separately below.']
    for key, p in notation.projectors.items():
        if p.get('kind')=='baryon':
            lines+=baryon_projector_note(p,key,notation)
            continue
        norm = scalar(p['normalization'])
        color_norm = p.get('color_normalization', p.get('color', {}).get('normalization', '1'))
        if color_norm != '1': norm += r'\,\left(' + scalar(color_norm) + r'\right)'
        suffix = notation.suffixes[key]
        lines += [r'\paragraph{$' + notation.matrix(p['matrix']['name']) + r'$ (\texttt{' + escape(key) + '})}',
                  r'\[\Phi_{' + suffix + '}=' + notation.norm(key) + notation.matrix(p['matrix']['name']) +
                  r',\qquad ' + notation.norm(key) + '=' + norm + r'.\]',
                  'Retained twists: ' + escape(str(p.get('twists', p.get('cq_twist_labels', 'library selection')))) + r'.\par',
                  'Library source: ' + escape(p.get('source', 'declared projector')) + r'.\par']
        bound=p.get('field_binding')
        if bound:
            lines += ['Bound CQ fractions: '+escape(str(bound['fraction_substitution']))+r'.\par',
                'CQ transverse arguments: '+escape(str(bound['transverse_arguments']))+r'.\par',
                'Field-preserving charge conjugation applied: '+escape(str(bound['charge_conjugated']))+
                '; state factor '+escape(bound['state_phase'])+r'.\par',
                r'The inverse field matrices act on both original spinor slots, followed by '
                r'the graph row/column ordering. These operations are included in $M_{'+suffix+r'}$. '
                'Scalar DA arguments are substituted once; unitary C does not conjugate their complex phases. '+
                'Daughter momenta and their order are unchanged.']
    if any(f['expression'].get('op')=='ExternalPolarization' for f in networks[0]['factors']):
        lines += [r'\paragraph{Elementary photon and field strength.}',
            r'An outgoing photon contributes $\varepsilon_\mu^*(q)$; an incoming photon contributes '
            r'$\varepsilon_\mu(q)$. It has no LCDA, parton-fraction convolution or polarization sum. '
            r'With all vertex momenta incoming and fields proportional to $e^{-ipx}$, '
            r'$F_{\mu\nu}=-i(p_\mu A_\nu-p_\nu A_\mu)$. Thus the dipole matrix is '
            r'$-2i\sigma^{\lambda\mu}p_\lambda(1\pm\gamma_5)$. '
            r'For $G^a_{\mu\nu}$ the additional term is $+g_sf^{abc}A^b_\mu A^c_\nu$; '
            r'its two functional derivatives give the displayed two-gluon contact term. '
            r'The intrinsic operator prefactor and the declared insertion coefficient are included separately, each once.']
    if any(f['rule_id'] in ('three_gluon','four_gluon') for n in networks for f in n['factors']):
        lines += [r'\paragraph{Gluon self interactions.}',
            'The complete colour and Lorentz tensor is retained as one factor, including its internal sum. '
            'Every attached vertex momentum is incoming and is derived from the signed edge routing. '
            'Topological candidates with vanishing colour factors remain in the note.']
    if any(p.get('kind')=='baryon' for p in notation.projectors.values()):
        lines += spin_regrouping_note()
    if measure:
        lines += measure_note(measure, notation)
        if measure.get('elementary_states'):
            lines += ['The convolution measure above contains only the hadronic LCDA states. '
                'Elementary photons have fixed external momentum and contribute no integration variables.']
    lines += [r'\clearpage\section{Per-graph raw amplitudes}',
              'The graph order is identical to the input diagram collection. Colour-zero candidates '
              'are retained with their full colour tensors. Each formula uses its own dummy indices.']
    for number, n in enumerate(networks, 1):
        m = n['metadata']; gid = m['graph_id']; formula = GraphFormula(n, notation)
        reduction=m.get('pqcd_reduction')
        if reduction and reduction.get('applied'):
            lines += [r'\paragraph{Selected pQCD reduction.}',
                'The following labeled exchange contribution reuses the standard-topology tensor of '
                r'\texttt{'+escape(reduction['source_graph_id'])+'}. '
                'The diagram label and flavor weight are retained. Its displayed momenta and matrix '
                'chain belong to that representative topology; this is the explicitly selected '
                'pQCD prescription, not an additional Wick contraction or multiplicity factor.']
        lines += [(r'\clearpage' if number > 1 else '') + r'\subsection{Graph ' + str(number) + '}',
                  'Diagram key: ' + r'\texttt{' + escape(gid) + '}. Operator/current: $' +
                  operator(m.get('operator', m.get('current', 'declared current'))) + r'$.\par',
                  r'\begingroup\small\begin{align}' +
                  (r'\mathcal A_{'+str(number)+r'}={}&\int[d\Pi]\,\mathcal I_{'+str(number)+r'},\nonumber\\ ' if measure else '') +
                  r'\mathcal I_{' + str(number) + '}={}&' +
                  (r'\nonumber\\ &\times ').join(formula.lines()) + r'.\label{eq:g' + str(number) + r'}\end{align}\endgroup']
        if m.get('contracted_color_factor') is not None:
            lines.append('Exact contraction of the displayed colour tensor: $'+scalar(m['contracted_color_factor'])+'$.'+
                (r' Thus $\mathcal I_{'+str(number)+r'}=0$; the candidate expression is retained for traceability.' if m.get('color_zero') else '')+r'\par')
        if formula.internal:
            lines.append('Internal momenta (edge keys of the original diagram):')
            lines.append(r'\begin{align*}')
            for f in n['factors']:
                if f['id'] in formula.internal:
                    lines.append(formula.internal[f['id']] + ' &= ' + notation.momentum(f['bindings']['momentum']) +
                                 r'\qquad (\texttt{' + escape(f['id']) + r'}),\\')
            lines.append(r'\end{align*}')
    if diagram_pdf and Path(diagram_pdf).is_file():
        # Use a local copy so arbitrary user paths never become TeX commands.
        diagram_copy = target.parent / (target.stem + '.diagrams.pdf')
        shutil.copyfile(diagram_pdf, diagram_copy)
        lines += [r'\clearpage\section{Diagram catalogue}',
                  'The following pages reproduce the supplied diagram collection in the same graph order.',
                  r'\includepdf[pages=-,pagecommand={\thispagestyle{empty}},fitpaper=true]{' + diagram_copy.name + '}']
    lines.append(r'\end{document}')
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    return {'note_tex': str(target.resolve())}



def baryon_projector_note(p,key,notation):
    from .note_spin_contractions import projector_layout,term_label
    suffix=notation.suffixes[key];terms=p['matrix']['terms'];first=projector_layout(p)
    indices={'alpha':r'\alpha','beta':r'\beta','gamma':r'\gamma'}
    order=''.join(indices[x] for x in first['pair_order'])
    selected={k for k,v in notation.projectors.items() if v.get('kind')=='baryon'}
    keys=[s['state'] for s in notation.states if s['state'] in selected]
    keys+=sorted(selected-set(keys),key=lambda k:(k!='initial',k))
    term_key=term_label(keys.index(key)+1)
    m='M_{'+suffix+','+term_key+'}';e='E_{'+suffix+','+term_key+'}'
    if any(t['auxiliary_rank'] for t in terms):
        m+='^{\\lambda_{'+term_key+'}}';e+='^{\\lambda_{'+term_key+'}}'
    names=[t['external_spinor'] for t in terms]
    base='V' if all(n.startswith(('v_','vbar_')) for n in names) else 'U'
    u=(r'\bar '+base if first['row_spinor'] else base)+'_{'+suffix+(','+term_key if len(set(names))>1 else '')+'}'
    eu=u+e if first['row_spinor'] else e+u
    import sympy as sp
    definition=p['matrix_element'];cn=p['color_normalization']
    # Nc is fixed to three by the epsilon tensor. Simplify only the common
    # scalar; no DA, Dirac matrix, spinor or phase is altered.
    effective=sp.simplify(sp.sympify(p['normalization'],locals={'nc':sp.Integer(3),'Sqrt':sp.sqrt})*
                          sp.sympify(cn,locals={'sqrt':sp.sqrt}))
    norm=sp.latex(effective)
    lines=[r'\paragraph{Three-quark projector $Y_{'+suffix+r'}$ (\texttt{'+escape(key)+'})}',
        r'\begin{align*}\Phi_{'+suffix+r'}^{abc}{}_{\alpha\beta\gamma}&=N_{'+suffix+r'}\epsilon^{abc}Y_{'+suffix+r'}{}_{\alpha\beta\gamma},\qquad N_{'+suffix+'}='+norm+r',\\',
        'Y_{'+suffix+r'}{}_{\alpha\beta\gamma}&=\sum_{'+term_key+'=1}^{'+str(len(terms))+'}'+
        (r'\sum_{\lambda_{'+term_key+'}}' if any(t['auxiliary_rank'] for t in terms) else '')
        +r'\bigl['+m+r'\bigr]_{'+order+r'}\,\bigl['+eu+r'\bigr]_\gamma.\end{align*}',
        'The displayed term label pairs the two CQ factors of exactly one term. '
        r'The same term label and the same suppressed transverse components occur in both factors. '
        'A term without a transverse index has no extra component sum. '
        'The external spinor is retained; no spin sum, transpose, adjoint, or twist structure is inserted in this note. '
        'Scalar DA factors belong to the paired symbolic matrices. Their explicit CQ definitions are in the Python artifact.',
        r'\begin{center}\begin{tabular}{llll}','$'+term_key+r'$ & CQ term & Spinor component & Transverse sums\\\hline']
    for i,t in enumerate(terms,1):
        name=t['external_spinor'];projection='+' if '_plus' in name else '-' if '_minus' in name else ''
        short=(r'\bar '+base if t['row_spinor'] else base)+'_{'+suffix+'}'+('^{'+projection+'}' if projection else '')
        lines.append(str(i)+r' & \texttt{'+escape(t['label'])+'} & $'+short+'$ & '+str(t['auxiliary_rank'])+r'\\')
    lines += [r'\end{tabular}\end{center}',
        r'\begin{minipage}{\linewidth}Binding to the original graph/YAML parton order (also the epsilon order):',r'\begin{center}\begin{tabular}{lll}',r'CQ slot & Constituent & Momentum\\\hline']
    for b in p['slot_binding']:
        lines.append('$'+indices[b['slot']]+'$ & $'+particle(b['constituent'])+'$ & $'+notation.aliases[b['momentum']]+r'$\\')
    lines += [r'\end{tabular}\end{center}\end{minipage}\par',
        r'The colour convention is $\epsilon^{123}=+1$ and $\epsilon^{abc}\epsilon^{abc}=6$. '
        'No permutation of the declared quark order is made. A changed order requires a consistently permuted CQ projector.']
    a=scalar(definition['prefactor'])
    lines += [r'\paragraph{Matrix-element definition for this state.}',
        r'\[W_{'+suffix+r'}^{abc}{}_{\alpha\beta\gamma}='+definition['operator_latex']+r'.\]',
        r'\begin{align*}\mathcal Q_{'+suffix+r'}&=a_{'+suffix+r'}\epsilon_{abc}W_{'+suffix+r'}^{abc},\qquad a_{'+suffix+'}='+a+r',\\',
        r'\mathcal Q_{'+suffix+'}&='+scalar(p['normalization'])+'Y_{'+suffix+r'},\qquad '
        r'\Phi_{'+suffix+r'}^{abc}=\frac{\epsilon^{abc}}{6a_{'+suffix+r'}}\mathcal Q_{'+suffix+r'}.\end{align*}',
        r'Here $\mathcal Q$ denotes the complete CQ right-hand side, including its stored prefactor. '
        r'The open projector $\Phi$ is the same matrix element $W$, with the same Fourier transformation applied. '
        r'All omitted spinor indices and Fourier integrations agree on both sides. '
        r'The fixed factor $1/(6a)$ follows from $\epsilon_{abc}\epsilon^{abc}=6$ at $N_c=3$; '
        r'it is applied once in $N_{'+suffix+r'}$, and is not a new physical input. '
        'No DA, decay constant, polarization sum or identical-flavour factorial is rescaled.']
    for reference in definition['references']:
        lines.append('Definition reference: '+escape(reference['doi'])+'; equations '+
            escape(', '.join(reference['equations']))+
            ('; PDF pages '+escape(', '.join(map(str,reference['pdf_pages']))) if reference['pdf_pages'] else '')+r'.\par')
    provenance={'explicit_source_definition':'explicit source definition',
        'matched_source_basis':'matched to the source spin basis',
        'flavor_extension_of_source_basis':'flavour extension of the source spin basis'}
    lines.append('Definition provenance: '+provenance[definition['definition_status']]+r'.\par')
    for note in definition['notes'][3:]:
        lines.append(escape(note)+r'\par')
    lines += ['Library source: '+escape(p['source'])+r'.\par']
    return lines


def baryon_measure_note(measure,notation):
    from .convolution_measure import independent_charts
    states=measure['states'];d=measure['mass_dimension']
    lines=[r'\paragraph{External LCDA convolution.}',
        r'Each $n$-parton state has $n-1$ independent fractions and transverse two-vectors. '
        'A three-quark state uses the simplex, with its dependent fraction fixed by the sum rule:',
        r'\[\int[d\Pi]_s=\int_0^1 dx_{s1}\int_0^{1-x_{s1}}dx_{s2}'
        r'\int_{\mathbb R^2}d^2\kappa_{s1}\int_{\mathbb R^2}d^2\kappa_{s2},\quad x_{s3}=1-x_{s1}-x_{s2}.\]',
        r'A meson uses $\int_0^1 dx_s\int_{\mathbb R^2}d^2\kappa_s$. '
        r'The total measure is $[d\Pi]=\prod_s[d\Pi]_s$, with fixed external hadron momenta and no decay phase space. '
        'The overall momentum delta distribution has been stripped. The heavy initial constituent is dependent; '
        'otherwise the last declared parton is dependent. There is no second integration over that parton.',
        r'\begin{center}\small\begin{tabular}{lll}',r'Independent momentum & Fraction key & Transverse keys\\\hline']
    for s in states:
        for c in independent_charts(s):
            lines.append('$'+notation.aliases[c['independent_parton']]+r'$ & \texttt{'+escape(c['fraction'])+r'} & \texttt{'+escape(', '.join(c['transverse_components']))+r'}\\')
    lines += [r'\end{tabular}\end{center}',
        r'\paragraph{Declared light-front projection.}',
        r'For states with unspecified parton components choose $\eta_s^2=0$, $P_s\cdot\eta_s\ne0$, '
        r'$e_{sa}\cdot P_s=e_{sa}\cdot\eta_s=0$ and $e_{sa}\cdot e_{sb}=-\delta_{ab}$. Then',
        r'\begin{align*}\widehat P_s&=P_s-\frac{P_s^2}{2P_s\cdot\eta_s}\eta_s,\\'
        r'k_{sj}&=x_{sj}\widehat P_s+\kappa_{sjx}e_{s1}+\kappa_{sjy}e_{s2}\quad(j\text{ independent}),\\'
        r'k_{s,\mathrm{dep}}&=P_s-\sum_{j\text{ independent}}k_{sj}.\end{align*}',
        r'This sets $k_{sj}\cdot\widehat P_s=0$ for independent partons in the reduced LCDA prescription. '
        'It is not an on-shell condition. The complete hadron momentum is conserved. '
        'Hard numerators and denominators receive no additional replacement. '
        'Explicit YAML light-cone components, when present, take precedence and are retained in the companion data.',
        r'\paragraph{Arguments and Fourier normalization.}',
        'All paired matrices for a state depend on the same independent variables in the table; '
        'dependent longitudinal and transverse arguments follow the sum rules. '
        r'The convention for each independent transverse pair is '
        r'$\Phi(b)=\int d^2\kappa\,e^{-i\kappa\cdot b}\Phi(\kappa)$, '
        r'with inverse measure $d^2b/(2\pi)^2$. Thus the displayed measure has no transverse $(2\pi)^{-2}$. '
        r'An equivalent normalized measure multiplies the full measure by $(2\pi)^{-'+str(d)+r'}$ '
        r'and multiplies each $n$-parton projector by $(2\pi)^{2(n-1)}$. '
        r'Longitudinal Fourier/Jacobian factors belong to the reduced DA definitions. '
        'LCDA prefactors, colour restoration, vertex phases and weak coefficients occur once in the integrand. '
        'The convolution remains unevaluated; no transverse model, spinor polarization, Fourier transformation or Sudakov factor is supplied by this raw stage.']
    return lines



def spin_regrouping_note():
    return [r'\paragraph{Explicit traces and external spinor chains.}',
        'For each graph the note temporarily resolves each symbolic three-spinor projector into '
        'its paired matrix, external matrix and external spinor. Every two-index matrix retains '
        'the original row/column ports. Following these connections gives one trace per closed '
        'component and one external-spinor bilinear per open component. '
        'A reversed traversal gives an ordinary transpose, including reversal of matrix order. '
        'It gives neither an adjoint nor an additional fermionic sign. '
        'The Wick sign and all hard tensors remain those of the original amplitude.',
        r'For example, one direct connection with paired components '
        r'$(M_b)_{\gamma\beta}$ and $(M_i)_{\gamma\prime\beta\prime}$ obeys',
        r'\[\sum_{\beta,\gamma,\beta\prime,\gamma\prime}'
        r'(H_u)_{\beta\prime\beta}(H_d)_{\gamma\prime\gamma}'
        r'(M_b)_{\gamma\beta}(M_i)_{\gamma\prime\beta\prime}'
        r'=\operatorname{Tr}[H_uM_b^TH_d^TM_i].\]',
        r'The third direct line becomes $\bar U E_i H_b U_b$ when the initial '
        'external matrix is the identity. Exchange connections can instead join both diquark '
        'matrices into the open bilinear, with no separate diquark trace. '
        'The note derives each case from endpoints; it does not impose this example on all graphs. '
        r'All displayed hard chains are expanded into their actual matrices. '
        r'A single scoped term sum ($i,j,\ldots$ in state order) pairs the M and E matrices of each state. '
        'An additional shared component sum is shown only for terms that have transverse indices. '
        'When a projected external spinor varies by CQ term, its term label is retained. '
        'No polarization sum is taken. These identities change only the readable note; '
        'the companion Python artifact continues to contract the original indexed tensors. '
        'No Dirac trace or concrete LCDA structure is evaluated in this rearrangement.']
