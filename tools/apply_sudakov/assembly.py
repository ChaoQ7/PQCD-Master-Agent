"""One stage-four projection -> Fourier -> evolution -> convolution pipeline.

Coordinates bind already-produced conventions. They do not calculate
any upstream graph, tensor, trace or Wick sign. Every supported external state
uses the same graph/LCDA loop and the same component coefficient solver.
"""
from copy import deepcopy
from pathlib import Path
import hashlib
import json

from symbolic.engine_api import scalar as sp, substitute, NAME
from tools.common import RESOURCES
from tools.convolution_measure import from_plan, independent_charts, FOURIER
from tools.physical_projection import assemble as project_amplitudes, Expressions
from tools.projection_checks import normal
from tools.strategy import decomposed, configure, mode
from tools.hard_approximations import parse as parse_approximations, bind as bind_approximations, apply as apply_approximations, free_symbols as hard_symbols
from tools.numeric_evaluate.wilson import bindings as wilson_bindings, provenance as wilson_provenance
from tools.numerical_parameters import merge as merge_parameters, resolve as resolve_parameters
from .engine import ConvolutionStage
from .jet import plan_states, graph_jet_decision
from .fourier import transform, radial_transform


def norm2(pair):return normal(sum((v*v for v in pair),sp.S.Zero))
def absvalue(x):return (getattr(sp,'Abs',None) or sp.SCALAR_FUNCTIONS['Abs'])(x)


def strip_denominators(value, denominators):
    """Remove the saved product without expanding a rational sum into poles.

    Producer normalizers may store an expanded polynomial denominator with a
    rational multiple. Proportionality is established by an exact polynomial
    identity, never by accepting a numerical sample as an identity.
    """
    product=sp.expand(sp.prod(denominators))
    def scalar(v):
        if v==0:return sp.S.Zero
        n,d=v.as_numer_denom()
        symbols=sorted(product.free_symbols|d.free_symbols,key=str)
        for shift in range(1,4):
            point={x:sp.Integer(i+shift) for i,x in enumerate(symbols)}
            a,b=substitute(d,point),substitute(product,point)
            if b==0:continue
            ratio=a/b
            if sp.expand(d-ratio*product)==0:return n/ratio
        cancel=getattr(sp,'cancel',None) or sp.Cancel
        return cancel(v*product)
    return value.applyfunc(scalar) if isinstance(value,sp.MatrixBase) else scalar(value)


class PlanCoordinates:
    def __init__(self,plan,payload,wavefunction_names=None):
        from tools.tensor_reduction import Context
        self.measure=from_plan(plan)
        self.context=Context(plan,[e['tensor_contraction'] for e in payload['amplitudes']],check_declared_momenta=False)
        self.context.expr=Expressions(self.context)
        self.expr=self.context.expr
        self.states=plan_states(plan)
        self.process=dict(states=self.states,gs_power=plan['calculation']['gs_power'])
        self.momenta=self.context.vectors
        self.pairs=[];self.impacts=[];self.state_impacts={};self.scales={};self.bindings={}
        da_names=sorted({n for e in payload['amplitudes'] for row in e.get('lcda_decomposition',{}).get('components',{}).values() for selection in row['selections'] for n in selection.get('distribution_names',[])})
        self.wavefunction_names=({name:wavefunction_names[name] for name in da_names} if wavefunction_names is not None
                                  else {name:'PhiHat'+str(i+1) for i,name in enumerate(da_names)})
        self.distribution_names=set(da_names)
        for s in self.measure['states']:
            charts=independent_charts(s);bs=[]
            for j,c in enumerate(charts,1):
                self.pairs.append(tuple(self.context.read(k) for k in c['transverse_components']))
                b=tuple(sp.Symbol('b_'+s['state']+'_'+str(j)+'_'+a) for a in ('x','y'))
                self.impacts.append(b);bs.append(b)
            self.state_impacts[s['state']]=bs
            if s['kinematics']['kind']=='null_projection':
                # Use exactly the light-front chart already declared in stage two.
                P=sp.Matrix([sp.Symbol(s['momentum']+'_'+str(i)) for i in range(4)])
                eta=self.context.vector(s['kinematics']['reference'])
                basis=[self.context.vector(e) for e in s['kinematics']['transverse_basis']]
                dot=lambda a,b:a[0]*b[0]-sum(a[i]*b[i] for i in range(1,4))
                p=P-dot(P,P)*eta/(2*dot(P,eta));vectors=[]
                for c in charts:
                    v=self.context.read(c['fraction'])*p+sum((self.context.read(k)*e for k,e in zip(c['transverse_components'],basis)),sp.zeros(4,1))
                    vectors.append(v)
                    self.bindings.update(zip([sp.Symbol(c['independent_parton']+'_'+str(i)) for i in range(4)],list(v)))
                dep=P-sum(vectors,sp.zeros(4,1))
                self.bindings.update(zip([sp.Symbol(s['dependent_parton']+'_'+str(i)) for i in range(4)],list(dep)))
                # eta is the normalized conjugate light-front reference. Q is
                # left symbolic rather than assigning a meson rest-frame scale.
                fractions={c['independent_parton']:self.context.read(c['fraction']) for c in charts}
                fractions[s['dependent_parton']]=1-sum(fractions.values(),sp.S.Zero)
                for name,x in fractions.items():self.scales[name]=('eta_'+s['state'],absvalue(x*dot(p,eta)))
        self.collinear=dict.fromkeys([v for pair in self.pairs for v in pair],sp.S.Zero)
        self.momenta={k:substitute(v,self.bindings) for k,v in self.momenta.items()}
        self.context.vectors={k:substitute(v,self.collinear) for k,v in self.momenta.items()}
        approximations=parse_approximations(plan)
        # The existing collinear numerator reduction precedes the declared,
        # ordered substitutions. Record every actual hard-kernel operation.
        self.numerator_operations=([{str(k):'0' for k in self.collinear}] if self.collinear else [])+approximations['numerator']
        self.denominator_operations=approximations['denominator']
        self._numerator_operations=bind_approximations(self.numerator_operations,self.read)
        self._denominator_operations=bind_approximations(self.denominator_operations,self.read)
        self.numerical={}
        self.radial_variables=[]
        self.scalar_bindings={};self.radial_wavefunctions=True
        from tools.common import LCDA_LIBRARY
        models={}
        for path in sorted(LCDA_LIBRARY.glob('NLCDA_*.cq')):
            for model in json.loads(path.read_text()):models[model['name']]=(model,path)
        for entry in payload['amplitudes']:
            for factor in entry['tensor_contraction']['factors']:
                if factor.get('rule_id')!='external_projector':continue
                projector=factor['projector'];sid=projector['state']
                selected=models.get(projector['lcda'])
                if selected is None:
                    self.radial_wavefunctions=False;continue
                model,path=selected
                fraction_names=projector.get('momentum_fractions',{}).get('variables',[])
                for original,alias in projector['symbol_aliases'].items():
                    if alias not in self.wavefunction_names:continue
                    if original not in model['distributions']:continue
                    self.scalar_bindings[alias]=dict(state=model['name'],distribution=original,
                        coordinates=model['variables'],path=str(path),fraction_names=fraction_names)
        if set(self.wavefunction_names)!=set(self.scalar_bindings):self.radial_wavefunctions=False
        self.fraction_limits=[(self.context.read(v['symbol']),self.context.read(v['lower']),self.context.read(v['upper']))
                              for v in self.measure['variables'] if v['dimension']==0]

    def bind(self,v):return substitute(v,self.bindings) if self.bindings else v
    def numerator(self,v):
        return apply_approximations(v,[self.bindings]+self._numerator_operations,distributions=self.wavefunction_names)
    def denominator(self,v):
        return apply_approximations(v,[self.bindings]+self._denominator_operations,distributions=self.wavefunction_names)
    def read(self,text):return self.expr.read(text)
    def wave(self,distribution,entry):
        mapping={}
        selections=entry.get('lcda_decomposition',{}).get('components',{})
        names={n:s['state'] for row in selections.values() for s in row['selections'] for n in s.get('distribution_names',[])}
        charts={s['state']:s for s in self.measure['states']}
        saved=entry.get('lcda_decomposition',{}).get('distribution_arguments',{})
        def walk(node):
            name=str(node) if isinstance(node,sp.Symbol) else getattr(node,'get_name',lambda:None)()
            if name is None:name=getattr(getattr(node,'func',None),'__name__',None)
            if name in names:
                state=names[name];s=charts[state]
                arguments=saved.get(state,{}).get(name)
                if arguments is None:
                    args=[self.read(c['fraction']) for c in independent_charts(s)]+[x for b in self.state_impacts[state] for x in b]
                else:
                    # k_CQ=A k_plan has b_CQ=A^{-T} b_plan. The library
                    # valence charts here are endpoint permutations (A^{-T}=A
                    # for two fields); general matrices are solved exactly.
                    charts_state=independent_charts(s);rank=len(charts_state)
                    fractions=[self.read(t) for t in arguments[:rank]]
                    ks=[self.read(c['transverse_components'][0]) for c in charts_state]
                    canonical=[self.read(arguments[rank+2*i]) for i in range(rank)]
                    A=sp.Matrix([[v.diff(k) for k in ks] for v in canonical])
                    if any(normal(v-sum(A[i,j]*ks[j] for j in range(rank)))!=0 for i,v in enumerate(canonical)):
                        raise ValueError('Nonlinear saved LCDA transverse chart: '+name)
                    dual=A.inv().T
                    bs=self.state_impacts[state]
                    impacts=[sum(dual[i,j]*bs[j][axis] for j in range(rank)) for i in range(rank) for axis in range(2)]
                    args=fractions+impacts
                binding=self.scalar_bindings.get(name)
                if binding is not None:
                    rank=len(independent_charts(s))
                    variables=dict(zip(binding['fraction_names'],args[:rank]))
                    if rank==1:variables['b']=sp.sqrt(sum(v*v for v in args[rank:]))
                    # Other CQ variables are external numerical inputs, such as
                    # complex time-like form factors; never infer or drop them.
                    args=[variables.get(v,sp.Symbol(v)) for v in binding['coordinates']]
                    self.numerical.setdefault('lcda_bindings',{})[self.wavefunction_names[name]]={
                        k:v for k,v in binding.items() if k!='fraction_names'}
                mapping[node]=sp.Function(self.wavefunction_names[name])(*args)
            else:
                for a in getattr(node,'args',()):walk(a)
        walk(distribution)
        return substitute(distribution,mapping)


def _documents(cxz):
    from tools.generate_diagrams.engine import read_documents
    manifest=json.loads(cxz.with_suffix('.inputs.json').read_text())
    docs=read_documents(cxz)
    if 'diagrams' in manifest:
        from tools.generate_diagrams.engine import stored_internal_lines
        return {g['id']:dict(g,endpoint_document=docs[g['document']],
                internal_lines=stored_internal_lines(docs[g['document']])) for g in manifest['diagrams']}
    name=manifest['topologies']
    if Path(name).name!=name:raise ValueError('Topology file must be a CXZ sibling')
    graphs=json.loads((cxz.parent/name).read_text())['graphs']
    if len(docs)!=len(graphs):raise ValueError('Saved graph and topology counts differ')
    return {g['id']:dict(g,endpoint_document=doc) for g,doc in zip(graphs,docs)}


def _kernel(coords,denominators,graph,profile,entry=None):
    stage=ConvolutionStage();stage.definitions=coords.context;stage.source_profile=profile
    threshold_context=dict(graph=graph,coords=coords,entry=entry or {},denominators=denominators,
                           profile=profile,pair_states=getattr(coords,'two_meson_lcda_states',{}))
    # An evaluated angular integral is an optimization of the same Fourier
    # definition. Failure of its quadratic pattern falls back to the general
    # parameter transform, never to a coefficient-only workflow.
    radial=None
    if getattr(coords,'radial_wavefunctions',False) and all(len(bs)==1 for bs in coords.state_impacts.values()):
        radii=[sp.Symbol('b'+str(i+1)) for i in range(len(coords.pairs))]
        radial=radial_transform(denominators,coords.pairs,radii)
    k=radial or transform(denominators,coords.pairs,coords.impacts)
    if radial:
        # All factors other than the hard kernel depend only on each radius.
        # These substitutions evaluate those radial factors after the exact
        # angular integral; they do not set the two Fourier vectors parallel.
        k['impact_substitutions']={v:(r if axis==0 else sp.S.Zero)
            for pair,r in zip(coords.impacts,k['effective_radii']) for axis,v in enumerate(pair)}
        radii=k['independent_radii']
        coords.radial_variables=sorted(set(coords.radial_variables)|{str(r) for r in radii})
    sub=k['impact_substitutions'];impacts={}
    for state,bs in coords.state_impacts.items():
        bs=[tuple(substitute(v,sub) for v in pair) for pair in bs]
        distances=[sp.sqrt(norm2(b)) for b in bs]
        distances += [sp.sqrt(norm2(tuple(a-c for a,c in zip(bs[i],bs[j])))) for i in range(len(bs)) for j in range(i)]
        impacts[state]=sp.Max(*distances) if len(distances)>1 else distances[0]
    inverse=[1/b for b in impacts.values() if b!=0]
    # epsilon is retained for Fourier continuation but not inside the real t.
    virtualities=[substitute(v,{x:sp.S.Zero for x in v.free_symbols if str(x) in ('epsilon','i0')}) for v in k['longitudinal_virtualities']]
    hard=[sp.sqrt(absvalue(v)) for v in virtualities]+inverse
    if not hard:raise ValueError('Graph has no hard virtuality or nonlocal impact distance')
    k['t']=sp.Max(*hard);k['state_impact_parameters']=impacts
    jet=graph_jet_decision(graph['endpoint_document'],coords.states,profile['topology_jet_rules'])
    k['jet_decision']=jet;k['threshold_x']=coords.read(jet['argument_text']) if jet['included'] else None
    k['threshold_route']=dict(jet.get('route',{}),graph_id=graph['id'])
    from .threshold_binding import bind
    bind(k,**threshold_context)
    k['limits']=coords.fraction_limits+[(v,-sp.oo,sp.oo) for pair in k['independent_impacts'] for v in pair]
    k['measure']=sp.S.One
    if radial:
        k['limits']=coords.fraction_limits+[(r,sp.S.Zero,sp.oo) for r in radii]
        k['measure']=sp.prod(radii)
    # The evolution assembler only needs resolved partons, momenta and reading.
    stage.definitions=coords
    return k,stage


def _coupling(value):
    return substitute(value,{s:sp.sqrt(4*sp.pi) for s in value.free_symbols if str(s)=='gs'})


def assemble(plan,strategy,payload,objects,source,strategy_path,cxz,save,lookup):
    from tools.flavor_components import has_components, expand, effective_plan
    if any(e.get('pqcd_reduction',{}).get('role_bindings') for e in payload['amplitudes']):
        return _assemble_roles(plan,strategy,payload,objects,source,strategy_path,cxz,save,lookup)
    if not has_components(plan):
        return _assemble_single(plan,strategy,payload,objects,source,strategy_path,cxz,save,lookup)
    grouped={b['id']:[] for b in expand(plan)}
    for entry in payload['amplitudes']:
        info=entry.get('flavor_component')
        if not info or info['id'] not in grouped:
            raise ValueError('A declared flavor sum requires a saved component ID on every amplitude')
        grouped[info['id']].append(entry)
    all_names=sorted({n for e in payload['amplitudes'] for row in e.get('lcda_decomposition',{}).get('components',{}).values()
                      for selection in row['selections'] for n in selection.get('distribution_names',[])})
    wavefunctions={name:'PhiHat'+str(i+1) for i,name in enumerate(all_names)}
    graphs=_documents(cxz);results=[];component_records=[]
    for branch in expand(plan):
        cid=branch['id'];entries=grouped[cid]
        info={k:v for k,v in branch.items() if k!='plan'}
        info['graph_count']=len(entries);component_records.append(info)
        if not entries:continue
        ids={e['graph_id'] for e in entries}
        branch_plan=effective_plan(plan,entries[0]['tensor_contraction'])
        result=_assemble_single(branch_plan,strategy,dict(payload,amplitudes=entries),
            {k:v for k,v in objects.items() if k in ids},source,strategy_path,cxz,save,lookup,
            graph_subset={k:v for k,v in graphs.items() if k in ids},wavefunction_names=wavefunctions)
        if result['status']!='assembled':return result
        for row in result['amplitudes']:row['flavor_component']=deepcopy(info)
        results.append(result)
    if not results:raise ValueError('No flavor component supplied a convolution amplitude')
    combined=deepcopy(results[0]);combined['amplitudes']=[];totals={};numerical={};radial=set()
    for result in results:
        combined['amplitudes'].extend(result['amplitudes'])
        for key,value in result['totals'].items():totals.setdefault(key,[]).append(lookup(value))
        numerical=merge_parameters(numerical,result['numerical'])
        radial.update(result['radial_variables'])
    combined.update(totals={k:save(sum(v,sp.S.Zero)) for k,v in totals.items()},numerical=numerical,
        radial_variables=sorted(radial),wavefunction_names=wavefunctions,flavor_components=component_records,
        flavor_sum='coherent amplitude sum; component coefficients already included upstream exactly once')
    return combined


def _assemble_roles(plan,strategy,payload,objects,source,strategy_path,cxz,save,lookup):
    """Consume saved physical-role bindings; do not repeat stage-two matching."""
    from tools.flavor_components import effective_plan,has_components,expand
    groups={};origins={};names=set()
    for entry in payload['amplitudes']:
        network=entry['tensor_contraction'];bound=effective_plan(plan,network)
        key=json.dumps([bound['kinematics'],bound['task']['description']['process']],sort_keys=True)
        if key not in groups:groups[key]=dict(plan=bound,entries=[])
        groups[key]['entries'].append(entry)
        for factor in network['factors']:
            p=factor.get('projector',{})
            for name,origin in p.get('pqcd_distribution_origins',{}).items():
                if name in origins and origins[name]!=origin:raise ValueError('Conflicting saved numerical DA origin: '+name)
                origins[name]=origin
        names.update(n for row in entry.get('lcda_decomposition',{}).get('components',{}).values()
                     for selection in row['selections'] for n in selection.get('distribution_names',[]))
    base={name:'PhiHat'+str(i+1) for i,name in enumerate(sorted({origins.get(n,n) for n in names}))}
    wavefunctions={name:base[origins.get(name,name)] for name in sorted(names)}
    graphs=_documents(cxz);results=[];role_records=[]
    for group in groups.values():
        entries=group['entries'];ids={e['graph_id'] for e in entries}
        result=_assemble_single(group['plan'],strategy,dict(payload,amplitudes=entries),
            {gid:objects[gid] for gid in ids},source,strategy_path,cxz,save,lookup,
            graph_subset={gid:graphs[gid] for gid in ids},wavefunction_names=wavefunctions)
        if result['status']!='assembled':return result
        info={e['graph_id']:e.get('flavor_component') for e in entries}
        for row in result['amplitudes']:
            if info[row['graph_id']]:row['flavor_component']=deepcopy(info[row['graph_id']])
        results.append(result)
        role_records.append(dict(graph_ids=sorted(ids),kinematics=deepcopy(group['plan']['kinematics'])))
    if not results:raise ValueError('No amplitudes supplied saved PP role bindings')
    combined=deepcopy(results[0]);combined['amplitudes']=[];totals={};numerical={};radial=set()
    for result in results:
        combined['amplitudes'].extend(result['amplitudes'])
        for key,value in result['totals'].items():totals.setdefault(key,[]).append(lookup(value))
        numerical=merge_parameters(numerical,result['numerical']);radial.update(result['radial_variables'])
    order={e['graph_id']:i for i,e in enumerate(payload['amplitudes'])}
    combined['amplitudes'].sort(key=lambda e:order[e['graph_id']])
    combined.update(totals={k:save(sum(v,sp.S.Zero)) for k,v in totals.items()},numerical=numerical,
        radial_variables=sorted(radial),wavefunction_names=wavefunctions,external_role_bindings=role_records)
    if has_components(plan):
        combined['flavor_components']=[dict({k:v for k,v in branch.items() if k!='plan'},
            graph_count=sum(e.get('flavor_component',{}).get('id')==branch['id'] for e in payload['amplitudes'])) for branch in expand(plan)]
        combined['flavor_sum']='coherent amplitude sum; destination component weights already included upstream once'
    return combined


def _assemble_single(plan,strategy,payload,objects,source,strategy_path,cxz,save,lookup,*,graph_subset=None,wavefunction_names=None):
    graphs=_documents(cxz) if graph_subset is None else graph_subset
    if set(graphs)!=set(objects):raise ValueError('CXZ and supplied amplitude graph IDs differ')
    # Consume the representative selected upstream, including its topology for
    # jet routing. Mixing a reused tensor with the original exchange topology
    # would assign the wrong endpoint to the same hard denominator.
    selected={e['graph_id']:e.get('pqcd_reduction') for e in payload['amplitudes'] if e.get('pqcd_reduction',{}).get('applied')}
    if selected:
        all_graphs=_documents(cxz);graphs=deepcopy(graphs)
        for gid,reduction in selected.items():
            graph=deepcopy(reduction.get('representative_graph') or all_graphs[reduction['source_graph_id']])
            graph['id']=gid
            graphs[gid]=graph
    coords=PlanCoordinates(plan,payload,wavefunction_names)
    from .threshold_binding import two_meson_states
    coords.two_meson_lcda_states=two_meson_states(plan,payload)
    profile=json.loads((RESOURCES/'configs/sudakov_source.json').read_text())
    from tools.numerical_parameters import from_plan as plan_parameters
    validation_path = Path(source).parent.parent/'planning_validation.json'
    frozen_line_shape = None
    if validation_path.is_file():
        checks = json.loads(validation_path.read_text(encoding='utf-8')).get('checks', [])
        frozen_line_shape = next((row['line_shape'] for row in checks
                                  if row['kind']=='numerical.p_wave_inputs' and 'line_shape' in row), None)
    requested,line_shape=plan_parameters(plan, frozen_line_shape=frozen_line_shape)
    # A source profile supplies defaults, never overrides established inputs.
    # Resolve evolution before graph assembly so notes and jet records use the
    # same explicit YAML values that will be passed to the numerical tool.
    profile['evolution']=resolve_parameters(coords.numerical,requested,scheme='source')['evolution']
    reduced={};entries=deepcopy(payload);contexts={}
    for entry in entries['amplitudes']:
        gid=entry['graph_id'];obj=objects[gid];den=sp.prod(obj['denominators'])
        entry['current']=entry.get('current') or entry.get('tensor_contraction',{}).get('metadata',{}).get('current')
        def numerator(v):
            n=_coupling(coords.numerator(strip_denominators(v,obj['denominators'])))
            if hard_symbols(n,distributions=coords.distribution_names) & set(coords.collinear):
                raise ValueError('Fourier requires transverse-independent numerators after declared approximations')
            return n
        reduced[gid]=dict(expression=numerator(obj['expression']),denominators=[],
            open_spinor_coefficients={n:numerator(v) for n,v in obj.get('open_spinor_coefficients',{}).items()},
            lcda_components={n:dict(part,coefficient=numerator(part['coefficient']),
                open_spinor_coefficients={c:numerator(v) for c,v in part.get('open_spinor_coefficients',{}).items()})
                for n,part in obj.get('lcda_components',{}).items()})
        contexts[gid]=coords.context
    if decomposed(strategy):
        result=project_amplitudes(plan,strategy,entries,reduced,source,strategy_path,save=save,contexts=contexts)
        if result['status']!='projected':return result
    else:
        result=dict(amplitudes=[],strategy=strategy,mode=mode(strategy),algebra_backend=payload['algebra_backend'],symbol_engine=NAME,
                    matrix_element=payload.get('matrix_element'),input_hashes=payload['input_hashes'])
        for entry in entries['amplitudes']:
            gid=entry['graph_id'];obj=reduced[gid]
            def kept(value,matrices):
                targets=matrices or {'matrix' if isinstance(value,sp.MatrixBase) else 'scalar':value}
                return {chain:dict(observables={('component_'+str(i+1)):save(v) for i,v in enumerate(list(t) if isinstance(t,sp.MatrixBase) else [t])}) for chain,t in targets.items()}
            result['amplitudes'].append(dict(graph_id=gid,current=entry.get('current'),normalization=entry.get('normalization'),
                projections=kept(obj['expression'],obj['open_spinor_coefficients']),lcda_projections={
                    n:dict(distribution_product=save(row['distribution_product']),projections=kept(row['coefficient'],row.get('open_spinor_coefficients',{})))
                    for n,row in obj['lcda_components'].items()}))
    totals={}
    for record,entry in zip(result['amplitudes'],payload['amplitudes']):
        if entry.get('pqcd_reduction'):
            record['pqcd_reduction']=deepcopy(entry['pqcd_reduction'])
        gid=record['graph_id'];graph=graphs[gid];obj=objects[gid]
        denominators=[coords.denominator(d) for d in obj['denominators']]
        kernel,stage=_kernel(coords,denominators,graph,profile,entry=entry)
        evolution=stage.assemble_evolution(kernel,graph.get('topology_id',kernel['jet_decision']['topology']))
        sub=kernel['impact_substitutions'];rows=record['lcda_projections']
        if not rows:
            rows={'unclassified':dict(distribution_product=save(sp.S.One),projections=record['projections'])}
            record['lcda_projections']=rows
        groups={};group_bodies={};all_coefficients=[]
        for name,row in rows.items():
            row['labels']=entry.get('lcda_decomposition',{}).get('components',{}).get(name,{})
            row['wavefunction_product']=save(substitute(coords.wave(lookup(row['distribution_product']),entry),sub))
            for chain,projection in row['projections'].items():
                all_coefficients.extend(lookup(v) for v in projection['observables'].values() if lookup(v)!=0)
        # A common exact multiplicative factor is only a presentation split.
        factors=None
        for value in all_coefficients:
            v=sp.factor(value);parts=list(v.args) if isinstance(v,sp.Mul) else [v]
            factors=parts if factors is None else [x for x in factors if x in parts]
        fractions={lim[0] for lim in coords.fraction_limits}
        common=sp.S.One*sp.prod([f for f in factors or [] if not (f.free_symbols & fractions)])
        # Library weights already occur in the stage-three amplitudes. Bind
        # only their scale, once the graph's Fourier hard scale is available.
        replacements,wilson_config=wilson_bindings(all_coefficients,kernel['t'],plan,sp)
        raw_common=common
        if replacements:
            coords.numerical['wilson']=wilson_config
            common=substitute(common,replacements)
        record['wilson_coefficients']=dict(applied=bool(replacements),
            scale_policy='graph_hard_scale' if replacements else 'fixed_or_absent',profile=wilson_provenance() if replacements else None,
            substitutions={str(s):save(v) for s,v in sorted(replacements.items(),key=lambda item:str(item[0]))},
            normalization='Existing Hamiltonian weights replaced in place; GF, CKM and Wilson included once')
        for name,row in rows.items():
            wave=lookup(row['wavefunction_product']);row['convolutions']={};row['hard_numerators']={}
            for chain,projection in row['projections'].items():
                for observable,value in projection['observables'].items():
                    coefficient=lookup(value);label=coefficient_label(record,chain,observable,len(row['projections']))
                    h=substitute(normal(coefficient/raw_common),replacements)
                    projection['observables'][observable]=save(substitute(coefficient,replacements))
                    row['hard_numerators'][label]=save(h)
                    body=common*h*wave*kernel['kernel']*evolution['expression']*kernel['measure']
                    integral=sp.Integral(body,*reversed(kernel['limits'])) if kernel['method']!='angular_bessel' else sp.Integral(body,*kernel['limits'])
                    if coefficient==0:integral=sp.S.Zero
                    row['convolutions'][label]=save(integral);groups.setdefault(label,[]).append(integral)
                    group_bodies.setdefault(label,[]).append(body if coefficient!=0 else sp.S.Zero)
        record.update(spectator_projection=deepcopy(entry.get('spectator_projection')),
            denominators=[save(d) for d in denominators],topology_id=graph.get('topology_id',kernel['jet_decision']['topology']),
            kernel=save(kernel['kernel']),hard_scale=save(kernel['t']),evolution=save(evolution['expression']),
            common_prefactor=save(common),complete_weight=save(common*kernel['kernel']*evolution['expression']),
            fourier=dict(method=kernel['method'],closed_transverse_transform=kernel['closed_transverse_transform'],
                impact_substitutions={str(k):save(v) for k,v in sub.items()},
                state_impact_parameters={k:save(v) for k,v in kernel['state_impact_parameters'].items()},
                parameter_limits=[dict(variable=save(v),lower=save(a),upper=save(b)) for v,a,b in kernel['parameter_limits']],
                reason=kernel.get('reason'),transverse_rank=kernel.get('transverse_rank')),
            longitudinal_virtualities={str(i+1):save(v) for i,v in enumerate(kernel['longitudinal_virtualities'])},
            integration_limits=[dict(variable=save(v),lower=save(a),upper=save(b)) for v,a,b in kernel['limits']],
            convolution_measure=save(kernel['measure']),
            component_names=list(groups),shape=[len(groups)],components=[save(sp.Integral(sum(v,sp.S.Zero),*(kernel['limits'] if kernel['method']=='angular_bessel' else list(reversed(kernel['limits']))))) for v in group_bodies.values()],
            evolution_details=_save_evolution(evolution,save),jet_function=_save_evolution(evolution,save)['jet_function'])
        for name,items in groups.items():totals.setdefault(name,[]).extend(items)
        # The same exact replacement also applies to the saved basis
        # coefficients/reconstruction expressions; this does not rerun a check.
        if replacements:
            def scaled(v):
                if isinstance(v,dict):
                    if {'srepr','latex','plain'}<=v.keys():return save(substitute(lookup(v),replacements))
                    return {k:scaled(x) for k,x in v.items()}
                if isinstance(v,list):return [scaled(x) for x in v]
                return v
            record['projections']=scaled(record['projections'])
            for row in rows.values():row['projections']=scaled(row['projections'])
    # Automatic LCDA/Wilson bindings accumulate while the graphs are assembled.
    # Apply explicit YAML last, preserving unspecified fields in those bindings.
    # Keep integration settings sparse: an absent bmax follows the active Lambda
    # in stage five rather than turning a default cutoff into an explicit input.
    coords.numerical=merge_parameters(coords.numerical,{'evolution':profile['evolution']},requested)
    result.update(status='assembled',representation='impact_space_amplitude_convolutions',
        convolution_assembled=True,projection_only=False,scheme='source',source=str(source),
        source_sha256=hashlib.sha256(Path(source).read_bytes()).hexdigest(),
        graph_source=str(cxz),graph_sha256=hashlib.sha256(cxz.read_bytes()).hexdigest(),
        strategy_sha256=hashlib.sha256(Path(strategy_path).read_bytes()).hexdigest() if strategy_path else None,
        fourier_convention=FOURIER,external_lcda_measure=coords.measure,
        wavefunction_names=getattr(coords,'wavefunction_names',{}),
        approximations=dict(numerator=coords.numerator_operations or ['all independent transverse momenta -> 0 in hard numerators'],denominator=coords.denominator_operations),
        coupling_substitutions=['gs^n = (4*pi)^(n/2) * AlphaS(t)^(n/2); AlphaS is included once in evolution'],
        sudakov_profile=profile,numerical=coords.numerical,radial_variables=getattr(coords,'radial_variables',[]) or [str(x) for x in getattr(coords.context,'symbols',{}).values() if str(x) in ('b1','b2')],
        totals={k:save(sum(v,sp.S.Zero)) for k,v in totals.items()},physical_validation='requires_review',
        numeric_ready=None,
        numeric_limitation='Determined by stage five from actual integrals, numerical bindings and function implementations; not by the Fourier method')
    if line_shape:
        result['p_wave_line_shape'] = line_shape
    return result


def coefficient_label(record,chain,observable,chain_count):
    endpoints=record.get('open_spinor_chains',{}).get(chain)
    if endpoints:
        return str(endpoints['left']['name'])+'|'+str(endpoints['right']['name'])+':'+observable
    return observable if chain_count==1 else chain+':'+observable


def _save_evolution(value,save):
    def item(v):
        if isinstance(v,dict):return {k:item(x) for k,x in v.items()}
        if isinstance(v,list):return [item(x) for x in v]
        if isinstance(v,sp.Basic) or isinstance(v,sp.MatrixBase):return save(v)
        return v
    result=item(value)
    for term in result['sudakov_terms']:term['light_cone_axis']=term.pop('axis')
    return result
