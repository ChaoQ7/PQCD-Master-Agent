"""Fourier routing and external-parton evolution for stage four."""
from symbolic.engine_api import scalar as sp, substitute, positive
from .evolution import (is_light_flavor, quark_flavor, state_records, state_partons,
                        valence_content, topology_jet_decision, has_baryon_external_state)

class ConvolutionStage:
    def _light_cone(self,momentum):
        d=self.definitions
        v=substitute(momentum,d.collinear)
        return [sp.factor((v[0]+v[3])/sp.sqrt(2)),
                sp.factor((v[0]-v[3])/sp.sqrt(2))]

    def _state_light_cone_reference(self,state,partons):
        """Read the LCDA ray, without making a massless hard momentum.

        An independent fraction parametrizes the light-front direction of its
        LCDA. Its longitudinal tangent can be null even when the full parton
        momentum contains a mass-dependent component on the conjugate ray.
        Explicit coordinates without a chart supply the same ray via
        their explicitly lightlike valence momenta. No magnitude comparison,
        hadron name or process-specific choice of plus/minus is used.
        """
        from tools.convolution_measure import independent_charts
        d=self.definitions
        side=state['state'];evidence=[]
        aliases=state.get('lcda_symbols',{})
        # Explicit YAML reference bindings are a declared light-front
        # convention, including for a massive state at rest whose fractions
        # scale both longitudinal components. They are not inferred from a
        # hadron name, a larger component or a new massless projection.
        if 'n' in aliases or 'v' in aliases:
            if not all(role in aliases for role in ('n','v')):
                raise ValueError('Sudakov LCDA reference for '+side+
                    ' requires both explicit n and v aliases')
            names={role:aliases[role] for role in ('n','v')}
            if any(name not in d.momenta for name in names.values()):
                raise ValueError('Sudakov LCDA reference for '+side+
                    ' names undeclared auxiliary vectors: '+str(names))
            n,v=[d.momenta[names[role]] for role in ('n','v')]
            dot=lambda a,b:sp.factor(a[0]*b[0]-sum(a[i]*b[i] for i in (1,2,3)))
            for actual,target,label in [(dot(n,n),0,'n^2'),(dot(v,v),0,'v^2'),(dot(n,v),1,'n.v')]:
                if sp.factor(actual-target)!=0:
                    raise ValueError('Sudakov LCDA reference for '+side+' violates '+label+
                        ': '+str(actual)+' (expected '+str(target)+')')
            if any(sp.factor(ray[i])!=0 for ray in (n,v) for i in (1,2)):
                raise ValueError('Sudakov LCDA reference for '+side+
                    ' must use longitudinal lightlike rays in the declared frame')
            rays=[self._light_cone(ray) for ray in (n,v)]
            axes=[[i for i,q in enumerate(ray) if q!=0] for ray in rays]
            if any(len(axis)!=1 for axis in axes) or axes[0][0]==axes[1][0]:
                raise ValueError('Sudakov LCDA reference for '+side+
                    ' must have n and v on opposite nonzero longitudinal null rays')
            if any(getattr(ray[0],'is_negative',None) is True for ray in (n,v)):
                raise ValueError('Sudakov LCDA reference for '+side+' must be future-directed')
            evidence.append(dict(axis=axes[0][0],source='explicit YAML LCDA reference pair',
                aliases=names,normalization='SP(n,v)=1',
                n=[str(q) for q in n],v=[str(q) for q in v],
                qualification='The input declares this light-front convention; no library or hard-momentum projection is inferred'))
        for chart in getattr(d,'measure',{}).get('states',[]):
            if chart['state']!=side:continue
            read=getattr(d,'read',None) or d.expr.read
            for independent in independent_charts(chart):
                name=independent['independent_parton']
                if name not in d.momenta:continue
                fraction=read(independent['fraction'])
                tangent=[sp.factor(v.diff(fraction)) for v in self._light_cone(d.momenta[name])]
                axes=[i for i,q in enumerate(tangent) if q!=0]
                if len(axes)==1:
                    evidence.append(dict(axis=axes[0],source='LCDA fraction tangent',
                        parton=name,fraction=str(independent['fraction']),tangent=tangent))
        # Explicit null-projection scales take precedence below. This fallback
        # binds explicit collinear
        # momenta which do not carry an independent-chart record.
        if not evidence:
            for particle,role,momentum in partons:
                components=self._light_cone(momentum)
                axes=[i for i,q in enumerate(components) if q!=0]
                if len(axes)==1:
                    evidence.append(dict(axis=axes[0],source='declared lightlike valence momentum',
                        parton=particle.get('momentum',role)))
        axes={item['axis'] for item in evidence}
        if len(axes)>1:
            raise ValueError('Sudakov LCDA reference for '+side+
                ' conflicts with the declared independent-fraction light-front direction')
        return dict(axis=next(iter(axes)) if len(axes)==1 else None,evidence=evidence)

    def _single_direction_scale(self,momentum,label,reference=None):
        components=self._light_cone(momentum)
        axis=(reference or {}).get('axis')
        if axis is not None:
            if components[axis]==0 and any(q!=0 for q in components):
                raise ValueError('Sudakov momentum contradicts the LCDA light-cone reference for '+label)
            return axis,components[axis]
        axes=[i for i,q in enumerate(components) if q!=0]
        if len(axes)!=1:
            raise ValueError('Sudakov needs an unambiguous LCDA light-cone reference for '+label+
                '; neither the fraction chart nor the lightlike valence momenta select one')
        return axes[0],components[axes[0]]

    def _external_partons(self,profile,kernel):
        """Derive light-valence Sudakov terms from the declared external states."""
        d=self.definitions
        policy=profile['parton_sudakov']
        terms=[]
        counts={}
        states=state_records(d.process)
        impacts=kernel.get('state_impact_parameters',{})
        for state in states:
            side=state['state']
            candidates=state_partons(state)
            if not valence_content(state,policy['light_flavors'])['quarks']:
                counts[side]=0
                continue
            if side not in impacts:
                raise ValueError('Fourier routing must supply the impact parameter for '+side)
            b=impacts[side]
            light=[]
            for i,particle in enumerate(candidates):
                if not is_light_flavor(particle,policy['light_flavors']):
                    continue
                role=particle.get('role',particle.get('momentum','parton_'+str(i+1)))
                if 'partons' in state:
                    name=particle.get('momentum')
                    if name not in d.momenta:
                        raise ValueError('Missing resolved valence momentum for '+side+' '+str(name))
                    momentum=d.momenta[name]
                else:
                    spectator=d.momenta[state['spectator_momentum']]
                    momentum=spectator if role=='spectator' else d.momenta[state['momentum']]-spectator
                light.append((particle,role,momentum))
            reference=self._state_light_cone_reference(state,light) if b!=0 else dict(axis='local',evidence=[])
            count=0
            for particle,role,momentum in light:
                if b==0:
                    axis,q='local',sp.S.Zero
                    term_reference=reference
                elif particle.get('momentum') in getattr(d,'scales',{}):
                    axis,q=d.scales[particle['momentum']]
                    term_reference=dict(axis=axis,evidence=[dict(source='declared null light-front reference')])
                else:
                    axis,q=self._single_direction_scale(momentum,side+' '+role,reference)
                    term_reference=reference
                terms.append({'state':side,'role':role,'flavor':quark_flavor(particle),
                              'antiparticle':particle.get('antiparticle',False) or
                                  str(particle.get('constituent',particle.get('flavor',''))).startswith('anti_'),
                              'scale':q,'impact_parameter':b,'axis':axis,
                              'reference_direction':term_reference,
                              'parton_light_cone_components':self._light_cone(momentum),
                              'hard_momentum_modified':False})
                count+=1
            counts[side]=count
        return terms,counts

    def assemble_evolution(self,kernel,topology):
        d=self.definitions
        profile=self.source_profile
        parton_terms,counts=self._external_partons(profile,kernel)
        s_function=sp.Function('SudakovS')
        s_terms=[]
        for term in parton_terms:
            term['factor']=s_function(term['scale'],term['impact_parameter']) if term['impact_parameter']!=0 else sp.S.Zero
            s_terms.append(term['factor'])
        s_total=sum(s_terms,sp.S.Zero)
        capped_double_log=sp.Function('CappedExp')(-s_total,sp.S.Zero)

        rg_terms=[]
        external_states=state_records(d.process)
        for state in external_states:
            side=state['state']
            content=valence_content(state,profile['parton_sudakov']['light_flavors'])
            if not content['quarks']:
                continue
            key=str(content['light'])+'_light_'+str(content['heavy'])+'_heavy'
            rule=profile['valence_rg_rules'].get(key)
            if rule is None:
                raise ValueError('No declared RG convention for '+side+': '+key)
            weight=d.expr.read(rule['weight'])
            impact=kernel['state_impact_parameters'][side]
            factor=sp.Function('QuarkRG')(impact,kernel['t'],weight) if impact!=0 else sp.S.Zero
            rg_terms.append({'state':side,'weight':weight,'impact_parameter':impact,'factor':factor,
                             'valence_content':content,'reference':rule['reference']})
        rg_total=sum((term['factor'] for term in rg_terms),sp.S.Zero)
        rg_exponential=sp.exp(rg_total)

        if has_baryon_external_state(external_states):
            jet=topology_jet_decision(topology,profile['topology_jet_rules'],external_states)
        elif 'jet_decision' in kernel:
            jet=dict(kernel['jet_decision'])
        else:
            jet=topology_jet_decision(topology,profile['topology_jet_rules'],external_states,
                                    kernel.get('threshold_route'))
        if jet['included']:
            if jet['argument_key']!='threshold_x':
                raise ValueError('Unsupported jet-function Fourier argument: '+str(jet['argument_key']))
            argument=kernel.get(jet['argument_key'])
            if argument is None:
                raise ValueError('The selected topology jet function has no routed Fourier argument')
            jet_factor=sp.Function(jet['function'])(argument)
            jet.update({'argument':argument,'factor':jet_factor,
                        'fourier_route':kernel.get('threshold_route'),
                        'threshold_c':profile['evolution']['threshold_c'],'applied':True})
        else:
            jet_factor=sp.S.One
            jet.update(factor=jet_factor,applied=False)

        alpha_power=sp.Rational(d.process['gs_power'],2)
        value=(sp.Function('AlphaS')(kernel['t'])**alpha_power*capped_double_log*rg_exponential*jet_factor)
        return {'expression':value,'source':profile['profile'],
                'alpha_s_power':alpha_power,
                'sudakov_terms':parton_terms,'light_parton_counts':counts,
                'double_log_sum':s_total,'capped_double_log':capped_double_log,
                'rg_terms':rg_terms,'rg_exponential':rg_exponential,
                'jet_function':jet}

    def evolution(self,kernel,topology):
        """Compatibility accessor for the assembled scalar evolution expression."""
        return self.assemble_evolution(kernel,topology)['expression']


def preflight_references(plan, *, require_nonlocal=False):
    """Use stage four's exact reference reader before expensive contractions.

    The preparation stage does not know which general many-body states become
    local after Fourier routing. Ambiguity there is conditional; a two-state
    bilinear transition has two nonlocal valence states and may require it.
    No momentum, mass, LCDA function or numerator prescription is changed.
    """
    from types import SimpleNamespace
    from tools.convolution_measure import from_plan, independent_charts
    from tools.tensor_reduction import Context
    from tools.common import RESOURCES
    from .jet import plan_states
    from tools.flavor_components import has_components, expand
    import json
    if has_components(plan):
        return [dict(check,flavor_component=branch['id'])
                for branch in expand(plan)
                for check in preflight_references(branch['plan'],require_nonlocal=require_nonlocal)]
    context=Context(plan,[],check_declared_momenta=False)
    measure=from_plan(plan)
    collinear={context.read(k):sp.S.Zero for state in measure['states']
        for chart in independent_charts(state) for k in chart['transverse_components']}
    stage=ConvolutionStage()
    stage.definitions=SimpleNamespace(momenta=context.vectors,measure=measure,
        collinear=collinear,read=context.read)
    policy=json.loads((RESOURCES/'configs/sudakov_source.json').read_text())['parton_sudakov']
    by_state={state['state']:state for state in measure['states']}
    checks=[]
    for state in plan_states(plan):
        sid=state['state'];location='plan.kinematics.states.'+sid+'.lcda_symbols'
        light=[(part,part['momentum'],context.vectors[part['momentum']])
               for part in state['partons'] if is_light_flavor(part,policy['light_flavors'])]
        if not light:continue
        if by_state.get(sid,{}).get('kinematics',{}).get('kind')=='null_projection':
            checks.append(dict(kind='evolution.reference',status='pass',location=location,
                detail='Stage four uses the declared null-projection LCDA reference for each independent chart'))
            continue
        try:
            reference=stage._state_light_cone_reference(state,light)
            for _,role,momentum in light:
                stage._single_direction_scale(momentum,sid+' '+role,reference)
            checks.append(dict(kind='evolution.reference',status='pass',location=location,
                detail='Stage-four Sudakov light-cone direction is determined without changing declared momenta',
                axis=reference['axis'],evidence=[{key:str(value) if key=='tangent' else value
                    for key,value in row.items()} for row in reference['evidence']]))
        except ValueError as error:
            checks.append(dict(kind='evolution.reference',
                status='fail' if require_nonlocal or state.get('lcda_symbols',{}).get('n') or state.get('lcda_symbols',{}).get('v') else 'conditional',
                location=location,detail=str(error),
                scope='Required for nonlocal Fourier impact distance; local states have no Sudakov term'))
    return checks

