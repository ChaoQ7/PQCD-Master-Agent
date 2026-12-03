"""Deterministic explicit C++ export following Program_v2 3's four-directory layout.

The generator may use SymPy. The generated main is a standalone GSL executable;
no Python, CQ parser or symbolic algebra is used during its numerical evaluation.
"""
from __future__ import annotations
from copy import deepcopy
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import shutil
import sys
import sympy as sp
from sympy.printing.cxx import CXX17CodePrinter
from sympy.core.function import AppliedUndef
from .engine import settings, functions, integral_channel, domain_signature
from .special_functions import BESSEL_NODES, numeric_bind, promote_complex_powers, input_value
from .nlcda import select, load, _parse
from ..common import LCDA_LIBRARY
from ..convolution_artifact import expression_value, write_convolution_artifact
from . import conversion
from . import wilson
from ..platform_support import compiler_command, gsl_flags, executable_name
from .conversion.configuration import DATABASE, FORMULAS, CONVERTERS, PROGRAM


class Printer(CXX17CodePrinter):
    def __init__(self, symbols=()):
        super().__init__()
        self.input_symbols=set(symbols)
        self.complex_argument=False
    def _print_Symbol(self, expr):
        return "physical_input::"+expr.name if expr.name in self.input_symbols else expr.name
    def _print_Float(self, expr):
        # Shortest decimal that round-trips to the SAME binary64 value.
        value=float(expr)
        if not math.isfinite(value) or (value==0 and expr.is_zero is not True):
            raise ValueError('C++ coefficient is outside binary64 range; balance scalar products before export')
        return repr(value)
    def _print_Rational(self, expr):
        denominator=int(expr.q)
        for factor in (2,5):
            while denominator%factor==0: denominator//=factor
        if denominator==1:
            return repr(float(expr))
        return super()._print_Rational(expr)
    def _print_Integer(self, expr): return str(expr)+'.0'
    def _print_ImaginaryUnit(self, expr): return 'Complex(0.0,1.0)'
    def _print_conjugate(self, expr): return 'std::conj(Complex('+self._print(expr.args[0])+'))'
    def _print_Pi(self, expr): return 'PI'
    def _real_extremum(self,name,expr):
        previous=self.complex_argument;self.complex_argument=False
        try:return 'std::'+name+'({' + ','.join(self._print(x) for x in expr.args) + '})'
        finally:self.complex_argument=previous
    def _print_Max(self, expr): return self._real_extremum('max',expr)
    def _print_Min(self, expr): return self._real_extremum('min',expr)
    def _print_Heaviside(self, expr): return 'Heaviside(' + ','.join(self._print(x) for x in expr.args) + ')'
    def _print_Pow(self,expr):
        if self.complex_argument and expr.exp.is_integer is not True:
            base='Complex('+self._print(expr.base)+')'
            if expr.exp==sp.Rational(1,2):return 'std::sqrt('+base+')'
            return 'std::pow('+base+','+self._print(expr.exp)+')'
        return super()._print_Pow(expr)
    def _bessel(self,name,expr):
        order=self._print(expr.args[0]);previous=self.complex_argument
        self.complex_argument=True
        try:argument=self._print(expr.args[1])
        finally:self.complex_argument=previous
        return name+'('+order+','+argument+')'
    def _print_besseli(self, expr): return self._bessel('BesselI',expr)
    def _print_besselk(self, expr): return self._bessel('BesselK',expr)
    def _print_besselj(self, expr): return self._bessel('BesselJ',expr)
    def _print_bessely(self, expr): return self._bessel('BesselY',expr)
    def _print_hankel1(self, expr): return self._bessel('Hankel1',expr)
    def _print_hankel2(self, expr): return self._bessel('Hankel2',expr)
    def _print_AppliedUndef(self, expr):
        if str(expr.func) in ('BoundaryValue','BoundaryPower'):
            value=self._print(expr.args[0]);previous=self.complex_argument
            self.complex_argument=False
            try:rest=','.join(self._print(x) for x in expr.args[1:])
            finally:self.complex_argument=previous
            return str(expr.func)+'('+value+','+rest+')'
        return str(expr.func) + '(' + ','.join(self._print(x) for x in expr.args) + ')'


def cpp(expr, symbols=()):
    return Printer(symbols).doprint(expr)


def digest(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(root, name, text):
    path=root/name;path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(text.rstrip()+'\n',encoding='utf-8')


def joint_component(suffix, plan, code):
    """Emit the already assembled, mapped integrand without factoring it again."""
    body=plan['body'];variables=plan['variables']
    for node in body.atoms(*BESSEL_NODES):
        order,argument=node.args
        if order.is_real is False or order.has(sp.I):
            raise ValueError('C++ Bessel implementation requires real order: '+str(node))
    arguments=','.join('double '+v.name for v in variables)
    call=','.join(v.name for v in variables)
    def render(name,expression,distances=(),upper=None):
        guards=''
        for index,distance in enumerate(distances):
            local='impact_radius'+str(index)
            guards+=('    const double '+local+' = '+code(distance)+';\n'
                     +'    if (!(isfinite('+local+') && '+local+'>0 && '+local+'<'+code(upper)+')) return Complex(0.0,0.0);\n')
        temporaries,reduced=sp.cse(promote_complex_powers(expression),symbols=sp.numbered_symbols('quad_tmp'))
        return ('static Complex '+name+'('+arguments+') {\n'+guards
                +''.join('    const auto '+str(symbol)+' = '+code(value)+';\n' for symbol,value in temporaries)
                +'    return '+code(reduced[0])+';\n}\n')
    formula='// Complete mapped integrand. All upstream weights and the coordinate Jacobian occur once.\n'
    if any(piece['distances'] for piece in plan['pieces']):
        names=[]
        for index,piece in enumerate(plan['pieces']):
            name=suffix+'_term'+str(index);names.append(name)
            formula+=render(name,piece['body'],piece['distances'],piece['upper'])
        formula+=render(suffix+'_integrand',sp.Add(*(sp.Function(name)(*variables) for name in names)))
    else:
        formula+=render(suffix+'_integrand',body)
    evaluate=('static Complex amp_'+suffix+'(const double* u) {\n'
              +''.join('    const double '+v.name+' = u['+str(i)+'];\n' for i,v in enumerate(variables))
              +'    return '+suffix+'_integrand('+call+');\n}\n'
              +'template<bool imaginary=false>\nstatic double amp_'+suffix+'_wrapper(double* u,size_t,void*) noexcept {\n'
              +'    try {auto z=amp_'+suffix+'(u); if (!isfinite(z.real()) || !isfinite(z.imag())) throw runtime_error("nonfinite '+suffix+'"); return imaginary ? z.imag() : z.real();}\n'
              +'    catch(const exception& e) {if (!callback_errors++) cerr<<e.what()<<"\\n";return numeric_limits<double>::quiet_NaN();}\n}\n')
    return formula,evaluate


def da_expression(model, symbol, stack=()):
    """Resolve CQ AST into an explicit scalar formula, including derived normalization."""
    if symbol in stack: raise ValueError('Cyclic CQ definition')
    record=model.record
    if symbol in record['variables']:return sp.Symbol(symbol,real=True)
    if symbol=='Pi':return sp.pi
    if symbol in record['derived'] and record['derived'][symbol].get('kind') == 's_wave_form_factor':
        from .s_wave import form_factor_expression
        return form_factor_expression(model, record['derived'][symbol]['recipe'])
    if symbol in record['parameters'] or symbol in record['derived']:
        return (sp.Float(model.parameter(symbol),17) if symbol in record['derived']
                else sp.Rational(str(model.parameter(symbol))))
    expression=record['auxiliary'].get(symbol)
    if expression is None:
        item=record['distributions'][symbol]
        if item.get('kind')=='delta' or item.get('status')=='source_ambiguity':
            raise ValueError('Resolve distribution/ambiguous CQ formula before C++ export')
        expression=item['expression']
    import ast
    def read(node):
        if isinstance(node,ast.Constant):return sp.Rational(str(node.value))
        if isinstance(node,ast.Name):return da_expression(model,node.id,(*stack,symbol))
        if isinstance(node,ast.UnaryOp):return -read(node.operand) if isinstance(node.op,ast.USub) else read(node.operand)
        if isinstance(node,ast.BinOp):
            a,b=read(node.left),read(node.right)
            return {ast.Add:lambda:a+b,ast.Sub:lambda:a-b,ast.Mult:lambda:a*b,
                    ast.Div:lambda:a/b,ast.Pow:lambda:a**b}[type(node.op)]()
        if isinstance(node,ast.Call):
            return {'Sqrt':sp.sqrt,'Exp':sp.exp,'Log':sp.log,'Cos':sp.cos,'Sin':sp.sin}[node.func.id](read(node.args[0]))
        raise ValueError('Unsupported CQ syntax')
    return read(_parse(expression))


def generate(payload, parameters, directory, source_path=None, converters=None, templates_dir=None, wilson_dir=None):
    converters=converters or conversion
    root=Path(directory)
    if root.exists():raise ValueError('Numerical program directory already exists: '+str(root))
    if payload.get('status')!='assembled' or payload.get('representation')!='impact_space_amplitude_convolutions':
        raise ValueError('C++ export requires assembled stage-four convolutions')
    config=settings(payload,parameters)
    config.pop('qualification',None)
    registry,hashes=functions(config,wilson_dir)
    formatter=find_formatter()
    prepared={}
    for gi,entry in enumerate(payload['amplitudes']):
        for ci,record in enumerate(entry['components']):
            try:
                prepared[gi,ci]=integral_channel(record,config,registry,set(payload.get('radial_variables',[])))
                plan=getattr(prepared[gi,ci][0],'integration_plan',None)
                if plan is not None:joint_component('preflight',plan,cpp)
            except (ValueError,TypeError) as exc:
                raise ValueError('Graph '+entry['graph_id']+', component '+str(ci)+': '+str(exc)) from exc
    root.mkdir(parents=True)
    for name in (DATABASE,FORMULAS,CONVERTERS,PROGRAM): (root/name).mkdir()
    for folder in ('amp','bbbb','calc','others','results'):(root/PROGRAM/folder).mkdir()
    (root/DATABASE/'LCDA').mkdir();(root/DATABASE/'普适函数').mkdir()
    (root/'note').mkdir()
    write_convolution_artifact(root/FORMULAS/'stage_four.py',payload)
    write(root,CONVERTERS+'/config_cpp.json',json.dumps(config,ensure_ascii=False,indent=2,allow_nan=False))
    fingerprint={FORMULAS+'/stage_four.py':digest(root/(FORMULAS+'/stage_four.py')),CONVERTERS+'/config_cpp.json':digest(root/(CONVERTERS+'/config_cpp.json'))}
    # One explicit DA file per external-state/model binding group.
    groups={};selected_records={};frozen_config=deepcopy(config)
    for name,binding in config['lcda_bindings'].items():
        state=binding['state']
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',state):raise ValueError('Invalid DA state name')
        model=select(state,path=binding.get('path') or LCDA_LIBRARY,overrides=binding.get('overrides',{}))
        # Freeze each function binding separately, including effective overrides.
        # Two instances of the same charge state may have different inputs.
        external_state=model.record.get('frozen_external_state',state)
        frozen_name=external_state+'__'+name
        # Save raw source values, never feed converted parameters back into
        # select. Every regeneration performs the same source->target operation.
        raw_record=load(binding.get('path') or LCDA_LIBRARY)[state]
        frozen_record=deepcopy(raw_record)
        frozen_record['name']=frozen_name
        frozen_record['frozen_external_state']=external_state
        raw_values={p:item['value'] for p,item in raw_record['parameters'].items()}
        raw_values.update(binding.get('overrides',{}))
        for parameter,value in raw_values.items():
            frozen_record['parameters'][parameter]['value']=value
        selected_records[frozen_name]=frozen_record
        frozen_config['lcda_bindings'][name].update(
            state=frozen_name,path=str((root/DATABASE/'LCDA/selected.nlcda.cq').resolve()),overrides={})
        coords=binding['coordinates'];expr=da_expression(model,binding['distribution'])
        real_coords=set(model.record.get('s_wave',{}).get('real_coordinates',[]))
        guard=''
        if real_coords:
            from .s_wave import threshold
            guard='    if (!(z > 0 && z < 1 && omega >= '+repr(threshold(model))+')) throw std::domain_error("S-wave DA domain");\n'
        groups.setdefault(frozen_name,[]).append('// '+json.dumps({k:v for k,v in binding.items() if k!='path'},ensure_ascii=False)+'\nstatic Complex '+name+'('
            +','.join(('double ' if x in real_coords else 'Complex ')+x for x in coords)+') {\n'+guard+'    return '+cpp(expr)+';\n}')
    for state,definitions in groups.items():write(root,PROGRAM+'/others/DAs_'+state+'.cpp','\n\n'.join(definitions))
    write(root,DATABASE+'/LCDA/selected.nlcda.cq',json.dumps(list(selected_records.values()),ensure_ascii=False,indent=2))
    write(root,CONVERTERS+'/config_cpp.json',json.dumps(frozen_config,ensure_ascii=False,indent=2,allow_nan=False))
    fingerprint[CONVERTERS+'/config_cpp.json']=digest(root/(CONVERTERS+'/config_cpp.json'))
    fingerprint[DATABASE+'/LCDA/selected.nlcda.cq']=digest(root/(DATABASE+'/LCDA/selected.nlcda.cq'))
    e=config['evolution'];p=config['integration']
    for name in config["symbols"]:
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*",name):raise ValueError("Invalid physical symbol name")
    code=lambda expr:cpp(expr,config["symbols"])
    def formula(record):
        expr=expression_value(record)
        return promote_complex_powers(numeric_bind(expr,{name:0 for name,value in config['symbols'].items() if value==0}))
    from ..apply_sudakov.evolution import coefficients
    b1,b2=coefficients(config)
    values={'beta1':b1,'beta2':b2,'lambda_qcd':e['lambda_qcd'],'nf':e['nf'],
            'mu_min':e['mu_min'] or 0,'euler_gamma':e.get('euler_gamma',.5772156649015329),
            'threshold_c':e['threshold_c'],'exponent_min':e['exponent_min'],'exponent_max':e['exponent_max']}
    constants='\n'.join('constexpr double '+k+' = '+repr(float(v))+';' for k,v in values.items())
    constants+='\nnamespace physical_input {\n'+''.join(
        'const '+('Complex' if input_value(value).has(sp.I) else 'double')+' '+name+' = '+cpp(input_value(value))+';\n'
        for name,value in config['symbols'].items())+'}\n'
    constants+='\nconstexpr bool has_mu_min = '+str(e['mu_min'] is not None).lower()+';'
    constants+='\nconstexpr bool nll = '+str(e['scheme']=='nll').lower()+';'
    constants+='\nconstexpr int warmup = '+str(p['warmup'])+', nitn = '+str(p['nitn'])+';'
    constants+='\nconstexpr size_t neval = '+str(p['neval'])+';\nconstexpr unsigned long random_seed = '+str(p['seed'])+';'
    templates_dir=Path(templates_dir) if templates_dir else Path(__file__).with_name('templates')
    template=templates_dir/'SharedPart.cpp'
    wilson_include=('#include "../../01数据库/普适函数/wilson/running.hpp"\nusing pqcd_wilson::WilsonC;'
                    if config.get('wilson') else '')
    write(root,PROGRAM+'/others/Shared.cpp',template.read_text().replace('// @CONFIG@',constants).replace('// @WILSON@',wilson_include))
    channels=[];props=[];includes=[];colors=[];color_records=[];coordinate_records=[]
    for gi,entry in enumerate(payload['amplitudes'],1):
        graph='P'+str(gi);geometry=[];amp_includes=[];calc=[]
        write_convolution_artifact(root/FORMULAS/(graph+'.py'),dict(payload,amplitudes=[entry],totals={}))
        color_source,color_record=converters.color.render(graph,entry,expression_value,code)
        colors.append(color_source);color_records.append(color_record)
        kernel=formula(entry['kernel']) if 'kernel' in entry else sp.Integer(1)
        evolution=formula(entry['evolution']) if 'evolution' in entry else sp.Integer(1)
        for ci,record in enumerate(entry['components']):
            ref,variables,bounds=prepared[gi-1,ci]
            plan=getattr(ref,'integration_plan',None)
            if plan is not None:
                suffix=graph+'_c'+str(ci)
                source,evaluate=joint_component(suffix,plan,code)
                write(root,PROGRAM+'/amp/'+suffix+'.cpp',source)
                amp_includes.append('#include "../amp/'+suffix+'.cpp"');calc.append(evaluate)
                details=converters.configuration.describe(entry['graph_id'],ci,variables,bounds,plan['body'])
                details.update(lowering=plan['method'],coordinate_maps=plan['terms'],endpoint_cut=plan['endpoint_cut'])
                coordinate_records.append(details)
                label=dict(graph_id=entry['graph_id'],component=ci,shape=entry.get('shape'),domain=bounds)
                if 'component_names' in entry:label['observable']=entry['component_names'][ci]
                channels.append(dict(label=label,name=suffix,dim=max(len(variables),1),ref=ref,
                                     domain_signature=domain_signature(ref,bounds)))
                continue
            expr=formula(record)
            body=expr.function if isinstance(expr,sp.Integral) else expr
            if body.has(sp.oo,sp.zoo,sp.nan):raise ValueError('Nonfinite symbolic integrand')
            if any(not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',s.name) for s in variables):raise ValueError('Invalid coordinate name')
            args=','.join('double '+v.name for v in variables)
            call=','.join(v.name for v in variables)
            suffix=graph+'_c'+str(ci)
            hard,measure=converters.fourier.separate(body,kernel,evolution,variables,payload.get('radial_variables',[]))
            coordinate_records.append(converters.configuration.describe(entry['graph_id'],ci,variables,bounds,body))
            component_name=entry.get('component_names',[str(i) for i in range(len(entry['components']))])[ci]
            write(root,PROGRAM+'/amp/'+suffix+'.cpp',
                '// Graph '+entry['graph_id']+'; component '+component_name+'.\n'
                '// Color, mass and projector normalization are ALREADY included upstream.\n'
                +converters.numerator.render(suffix+'_numerator',hard,args,config['lcda_bindings'],config['symbols'],cpp))
            amp_includes.append('#include "../amp/'+suffix+'.cpp"')
            local_kernel=kernel
            virtuality_lines=[]; distance_lines=[]
            # Optional presentation of exactly separable arguments. All other
            # arguments are compiled in full; no distance match is required.
            for ki,bessel in enumerate(sorted(kernel.atoms(*BESSEL_NODES),key=str)):
                order,arg=bessel.args
                principal=str(arg.func)=='BesselArgument'
                if principal:arg=arg.args[0]
                if order.is_real is False or order.has(sp.I):raise ValueError('Bessel order must be real')
                radial=[v for v in variables if v.name in payload.get('radial_variables',[]) and arg.has(v)]
                if len(radial)!=1:continue
                radius=radial[0];tag=suffix+'_k'+str(ki)
                if arg.has(sp.I) or any(str(call.func) in ('BoundaryPower','BoundaryValue') for call in arg.atoms(AppliedUndef)):
                    # Keep the supplied complex argument and its cut direction.
                    geometry.append(converters.fourier.distance(tag+'_distance',radius,args))
                    continue
                omega=converters.scale.virtuality(arg,radius,variables,payload.get('radial_variables',[]))
                if omega is None:continue
                if sp.simplify(arg-radius*sp.sqrt(omega))!=0:
                    # Squaring must not erase an argument's sign/branch.
                    geometry.append(converters.fourier.distance(tag+'_distance',radius,args))
                    continue
                props.append(converters.scale.render(tag+'_omega',omega,args,code))
                geometry.append(converters.fourier.distance(tag+'_distance',radius,args))
                virtuality_lines.append('    const double '+tag+'_virtuality = '+tag+'_omega('+call+');')
                distance_lines.append('    const double '+tag+'_radius = '+tag+'_distance('+call+');')
                newarg=sp.Symbol(tag+'_radius',positive=True)*sp.sqrt(sp.Symbol(tag+'_virtuality',positive=True))
                if principal:newarg=sp.Function('BesselArgument')(newarg)
                local_kernel=local_kernel.xreplace({bessel:bessel.func(order,newarg)})
            local_evolution=evolution
            for si,scale_expression in enumerate(converters.scale.hard_scales(evolution)):
                scale_name=suffix+'_scale'+str(si)
                props.append('// Hard scale t [GeV], distinct from longitudinal omega [GeV^2].\n'
                             +'static double '+scale_name+'('+args+') {return '+code(scale_expression)+';}')
                local_evolution=local_evolution.xreplace({scale_expression:sp.Function(scale_name)(*variables)})
            decode='\n'.join('    const double '+v.name+' = '+repr(lo)+' + '+repr(hi-lo)+' * u['+str(j)+']; // '+v.name+' in ['+repr(lo)+', '+repr(hi)+']' for j,(v,(_,lo,hi)) in enumerate(zip(variables,bounds)))
            jac=1.
            for _,lo,hi in bounds:jac*=hi-lo
            calc.append('static Complex amp_'+suffix+'(const double* u) {\n'
                +'    // 1 Coordinates and endpoint/radial cutoffs.\n'+decode+'\n'
                +'    // 2 Jacobian and polar radial measure (each exactly once).\n'
                +'    const double jacobian = '+repr(jac)+';\n    const double measure = '+code(measure)+';\n'
                +'    // 3 Longitudinal omega functions: others/Scale.cpp.\n'
                +'\n'.join(virtuality_lines)+'\n'
                +'    // 4 Fourier distances: bbbb/bb'+graph+'.cpp.\n'
                +'\n'.join(distance_lines)+'\n'
                +'    // 5 Task-defined scales, Sudakov, RG and coupling; no new physics factors.\n'
                +'    const double evolution = '+code(local_evolution)+';\n'
                +'    // 6 Explicit numerator and bound LCDAs.\n'
                +'    const Complex numerator = '+suffix+'_numerator('+call+');\n'
                +'    // 7 Fourier kernel, preserving Heaviside(0)=1/2.\n'
                +'    const Complex kernel = '+code(local_kernel)+';\n'
                +'    // 8 Upstream normalization is in numerator; multiply measure once.\n'
                +'    return numerator * kernel * evolution * measure * jacobian;\n}\n'
                +'template<bool imaginary=false>\nstatic double amp_'+suffix+'_wrapper(double* u,size_t,void*) noexcept {\n'
                +'    try {auto z=amp_'+suffix+'(u); if (!isfinite(z.real()) || !isfinite(z.imag())) throw runtime_error("nonfinite '+suffix+'"); return imaginary ? z.imag() : z.real();}\n'
                +'    catch(const exception& e) {if (!callback_errors++) cerr<<e.what()<<"\\n";return numeric_limits<double>::quiet_NaN();}\n}')
            label={'graph_id':entry['graph_id'],'component':ci,'shape':entry.get('shape'),'domain':bounds}
            if 'component_names' in entry:label['observable']=entry['component_names'][ci]
            channels.append({'label':label,'name':suffix,'dim':max(len(variables),1),'ref':ref,
                             'domain_signature':domain_signature(ref,bounds)})
        write(root,PROGRAM+'/bbbb/bb'+graph+'.cpp','// Physical and Fourier radii supplied by stage four; no extra angular integration.\n'+'\n'.join(geometry))
        write(root,PROGRAM+'/calc/'+graph+'.cpp','#include "../bbbb/bb'+graph+'.cpp"\n'+'\n'.join(amp_includes)+'\n\n'+'\n\n'.join(calc))
        includes.append('#include "'+graph+'.cpp"')
    write(root,PROGRAM+'/others/Scale.cpp','\n\n'.join(props) or '// No longitudinal Fourier virtualities in this task.')
    write(root,PROGRAM+'/others/ColorFactor.cpp','\n\n'.join(colors))
    write(root,FORMULAS+'/color_factors.json',json.dumps(color_records,ensure_ascii=False,indent=2))
    write(root,CONVERTERS+'/integration_map.json',json.dumps(coordinate_records,ensure_ascii=False,indent=2))
    # Integrate coherent observable sums directly, so cross-graph cancellations are retained.
    totals=[];aggregate=[]
    if payload.get('mode')=='decomposed':
        for ti,name in enumerate(dict.fromkeys(c['label']['observable'] for c in channels)):
            indices=[i for i,c in enumerate(channels) if c['label']['observable']==name]
            same_domain=all(channels[i]['domain_signature']==channels[indices[0]]['domain_signature'] for i in indices)
            if config['observable_transform']=='absolute' and not same_domain:
                raise ValueError('Coherent observable sum requires matching integration coordinates')
            expr=' + '.join('amp_'+channels[i]['name']+'(u)' for i in indices)
            if config['observable_transform']=='absolute':expr='Complex(abs('+expr+'),0.0)'
            dimension=max(channels[i]['dim'] for i in indices)
            domain=channels[indices[0]]['label']['domain'] if same_domain else [['unit_'+str(j+1),0.,1.] for j in range(dimension)]
            label={'observable':name,'aggregate':True,'graph_id':'coherent_sum','component':0,'domain':domain}
            suffix='total'+str(ti)
            aggregate.append('static Complex amp_'+suffix+'(const double* u) {return '+expr+';}\n'
                +'template<bool imaginary=false> static double amp_'+suffix+'_wrapper(double* u,size_t,void*) noexcept {\n'
                +'try {auto z=amp_'+suffix+'(u);if (!isfinite(z.real()) || !isfinite(z.imag())) throw runtime_error("nonfinite total");return imaginary?z.imag():z.real();}\n'
                +'catch(const exception& e){if (!callback_errors++) cerr<<e.what()<<"\\n";return numeric_limits<double>::quiet_NaN();}}')
            totals.append({'label':label,'name':suffix,'dim':dimension})
    all_channels=channels+totals
    task_rows=[]
    for c in all_channels:
        for imag in (False,True):task_rows.append('{&amp_'+c['name']+'_wrapper<'+str(imag).lower()+'>,"'+c['name']+('_imag' if imag else '_real')+'",'+str(c['dim'])+'}')
    headers='#include "../others/Shared.cpp"\n'+'\n'.join('#include "../others/DAs_'+s+'.cpp"' for s in groups)+'\n#include "../others/ColorFactor.cpp"\n#include "../others/Scale.cpp"\n'+'\n'.join(includes)+'\n'+'\n'.join(aggregate)
    # --point uses the SAME compiled integrands as integration, for independent regression.
    point_dispatch='\n'.join('case '+str(i)+': z=amp_'+c['name']+'(u.data());break;' for i,c in enumerate(channels))
    main=headers+'\nint main(int argc,char** argv) {\ntry {\ngsl_set_error_handler_off();\n'
    main+='if (argc>1 && string(argv[1])=="--point") {if(argc<4) throw runtime_error("--point index coordinates");int idx=stoi(argv[2]);vector<double> u;for(int j=3;j<argc;++j)u.push_back(stod(argv[j]));\n'
    main+='const size_t dims[]={'+','.join(str(c['dim']) for c in channels)+'};if(idx<0 || idx>='+str(len(channels))+' || u.size()!=dims[idx]) throw runtime_error("point dimension/index");Complex z;switch(idx){'+point_dispatch+'default:throw runtime_error("index");}if(!isfinite(z.real())||!isfinite(z.imag()))throw runtime_error("nonfinite point");cout<<setprecision(17)<<z.real()<<" "<<z.imag()<<"\\n";return 0;}\n'
    main+='vector<IntTask> tasks={'+',\n'.join(task_rows)+'};\nrun_tasks(tasks);\n'
    main+='ofstream out(argc>1?argv[1]:"results/integrals.json");if(!out)throw runtime_error("Cannot open results");out<<setprecision(17)<<"[";\n'
    main+='for(size_t i=0;i<tasks.size();++i){if(i)out<<",";out<<"{\\"mean\\":"<<tasks[i].res<<",\\"error\\":"<<tasks[i].err<<",\\"chisq\\":"<<(isfinite(tasks[i].chisq)?tasks[i].chisq:0)<<"}";}out<<"]\\n";return 0;\n'
    main+='}catch(const exception& e){cerr<<e.what()<<"\\n";return 2;}}'
    write(root,PROGRAM+'/calc/main.cpp',main)
    manifest=export_workflow(root,config,selected_records,hashes,fingerprint,channels,totals,
                             source_path,formatter,converters,templates_dir,wilson_dir)
    return root,config,channels,totals,manifest


CLANG_STYLE = """BasedOnStyle: LLVM
IndentWidth: 4
ColumnLimit: 100
SortIncludes: Never
AllowShortFunctionsOnASingleLine: None
AllowShortIfStatementsOnASingleLine: Never
AllowShortLoopsOnASingleLine: false
BreakBeforeBraces: Attach
"""


def find_formatter():
    candidates=[Path(sys.executable).parent/'clang-format',shutil.which('clang-format')]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():return str(candidate)
    raise RuntimeError('Readable C++ export requires clang-format==21.1.8; install requirements.txt')


def export_workflow(root,config,selected_records,hashes,fingerprint,channels,totals,
                    source_path,formatter,converters,templates_dir,wilson_dir=None):
    # Category files retain source snapshots; selected models freeze effective
    # values per function binding, with no further flavor-sign resolution.
    categories={'重介子':['BM','HM','CC'],'轻介子':['PM','VM'],
                '重重子':['BB','CB'],'轻重子':['LB']}
    for name,suffixes in categories.items():
        records=[]
        for suffix in suffixes:
            path=LCDA_LIBRARY/('NLCDA_'+suffix+'.cq')
            if path.exists():records.extend(json.loads(path.read_text()))
        write(root,DATABASE+'/LCDA/'+name+'.cq',json.dumps(records,ensure_ascii=False,indent=2))
    # Universal C++ functions are included directly by Shared.cpp, without a second implementation.
    for source,name in [('Coupling.cpp','跑动耦合常数.cpp'),('Sudakov.cpp','Sudakov因子.cpp'),
                        ('Bessel.cpp','硬核Bessel函数.cpp')]:
        write(root,DATABASE+'/普适函数/'+name,(templates_dir/source).read_text())
    for name in ('amos.hpp','AMOS-LICENSE.txt','AMOS-README.md'):
        shutil.copy2(templates_dir/name,root/DATABASE/'普适函数'/name)
    if config.get('wilson'):
        wilson.export(root/DATABASE/'普适函数/wilson',wilson_dir)
        wilson.export(root/CONVERTERS/'wilson',wilson_dir)
        write(root,DATABASE+'/普适函数/Wilson系数.md',
              'wilson/running.hpp 按第四步的 WilsonC(i,t_g) 在每个积分点求值。'
              '五味/四味演化在4.8 GeV分段，参数和来源见wilson/profile.json。'
              'GF、CKM和Wilson已在上游表达式内，本阶段不再额外相乘。')
    else:
        write(root,DATABASE+'/普适函数/Wilson系数.md',
              '本次没有启用四夸克Wilson演化；沿用上游固定系数或单位系数。')
    write(root,DATABASE+'/LCDA/README.md',
          '四类 cq 文件保存库快照；selected.nlcda.cq 保存本次实际选中的模型。'
          '实际坐标顺序、参数覆盖在 03转换工具/config_cpp.json 中。'
          'DAs_外态.cpp 是按本次模型生成的函数；修改数据库后须重新生成和编译。')
    conversion_source=Path(converters.__file__).parent
    shutil.copytree(conversion_source,root/CONVERTERS/'conversion',
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    shutil.copytree(templates_dir,root/CONVERTERS/'templates',
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    master=str(Path(__file__).resolve().parents[2])
    script='#!/usr/bin/env python3\n"""Regenerate from these frozen inputs with the copied conversion stages."""\nimport json\nimport os\nimport sys\nfrom runpy import run_path\nfrom pathlib import Path\nhere=Path(__file__).resolve().parent\nroot=here.parent\nos.environ[\'PQCD_RUNS_DIR\']=str(root.resolve())\nsys.path.insert(0, MASTER_PATH)\nfrom tools.numeric_evaluate.cpp_program import generate\nfrom tools.convolution_artifact import convolution_record\nsys.path.insert(0, str(here))\nimport conversion\nif len(sys.argv)!=2:\n    raise SystemExit(\'Usage: python generate_explicit_cpp.py NEW_DIRECTORY\')\nconfig=json.loads((here/\'config_cpp.json\').read_text())\nfor binding in config[\'lcda_bindings\'].values():\n    binding[\'path\']=str(root/\'01数据库/LCDA/selected.nlcda.cq\')\ngenerate(convolution_record(run_path(str(root/\'02符号公式/stage_four.py\'))),config,\n         Path(sys.argv[1]),converters=conversion,templates_dir=here/\'templates\', wilson_dir=here/\'wilson\')\n'.replace('MASTER_PATH',repr(master))
    write(root,CONVERTERS+'/generate_explicit_cpp.py',script)
    write(root,CONVERTERS+'/README.md',
          '# 转换工具\n\n'
          'generate_explicit_cpp.py 是统一重新生成入口；使用旁边 conversion 中的分阶段实现和 templates。\n\n'
          '| 文件 | 职责 |\n|---|---|\n'
          '| conversion/numerator.py | 分离 DA 槽位、局部参数和分子公式 |\n'
          '| conversion/fourier.py | 分离已完成 Fourier 的核、测度和分子；输出距离函数 |\n'
          '| conversion/color.py | 导出上游色因子；列出非零值和来源，不重复相乘 |\n'
          '| conversion/scale.py | 导出传播子纵向虚度，区分硬尺度 t |\n'
          '| conversion/configuration.py | 参数、坐标、积分域与函数绑定描述 |\n\n'
          'config_cpp.json 固定本次物理及积分参数；integration_map.json 列出每分量的坐标及区间。\n'
          '这里只将第四步已推导的 Fourier 结果转成 C++，不再次做 Fourier。'
          '新的动量空间输入仍由主流程第四步处理。\n'
          '重新生成需要 PQCD_Master 中的工具运行环境；脚本内 MASTER_PATH 路径搬移后需更新。'
          '生成后的 04数值程序/calc/main 独立运行，不需要 Python。\n')
    write(root,'.clang-format',CLANG_STYLE)
    cpp_files=sorted((root/PROGRAM).rglob('*.cpp'))+sorted((root/DATABASE/'普适函数').glob('*.cpp'))
    subprocess.run([formatter,'-i',*map(str,cpp_files)],check=True,capture_output=True,text=True)
    # Data, converter source and universal code are all checked before a rebuild.
    for folder in (DATABASE,FORMULAS,CONVERTERS):
        for path in sorted((root/folder).rglob('*')):
            if path.is_file():fingerprint[path.relative_to(root).as_posix()]=digest(path)
    sources={path.relative_to(root).as_posix():digest(path) for path in sorted((root/PROGRAM).rglob('*.cpp'))}
    template_hashes={p.name:digest(p) for p in sorted(templates_dir.iterdir()) if p.is_file()}
    manifest={'format':'PQCD_numeric_workflow_v2','generator_sha256':digest(__file__),
              'template_sha256':template_hashes,'inputs':fingerprint,'lcda_sha256':hashes,'sources':sources,
              'channels':[c['label'] for c in channels],'totals':[c['label'] for c in totals],
              'integration':'GSL VEGAS; coherent totals integrated directly; covariance unavailable',
              'normalization':'All color/projector factors already included upstream; ColorFactor.cpp only reports supplied values',
              'source_path':str(source_path) if source_path else None,
              'wilson_profile':wilson.provenance(wilson_dir) if config.get('wilson') else None,
              'formatter':subprocess.run([formatter,'--version'],capture_output=True,text=True,check=True).stdout.strip()}
    write(root,'manifest.json',json.dumps(manifest,ensure_ascii=False,indent=2))
    write(root,'README.md',
          '# 解析公式到数值程序\n\n'
          '01数据库 → 02符号公式 → 03转换工具 → 04数值程序。\n\n'
          '- 01数据库：LCDA/非微扰输入快照，普适 Sudakov、跑动耦合和 Bessel C++ 函数。\n'
          '- 02符号公式：第四步完整产物、逐图表达式和色因子记录。\n'
          '- 03转换工具：分子、Fourier 结果、色因子、尺度和配置转换模块及生成器。\n'
          '- 04数值程序：amp、bbbb、others、calc 和 results。\n\n'
          '参数采用物理符号命名，DA 在分子函数内赋予局部变量。'
          '十进制输入先按其书面值计算，输出 double 最短回读字符串；归一化积分系数保留 double 精度。\n'
          'Shared.cpp 包含数据库中的公共函数；Scale.cpp 区分 omega [GeV²] 与硬尺度 t [GeV]。'
          'ColorFactor.cpp 仅核查已计入振幅的颜色迹，不再次乘入。\n\n'
          '在本目录编译运行（只编译一个翻译单元）：\n```sh\n'
          'c++ -std=c++17 -O2 04数值程序/calc/main.cpp $(pkg-config --cflags --libs gsl) -o 04数值程序/calc/main\n'
          './04数值程序/calc/main 04数值程序/results/integrals.json\n```\n\n'
          '生成后的数值程序不需要 Python。修改输入或配置后重新生成、编译，编译前校验来源指纹。\n'
          '形状因子在被积函数层相干求和后单独积分，不将相关分图误差按独立误差相加；协方差不提供。\n'
          '微扰横向距离采用 0<b_state<1/Lambda_QCD，上限随本次 Lambda 联动并留数值端点余量；'
          '配置较小 bmax 时沿用该值。Cartesian 圆盘及相关距离支持域保存在 integration_map.json，'
          '域外点在计算 Sudakov/RG 前排除；普通数学无穷积分另按其原积分域映射。\n'
          'I/K/J/Y 及 Hankel H1/H2 支持实阶数（含负阶）与复宗量：正实轴用 GSL，复平面用随附 AMOS。'
          '按主支及上游显式 ±i0 求值；不取绝对值替代。溢出、奇点及精度/收敛失败会报告。\n'
          'Bessel 宗量直接按上游完整表达式计算，支持多径向变量、夹角和 Cartesian 距离组合；'
          '虚度/单径向距离的精确拆分仅作可选整理，不作为生成程序的条件。'
          '沿用原测度、积分域和 Jacobian，不新增角积分或重新做 Fourier。\n'
          'note/fixed_point_check.json 保存固定点检查；低采样运行只验证实现，不代表物理收敛。\n')
    (root/'build.ps1').write_text((templates_dir/'build.ps1').read_text(encoding='utf-8-sig'),encoding='utf-8-sig')
    with (root/'README.md').open('a',encoding='utf-8') as readme:
        readme.write('\nWindows 原生编译：powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\\build.ps1\n'
                     '编译并运行：在上述命令末尾加 -Run。脚本读取 PQCD_DATA_DIR 下的环境配置；无需 WSL。\n')
    return manifest


def build(root):
    root=Path(root)
    manifest=json.loads((root/'manifest.json').read_text())
    for name,expected in {**manifest['inputs'],**manifest['sources']}.items():
        if digest(root/name)!=expected:raise ValueError('Stale numerical source/config: '+name)
    compiler=compiler_command()
    binary=root/(PROGRAM+'/calc/'+executable_name('main'))
    command=compiler+['-std=c++17','-O2',str(root/(PROGRAM+'/calc/main.cpp')),*gsl_flags(),'-o',str(binary)]
    result=subprocess.run(command,capture_output=True,text=True,timeout=180)
    write(root,'note/build.json',json.dumps({'command':command,'returncode':result.returncode,'stdout':result.stdout,'stderr':result.stderr},indent=2))
    if result.returncode:raise RuntimeError('C++ build failed: '+result.stderr[-5000:])
    return binary


def calculate_cpp(payload,parameters,directory,source_path=None):
    import numpy as np
    root,config,channels,totals,manifest=generate(payload,parameters,directory,source_path)
    binary=build(root)
    checks=[]
    rng=np.random.default_rng(1731)
    for i,c in enumerate(channels):
        # Exercise equal-radius branch boundaries without setting all fractions
        # equal, which deliberately hits integrable logarithmic propagator poles.
        # Joint lowering may reorder coordinates; use its saved variable map.
        radial_names=set(payload.get('radial_variables',[]))
        plan=getattr(c['ref'],'integration_plan',None)
        if plan is not None:
            radial_names={coord['unit_variable'] for term in plan['terms']
                for coord in term['coordinates'] if coord['source_variable'] in radial_names}
        radial_positions=[j for j,bound in enumerate(c['label']['domain']) if bound[0] in radial_names]
        equal_low=rng.uniform(.08,.92,c['dim']);equal_high=rng.uniform(.08,.92,c['dim'])
        equal_low[radial_positions]=.23;equal_high[radial_positions]=.61
        points=[equal_low,equal_high,
                np.linspace(.17,.79,c['dim']),np.linspace(.79,.17,c['dim']),
                *rng.uniform(.08,.92,size=(4,c['dim']))]
        for coordinates in points:
            point=np.asarray([coordinates])
            expected=complex(c['ref'](point)[0])
            run=subprocess.run([str(binary),'--point',str(i),*map(str,point[0])],capture_output=True,text=True,check=True)
            real,imag=map(float,run.stdout.split());actual=complex(real,imag)
            if not np.isfinite([actual.real,actual.imag,expected.real,expected.imag]).all():raise ValueError('Nonfinite fixed-point value')
            error=abs(actual-expected);tolerance=1e-11+2e-9*abs(expected)
            checks.append({'channel':i,'unit_point':point[0].tolist(),'expected':[expected.real,expected.imag],
                           'actual':[real,imag],'absolute_error':error,'tolerance':tolerance,'passed':error<=tolerance})
    write(root,'note/fixed_point_check.json',json.dumps(checks,indent=2))
    if not all(c['passed'] for c in checks):raise ValueError('C++ fixed-point comparison failed; integration not run')
    result_path=root/PROGRAM/'results/integrals.json'
    run=subprocess.run([str(binary),str(result_path)],capture_output=True,text=True,timeout=int(os.getenv('PQCD_TIMEOUT','300')))
    write(root,'note/run.json',json.dumps({'returncode':run.returncode,'stdout':run.stdout,'stderr':run.stderr},indent=2))
    if run.returncode:raise RuntimeError('Generated C++ numerical program failed: '+run.stderr[-4000:])
    values=json.loads(result_path.read_text());labels=[];ff={}
    for i,c in enumerate(channels+totals):
        real,imag=values[2*i:2*i+2]
        estimate={'real':real['mean'],'imag':imag['mean'],'real_error':real['error'],'imag_error':imag['error']}
        label={**c['label'],**estimate};labels.append(label)
        if c in totals:ff[label['observable']]=estimate
    return {'status':'evaluated','mode':payload.get('mode','components'),'observables':ff,'matrix_element':payload.get('matrix_element'),'components':labels,
            'method':'explicit_cpp_gsl_vegas','observable_transform':config['observable_transform'],'config':config,
            'covariance':None,'Q':None,'chi2':None,'dof':None,'lcda_sha256':manifest['lcda_sha256'],
            'program_directory':str(root),'program_manifest_sha256':digest(root/'manifest.json'),
            'physical_validation':'requires_review','fixed_point_checks':len(checks),
            'qualification':'Statistical integration errors only; coherent totals integrated directly; no shared-sample covariance. Endpoint/cutoff systematics not included.'}
