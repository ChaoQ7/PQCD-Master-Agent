"""Fixed coordinate and rest-frame conventions reach the real planning path."""
from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest

import jsonschema
import sympy as sp
import yaml

from agent_dialogue import Session,ToolBox,TOOL_SCHEMAS
from pipeline_fixture import public_fixture_plan,FakeBridge,FIXTURE_TASK
from planning_host import canonical_drafts
from tools.calculation_reduction import public_kinematics,source_hashes,reduce_auxiliary_vectors
from tools.planning_kinematics import _vectors,_dot
from tools.convolution_coordinates import scalar
from tools.physical_plan import compile_plan,model_plan_from_internal,public_schema
from tools.task_contract import parse_process_answer

ROOT=Path(__file__).resolve().parents[1]


class CalculationReductionTests(unittest.TestCase):
    def test_saved_public_plan_omits_lcda_copies_and_keeps_explicit_overrides(self):
        from tools.planning_kinematics import numeric_symbols

        source=public_fixture_plan()
        source['kinematics']['states'].pop(0)
        symbols=source['output']['numeric_parameters']['symbols']
        symbols.update(m_b=5.28,f_b=0.21,omega_b=0.4)
        draft=canonical_drafts({'plan':source})
        public=yaml.safe_load(draft['model_plan_yaml'])['output']['numeric_parameters']['symbols']
        self.assertFalse({'m_b','f_b','omega_b'} & public.keys())
        self.assertEqual(public['M'],5.28)
        before=numeric_symbols(compile_plan(source)[0])[0]
        after=numeric_symbols(yaml.safe_load(draft['plan_yaml']))[0]
        for name in ('M','f_b','omega_b'):
            self.assertEqual(before[sp.Symbol(name)],after[sp.Symbol(name)])
        symbols['omega_b']=0.42
        override=yaml.safe_load(canonical_drafts({'plan':source})['model_plan_yaml'])
        self.assertEqual(override['output']['numeric_parameters']['symbols']['omega_b'],0.42)

    def automatic_decay(self, initial, finals):
        return {'task':{'calculation_type':'amplitude','process':{'initial':initial,'finals':[
            {'id':f'final{i}','name':name} for i,name in enumerate(finals,1)]}},
            'calculation':{'loops':0,'twists':['twist-unclassified',2,3,4]}}

    def test_hard_order_and_substitutions_follow_the_compiled_decay(self):
        source = self.automatic_decay('B0',['pi+','pi-'])
        compiled, selection = compile_plan(source,{'massless_states':['final1','final2']})
        self.assertNotIn('gs_power',public_schema()['properties']['calculation']['properties'])
        self.assertEqual(compiled['calculation']['gs_power'],2)
        report = selection['calculation_reduction']
        self.assertEqual(report['hard_scattering_order']['tested'],[{'gs_power':2,'connected_graphs':144}])
        rules = report['hard_kernel']['effective_rules']
        masses = {'m_b':'M_initial','m_u':'0','m_d':'0','m_s':'0'}
        transverse = {f'k{i}{axis}':'0' for i in range(1,4) for axis in ('x','y')}
        self.assertEqual(rules,{'numerator':[{**transverse,**masses}],'denominator':[masses]})
        self.assertNotIn('approximations',source['calculation'])
        self.assertEqual(scalar(compiled['kinematics']['constraints']['mass_squared']['final1']),0)
        self.assertNotIn('m0_pi',rules['numerator'][0])
        source['calculation']['approximations'] = ['denominator: m_s=m_s_hard']
        _, selection = compile_plan(source)
        rules = selection['calculation_reduction']['hard_kernel']['effective_rules']
        self.assertEqual(rules['numerator'][0]['m_s'],'0')
        self.assertEqual(rules['denominator'][0],{'m_s':'m_s_hard'})
        self.assertNotIn('m_s',rules['denominator'][1])

    def test_unsupported_loop_order_does_not_fall_back_to_tree_level(self):
        source = self.automatic_decay('B0',['pi+','pi-'])
        source['calculation']['loops'] = 1
        with self.assertRaisesRegex(ValueError,'无法计算 loops: 1'):
            compile_plan(source)

    def test_radiative_order_includes_the_chromomagnetic_vertex(self):
        source = self.automatic_decay('Lambda_b',['Lambda','gamma'])
        compiled, selection = compile_plan(source)
        self.assertEqual(compiled['calculation']['gs_power'],2)
        self.assertEqual(selection['calculation_reduction']['hard_scattering_order']['candidates'],[2,4])
        compiled, selection = compile_plan(source,{'interaction_request':['O8g']})
        self.assertEqual(compiled['calculation']['gs_power'],4)
        self.assertEqual(selection['calculation_reduction']['hard_scattering_order']['tested'],
                         [{'gs_power':4,'connected_graphs':68}])

    def test_d_projector_mass_stays_distinct_from_the_light_propagator_mass(self):
        from tools.hard_approximations import propagator_mass

        source = self.automatic_decay('Bbar0',['D+','pi-'])
        compiled, selection = compile_plan(source)
        self.assertEqual(propagator_mass(compiled,'d'),'m_d_propagator')
        rules = selection['calculation_reduction']['hard_kernel']['effective_rules']
        for scope in ('numerator','denominator'):
            self.assertEqual(rules[scope][0]['m_d_propagator'],'0')
            self.assertNotIn('m_d',rules[scope][0])

    def test_old_public_power_is_checked_against_inference(self):
        source = self.automatic_decay('B0',['pi+','pi-'])
        source['calculation']['gs_power'] = 2
        self.assertEqual(compile_plan(source)[0]['calculation']['gs_power'],2)
        source['calculation']['gs_power'] = 4
        with self.assertRaisesRegex(ValueError,'请删除该字段'):
            compile_plan(source)

    def test_two_body_plan_derives_on_shell_totals_and_cq_charts(self):
        from tools.convolution_measure import from_plan
        from tools.planning_kinematics import numeric_symbols

        source = self.automatic_decay('Lambda_b',['Lambda_c','pi-'])
        jsonschema.validate(source,public_schema())
        compiled, selection = compile_plan(source)
        self.assertEqual(compiled['calculation']['gs_power'],4)
        states = compiled['kinematics']['states']
        self.assertEqual([part['constituent'] for part in states[1]['partons']],['u','d','c'])
        measure = from_plan(compiled)['states']
        self.assertEqual([chart['independent_constituent'] for chart in measure[1]['independents']],['u','d'])
        vectors, _ = _vectors(compiled)
        parent, first, second = (vectors[state['momentum']] for state in states)
        self.assertEqual((parent-first-second).applyfunc(sp.simplify),sp.zeros(4,1))
        bindings = numeric_symbols(compiled)[0]
        self.assertGreater(float((first[0]-first[1]).subs(bindings)),0)
        self.assertLess(float((second[0]-second[1]).subs(bindings)),0)
        for vector, mass in [(first,2.286),(second,.14)]:
            self.assertAlmostEqual(float(_dot(vector,vector).subs(bindings)),mass**2)
        self.assertEqual(selection['calculation_reduction']['final_kinematics']['conservation_residual'],['0']*4)
        with self.assertRaisesRegex(ValueError,'below threshold'):
            compile_plan(source,{'mass_overrides':{'final1':6.0}})

    def test_library_binds_the_used_weak_parameters_for_conjugate_decays(self):
        from interaction_library import bind_coefficient_flavor,resolve
        from tools.numeric_evaluate.wilson import bindings

        expressions = []
        for initial in ('B0','Bbar0'):
            source = self.automatic_decay(initial,['pi+','pi-'])
            compiled, selection = compile_plan(source,{'massless_states':['final1','final2']})
            info = selection['calculation_reduction']['weak_parameters']
            symbols = compiled['output']['numeric_parameters']['symbols']
            self.assertEqual(symbols['GF'],1.1663787e-05)
            self.assertEqual(info['constant_sources']['GF'],
                             'library/hamiltonian/weak_parameters.json:constants.GF')
            self.assertEqual(set(info['ckm_symbols']),{'Vud','Vub','Vcd','Vcb','Vtd','Vtb'})
            self.assertEqual(symbols['Vub']['imag'],-0.0034012749037793046)
            self.assertNotIn('Vus',symbols)
            resolved = resolve(compiled['interaction'],compiled['kinematics']['states'])
            term = resolved['terms'][0]
            expressions.append(sp.sympify(bind_coefficient_flavor(term['record']['ckm'],term['bindings'])))
            coefficient, scale = sp.symbols('C1 t_g')
            replacements, options = bindings([coefficient],scale,compiled,sp)
            self.assertEqual(replacements[coefficient],sp.Function('WilsonC')(1,scale))
            self.assertEqual(options,{'scheme':info['wilson_scheme']})
        self.assertEqual(expressions[0],sp.conjugate(expressions[1]))

    def vector_fixture(self,record):
        from pipeline_fixture import FIXTURE_PLAN
        plan=yaml.safe_load(FIXTURE_PLAN)
        plan['kinematics'].pop('vectors',None)
        final=plan['kinematics']['states'][1]
        final['partons'][0]['components']=[2,1,0,0]
        final['partons'][1]['components']=[0,0,0,0]
        return plan,{'projectors':[dict(name='pi',**record)],'numerical_models':[]}

    def test_transfer_and_reference_vectors_are_generated_from_existing_momenta(self):
        source=public_fixture_plan()
        self.assertNotIn('vectors',source['kinematics'])
        compiled,selection=compile_plan(source)
        vectors,_=_vectors(compiled)
        self.assertEqual(vectors['q'],vectors['p']-vectors['p_prime'])
        n,v=vectors['n_final1'],vectors['v_final1']
        self.assertEqual((_dot(n,n),_dot(v,v),_dot(n,v)),(0,0,1))
        self.assertEqual(n,sp.Matrix([0,1,0,0]))
        self.assertEqual(selection['calculation_reduction']['auxiliary_vectors']['status'],'derived')

    def test_public_plan_rejects_empty_and_redundant_vector_formulas(self):
        for vectors in [[],[{'id':'q','expression':'p-p_prime'}],[{'id':'q','components':[1,2,0,0]}]]:
            with self.subTest(vectors=vectors):
                source=public_fixture_plan();source['kinematics']['vectors']=vectors
                with self.assertRaises(ValueError):compile_plan(source)
        source=public_fixture_plan();source['kinematics']['vectors']=[{'id':'q','components':['M/Sqrt(2)',0,0,0]}]
        with self.assertRaisesRegex(ValueError,'omit this redundant vector'):compile_plan(source)

    def test_longitudinal_polarization_is_transverse_and_unit_normalized(self):
        plan,library=self.vector_fixture({'type':'light vector meson','twist-2':['GS(eps_l_star)']})
        report=reduce_auxiliary_vectors(plan,'amplitude',library)
        vectors,_=_vectors(plan);eps=vectors['eps_l_star_final1'];P=vectors['p_prime']
        self.assertEqual(sp.simplify(_dot(eps,P)),0)
        self.assertEqual(sp.simplify(_dot(eps,eps)),-1)
        self.assertEqual(report['status'],'derived')
        state=plan['kinematics']['states'][1]
        state['partons'][0]['components']=[1,1,0,0]
        plan['kinematics'].pop('vectors');state.pop('lcda_symbols')
        report=reduce_auxiliary_vectors(plan,'amplitude',library)
        self.assertEqual(report['status'],'requires_physical_inputs')
        self.assertNotIn('eps_l_star_final1',_vectors(plan)[0])

    def test_transverse_polarization_remains_independent(self):
        plan,library=self.vector_fixture({'type':'light vector meson','twist-2':['GS(eps_t_star)']})
        report=reduce_auxiliary_vectors(plan,'amplitude',library)
        self.assertEqual(report['missing_physical_inputs'][0]['roles'],['eps_t_star'])
        plan['kinematics']['vectors']=[{'id':'eps_t_star_final1','components':[0,0,1,0]}]
        report=reduce_auxiliary_vectors(plan,'amplitude',library,reject_redundant=True)
        self.assertEqual(report['status'],'derived')

    def test_only_second_daughter_is_fixed_by_conservation(self):
        record={'type':'P-wave two-meson','twist-2':['GS(p1)*GS(p2)'],
                'momentum_fractions':{'daughter_order':{'slots':[{'momentum':'p1'},{'momentum':'p2'}]}}}
        plan,library=self.vector_fixture(record)
        report=reduce_auxiliary_vectors(plan,'amplitude',library)
        self.assertEqual(report['status'],'requires_physical_inputs')
        plan['kinematics']['vectors']=[{'id':'p1_final1','components':['6/5','2/5','1/10',0]}]
        report=reduce_auxiliary_vectors(plan,'amplitude',library,reject_redundant=True)
        vectors,_=_vectors(plan)
        self.assertEqual(vectors['p1_final1']+vectors['p2_final1'],vectors['p_prime'])
        self.assertEqual(report['status'],'derived')

    def test_fixed_coordinate_fields_are_not_model_inputs(self):
        for location in ('kinematics','vector'):
            for field,value in [('coordinates','light_cone'),('component_order',['plus','minus','x','y'])]:
                with self.subTest(location=location,field=field):
                    plan=public_fixture_plan()
                    target=plan['kinematics'] if location=='kinematics' else {'id':'n','components':[0,1,0,0]}
                    target[field]=value
                    if location=='vector':plan['kinematics']['vectors']=[target]
                    with self.assertRaises(jsonschema.ValidationError):jsonschema.validate(plan,public_schema())
                    with self.assertRaisesRegex(ValueError,'calculation_reduction'):compile_plan(plan)

    def test_meson_rest_frame_preserves_physical_distribution_and_source(self):
        source=public_fixture_plan();before=deepcopy(source)
        compiled,selection=compile_plan(source)
        report=selection['calculation_reduction']
        self.assertEqual(source,before)
        self.assertNotIn('coordinates',source['kinematics'])
        self.assertEqual(compiled['kinematics']['coordinates'],'light_cone')
        self.assertEqual(compiled['kinematics']['component_order'],['plus','minus','x','y'])
        self.assertEqual(report['initial']['status'],'verified')
        self.assertEqual(report['initial']['mass_expression'],'M')
        self.assertAlmostEqual(report['initial']['mass_GeV'],5.28)
        self.assertEqual(report['initial']['generated_partons'],[])
        self.assertEqual(report['initial']['residuals'],['0']*4)
        for left,right in zip(source['kinematics']['states'][0]['partons'],compiled['kinematics']['states'][0]['partons']):
            self.assertEqual(left['components'],right['components'])

    def test_three_parton_baryon_uses_same_frame_and_only_completes_missing_line(self):
        raw=yaml.safe_load((ROOT/'examples/lambdab-lambdac-pi/plan.yaml').read_text())
        source=model_plan_from_internal(raw,parse_process_answer('Lambda_b -> Lambda_c pi-'))
        initial=source['kinematics']['states'][0];initial['lcda_symbols']={'m':'M'}
        initial['partons'][1]['components']=['M*x1/Sqrt(2)',0,'k1x','k1y']
        initial['partons'][2]['components']=['M*x2/Sqrt(2)',0,'k2x','k2y']
        before=deepcopy(source)
        value,selection=compile_plan(source)
        self.assertEqual(source,before)
        report=selection['calculation_reduction']['initial']
        self.assertEqual(report['status'],'verified')
        self.assertEqual(report['generated_partons'],['kb'])
        self.assertIn('NLCDA_BB.cq',report['mass_source'])
        actual=value['kinematics']['states'][0]
        for index in (1,2):self.assertEqual(actual['partons'][index]['components'],initial['partons'][index]['components'])
        total=[sp.simplify(sum(scalar(p['components'][i]) for p in actual['partons'])) for i in range(4)]
        expected=[scalar(x) for x in report['components']]
        self.assertEqual([sp.simplify(a-b) for a,b in zip(total,expected)],[0]*4)

    def test_same_generation_works_for_two_parton_meson(self):
        source=public_fixture_plan();source['kinematics']['states'][0]['partons'][0].pop('components')
        result,selection=compile_plan(source)
        self.assertEqual(selection['calculation_reduction']['initial']['generated_partons'],['k2'])
        self.assertEqual(selection['calculation_reduction']['initial']['residuals'],['0']*4)
        self.assertEqual(result['kinematics']['states'][0]['partons'][1]['components'],source['kinematics']['states'][0]['partons'][1]['components'])

    def test_omitted_initial_uses_catalog_and_one_spectator_chart(self):
        from tools.convolution_measure import from_plan

        plan = public_fixture_plan()
        plan['kinematics']['states'].pop(0)
        jsonschema.validate(plan, public_schema())
        compiled, report = compile_plan(plan)
        initial = compiled['kinematics']['states'][0]
        self.assertEqual(initial['lcda'], 'B')
        self.assertEqual(initial['momentum'], 'p_initial')
        measure = from_plan(compiled)['states'][0]
        self.assertEqual(measure['independent_constituent'], 'anti_u')
        self.assertEqual(measure['matrix_arguments'], ['x1','k1x','k1y'])
        actual, _ = _vectors(compiled)
        self.assertEqual(actual['p_initial'], sp.Matrix(['M/sqrt(2)', 'M/sqrt(2)', 0, 0]))
        self.assertEqual(report['calculation_reduction']['initial']['spectator_axis'], 'plus')

    def test_omitted_baryon_uses_cq_order_and_two_spectators(self):
        from tools.convolution_measure import from_plan

        raw = yaml.safe_load((ROOT/'examples/lambdab-lambdac-pi/plan.yaml').read_text())
        source = model_plan_from_internal(raw, parse_process_answer('Lambda_b -> Lambda_c pi-'))
        source['kinematics']['states'].pop(0)
        compiled, report = compile_plan(source)
        initial = compiled['kinematics']['states'][0]
        self.assertEqual([part['constituent'] for part in initial['partons']], ['u','d','b'])
        measure = from_plan(compiled)
        slots = measure['states'][0]
        self.assertEqual([c['independent_constituent'] for c in slots['independents']], ['u','d'])
        self.assertTrue(any(c.get('kind')=='simplex' and c.get('state')=='initial' for c in measure['constraints']))
        self.assertEqual(report['calculation_reduction']['initial']['residuals'], ['0']*4)

    def test_complete_moving_initial_state_is_rejected(self):
        source=public_fixture_plan();part=source['kinematics']['states'][0]['partons'][0]
        part['components'][0]='('+part['components'][0]+')+0.2'
        part['components'][1]='('+part['components'][1]+')-0.2'
        with self.assertRaisesRegex(ValueError,'fixed rest frame'):compile_plan(source)

    def test_mass_source_is_required_and_explicit_human_override_is_preserved(self):
        from tools.calculation_reduction import reduce_initial_frame
        compiled,_=compile_plan(public_fixture_plan())
        with self.assertRaisesRegex(ValueError,'verified initial hadron mass'):
            reduce_initial_frame(compiled,library={'projectors':[],'numerical_models':[]})
        source=public_fixture_plan();source['output']['numeric_parameters']['symbols']['M']=6.1
        result,selection=compile_plan(source,{'mass_overrides':{'initial':6.1}})
        report=selection['calculation_reduction']['initial']
        self.assertEqual(report['mass_GeV'],6.1)
        self.assertEqual(report['mass_source'],'host.task_contract.mass_overrides.initial')
        self.assertEqual(result['output']['numeric_parameters']['symbols']['M'],6.1)

    def test_existing_cartesian_vectors_convert_without_changing_four_vector(self):
        result=public_kinematics({'coordinates':'cartesian','component_order':['t','x','y','z'],
            'states':[{'state':'initial','partons':[{'momentum':'k','components':['E',1,2,3]}]}],
            'vectors':[{'id':'n','coordinates':'light_cone','components':[0,1,0,0]}]})
        actual=[scalar(x) for x in result['states'][0]['partons'][0]['components']]
        E=sp.Symbol('E');expected=[(E+3)/sp.sqrt(2),(E-3)/sp.sqrt(2),1,2]
        self.assertEqual([sp.simplify(a-b) for a,b in zip(actual,expected)],[0]*4)
        self.assertEqual([scalar(x) for x in result['vectors'][0]['components']],[0,1,0,0])
        self.assertNotIn('coordinates',result['vectors'][0])

    def test_calculation_tool_preview_and_saved_review_share_the_same_record(self):
        self.assertIn('calculation_reduction',[row['function']['name'] for row in TOOL_SCHEMAS])
        with tempfile.TemporaryDirectory() as directory:
            session=Session(Path(directory)/'chat');session.messages.append({'role':'user','content':FIXTURE_TASK})
            bridge=FakeBridge(directory);captured={}
            def reviewer(payload):
                captured.update(payload)
                return json.dumps({'decision':'pass','summary':'Fixture check','findings':[],
                    'checks':[{'item':i,'object':'fixture','evidence':'fixture','conclusion':'checked'} for i in range(1,7)]})
            box=ToolBox(session,bridge=bridge,reviewer=reviewer,emit=lambda _:None)
            request={'plan':public_fixture_plan()};preview=box.call('calculation_reduction',request)
            self.assertEqual(bridge.calls,[])
            saved=box.call('save_plan_draft',request)
            record=json.loads((session.directory/'calculation-reduction.json').read_text())
            self.assertEqual(record,preview['calculation_reduction'])
            self.assertEqual(record,saved['calculation_reduction'])
            self.assertEqual(record,captured['calculation_reduction'])
            self.assertEqual(record['sources'],source_hashes())
            self.assertEqual(canonical_drafts({},session.directory)['calculation_reduction'],record)
            self.assertEqual(bridge.calls,[])

    def test_fixed_coordinate_questions_do_not_reach_user(self):
        with tempfile.TemporaryDirectory() as directory:
            def no_question(_):self.fail('Fixed calculation conventions must not be asked')
            box=ToolBox(Session(directory),reader=no_question,emit=lambda _:None)
            for question in ['采用光锥坐标还是 Cartesian 坐标？','四动量的分量顺序怎么选？','初态静止系还是运动系？',
                             'gs_power 取几？','分子中的横动量是否取零？','分母是否保留横动量？','轻夸克质量怎么取？']:
                self.assertEqual(box.ask(question,setting='approximations')['status'],'not_required')
            with self.assertRaisesRegex(ValueError,'initial_rapidity'):
                box.call('solve_kinematics',{'initial_mass':5.28,'final_mass':0,'q2':0,'initial_rapidity':1})


if __name__=='__main__':unittest.main()
