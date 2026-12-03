"""Standard identities -> net flavor -> complete Hamiltonian, without AI fields."""
from copy import deepcopy
from collections import Counter
import json
from pathlib import Path
import re
import tempfile
import unittest

import yaml

from tools.particle_catalog import lookup,records,key
from tools.task_contract import parse_process_answer
from tools.flavor_selection import select,flavor_change,CATALOG
from tools.physical_plan import compile_plan,model_plan_from_internal,public_schema
from planning_host import canonical_drafts,contract_from_messages
from pipeline_fixture import public_fixture_plan

ROOT=Path(__file__).resolve().parents[1]


class FlavorSelectionTests(unittest.TestCase):
    def test_standard_names_and_aliases_fix_components(self):
        self.assertEqual(lookup('B̄⁰')['constituents'],['b','anti_d'])
        self.assertEqual(lookup('B0')['constituents'],['anti_b','d'])
        self.assertEqual(lookup('Lambda_b')['constituents'],['b','u','d'])
        self.assertEqual(len(lookup('pi0')['flavor_components']),2)
        aliases={}
        for row in records():
            for name in [row['name'],*row['aliases']]:
                if key(name) in aliases:self.assertEqual(aliases[key(name)],row['name'])
                aliases[key(name)]=row['name']
        for name in ['B','K','Xi_b']:self.assertIsNone(lookup(name))

    def test_multihadron_user_text_is_parsed_without_asking_composition(self):
        process=parse_process_answer('计算 B⁰ → π⁺π⁻ 的 BR 和 CPV')
        self.assertEqual([p['name'] for p in process['finals']],['pi+','pi-'])
        self.assertEqual(process['initial']['constituents'],['anti_b','d'])
        for text in ['B0 -> Xunknown pi-','B0 -> pi+ Xunknown','B -> pi+ pi-']:
            self.assertIsNone(parse_process_answer(text))

    def test_nonleptonic_quark_pair_cancellation_and_charm_change(self):
        cases={
            'B0 -> pi+ pi-':'H_anti_b_to_anti_d',
            'Bbar0 -> pi+ pi-':'H_b_to_d',
            'B- -> K- pi0':'H_b_to_s',
            'Bsbar0 -> pi+ pi-':'H_b_to_s',
            'Bbar0 -> D+ pi-':'H_b_to_d_CC_cu',
            'B0 -> D- pi+':'H_anti_b_to_anti_d_CC_cu',
            'Bbar0 -> pi+ D-':'H_b_to_d_CC_uc',
        }
        for text,name in cases.items():
            with self.subTest(text=text):self.assertEqual(select(parse_process_answer(text))['hamiltonian'],name)
        result=select(parse_process_answer('B0 -> pi+ pi-'))
        self.assertEqual(result['flavor_change'],{'b':1,'d':-1})
        self.assertEqual(len(result['operators']),12)
        self.assertIn('O1c_hc',result['operators']);self.assertIn('O10_hc',result['operators'])

    def test_equal_quark_flavor_with_different_external_classes(self):
        cases={'Bbar0 -> Kstarbar0 photon':'H_b_to_s_radiative',
               'Bbar0 -> Kbar0 mu+ mu-':'H_b_to_s_ll',
               'Bbar0 -> Kbar0 nu_mu anti_nu_mu':'H_b_to_s_nunu',
               'B- -> D0 mu- anti_nu_mu':'H_b_to_c_lnu'}
        for text,name in cases.items():
            with self.subTest(text=text):self.assertEqual(select(parse_process_answer(text))['hamiltonian'],name)
        with self.assertRaisesRegex(ValueError,'do not match'):select(parse_process_answer('B- -> D0 mu- nu_mu'))
        with self.assertRaisesRegex(ValueError,'unavailable'):select(parse_process_answer('B- -> K- pi+'))

    def test_catalog_matches_are_unique_and_agree_with_operator_fields(self):
        rows=json.loads(CATALOG.read_text());automatic=[]
        for row in rows:
            condition=row['selection']
            if condition['automatic']:
                signature=json.dumps({k:v for k,v in condition.items() if k!='automatic'},sort_keys=True)
                self.assertNotIn(signature,automatic);automatic.append(signature)
            operators={x['name']:x for x in json.loads((CATALOG.parent/row['operator_file']).read_text())}
            for name in row['operators']:
                balance=Counter()
                for field,bar in re.findall(r'\b([a-z]+?)(bar)?\[(?:alpha|beta)\]',operators[name]['operator']):
                    if field=='f':continue
                    flavor=row['bindings'].get(field,field)
                    if flavor in {'u','d','s','c','b'}:balance[flavor]+=1 if bar else -1
                actual={k:v for k,v in sorted(balance.items()) if v}
                self.assertEqual(actual,condition['flavor_change'],(row['name'],name))

    def test_public_plan_has_no_flavor_or_interaction_input(self):
        schema=public_schema()
        self.assertNotIn('interaction',schema['properties'])
        self.assertNotIn('matrix_element',schema['properties']['task']['properties'])
        state=schema['properties']['kinematics']['properties']['states']['items']
        self.assertNotIn('constituent',state['properties']['partons']['items']['properties'])
        self.assertNotIn('flavor_components',state['properties'])
        source=public_fixture_plan();before=deepcopy(source)
        result,selection=compile_plan(source,{'calculation_kind':'form_factor'})
        self.assertEqual(source,before)
        self.assertEqual(result['kinematics']['states'][0]['partons'][0]['constituent'],'b')
        self.assertEqual(result['interaction']['names'],['vector_current','tensor_current'])
        self.assertEqual(selection['flavor_change'],{'b':-1,'d':1})
        source['interaction']={'kind':'hamiltonian','names':['H_b_to_s']}
        with self.assertRaisesRegex(ValueError,'program-owned'):compile_plan(source)

    def test_names_only_plan_compiles_full_hamiltonian_and_freezes_evidence(self):
        raw=yaml.safe_load((ROOT/'examples/b0-pipi/plan.yaml').read_text())
        process=parse_process_answer('B0 -> pi+ pi-')
        source=model_plan_from_internal(raw,process);before=deepcopy(source)
        result,selection=compile_plan(source,{'process':process,'calculation_kind':'decay'})
        self.assertEqual(result['interaction'],{'kind':'hamiltonian','names':['H_anti_b_to_anti_d']})
        self.assertEqual(source,before)
        from diagram_engine import enumerate_plan
        topology=enumerate_plan(yaml.safe_dump(result))
        self.assertEqual(len(topology['graphs']),144)
        self.assertEqual(len(selection['operators']),12)
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory);draft=canonical_drafts({'plan':source},task_contract={'process':process,'calculation_kind':'decay'})
            for name in ['plan','strategy']:(path/(name+'.draft.yaml')).write_text(draft[name+'_yaml'])
            for name in ['flavor_selection','strategy_reduction']:
                (path/(name.replace('_','-')+'.json')).write_text(json.dumps(draft[name]))
            self.assertEqual(canonical_drafts({},path)['flavor_selection']['hamiltonian'],'H_anti_b_to_anti_d')

    def test_explicit_operator_subset_must_be_authorized_in_user_text(self):
        raw=yaml.safe_load((ROOT/'examples/b0-pipi/plan.yaml').read_text())
        process=parse_process_answer('B0 -> pi+ pi-');source=model_plan_from_internal(raw,process)
        contract=contract_from_messages([{'role':'user','content':'计算 B0 -> pi+ pi-，仅 O1u_hc 贡献'}])
        compiled,_=compile_plan(source,contract)
        self.assertEqual(compiled['interaction']['names'],['O1u_hc'])
        with self.assertRaisesRegex(ValueError,'not part'):
            compile_plan(source,dict(contract,interaction_request=['O1u']))

    def test_mixed_state_net_flavor_is_checked_per_component(self):
        process=parse_process_answer('B- -> K- pi0')
        self.assertEqual(flavor_change(process),{'b':-1,'s':1})
        process['finals'][1]['flavor_components'][1][-1]='anti_s'
        with self.assertRaisesRegex(ValueError,'unique net flavor'):flavor_change(process)

    def test_resolved_process_answers_composition_questions_without_input(self):
        from agent_dialogue import Session,ToolBox
        with tempfile.TemporaryDirectory() as directory:
            session=Session(directory);session.messages.append({'role':'user','content':'计算 B0 -> pi+pi- 的 BR'})
            def no_input(_):self.fail('Standard particle composition must not be asked again')
            box=ToolBox(session,reader=no_input,emit=lambda _:None)
            preview=box.call('resolve_process',{})
            self.assertEqual(preview['selection']['hamiltonian'],'H_anti_b_to_anti_d')
            self.assertEqual(box.ask('初末态价夸克组分是什么？',setting='process')['status'],'not_required')
            self.assertEqual(box.ask('应该使用哪个哈密顿量？')['status'],'not_required')

    def test_particle_name_plan_is_the_only_model_schema(self):
        import jsonschema
        from agent_dialogue import TOOL_SCHEMAS
        schema=next(s['function']['parameters']['properties']['plan'] for s in TOOL_SCHEMAS if s['function']['name']=='save_plan_draft')
        value=public_fixture_plan();jsonschema.validate(value,schema)
        value['kinematics']['states'][0]['partons'][0]['constituent']='b'
        with self.assertRaises(jsonschema.ValidationError):jsonschema.validate(value,schema)

    def test_public_plan_rejects_prose_labels_and_fixed_output_controls(self):
        import jsonschema
        cases=[(('task','name'),'B0_pipi'),(('task','description'),{'observable':'BR and CPV'}),
               (('task','observable'),'Fplus'),(('task','task_mode'),'standard'),
               (('calculation','order'),'LO'),(('output','items'),['amplitude'])]
        for path,payload in cases:
            with self.subTest(field='.'.join(path)):
                value=public_fixture_plan();value[path[0]][path[1]]=payload
                with self.assertRaises(jsonschema.ValidationError):jsonschema.validate(value,public_schema())
                with self.assertRaises(ValueError):compile_plan(value)

    def test_executable_template_and_automatic_internal_fields(self):
        import jsonschema
        from tools.plan_schema import validate_schema
        value=yaml.safe_load((ROOT/'plan_template.yaml').read_text())
        value['task']={'calculation_type':'form_factor','process':{'initial':'B-','finals':[{'id':'final1','name':'pi-'}]}}
        value['calculation'].update(loops=0,twists=['twist-unclassified','twist-2','twist-3'])
        for state in value['kinematics']['states']:
            for part in state['partons']:part['components']=[0,0,0,0]
        jsonschema.validate(value,public_schema())
        source=public_fixture_plan();source.pop('output');before=deepcopy(source)
        drafts=canonical_drafts({'plan':source});internal=yaml.safe_load(drafts['plan_yaml'])
        strategy=yaml.safe_load(drafts['strategy_yaml']);validate_schema(internal,strategy)
        self.assertEqual(source,before)
        self.assertEqual(yaml.safe_load(drafts['model_plan_yaml']),source)
        self.assertEqual(set(source['task']),{'calculation_type','process'})
        self.assertNotIn('gs_power',source['calculation'])
        self.assertEqual(internal['calculation']['gs_power'],2)
        self.assertEqual(internal['task']['name'],'form_factor_B_minus_pi_minus')
        self.assertEqual(internal['task']['task_mode'],'standard')
        self.assertEqual(internal['task']['description']['process'],source['task']['process'])
        self.assertEqual(internal['output']['items'],['amplitude','coefficients','convolution_formula','numerical_result'])
        self.assertEqual(internal['interaction']['names'],['vector_current','tensor_current'])

    def test_explicit_user_subset_still_selects_current_and_extraction(self):
        value=public_fixture_plan()
        drafts=canonical_drafts({'plan':value},task_contract={'calculation_kind':'form_factor','observables':['Fplus']})
        self.assertEqual(yaml.safe_load(drafts['plan_yaml'])['interaction']['names'],['vector_current'])
        self.assertEqual(drafts['strategy_reduction']['form_factors']['names'],['Fplus'])

    def test_calculation_type_is_required_and_exclusive(self):
        import jsonschema
        schema=public_schema()
        for choice in [None,'form_factor/amplitude','decay','',[],['form_factor','amplitude']]:
            with self.subTest(choice=choice):
                value=public_fixture_plan()
                if choice is None:value['task'].pop('calculation_type')
                else:value['task']['calculation_type']=choice
                with self.assertRaises(jsonschema.ValidationError):jsonschema.validate(value,schema)
                with self.assertRaisesRegex(ValueError,'calculation_type'):compile_plan(value)

    def test_same_states_and_flavor_use_explicit_calculation_type(self):
        source=public_fixture_plan()
        process=parse_process_answer('B- -> pi-')
        factor,_=compile_plan(source)
        self.assertEqual(factor['interaction']['kind'],'operator')
        source['task']['calculation_type']='amplitude'
        amplitude,evidence=compile_plan(source)
        self.assertEqual(amplitude['interaction'],{'kind':'hamiltonian','names':['H_b_to_d']})
        self.assertEqual(evidence['calculation_type'],'amplitude')
        self.assertNotIn('calculation_type',amplitude['task'])
        with self.assertRaisesRegex(ValueError,'不一致'):
            compile_plan(source,{'process':process,'calculation_kind':'form_factor'})

    def test_pi_zero_weights_are_filled_by_program(self):
        raw=yaml.safe_load((ROOT/'examples/b0-pipi/plan.yaml').read_text());process=parse_process_answer('B- -> K- pi0')
        source={'task':{'calculation_type':'amplitude','process':{'initial':'B-','finals':[{'id':'final1','name':'K-'},{'id':'final2','name':'pi0'}]}},
                'kinematics':{'states':[]},'calculation':deepcopy(raw['calculation'])}
        source['calculation'].pop('order',None)
        for sid in ['initial','final1','final2']:
            source['kinematics']['states'].append({'state':sid,'momentum':'p_'+sid,'partons':[{'momentum':'k1_'+sid},{'momentum':'k2_'+sid}]})
        value,report=compile_plan(source,{'process':process,'calculation_kind':'decay'})
        self.assertEqual(report['hamiltonian'],'H_b_to_s')
        state=value['kinematics']['states'][2]
        self.assertEqual(state['flavor_components'],lookup('pi0')['flavor_components'])
        self.assertEqual([p['constituent'] for p in state['partons']],[1,2])


if __name__=='__main__':unittest.main()
