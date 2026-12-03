from copy import deepcopy
from pathlib import Path
import unittest

import yaml

from tools.plan_schema import validate_schema
from tools.task_contract import (normalize_process, normalize_observable,
                                 parse_process_answer, validate_contract)


ROOT=Path(__file__).resolve().parents[1]


def example():
    folder=ROOT/'examples/btok'
    return yaml.safe_load((folder/'plan.yaml').read_text()),yaml.safe_load((folder/'strategy.yaml').read_text())


class PlanSchemaTests(unittest.TestCase):
    def test_existing_generic_examples_include_mixing_baryons_and_photon(self):
        for path in (ROOT/'examples').glob('*/plan.yaml'):
            with self.subTest(example=path.parent.name):
                validate_schema(yaml.safe_load(path.read_text()),yaml.safe_load((path.parent/'strategy.yaml').read_text()))

    def test_misplaced_numeric_parameters_is_an_error_at_the_source(self):
        plan,strategy=example()
        plan['calculation']['numeric_parameters']=plan['output'].pop('numeric_parameters',{})
        with self.assertRaisesRegex(ValueError,r'plan.calculation: unknown fields numeric_parameters.*plan.output.numeric_parameters'):
            validate_schema(plan,strategy)

    def test_unknown_nested_strategy_key_is_rejected(self):
        plan,strategy=example()
        strategy['matrix_element_definitions'][0]['observablez']={'Fplus':'f1'}
        with self.assertRaisesRegex(ValueError,r'strategy.matrix_element_definitions\[0\].*unknown fields observablez'):
            validate_schema(plan,strategy)

    def test_unknown_numeric_option_is_not_silently_ignored(self):
        plan,strategy=example()
        plan['output']['numeric_parameters']={'integration':{'n_eval':2000}}
        with self.assertRaisesRegex(ValueError,r'plan.output.numeric_parameters.integration.*n_eval'):
            validate_schema(plan,strategy)

    def test_duplicate_momentum_ids_are_rejected(self):
        plan,strategy=example()
        plan['kinematics']['states'][1]['partons'][0]['momentum']=plan['kinematics']['states'][0]['partons'][0]['momentum']
        with self.assertRaisesRegex(ValueError,'duplicate'):
            validate_schema(plan,strategy)

    def test_bool_cannot_be_a_coupling_order(self):
        plan,strategy=example();plan['calculation']['gs_power']=True
        with self.assertRaisesRegex(ValueError,r'plan.calculation.gs_power.*integer'):
            validate_schema(plan,strategy)

    def test_unsupported_executable_syntax_and_placeholder_are_rejected(self):
        for value in ["__import__('os').getcwd()",'<plus>',True,float('inf')]:
            with self.subTest(value=value):
                plan,strategy=example();plan['kinematics']['states'][0]['partons'][0]['components'][0]=value
                with self.assertRaises(ValueError):validate_schema(plan,strategy)

    def test_lcda_symbols_are_identifier_aliases(self):
        plan,strategy=example();plan['kinematics']['states'][1]['lcda_symbols']={'n':'Vec(1,0,0,1)'}
        with self.assertRaisesRegex(ValueError,r'lcda_symbols.n.*identifier'):
            validate_schema(plan,strategy)

    def test_explicit_constraints_are_supported(self):
        plan,strategy=example()
        plan['kinematics']['constraints']={'mass_squared':{'initial':'m**2','p_prime':'m_pi**2'},'q2':0}
        validate_schema(plan,strategy)
        plan['kinematics']['constraints']['mass_squared']['phantom']=0
        with self.assertRaisesRegex(ValueError,'unknown state or momentum'):
            validate_schema(plan,strategy)

    def test_numeric_complex_values_and_null_mu_min_remain_valid(self):
        plan,strategy=example()
        plan['output']['numeric_parameters']={'symbols':{'V':{'real':.3,'imag':.2}},'evolution':{'mu_min':None},'q2_GeV2':0}
        validate_schema(plan,strategy)


class TaskContractTests(unittest.TestCase):
    def test_process_parser_matches_explicit_and_unicode_answers(self):
        variants=['B⁻(b anti_u) → K⁻(s anti_u)','B- to K-','计算 B-→K- 的 F₊、F₀ 和 F_T，q²=0']
        for text in variants:
            with self.subTest(text=text):
                p=parse_process_answer(text)
                self.assertEqual(p['initial']['constituents'],['b','anti_u'])
                self.assertEqual(p['finals'][0]['constituents'],['s','anti_u'])
        for text in ['B0bar to K-','B̄⁰→K⁻','B̄⁰(b d̄) → K⁻(s ū)']:
            with self.subTest(text=text):self.assertEqual(parse_process_answer(text)['initial']['constituents'],['b','anti_d'])
        self.assertEqual(parse_process_answer('B̄⁰→π⁺')['finals'][0]['constituents'],['u','anti_d'])

    def test_process_wide_constituent_annotations_are_assigned_by_role(self):
        variants=[
            'B⁻ → K⁻（b anti_u → s anti_u，即 b→s 跃迁）',
            'B⁻ → K⁻（b anti_u → s anti_u; corresponding transition b->s）',
            'B⁻ → K⁻（anti_u b → anti_u s）',
            'B⁻ → K⁻（b + anti_u -> s + anti_u）',
            'B⁻ → K⁻（anti_u b to anti_u s）',
            'B⁻ → K⁻（初态 anti_u b，末态 anti_u s）',
            'B⁻ → K⁻（初态 anti_u + b，末态 s + anti_u）',
            '确认：B⁻ → K⁻（价夸克初始 anti_u + b，末态 s + anti_u），b→s 跃迁',
            'B- -> K- (initial anti_u b; final s anti_u)',
            'process = B⁻ → K⁻（initial B，constituents [b, anti_u]；final K_minus，constituents [s, anti_u]；跃迁 b→s）',
        ]
        for text in variants:
            with self.subTest(text=text):
                process=parse_process_answer(text)
                self.assertCountEqual(process['initial']['constituents'],['b','anti_u'])
                self.assertCountEqual(process['finals'][0]['constituents'],['s','anti_u'])

    def test_global_constituent_annotations_do_not_override_particle_identity(self):
        for text in [
            'B⁻ → K⁻（anti_d b → anti_u s）',
            'B⁻ → K⁻（anti_u b → d anti_s）',
            'B⁻ → K⁻（初态 anti_d b，末态 anti_u s）',
            'B⁻ → K⁻（初态 anti_u b，末态 d anti_s）',
            'B⁻(b anti_u) → K⁻(s anti_u)（初态 b anti_d）',
        ]:
            with self.subTest(text=text),self.assertRaisesRegex(ValueError,'disagrees with its explicit constituents'):
                parse_process_answer(text)

    def test_nonconstituent_prose_keeps_known_identity_but_invalid_flavors_do_not(self):
        process=parse_process_answer('B⁻ → K⁻（反冲末态），b→s 跃迁')
        self.assertEqual(process['finals'][0]['constituents'],['s','anti_u'])
        self.assertIsNone(parse_process_answer('B⁻ → K⁻（anti_u 未知 s）'))

    def test_ambiguous_process_is_not_invented(self):
        for text in ['B to pi','B→K','B- to pi','B0 -> Xunknown pi-']:
            with self.subTest(text=text):self.assertIsNone(parse_process_answer(text))

    def test_incorrect_name_and_explicit_composition_cannot_confirm_each_other(self):
        with self.assertRaisesRegex(ValueError,'disagrees with its explicit constituents'):
            parse_process_answer('B⁻(b dbar) -> K-')
        with self.assertRaisesRegex(ValueError,'disagrees with its explicit flavor components'):
            normalize_process({'initial':{'name':'B-','flavor_components':[['1','b','anti_d']]},
                'finals':[{'name':'K-'}]})

    def test_pdg_neutral_B_identity_and_charge_conjugate_are_distinct(self):
        self.assertEqual(parse_process_answer('B0 to K0')['initial']['constituents'],['anti_b','d'])
        self.assertEqual(parse_process_answer('Bbar0 to Kbar0')['initial']['constituents'],['b','anti_d'])

    def test_generic_model_name_cannot_hide_changed_initial_state(self):
        plan,strategy=example()
        contract={'process':parse_process_answer('B0bar to K-')}
        with self.assertRaisesRegex(ValueError,r'initial.partons: actual constituents.*differ from confirmed Bbar0'):
            validate_contract(plan,strategy,contract)

    def test_parton_order_is_not_a_physical_identity_change(self):
        plan,strategy=example();plan['kinematics']['states'][0]['partons'].reverse()
        validate_contract(plan,strategy,{'process':parse_process_answer('B- to K-')})

    def test_unregistered_states_with_explicit_constituents_are_accepted(self):
        process=normalize_process({'initial':{'name':'my_heavy_hadron','constituents':['b','anti_u']},
            'finals':[{'id':'final1','name':'my_strange_hadron','constituents':['s','anti_u']}]})
        plan,strategy=example();validate_contract(plan,strategy,{'process':process})

    def test_observable_aliases_preserve_the_same_task(self):
        plan,strategy=example()
        validate_contract(plan,strategy,{'observables':['F₊','F₀','F_T']})
        self.assertEqual(normalize_observable('F_zero'),'F0')
        self.assertEqual(normalize_observable('f_plus'),'Fplus')
        with self.assertRaisesRegex(ValueError,'targets differ'):
            validate_contract(plan,strategy,{'observables':['Fplus']})

    def test_q2_target_change_or_omission_is_rejected(self):
        plan,strategy=example();contract={'q2_points_GeV2':[0]}
        for point in [1,None]:
            with self.subTest(point=point):
                plan['output']['numeric_parameters']={} if point is None else {'q2_GeV2':point}
                with self.assertRaises(ValueError):validate_contract(plan,strategy,contract)
        plan['output']['numeric_parameters']={'q2_GeV2':0}
        validate_contract(plan,strategy,contract)

    def test_symbolic_q2_declaration_cannot_bypass_the_confirmed_point(self):
        plan,strategy=example();contract={'q2_points_GeV2':[0]}
        plan['kinematics']['constraints']={'q2':'m**2*(1-eta)'}
        plan['output']['numeric_parameters']['symbols']['eta']=.8
        with self.assertRaisesRegex(ValueError,'point differs from the confirmed task'):
            validate_contract(plan,strategy,contract)
        plan['output']['numeric_parameters']['symbols']['eta']=1
        validate_contract(plan,strategy,contract)

    def test_one_run_cannot_claim_a_multi_point_scan(self):
        plan,strategy=example()
        plan['output']['numeric_parameters']['q2_points_GeV2']=[0,4]
        plan['kinematics']['constraints']={'q2':0}
        with self.assertRaisesRegex(ValueError,'a single run computes one point'):
            validate_contract(plan,strategy,{'q2_points_GeV2':[0,4]})

    def test_mixed_flavor_contract_checks_each_component(self):
        plan,strategy=example();state=plan['kinematics']['states'][1]
        for i,p in enumerate(state['partons'],1):p['constituent']=i
        state['flavor_components']=[['1/Sqrt(2)','u','anti_u'],['-1/Sqrt(2)','d','anti_d']]
        contract={'process':{'initial':{'name':'B-','constituents':['b','anti_u']},'finals':[
            {'id':'final1','name':'neutral_mixed_state','flavor_components':deepcopy(state['flavor_components'])}]}}
        validate_contract(plan,strategy,contract)
        state['flavor_components'][1][0]='1/Sqrt(2)'
        with self.assertRaisesRegex(ValueError,'differ from confirmed neutral_mixed_state'):validate_contract(plan,strategy,contract)
        state['flavor_components'][1][0]='-1/Sqrt(2)'
        state['flavor_components'][1][1]='s'
        with self.assertRaisesRegex(ValueError,'differ from confirmed neutral_mixed_state'):validate_contract(plan,strategy,contract)


if __name__=='__main__':unittest.main()
