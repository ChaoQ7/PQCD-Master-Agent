"""The dialogue wrapper must enforce the shared checks on valid physical plans.

The former fixture had dimensionless momentum components, an incomplete strategy,
no observable description, and two basis vectors for one coefficient.  Those
inputs cannot establish that a planning validator accepts a correct calculation.
"""
from copy import deepcopy
from pathlib import Path
import unittest

import yaml

import spec_check
from tools.planning_validation import inspect_plan, selected_library
from tools.task_contract import parse_process_answer


ROOT=Path(__file__).resolve().parents[1]


def example():
    folder=ROOT/'examples/btok'
    return yaml.safe_load((folder/'plan.yaml').read_text()),yaml.safe_load((folder/'strategy.yaml').read_text())


def run(plan,strategy,**options):
    return spec_check.run(yaml.safe_dump(plan),yaml.safe_dump(strategy),**options)


def checks(report,kind,status=None):
    return [row for row in report['checks'] if row['kind']==kind and
            (status is None or row['status']==status)]


class SpecCheckTests(unittest.TestCase):
    def test_valid_complete_pair_reports_no_failure_and_four_graphs(self):
        plan,strategy=example();report=run(plan,strategy)
        self.assertNotEqual(report['status'],'fail',report['checks'])
        self.assertTrue(any(c['kind']=='physical.mass_source' and c['status']=='unverified' for c in report['checks']))
        self.assertEqual(report['topology']['graph_count'],4)
        self.assertAlmostEqual(report['kinematics']['invariants']['transfer']['q2_GeV2'],0)

    def test_wrapper_and_shared_inspector_return_the_same_evidence(self):
        plan,strategy=example()
        direct=inspect_plan(deepcopy(plan),deepcopy(strategy))
        wrapped=run(plan,strategy,settings={'engine':'native'})
        for key in ('status','version','checks','topology','kinematics'):
            self.assertEqual(wrapped[key],direct[key],key)
        self.assertEqual(wrapped['settings'],{'engine':'native'})

    def test_coupling_order_is_checked_with_actual_topology(self):
        plan,strategy=example();plan['calculation']['gs_power']=1
        report=run(plan,strategy)
        self.assertEqual(report['status'],'fail')
        self.assertTrue(checks(report,'topology.dry_run','fail'))
        self.assertIsNone(report['topology'])

    def test_library_binding_uses_process_names_without_lcda_override(self):
        plan,strategy=example();report=run(plan,strategy)
        binding=checks(report,'lcda.binding')
        self.assertEqual({x['record'] for x in binding},{'B','K_minus'})
        self.assertTrue(all(x['status']=='pass' for x in binding))

    def test_actual_library_binder_applies_charge_conjugation(self):
        plan,strategy=example();report=run(plan,strategy)
        initial=next(x for x in checks(report,'lcda.binding') if x['location'].endswith('.initial'))
        self.assertTrue(initial['charge_conjugated'])
        self.assertEqual({x['constituent'] for x in initial['field_slots']},{'b','anti_u'})
        self.assertEqual(initial['fraction_substitution'],{'x':'x1'})

    def test_library_rejects_charge_state_with_wrong_actual_flavors(self):
        plan,strategy=example()
        final=plan['kinematics']['states'][1]
        final['partons'][0]['constituent']='u'
        final['partons'][1]['constituent']='anti_s'
        report=run(plan,strategy)
        self.assertEqual(report['status'],'fail')
        self.assertTrue(checks(report,'library.bindings','fail'))

    def test_matrix_element_contract_is_exact(self):
        plan,strategy=example();strategy['matrix_element_definitions'][0]['matrix_element']+=' extra'
        self.assertTrue(checks(run(plan,strategy),'matrix_element.contract','fail'))

    def test_basis_cannot_use_undeclared_vector_name(self):
        plan,strategy=example();strategy['matrix_element_definitions'][0]['basis'][0]='nope'
        report=run(plan,strategy)
        self.assertTrue(checks(report,'basis.names_shapes','fail'))

    def test_reference_pair_is_inferred_on_the_unique_ray(self):
        plan,strategy=example();report=run(plan,strategy)
        pair=checks(report,'lcda.reference_pair')
        self.assertTrue(any(x['location'].endswith('.n.v') and x.get('actual')=='1' for x in pair))
        self.assertTrue(all(x['status']=='pass' for x in pair))

    def test_explicit_reference_pair_norm_and_orientation_are_verified(self):
        plan,strategy=example();kin=plan['kinematics'];state=kin['states'][1]
        state['lcda_symbols']={'n':'n_ref','v':'v_ref'}
        kin['vectors'] += [dict(id='n_ref',components=[0,2,0,0]),dict(id='v_ref',components=['1/2',0,0,0])]
        self.assertNotEqual(run(plan,strategy)['status'],'fail')
        kin['vectors'][-2]['components']=[0,'1/Sqrt(2)',0,0]
        kin['vectors'][-1]['components']=['1/Sqrt(2)',0,0,0]
        report=run(plan,strategy)
        bad=checks(report,'lcda.reference_pair','fail')
        self.assertTrue(any(x.get('actual')=='1/2' for x in bad),bad)
        kin['vectors'][-2]['components']=[1,0,0,0]
        kin['vectors'][-1]['components']=[0,1,0,0]
        self.assertTrue(checks(run(plan,strategy),'lcda.reference_direction','fail'))

    def test_q2_mismatch_is_computed_from_actual_components(self):
        plan,strategy=example();plan['output']['numeric_parameters']['symbols']['eta']=.8
        plan['output']['numeric_parameters']['q2_GeV2']=0
        report=run(plan,strategy)
        self.assertTrue(checks(report,'kinematics.q2','fail'))
        self.assertAlmostEqual(report['kinematics']['invariants']['transfer']['q2_GeV2'],5.57568)

    def test_missing_numeric_symbol_fails_but_analytic_condition_is_retained(self):
        plan,strategy=example();del plan['output']['numeric_parameters']['symbols']['eta']
        report=run(plan,strategy)
        self.assertTrue(checks(report,'kinematics.q2','fail'))
        plan['output']['items']=['amplitude','coefficients','convolution_formula']
        report=run(plan,strategy)
        self.assertNotEqual(report['status'],'fail',report['checks'])
        self.assertTrue(checks(report,'kinematics.q2','conditional'))

    def test_three_related_vectors_have_rank_two_even_with_finite_masses(self):
        plan,strategy=example()
        entry=strategy['matrix_element_definitions'][0]
        entry['basis']=['p','p_prime','q'];entry['coefficients']=['a','b','c']
        entry['observables']={'Fplus':'(a+b)/2'}
        report=run(plan,strategy)
        deficient=checks(report,'basis.rank','fail')
        self.assertTrue(any(x['rank']==2 and x['columns']==3 for x in deficient),deficient)
        self.assertTrue(checks(report,'kinematics.q2','pass'))

    def test_misplaced_numeric_parameters_fails_structure_before_topology(self):
        plan,strategy=example()
        plan['calculation']['numeric_parameters']=plan['output'].pop('numeric_parameters')
        report=run(plan,strategy)
        self.assertTrue(checks(report,'plan.schema','fail'))
        self.assertFalse(checks(report,'topology.dry_run'))

    def test_plus_and_minus_frames_use_the_same_fraction_rule(self):
        plan,strategy=example();minus=run(plan,strategy)
        kin=plan['kinematics']
        for state in kin['states']:
            for parton in state['partons']:
                p,m,x,y=parton['components'];parton['components']=[m,p,x,y]
        plus=run(plan,strategy)
        self.assertNotEqual(minus['status'],'fail');self.assertNotEqual(plus['status'],'fail')
        self.assertEqual(minus['topology']['graph_count'],plus['topology']['graph_count'])
        self.assertEqual(minus['kinematics']['invariants'],plus['kinematics']['invariants'])

    def test_frozen_task_rejects_replacing_neutral_B_with_charged_B(self):
        plan,strategy=example();plan['output']['numeric_parameters']['q2_GeV2']=0
        contract={'process':parse_process_answer('Bbar0 to K-'),
                  'observables':['F₊','F₀','F_T'],'q2_points_GeV2':[0], 'massless_states':['final1']}
        report=run(plan,strategy,task_contract=contract)
        self.assertTrue(checks(report,'task.contract','fail'))
        contract['process']=parse_process_answer('B- to K-')
        self.assertEqual(run(plan,strategy,task_contract=contract)['status'],'pass')

    def test_unparsable_yaml_is_a_reported_failure(self):
        _,strategy=example()
        report=spec_check.run('task: [',yaml.safe_dump(strategy))
        self.assertEqual(report['status'],'fail')
        self.assertTrue(report['checks'])


if __name__=='__main__':unittest.main()
