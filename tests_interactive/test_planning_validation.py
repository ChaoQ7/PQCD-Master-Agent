"""The shared preparation gate rejects real input failures before five stages."""
from copy import deepcopy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml

from tools.planning_validation import (PlanningValidationError, _isolated_inspection,
                                       inspect_plan, selected_library, validate_plan)


ROOT = Path(__file__).resolve().parents[1]


def valid_plan():
    plan = yaml.safe_load((ROOT/'examples/btok/plan.yaml').read_text(encoding='utf-8'))
    strategy = yaml.safe_load((ROOT/'examples/btok/strategy.yaml').read_text(encoding='utf-8'))
    return plan, strategy


def checks_for(report, kind):
    return [row for row in report['checks'] if row['kind'] == kind]


class SharedValidationTests(unittest.TestCase):
    def test_actual_order_one_has_no_tree_order_two_has_four(self):
        plan, strategy = valid_plan()
        plan['calculation']['gs_power'] = 1
        bad = inspect_plan(plan, strategy, require_numeric=False)
        self.assertEqual(checks_for(bad, 'topology.dry_run')[0]['status'], 'fail')
        self.assertEqual(checks_for(bad, 'topology.dry_run')[0]['failure_class'], 'no_matching_topology')
        plan['calculation']['gs_power'] = 2
        good = inspect_plan(plan, strategy, require_numeric=False)
        self.assertEqual(checks_for(good, 'topology.dry_run')[0]['status'], 'pass')
        self.assertEqual(good['topology']['graph_count'], 4)

    def test_current_flow_uses_constituents_not_task_title(self):
        plan, strategy = valid_plan()
        plan['interaction']['bindings'] = {'q_in': 'b', 'q_out': 's'}
        initial = next(s for s in plan['kinematics']['states'] if s['state']=='initial')
        next(p for p in initial['partons'] if p['constituent']=='anti_u')['constituent'] = 'anti_d'
        result = inspect_plan(plan, strategy, require_numeric=False)
        self.assertEqual(checks_for(result, 'interaction.flavor_flow')[0]['status'], 'fail')
        self.assertFalse(checks_for(result, 'topology.dry_run'))

    def test_validation_preserves_submitted_values(self):
        plan, strategy = valid_plan()
        before_plan, before_strategy = deepcopy(plan), deepcopy(strategy)
        inspect_plan(plan, strategy, require_numeric=False)
        self.assertEqual(plan, before_plan)
        self.assertEqual(strategy, before_strategy)

    def test_wrong_parameter_layer_stops_before_enumeration(self):
        plan, strategy = valid_plan()
        plan['calculation']['numeric_parameters'] = plan['output'].pop('numeric_parameters', {})
        with patch('diagram_engine.enumerate_plan') as enumerate_graphs:
            result = inspect_plan(plan, strategy, require_numeric=False)
        self.assertEqual(result['status'], 'fail')
        self.assertEqual(checks_for(result, 'plan.schema')[0]['status'], 'fail')
        enumerate_graphs.assert_not_called()

    def test_exception_carries_the_repeatable_report(self):
        plan, strategy = valid_plan()
        plan['calculation']['gs_power'] = 1
        with self.assertRaises(PlanningValidationError) as caught:
            validate_plan(plan, strategy, require_numeric=False)
        self.assertEqual(caught.exception.report['status'], 'fail')
        self.assertTrue(checks_for(caught.exception.report, 'topology.dry_run'))

    def test_selected_records_include_only_actual_states(self):
        plan, _ = valid_plan()
        result = selected_library(plan)
        self.assertEqual({r['name'] for r in result['projectors']}, {'B', 'K_minus'})
        self.assertEqual({r['name'] for r in result['numerical_models']}, {'B', 'K_minus'})

    def test_actual_field_binder_reproduces_fraction_ownership(self):
        plan, strategy = valid_plan()
        report = inspect_plan(plan, strategy, require_numeric=False)
        final = next(row for row in checks_for(report, 'lcda.binding')
                     if row['location'].endswith('final1'))
        # In this declared chart x2 belongs to anti_u, while library x belongs
        # to s. This is an actual binder result, not a guess from parton order.
        self.assertEqual(final['fraction_substitution']['x'], '1-x2')

    def test_selected_twists_must_retain_every_external_lcda(self):
        plan,strategy=valid_plan();plan['calculation']['twists']=[2,3]
        report=inspect_plan(plan,strategy,require_numeric=False)
        failures=[row for row in report['checks'] if row['status']=='fail']
        self.assertTrue(any('No selected LCDA twist terms for initial (B)' in row['detail']
                            and 'twist-unclassified' in row['detail'] for row in failures))
        plan['calculation']['twists'].append('twist-unclassified')
        report=inspect_plan(plan,strategy,require_numeric=False)
        self.assertFalse([row for row in report['checks'] if row['status']=='fail'])
        rows=checks_for(report,'lcda.twists')
        self.assertEqual(next(row for row in rows if row['record']=='B')['groups'],['twist-unclassified'])

    def test_prose_cannot_masquerade_as_an_executable_hard_substitution(self):
        plan,strategy=valid_plan()
        plan['calculation']['approximations']=['numerator substitutions: m_s=0']
        report=inspect_plan(plan,strategy,require_numeric=False)
        self.assertEqual(checks_for(report,'approximations.syntax')[0]['status'],'fail')
        self.assertIn('numerator:',checks_for(report,'approximations.syntax')[0]['detail'])

    def test_plugin_package_isolation_does_not_change_host_import_path(self):
        plan, strategy = valid_plan()
        before = list(sys.path)
        report = _isolated_inspection(plan, strategy, task_contract=None,
                                      library=None, diagram_dry_run=True, require_numeric=False)
        self.assertEqual(sys.path, before)
        self.assertEqual(checks_for(report, 'topology.dry_run')[0]['status'], 'pass')

    def test_diagram_only_can_use_formal_momenta(self):
        plan, _ = valid_plan()
        plan['output'] = {'items': ['diagrams']}
        for state in plan['kinematics']['states']:
            state.pop('convolution', None)
            for parton in state['partons']: parton.pop('components', None)
        report = inspect_plan(plan, {'matrix_element_definitions': None, 'extraction_method': None})
        self.assertEqual(checks_for(report, 'topology.dry_run')[0]['status'], 'pass')
        self.assertFalse(any(r['status']=='fail' for r in checks_for(report, 'kinematics.numeric')))

    def test_frozen_user_point_is_compared_to_actual_invariant(self):
        plan, strategy = valid_plan()
        plan['output']['numeric_parameters']['symbols']['eta'] = .8
        plan['task']['description']['observable'] = 'Fplus F0 FT'
        plan['kinematics']['constraints'] = {'q2': 'm**2*(1-eta)'}
        contract = {'process': {'initial': {'name': 'B-', 'constituents': ['b','anti_u']},
            'finals': [{'id': 'final1','name': 'K-','constituents': ['s','anti_u']}]},
            'observables': ['Fplus','F0','FT'], 'q2_points_GeV2': [0]}
        result = inspect_plan(plan,strategy,task_contract=contract)
        actual = checks_for(result,'task.actual_q2')[0]
        self.assertEqual(actual['status'],'fail')
        self.assertAlmostEqual(actual['actual_q2_GeV2'],5.28**2*.2)
        self.assertEqual(actual['confirmed_q2_GeV2'],0)

    def test_one_point_cannot_claim_a_confirmed_scan(self):
        plan,strategy = valid_plan()
        contract = {'process': {'initial': {'name': 'B-', 'constituents': ['b','anti_u']},
            'finals': [{'id': 'final1','name': 'K-','constituents': ['s','anti_u']}]},
            'observables': ['Fplus','F0','FT'], 'q2_points_GeV2': [0,4]}
        result = inspect_plan(plan,strategy,task_contract=contract)
        self.assertEqual(checks_for(result,'task.actual_q2')[0]['status'],'fail')

    def test_bridge_respects_explicit_analytic_output(self):
        import bridge
        plan,strategy = valid_plan()
        plan['output']['items']=['amplitude','coefficients']
        parsed,_=bridge.parse_plan(yaml.safe_dump(plan),yaml.safe_dump(strategy),analytic_only=False)
        self.assertEqual(parsed['output']['items'],['amplitude','coefficients'])

    def test_bridge_preflight_creates_no_calculation_run(self):
        import bridge
        plan,strategy=valid_plan()
        with tempfile.TemporaryDirectory() as directory, patch.dict(os.environ,{'PQCD_DATA_DIR':directory}):
            report=bridge.validate(yaml.safe_dump(plan),yaml.safe_dump(strategy))
            self.assertNotEqual(report['status'],'fail')
            self.assertEqual(list((Path(directory)/'runs').glob('run_*')),[])

    def test_physics_worker_cannot_receive_model_credentials(self):
        import bridge
        environment={'OPENAI_API_KEY':'test-main','OPENAI_REVIEW_API_KEY':'test-review',
                     'OPENAI_REVIEW_BASE_URL':'https://example.invalid',
                     'DEEPSEEK_API_KEY':'test-deepseek','ANTHROPIC_API_KEY':'test-anthropic'}
        with tempfile.TemporaryDirectory() as directory, patch.dict(os.environ,environment):
            with patch('bridge.subprocess.run',return_value=subprocess.CompletedProcess([],0,'{"status":"ok"}','')) as run:
                result=bridge.worker('validate',Path(directory),'native')
            self.assertEqual(result['status'],'ok')
            passed=run.call_args.kwargs['env']
            self.assertFalse(any(name.startswith(('OPENAI_','DEEPSEEK_','ANTHROPIC_')) for name in passed))

    def test_integral_coordinates_cannot_be_frozen_as_scalars(self):
        plan,strategy=valid_plan()
        plan['output']['numeric_parameters']['symbols']['x1']=.2
        result=inspect_plan(plan,strategy)
        failures=[row for row in result['checks'] if row['status']=='fail']
        self.assertTrue(any(row['kind']=='library.bindings' and 'integration variables cannot' in row['detail'] for row in failures))

    def test_stage_five_numerical_settings_are_checked_before_execution(self):
        for options in [{'evolution':{'scheme':'unsupported'}},
                        {'evolution':{'threshold_c':-.1}},
                        {'integration':{'endpoint_cut':.7}}]:
            plan,strategy=valid_plan()
            plan['output']['numeric_parameters'].update(options)
            with self.subTest(options=options):
                result=inspect_plan(plan,strategy)
                rows=checks_for(result,'numerical.settings')
                self.assertEqual(rows[0]['status'],'fail')

    def test_warmup_samples_cannot_be_mistaken_for_rounds(self):
        from tools.numerical_parameters import validate_warmup
        for value in [0,3,5,100]:self.assertEqual(validate_warmup(value),value)
        for value in [40000,-1,True,3.5]:
            with self.subTest(value=value),self.assertRaisesRegex(ValueError,'warmup.*轮数'):
                validate_warmup(value)
        plan,strategy=valid_plan()
        plan['output']['numeric_parameters'].setdefault('integration',{})['warmup']=40000
        result=inspect_plan(plan,strategy)
        self.assertEqual(result['status'],'fail')
        self.assertIn('每轮采样数使用 neval',checks_for(result,'plan.schema')[0]['detail'])

    def test_planning_metadata_is_not_given_to_the_numerical_engine(self):
        plan,strategy=valid_plan()
        plan['output']['numeric_parameters']['q2_GeV2']=0
        result=inspect_plan(plan,strategy)
        self.assertEqual(checks_for(result,'numerical.settings')[0]['status'],'pass')

    def test_multihadron_scalar_amplitude_does_not_invent_a_transfer_point(self):
        folder=ROOT/'examples/bminus-pi-pi0'
        plan=yaml.safe_load((folder/'plan.yaml').read_text())
        strategy=yaml.safe_load((folder/'strategy.yaml').read_text())
        process={'initial':{'name':'B-','constituents':['b','anti_u']},'finals':[]}
        for state in plan['kinematics']['states']:
            if state['state']=='initial':continue
            particle={'id':state['state'],'name':'pi0' if state.get('flavor_components') else 'pi-'}
            if state.get('flavor_components'):particle['flavor_components']=state['flavor_components']
            else:particle['constituents']=[part['constituent'] for part in state['partons']]
            process['finals'].append(particle)
        contract={'process':process,'observables':['A_Bm_pim_pi0'],
                  'massless_states':['final1','final2']}
        result=inspect_plan(plan,strategy,task_contract=contract,require_numeric=False)
        self.assertFalse([row for row in result['checks'] if row['status']=='fail'])
        self.assertEqual(result['topology']['graph_count'],304)
        self.assertFalse(checks_for(result,'task.actual_q2'))

    def test_multihadron_transfer_requires_a_subsystem_definition(self):
        folder=ROOT/'examples/bminus-pi-pi0'
        plan=yaml.safe_load((folder/'plan.yaml').read_text())
        strategy=yaml.safe_load((folder/'strategy.yaml').read_text())
        contract={'process':{'initial':{'name':'B-','constituents':['b','anti_u']},
            'finals':[{'id':'final1','name':'pi-','constituents':['d','anti_u']},
                      {'id':'final2','name':'pi0','flavor_components':plan['kinematics']['states'][2]['flavor_components']}]},
            'observables':['A_Bm_pim_pi0'],'massless_states':['final1','final2'],
            'q2_points_GeV2':[0]}
        plan.setdefault('output',{}).setdefault('numeric_parameters',{})['q2_GeV2']=0
        result=inspect_plan(plan,strategy,task_contract=contract,require_numeric=False)
        actual=checks_for(result,'task.actual_q2')[0]
        self.assertEqual(actual['status'],'fail')
        self.assertIsNone(actual['actual_q2_GeV2'])


if __name__ == '__main__': unittest.main()
