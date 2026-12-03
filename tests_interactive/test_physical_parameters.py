"""Independent mass sources cannot be replaced by self-consistent wrong inputs."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

import yaml

from tools.physical_parameters import expected_masses, mass_values, validate_mass_sources
from tools.planning_kinematics import inspect
from tools.planning_validation import selected_library


ROOT=Path(__file__).resolve().parents[1]


def fixture():
    plan=yaml.safe_load((ROOT/'examples/btok/plan.yaml').read_text())
    strategy=yaml.safe_load((ROOT/'examples/btok/strategy.yaml').read_text())
    plan['kinematics']['constraints']={'mass_squared':{'initial':'m**2','final1':0},'q2':0}
    contract={'process':{'initial':{'name':'B-'},'finals':[{'id':'final1','name':'K-'}]},
              'observables':['Fplus','F0','FT'],'q2_points_GeV2':[0],'massless_states':['final1']}
    return plan,strategy,contract


def fails(checks):return [row for row in checks if row['status']=='fail']


class PhysicalParameterTests(unittest.TestCase):
    def test_actual_selected_library_mass_roles(self):
        plan,_,_=fixture();library=selected_library(plan)
        values=mass_values(library)
        self.assertEqual(values['B']['parameter'],'m_b')
        self.assertEqual(values['K_minus']['parameter'],'m_k')
        self.assertEqual(values['B']['value'],5.28)
        self.assertEqual(values['K_minus']['value'],.494)
        self.assertNotIn('pi',values)

    def test_wrong_mass_and_its_matching_self_constraint_are_rejected(self):
        plan,strategy,contract=fixture();library=selected_library(plan)
        plan['output']['numeric_parameters']['symbols']['m']=4.4
        kinematics=inspect(plan,strategy,library)
        self.assertEqual(kinematics['status'],'pass')
        result=validate_mass_sources(plan,library,contract,kinematics['invariants'])
        rows=fails(result)
        self.assertEqual(len(rows),1)
        self.assertEqual(rows[0]['location'],'plan.kinematics.states.initial')
        self.assertAlmostEqual(rows[0]['actual_mass_squared_GeV2'],4.4**2)
        self.assertAlmostEqual(rows[0]['expected_mass_squared_GeV2'],5.28**2)

    def test_massless_final_requires_real_host_choice(self):
        plan,strategy,contract=fixture();library=selected_library(plan)
        contract.pop('massless_states')
        result=validate_mass_sources(plan,library,contract,inspect(plan,strategy,library))
        self.assertEqual(fails(result)[0]['location'],'plan.kinematics.states.final1')
        # Model prose and its own mass constraint do not supply authorization.
        plan['calculation']['approximations'].append('external final1 mass squared = 0')
        result=validate_mass_sources(plan,library,contract,inspect(plan,strategy,library))
        self.assertEqual(fails(result)[0]['expected_mass_GeV'],.494)

    def test_authorized_massless_kinematics_preserves_library_mass_in_definition(self):
        plan,strategy,contract=fixture();library=selected_library(plan)
        before=deepcopy((plan,strategy,library))
        result=validate_mass_sources(plan,library,contract,inspect(plan,strategy,library))
        self.assertFalse(fails(result))
        values=expected_masses(plan,library,contract)['states']['final1']
        self.assertEqual(values['value'],0)
        self.assertEqual(values['library_mass']['value'],.494)
        self.assertEqual((plan,strategy,library),before)

    def test_real_host_mass_override_has_separate_provenance(self):
        plan,strategy,contract=fixture();library=selected_library(plan)
        plan['output']['numeric_parameters']['symbols']['m']=4.4
        contract['mass_overrides']={'initial':4.4}
        result=validate_mass_sources(plan,library,contract,inspect(plan,strategy,library))
        self.assertFalse(fails(result))
        initial=expected_masses(plan,library,contract)['states']['initial']
        self.assertEqual(initial['value'],4.4)
        self.assertEqual(initial['library_mass']['value'],5.28)
        self.assertEqual(initial['source'],'host.task_contract.mass_overrides.initial')

    def test_unknown_mass_role_does_not_guess_m_b_from_another_state(self):
        plan,strategy,contract=fixture();plan['kinematics']['states'][1]['lcda']='unregistered_custom'
        library=selected_library(plan)
        library['numerical_models'].append({'name':'unregistered_custom','parameters':{'m_b':{'value':5.28,'unit':'GeV'}}})
        contract.pop('massless_states')
        report=expected_masses(plan,library,contract)
        self.assertEqual(report['states']['final1']['status'],'unverified')
        self.assertTrue(fails(report['checks']))
        self.assertIn('mass or source',fails(report['checks'])[0]['detail'])

    def test_custom_state_can_use_explicit_user_mass_without_registering_channel(self):
        plan,_,contract=fixture();plan['kinematics']['states'][1]['lcda']='unregistered_custom'
        contract.pop('massless_states');contract['mass_overrides']={'final1':.7}
        report=expected_masses(plan,selected_library(plan),contract)
        self.assertEqual(report['states']['final1']['value'],.7)
        self.assertFalse(fails(report['checks']))

    def test_compound_pair_resonance_mass_is_not_external_invariant(self):
        library={'numerical_models':[{'name':'piplus_piminus_f980_S',
            'parameters':{'m_f':{'value':.99,'unit':'GeV'},'m_pi':{'value':.14,'unit':'GeV'}}}]}
        self.assertEqual(mass_values(library)['piplus_piminus_f980_S']['status'],'unverified')

    def test_charmonium_uses_hadron_mass_not_quark_mass(self):
        library={'numerical_models':[{'name':'Jpsi_L','parameters':{
            'm_c':{'value':1.275,'unit':'GeV'},'m_jpsi':{'value':3.097,'unit':'GeV'}}}]}
        self.assertEqual(mass_values(library)['Jpsi_L']['value'],3.097)

    def test_role_values_come_from_records_not_copied_constants(self):
        library={'numerical_models':[{'name':'B','parameters':{'m_b':{'value':6.1,'unit':'GeV'}}}]}
        self.assertEqual(mass_values(library)['B']['value'],6.1)

    def test_missing_wrong_unit_or_duplicate_record_is_unverified(self):
        cases=[{}, {'m_b':{'value':5.28,'unit':'MeV'}}, {'m_b':{'value':float('nan'),'unit':'GeV'}}]
        for parameters in cases:
            with self.subTest(parameters=parameters):
                library={'numerical_models':[{'name':'B','parameters':parameters}]}
                self.assertEqual(mass_values(library)['B']['status'],'unverified')
        model={'name':'B','parameters':{'m_b':{'value':5.28,'unit':'GeV'}}}
        self.assertEqual(mass_values({'numerical_models':[model,model]})['B']['status'],'unverified')

    def test_unknown_or_conflicting_host_state_choices_fail(self):
        plan,_,contract=fixture();library=selected_library(plan)
        for update in [{'massless_states':['missing']},{'mass_overrides':{'final1':.494}},
                       {'mass_overrides':{'initial':-1}},{'mass_overrides':{'initial':'5.28'}}]:
            with self.subTest(update=update):
                modified={**contract,**update}
                self.assertTrue(fails(expected_masses(plan,library,modified)['checks']))

    def test_legacy_plugin_plan_retains_its_explicit_massless_approximation(self):
        plan,strategy,_=fixture();library=selected_library(plan)
        checks=validate_mass_sources(plan,library,None,inspect(plan,strategy,library))
        self.assertFalse(fails(checks))
        self.assertTrue(any(row['status']=='unverified' for row in checks))

    def test_strict_numeric_task_requires_actual_computed_invariants(self):
        plan,_,contract=fixture();checks=validate_mass_sources(plan,selected_library(plan),contract,{})
        self.assertEqual(len(fails(checks)),2)

    def test_elementary_photon_mass_does_not_depend_on_hadron_roles(self):
        plan,_,contract=fixture();state=plan['kinematics']['states'][1]
        state.update(partons=[{'constituent':'photon','momentum':'gamma'}],momentum='photon')
        contract.pop('massless_states')
        report=expected_masses(plan,selected_library(plan),contract)
        self.assertEqual(report['states']['final1']['value'],0)
        self.assertEqual(report['states']['final1']['source'],'elementary:photon')

    def test_metadata_contains_roles_not_numeric_values_or_process_rules(self):
        value=json.loads((ROOT/'resources/planning/parameter_roles.json').read_text())
        for name,role in value['models'].items():
            self.assertIsInstance(role['mass_parameter'],str)
            self.assertNotIn('value',role)
            self.assertNotIn('process',role)


if __name__=='__main__':unittest.main()
