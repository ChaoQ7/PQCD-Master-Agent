"""Physical form-factor normalization is checked independently of basis fitting."""
from copy import deepcopy
from pathlib import Path
import unittest

import yaml

from tools.form_factor_definition_check import inspect
from tools.planning_validation import selected_library


ROOT=Path(__file__).resolve().parents[1]


def fixture():
    plan=yaml.safe_load((ROOT/'examples/btok/plan.yaml').read_text())
    strategy=yaml.safe_load((ROOT/'examples/btok/strategy.yaml').read_text())
    plan['kinematics']['constraints']={'q2':0,'mass_squared':{'initial':'m**2','final1':0}}
    return plan,strategy,selected_library(plan)


def tensor(strategy):return next(row for row in strategy['matrix_element_definitions'] if row['current']=='tensor')
def vector(strategy):return next(row for row in strategy['matrix_element_definitions'] if row['current']=='vector')
def failures(report):return [row for row in report['checks'] if row['status']=='fail']


class FormFactorDefinitionTests(unittest.TestCase):
    def test_existing_physical_vector_and_tensor_maps_pass(self):
        plan,strategy,library=fixture();report=inspect(plan,strategy,library)
        self.assertEqual(report['status'],'pass',report)
        self.assertTrue(all(row.get('residual') is not None for row in report['checks']))

    def test_one_wedge_and_two_wedge_definitions_are_equivalent(self):
        plan,strategy,library=fixture();entry=tensor(strategy)
        for basis in ['I*Wedge(p+p_prime,q)/(m+m_k)',
                      '2*I*Wedge(p_prime,q)/(m+m_k)',
                      '-2*I*Wedge(p,p_prime)/(m+m_k)']:
            with self.subTest(basis=basis):
                entry['basis']=[basis];entry['coefficients']=['f_t'];entry['observables']={'FT':'f_t'}
                self.assertEqual(inspect(plan,strategy,library)['status'],'pass')

    def test_factor_two_error_is_rejected(self):
        plan,strategy,library=fixture();entry=tensor(strategy)
        entry['basis']=['2*I*Wedge(p+p_prime,q)/(m+m_k)'];entry['coefficients']=['t'];entry['observables']={'FT':'t'}
        rows=failures(inspect(plan,strategy,library))
        self.assertIn('t',rows[0]['derived_map'])
        self.assertIn('t',rows[0]['residual'])

    def test_missing_I_is_rejected_but_compensating_map_is_accepted(self):
        plan,strategy,library=fixture();entry=tensor(strategy)
        entry['basis']=['Wedge(p+p_prime,q)/(m+m_k)'];entry['coefficients']=['t'];entry['observables']={'FT':'t'}
        self.assertTrue(failures(inspect(plan,strategy,library)))
        entry['observables']={'FT':'-I*t'}
        self.assertFalse(failures(inspect(plan,strategy,library)))

    def test_wrong_mass_sum_is_rejected(self):
        plan,strategy,library=fixture();entry=tensor(strategy)
        entry['basis']=['I*Wedge(p+p_prime,q)/(m-m_k)'];entry['coefficients']=['t'];entry['observables']={'FT':'t'}
        self.assertTrue(failures(inspect(plan,strategy,library)))

    def test_hard_massless_final_still_retains_physical_mass_in_tensor_definition(self):
        plan,strategy,library=fixture();entry=tensor(strategy)
        entry['basis']=['I*Wedge(p+p_prime,q)/m'];entry['coefficients']=['t'];entry['observables']={'FT':'t'}
        contract={'massless_states':['final1']}
        result=inspect(plan,strategy,library,task_contract=contract)
        self.assertTrue(failures(result))
        self.assertEqual(failures(result)[0]['mass_sources']['final_mass_GeV'],'247/500')

    def test_vector_map_wrong_factor_is_rejected(self):
        plan,strategy,library=fixture();entry=vector(strategy)
        entry['basis']=['p','p_prime'];entry['coefficients']=['a','b']
        entry['observables']={'F_plus':'a+b','F_zero':'(a+b)/2'}
        rows=failures(inspect(plan,strategy,library))
        self.assertTrue(any(row['location'].endswith('F_plus') for row in rows))

    def test_pq_basis_identity_map_is_accepted(self):
        plan,strategy,library=fixture();entry=vector(strategy)
        entry['basis']=['p+p_prime','q'];entry['coefficients']=['a','b']
        entry['observables']={'Fplus':'a','F0':'a+(1-eta)*b'}
        self.assertFalse(failures(inspect(plan,strategy,library)))

    def test_q_squared_zero_proof_does_not_claim_general_identity(self):
        plan,strategy,library=fixture();entry=vector(strategy)
        entry['basis']=['p','p_prime'];entry['coefficients']=['a','b']
        entry['observables']={'Fplus':'(a+b)/2','F0':'(a+b)/2'}
        result=inspect(plan,strategy,library)
        row=next(row for row in result['checks'] if row['location'].endswith('.F0'))
        self.assertEqual(row['status'],'pass')
        self.assertEqual(row['proof_scope'],'declared_numerical_point')
        self.assertNotEqual(row['symbolic_residual'],'0')

    def test_general_vector_mapping_fails_when_used_at_another_point(self):
        plan,strategy,library=fixture();plan['output']['numeric_parameters']['symbols']['eta']=.8
        entry=vector(strategy);entry['basis']=['p','p_prime'];entry['coefficients']=['a','b']
        entry['observables']={'Fplus':'(a+b)/2','F0':'(a+b)/2'}
        self.assertTrue(failures(inspect(plan,strategy,library)))

    def test_definition_uses_actual_projection_substitutions(self):
        plan,strategy,library=fixture()
        method=next(m for m in strategy['extraction_method'] if m['interaction']=='vector_current')
        method['substitutions']={'eta':'0'}
        result=inspect(plan,strategy,library)
        self.assertTrue(failures(result))
        self.assertTrue(any(row['kind']=='basis.point_conditions' for row in result['checks']))

    def test_method_mass_change_is_not_hidden_from_tensor_map(self):
        plan,strategy,library=fixture()
        method=next(m for m in strategy['extraction_method'] if m['interaction']=='tensor_current')
        method['substitutions']={'r':'2*r'}
        self.assertTrue(failures(inspect(plan,strategy,library)))

    def test_insertion_phase_is_not_multiplied_again_in_definition(self):
        plan,strategy,library=fixture();plan['task']['matrix_element']['insertion_factor']='-I'
        # A map checks the named matrix-element definition. The declaration
        # gate separately determines whether the requested object is J or -iJ.
        # This helper must not silently multiply or cancel an insertion phase.
        self.assertFalse(failures(inspect(plan,strategy,library)))

    def test_unknown_physical_mass_is_unverified_not_guessed(self):
        plan,strategy,library=fixture()
        library['numerical_models']=[r for r in library['numerical_models'] if r['name']!='K_minus']
        result=inspect(plan,strategy,library)
        self.assertFalse(failures(result))
        self.assertTrue(any(row['status']=='unverified' for row in result['checks']))

    def test_other_spin_process_or_custom_ff_remains_available(self):
        plan,strategy,library=fixture()
        custom=deepcopy(library)
        next(row for row in custom['projectors'] if row['name']=='K_minus')['type']='new spin state'
        self.assertEqual(inspect(plan,strategy,custom)['status'],'unverified')
        tensor(strategy)['basis']=['2*I*Wedge(p+p_prime,q)/(m_b+m_k)']
        result=inspect(plan,strategy,library,task_contract={'custom_form_factors':['FT']})
        self.assertFalse(failures(result))
        self.assertTrue(any(row['status']=='unverified' for row in result['checks']))

    def test_axial_or_pseudotensor_is_not_assumed_to_be_the_canonical_operator(self):
        plan,strategy,library=fixture()
        for row in strategy['matrix_element_definitions']:
            row['interaction']='axial_current' if row['current']=='vector' else 'pseudotensor_current'
        result=inspect(plan,strategy,library)
        self.assertEqual(result['status'],'unverified')
        self.assertTrue(all(row['status']=='unverified' for row in result['checks']))

    def test_pseudoscalar_identification_uses_projectors_not_state_names(self):
        plan,strategy,library=fixture()
        # A newly registered pseudoscalar state is recognized by its actual
        # projector structure; a channel-specific name list is unnecessary.
        for state in plan['kinematics']['states']:
            state['lcda']='custom_initial' if state['state']=='initial' else 'custom_final'
        for record in library['projectors']:
            record['name']='custom_initial' if record['name']=='B' else 'custom_final'
        vector(strategy)['observables']={'Fplus':'2*f1+f2','F0':'f1'}
        vector(strategy)['basis']=['p','p_prime'];vector(strategy)['coefficients']=['f1','f2']
        result=inspect(plan,strategy,library)
        self.assertTrue(failures(result))

    def test_library_mass_overrides_have_real_physical_source(self):
        plan,strategy,library=fixture();entry=tensor(strategy)
        entry['basis']=['I*Wedge(p+p_prime,q)/(5.28+0.5)'];entry['coefficients']=['t'];entry['observables']={'FT':'t'}
        self.assertTrue(failures(inspect(plan,strategy,library)))
        self.assertFalse(failures(inspect(plan,strategy,library,task_contract={'mass_overrides':{'final1':.5}})))

    def test_checker_keeps_original_plan_and_strategy(self):
        plan,strategy,library=fixture();before=deepcopy((plan,strategy,library))
        inspect(plan,strategy,library)
        self.assertEqual((plan,strategy,library),before)


if __name__=='__main__':unittest.main()
