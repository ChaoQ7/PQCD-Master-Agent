"""The shared checker computes actual invariants and basis ranks."""
from copy import deepcopy
import math
import unittest

import sympy as sp

from tools.planning_kinematics import (Expressions, inspect, numeric_symbols, _target_q2,
                                       solve_two_body_kinematics)


LIBRARY={'projectors':[{'name':'pi','reference_vectors':{'kind':'lightlike_dual_pair',
    'along':'n','opposite':'v','normalization':'SP(n,v)=1','source':'test'},
    'twist-3':['GS(n)*GS(v)']}],
    'numerical_models':[{'name':'B','parameters':{'m_b':{'value':5.28}}},
                        {'name':'pi','parameters':{'m_pi':{'value':.14}}}]}


def fixture():
    plan={'task':{'description':{'process':{'initial':'B','finals':[{'id':'final1','name':'pi'}]},
        'observable':'Fplus, F0 and FT at q2=0'},'matrix_element':{'definition':'<pi|J|B>'}},
        'interaction':{'names':['vector_current','tensor_current']},
        'kinematics':{'coordinates':'light_cone','component_order':['plus','minus','x','y'],
            'vectors':[{'id':'q','expression':'p-p_prime'}],
            'constraints':{'mass_squared':{'initial':'M**2','final1':0},'q2':0},
            'states':[
                {'state':'initial','momentum':'p','partons':[
                    {'constituent':'anti_u','momentum':'soft','components':['M*x1/Sqrt(2)',0,'k1x','k1y']},
                    {'constituent':'b','momentum':'heavy','components':['M*(1-x1)/Sqrt(2)','M/Sqrt(2)','-k1x','-k1y']}]},
                {'state':'final1','momentum':'p_prime','partons':[
                    {'constituent':'d','momentum':'quark','components':[0,'M*eta*x2/Sqrt(2)','k2x','k2y']},
                    {'constituent':'anti_u','momentum':'anti','components':[0,'M*eta*(1-x2)/Sqrt(2)','-k2x','-k2y']}],
                 'convolution':{'independents':[{'independent_parton':'quark','fraction':'x2',
                    'transverse_components':['k2x','k2y']}]}}]},
        'calculation':{'twists':['twist-3']},
        'output':{'items':['coefficients','numerical_result'],
            'numeric_parameters':{'q2_GeV2':0,'symbols':{'M':5.28,'eta':1,'mP':.14}}}}
    strategy={'matrix_element_definitions':[
        {'interaction':'vector_current','current':'vector','basis':['p','p_prime'],
         'coefficients':['a','b'],'observables':{'Fplus':'(a+b)/2','F0':'(a+b)/2'}},
        {'interaction':'tensor_current','current':'tensor',
         'basis':['I*Wedge(p+p_prime,q)/(M+mP)'],'coefficients':['t'],'observables':{'FT':'t'}}]}
    return plan,strategy


def failures(result,kind=None):
    return [c for c in result['checks'] if c['status']=='fail' and (kind is None or c['kind']==kind)]


class PlanningKinematicsTests(unittest.TestCase):
    def test_valid_massless_chart_checks_actual_point(self):
        plan,strategy=fixture();result=inspect(plan,strategy,LIBRARY)
        self.assertEqual(result['status'],'pass',result)
        self.assertAlmostEqual(result['invariants']['p']['mass_squared_GeV2'],5.28**2)
        self.assertAlmostEqual(result['invariants']['transfer']['q2_GeV2'],0)

    def test_q2_target_is_read_at_real_parameter_entry(self):
        plan,strategy=fixture();plan['output']['numeric_parameters']['q2_GeV2']=3
        result=inspect(plan,strategy,LIBRARY)
        self.assertTrue(failures(result,'kinematics.q2'))

    def test_formula_prose_is_not_truncated_into_a_numeric_target(self):
        plan,_=fixture();plan['kinematics']['constraints'].pop('q2')
        plan['output']['numeric_parameters'].pop('q2_GeV2')
        plan['task']['description']['observable']='coefficient at symbolic transfer'
        plan['task']['matrix_element']['kinematic_variables']={'q2':'q2=1-eta'}
        self.assertEqual(_target_q2(plan),[])

    def test_nonzero_actual_q2_is_not_proven_by_observable_identity(self):
        plan,strategy=fixture();plan['output']['numeric_parameters']['symbols']['eta']=.8
        result=inspect(plan,strategy,LIBRARY)
        self.assertTrue(failures(result,'kinematics.q2'))
        self.assertAlmostEqual(result['invariants']['transfer']['q2_GeV2'],.2*5.28**2)

    def test_three_vectors_q_is_always_dependent(self):
        plan,strategy=fixture();strategy['matrix_element_definitions'][0]['basis'].append('q')
        strategy['matrix_element_definitions'][0]['coefficients'].append('c')
        result=inspect(plan,strategy,LIBRARY)
        row=failures(result,'basis.rank')[0]
        self.assertEqual((row['rank'],row['columns']),(2,3))

    def test_projection_substitutions_cannot_hide_degenerate_basis(self):
        for field in ['substitutions','numerator_substitutions']:
            with self.subTest(field=field):
                plan,strategy=fixture()
                strategy['extraction_method']=[{'interaction':'vector_current',field:{'eta':'0'}}]
                result=inspect(plan,strategy,LIBRARY)
                self.assertTrue(failures(result,'basis.rank'))
                self.assertTrue(failures(result,'basis.point_conditions'))

    def test_internal_numerator_fraction_limit_does_not_change_external_point(self):
        plan,strategy=fixture()
        strategy['extraction_method']=[{'interaction':'vector_current','numerator_substitutions':{'x1':'0'}}]
        result=inspect(plan,strategy,LIBRARY)
        self.assertFalse(failures(result,'basis.point_conditions'))

    def test_spinor_sandwich_is_not_reported_as_verified_full_component_rank(self):
        plan,strategy=fixture()
        strategy['extraction_method']=[{'interaction':'vector_current','left_projector':'Identity()'}]
        result=inspect(plan,strategy,LIBRARY)
        row=next(c for c in result['checks'] if c['kind']=='basis.rank')
        self.assertEqual(row['status'],'unverified')

    def test_three_wedges_only_have_rank_one(self):
        plan,strategy=fixture();row=strategy['matrix_element_definitions'][1]
        row['basis']=['Wedge(p,p_prime)','Wedge(p,q)','Wedge(p_prime,q)']
        row['coefficients']=['a','b','c'];row['observables']={'FT':'a+b+c'}
        report=inspect(plan,strategy,LIBRARY)
        self.assertEqual(failures(report,'basis.rank')[0]['rank'],1)

    def test_wrong_dual_pair_has_dot_one_half(self):
        plan,strategy=fixture()
        plan['kinematics']['vectors'] += [
            {'id':'n','components':[0,'1/Sqrt(2)',0,0]},
            {'id':'v','components':['1/Sqrt(2)',0,0,0]}]
        plan['kinematics']['states'][1]['lcda_symbols']={'n':'n','v':'v'}
        rows=failures(inspect(plan,strategy,LIBRARY),'lcda.reference_pair')
        self.assertEqual(rows[0]['actual'],'1/2')

    def test_massive_pion_has_explicit_normalized_pair(self):
        plan,strategy=fixture();kin=plan['kinematics'];final=kin['states'][1]
        solved=solve_two_body_kinematics(5.28,.14,0)
        plan['output']['numeric_parameters']['symbols'].update(solved['symbols'])
        kin['constraints']=solved['constraints']
        first,second=solved['final_components'][:2]
        final['partons'][0]['components']=['x2*('+first+')','x2*('+second+')','k2x','k2y']
        final['partons'][1]['components']=['(1-x2)*('+first+')','(1-x2)*('+second+')','-k2x','-k2y']
        kin['vectors'] += [{'id':'n','components':[0,1,0,0]},
                           {'id':'v','components':[1,0,0,0]}]
        final['lcda_symbols']={'n':'n','v':'v'}
        self.assertFalse(failures(inspect(plan,strategy,LIBRARY)))

    def test_massive_pion_requires_pair_for_selected_twist(self):
        plan,strategy=fixture();kin=plan['kinematics'];final=kin['states'][1]
        final['partons'][0]['components'][0]='x2*m_pi**2/(M*Sqrt(2))'
        final['partons'][1]['components'][0]='(1-x2)*m_pi**2/(M*Sqrt(2))'
        kin['constraints']['mass_squared']['final1']='m_pi**2'
        # This arbitrary eta does not solve q²=0, independently of the pair.
        self.assertTrue(failures(inspect(plan,strategy,LIBRARY),'lcda.reference_pair'))

    def test_plus_and_minus_rays_use_same_fraction_rule(self):
        plan,strategy=fixture()
        for state in plan['kinematics']['states']:
            for part in state['partons']:
                c=part['components'];part['components']=[c[1],c[0],c[2],c[3]]
        self.assertFalse(failures(inspect(plan,strategy,LIBRARY)))

    def test_small_nonzero_opposite_component_does_not_force_that_fraction_axis(self):
        plan,strategy=fixture();kin=plan['kinematics'];final=kin['states'][1]
        # The independent quark carries its fraction on the large minus ray;
        # the dependent line owns the small plus component in this projection.
        final['partons'][1]['components'][0]='m_pi**2/(M*Sqrt(2))'
        kin['constraints']['mass_squared']['final1']='m_pi**2'
        kin['vectors'] += [{'id':'n','components':[0,1,0,0]}, {'id':'v','components':[1,0,0,0]}]
        final['lcda_symbols']={'n':'n','v':'v'}
        result=inspect(plan,strategy,LIBRARY)
        self.assertFalse(failures(result,'convolution.coordinates'))

    def test_cartesian_and_reordered_lightcone_have_same_invariants(self):
        for mode in ['cartesian','reordered']:
            with self.subTest(mode=mode):
                plan,strategy=fixture();kin=plan['kinematics']
                # Cartesian input needs explicit chart choices for both states.
                kin['states'][0]['convolution']={'independents':[dict(independent_parton='soft',fraction='x1',transverse_components=['k1x','k1y'])]}
                for state in kin['states']:
                    for part in state['partons']:
                        a,b,x,y=map(lambda v:Expressions().read(v),part['components'])
                        value=[(a+b)/sp.sqrt(2),x,y,(a-b)/sp.sqrt(2)] if mode=='cartesian' else [y,b,x,a]
                        part['components']=[str(v).replace('sqrt(','Sqrt(') for v in value]
                kin['coordinates']='cartesian' if mode=='cartesian' else 'light_cone'
                kin['component_order']=['t','x','y','z'] if mode=='cartesian' else ['y','minus','x','plus']
                result=inspect(plan,strategy,LIBRARY)
                self.assertFalse(failures(result),result)
                self.assertAlmostEqual(result['invariants']['transfer']['q2_GeV2'],0)

    def test_vector_square_in_observable_is_rejected(self):
        plan,strategy=fixture();strategy['matrix_element_definitions'][0]['observables']['F0']='a+b/(p**2-p_prime**2)'
        result=inspect(plan,strategy,LIBRARY)
        self.assertTrue(failures(result,'observable.expression'))
        self.assertIn('SP(p,p)',failures(result,'observable.expression')[0]['detail'])

    def test_unknown_scalar_in_numeric_observable_is_rejected(self):
        plan,strategy=fixture();strategy['matrix_element_definitions'][0]['observables']['F0']='a+q2*b'
        self.assertTrue(failures(inspect(plan,strategy,LIBRARY),'observable.symbols'))

    def test_missing_numeric_component_cannot_be_skipped(self):
        plan,strategy=fixture();plan['output']['numeric_parameters']['symbols'].pop('M')
        self.assertTrue(failures(inspect(plan,strategy,LIBRARY),'kinematics.mass_squared'))
        self.assertEqual(inspect(plan,strategy,LIBRARY,require_numeric=False)['status'],'conditional')

    def test_explicit_mass_constraint_rejects_wrong_B_mass(self):
        plan,strategy=fixture();initial=plan['kinematics']['states'][0]
        initial['partons'][1]['components'][1]='2.565992'
        self.assertTrue(failures(inspect(plan,strategy,LIBRARY),'kinematics.mass_constraint'))

    def test_selected_model_parameters_are_used_only_when_unique(self):
        plan,_=fixture();library=deepcopy(LIBRARY)
        library['numerical_models'][0]['parameters'].update({'shape':{'value':1},'same':{'value':2}})
        library['numerical_models'][1]['parameters'].update({'shape':{'value':3},'same':{'value':2}})
        bindings,sources,ambiguous,_=numeric_symbols(plan,library)
        self.assertNotIn(sp.Symbol('shape'),bindings)
        self.assertEqual(bindings[sp.Symbol('same')],2)
        self.assertIn('shape',ambiguous)
        plan['output']['numeric_parameters']['symbols']['shape']=4
        bindings,_,ambiguous,_=numeric_symbols(plan,library)
        self.assertEqual(bindings[sp.Symbol('shape')],4)
        self.assertNotIn('shape',ambiguous)

    def test_ordinary_many_body_amplitude_does_not_require_single_q2(self):
        plan,_=fixture();plan['kinematics']['states'].append(deepcopy(plan['kinematics']['states'][1]))
        last=plan['kinematics']['states'][-1];last.update(state='final2',momentum='other')
        for part in last['partons']:
            part['momentum']+='other'
            part['components']=[str(v).replace('x2','x3').replace('k2','k3') for v in part['components']]
        last['convolution']['independents'][0].update(independent_parton='quarkother',fraction='x3',transverse_components=['k3x','k3y'])
        plan['kinematics']['constraints'].pop('q2');plan['output']['numeric_parameters'].pop('q2_GeV2')
        result=inspect(plan,{'matrix_element_definitions':None},LIBRARY)
        self.assertFalse(failures(result,'kinematics.q2'))

    def test_report_does_not_mutate_task_or_choose_approximation(self):
        plan,strategy=fixture();before=deepcopy((plan,strategy))
        inspect(plan,strategy,LIBRARY)
        self.assertEqual((plan,strategy),before)

    def test_parser_does_not_execute_yaml(self):
        for text in ["__import__('os').getcwd()",'p.__class__','[p][0]']:
            with self.subTest(text=text),self.assertRaises(ValueError):Expressions().read(text)

    def test_two_body_solver_reconstructs_mass_and_q2_for_both_rays(self):
        for direction in ['plus','minus']:
            result=solve_two_body_kinematics(5.28,.494,0,direction,initial_rapidity=.7)
            self.assertTrue(all(abs(v)<1e-10 for v in result['numeric_check']['residuals'].values()))
            self.assertLess(result['numeric_check']['component_values']['p_prime_plus'],result['numeric_check']['component_values']['p_prime_minus']) if direction=='minus' else self.assertGreater(result['numeric_check']['component_values']['p_prime_plus'],result['numeric_check']['component_values']['p_prime_minus'])

    def test_solver_primary_output_keeps_symbolic_mass_relations(self):
        from tools.convolution_coordinates import scalar
        solved=solve_two_body_kinematics(5.28,.494,0,direction='plus')
        M,m=sp.symbols('M mPkin')
        self.assertEqual(sp.simplify(scalar(solved['initial_components'][0])-M/sp.sqrt(2)),0)
        self.assertEqual(sp.simplify(scalar(solved['final_components'][0])-M/sp.sqrt(2)),0)
        self.assertEqual(sp.simplify(scalar(solved['final_components'][1])-m**2/(sp.sqrt(2)*M)),0)
        self.assertNotIn('p_prime_plus',solved['symbols'])
        self.assertTrue(all(value=='0' for value in solved['symbolic_residuals'].values()))
        self.assertAlmostEqual(solved['numeric_check']['component_values']['p_prime_minus'],.03268172546470445)

    def test_general_symbolic_point_needs_no_numeric_mass(self):
        solved=solve_two_body_kinematics('mB','mK','Q2',direction='minus')
        self.assertFalse(solved['numeric_check']['checked'])
        self.assertTrue(all(value=='0' for value in solved['symbolic_residuals'].values()))
        self.assertIn('Q2',str(solved['final_components']))
        self.assertEqual(solved['symbols'],{})

    def test_symbolic_boost_is_supported_by_actual_component_readers(self):
        from tools.convolution_coordinates import scalar
        from tools.tensor_amplitude import arithmetic
        solved=solve_two_body_kinematics(5.28,.494,0,initial_rapidity=.7)
        text=solved['initial_components'][0]
        self.assertIn('Exp(rapidity)',text)
        self.assertIn(sp.Symbol('rapidity'),scalar(text).free_symbols)
        self.assertAlmostEqual(complex(arithmetic(text,solved['symbols'])).real,
                               solved['numeric_check']['component_values']['p_plus'])

    def test_solver_rejects_unphysical_point_or_missing_numbers(self):
        for arguments in [(5.28,.494,100),(-5,.494,0),(5,-.1,0)]:
            with self.subTest(arguments=arguments),self.assertRaises(ValueError):solve_two_body_kinematics(*arguments)


if __name__=='__main__':unittest.main()
