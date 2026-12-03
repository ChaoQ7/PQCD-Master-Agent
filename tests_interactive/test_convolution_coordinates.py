"""Regression coverage for actual momentum/fraction binding, independent of names."""
import unittest

import sympy as sp

from tools.convolution_coordinates import scalar
from tools.convolution_measure import from_plan, bind_point
from tools.kinematics_check import inspect


def component_text(value):
    return str(value).replace('sqrt(', 'Sqrt(')


def pion_plan():
    return {
        'interaction': {'names': ['vector_current']},
        'kinematics': {'coordinates': 'light_cone',
            'component_order': ['plus', 'minus', 'x', 'y'], 'states': [
                {'state': 'initial', 'momentum': 'p', 'partons': [
                    {'constituent': 'b', 'momentum': 'heavy',
                     'components': ['M*(1-x1)/Sqrt(2)', 'M/Sqrt(2)', '-k1x', '-k1y']},
                    {'constituent': 'anti_u', 'momentum': 'soft',
                     'components': ['M*x1/Sqrt(2)', 0, 'k1x', 'k1y']}]},
                {'state': 'final1', 'momentum': 'p_prime', 'partons': [
                    {'constituent': 'anti_u', 'momentum': 'spectator_prime',
                     'components': [0, 'M*eta*x2/Sqrt(2)', 'k2x', 'k2y']},
                    {'constituent': 'd', 'momentum': 'active_prime',
                     'components': [0, 'M*eta*(1-x2)/Sqrt(2)', '-k2x', '-k2y']}],
                 'convolution': {'independents': [{'independent_parton': 'spectator_prime',
                     'fraction': 'x2', 'transverse_components': ['k2x', 'k2y']}]}}]},
        'task': {'matrix_element': {'kinematic_variables': {'transfer': 'q^2 = 0'}}},
        'output': {'numeric_parameters': {'symbols': {'M': 5.28, 'eta': 1}}}}


class CoordinateTests(unittest.TestCase):
    def test_correct_chart_preserves_point_and_q2(self):
        plan = pion_plan(); measure = from_plan(plan)
        self.assertTrue(all(s['coordinate_check']['checked'] for s in measure['states']))
        values = bind_point(measure, dict(x1=.1, x2=.3, k1x=.2, k1y=.4, k2x=.7, k2y=.9),
                            dict(M=5.28, eta=1))
        self.assertAlmostEqual(values['spectator_prime'][1], .7)
        self.assertAlmostEqual(values['active_prime'][1], -.7)
        self.assertAlmostEqual(values['p_prime'][0], 5.28/2)
        self.assertAlmostEqual(inspect(plan)['q2'], 0)

    def test_original_bpi_wrong_parton_is_rejected(self):
        plan = pion_plan()
        plan['kinematics']['states'][1]['convolution']['independents'][0]['independent_parton'] = 'active_prime'
        with self.assertRaisesRegex(ValueError, 'active_prime.*fraction x2.*1 - x2'):
            from_plan(plan)

    def test_consistent_active_quark_coordinate_is_allowed(self):
        plan = pion_plan(); final = plan['kinematics']['states'][1]
        chart = final['convolution']['independents'][0]
        chart['independent_parton'] = 'active_prime'
        # A genuine variable redefinition changes every component, not only a label.
        for part in final['partons']:
            part['components'] = [component_text(scalar(c).subs({sp.Symbol('x2'): 1-sp.Symbol('y2'),
                sp.Symbol('k2x'): -sp.Symbol('ly'), sp.Symbol('k2y'): -sp.Symbol('lz')}))
                for c in part['components']]
        chart.update(fraction='y2', transverse_components=['ly', 'lz'])
        from_plan(plan)

    def test_transverse_sign_mismatch_is_rejected(self):
        plan = pion_plan()
        final = plan['kinematics']['states'][1]
        final['partons'][0]['components'][2] = '-k2x'
        final['partons'][1]['components'][2] = 'k2x'
        with self.assertRaisesRegex(ValueError, 'transverse coordinate k2x'):
            from_plan(plan)

    def test_fraction_error_cannot_hide_behind_matching_transverse(self):
        plan = pion_plan(); final = plan['kinematics']['states'][1]
        for p in final['partons']:
            p['components'][1] = component_text(scalar(p['components'][1]).subs(sp.Symbol('x2'), 1-sp.Symbol('x2')))
        with self.assertRaisesRegex(ValueError, 'fraction x2 disagrees'):
            from_plan(plan)

    def test_total_momentum_must_not_depend_on_internal_fraction(self):
        plan = pion_plan(); final = plan['kinematics']['states'][1]
        final['partons'][1]['components'][1] = 'M*(1-x2)/Sqrt(2)'
        with self.assertRaisesRegex(ValueError, 'total hadron momentum minus depends'):
            from_plan(plan)

    def test_cross_state_internal_dependence_is_rejected(self):
        plan = pion_plan(); initial = plan['kinematics']['states'][0]
        initial['partons'][0]['components'][1] = 'M*x2/Sqrt(2)'
        with self.assertRaisesRegex(ValueError, 'total hadron momentum minus depends'):
            from_plan(plan)

    def test_reordered_light_cone_components(self):
        plan = pion_plan()
        plan['kinematics']['component_order'] = ['y', 'minus', 'x', 'plus']
        for state in plan['kinematics']['states']:
            for part in state['partons']:
                c = part['components']; part['components'] = [c[3], c[1], c[2], c[0]]
        from_plan(plan)
        self.assertAlmostEqual(inspect(plan)['q2'], 0)

    def test_fraction_does_not_require_scaling_the_small_component(self):
        plan = pion_plan(); initial = plan['kinematics']['states'][0]
        initial['partons'][1]['components'][1] = '(mu**2+k1x**2+k1y**2)/(M*x1*Sqrt(2))'
        initial['partons'][0]['components'][1] = 'M/Sqrt(2)-(mu**2+k1x**2+k1y**2)/(M*x1*Sqrt(2))'
        check = from_plan(plan)['states'][0]['coordinate_check']
        self.assertEqual(check['charts'][0]['longitudinal_axes'], ['plus'])

    def test_cartesian_components_and_q2(self):
        plan = pion_plan(); kin = plan['kinematics']
        kin.update(coordinates='cartesian', component_order=['t', 'x', 'y', 'z'])
        kin['states'][0]['convolution'] = {'independents': [
            {'independent_parton': 'soft', 'fraction': 'x1', 'transverse_components': ['k1x', 'k1y']}]}
        for state in kin['states']:
            for part in state['partons']:
                plus, minus, x, y = map(scalar, part['components'])
                part['components'] = list(map(component_text, [(plus+minus)/sp.sqrt(2), x, y, (plus-minus)/sp.sqrt(2)]))
        measure = from_plan(plan)
        values = bind_point(measure, dict(x1=.1, x2=.3, k1x=.2, k1y=.4, k2x=.7, k2y=.9), dict(M=5.28, eta=1))
        self.assertAlmostEqual(values['p_prime'][3], -5.28/2)
        self.assertAlmostEqual(inspect(plan)['q2'], 0)

    def test_baryon_simplex_with_declared_components(self):
        plan = pion_plan(); final = plan['kinematics']['states'][1]
        final['partons'] = [
            dict(constituent='u', momentum='a', components=[0, 'E*z1', 'a_x', 'a_y']),
            dict(constituent='d', momentum='b', components=[0, 'E*z2', 'b_x', 'b_y']),
            dict(constituent='s', momentum='c', components=[0, 'E*(1-z1-z2)', '-a_x-b_x', '-a_y-b_y'])]
        final['convolution']['independents'] = [
            dict(independent_parton='a', fraction='z1', transverse_components=['a_x', 'a_y']),
            dict(independent_parton='b', fraction='z2', transverse_components=['b_x', 'b_y'])]
        measure = from_plan(plan)
        self.assertEqual(measure['constraints'][0]['fractions'], ['z1', 'z2'])
        self.assertTrue(measure['states'][1]['coordinate_check']['checked'])

    def test_undeclared_null_projection_stays_available(self):
        plan = pion_plan()
        for state in plan['kinematics']['states']:
            state.pop('convolution', None)
            for part in state['partons']: part.pop('components')
        self.assertTrue(all(s['kinematics']['kind']=='null_projection' for s in from_plan(plan)['states']))

    def test_scalar_parser_rejects_executable_syntax(self):
        for expression in ["__import__('builtins').sum([1,2])", '(1).__class__', 'True', '1/0', '1e999']:
            with self.subTest(expression=expression), self.assertRaises(ValueError): scalar(expression)

    def test_scalar_reader_is_exact_and_does_not_reinterpret_symbol_names(self):
        self.assertEqual(scalar('0.1 + 1/10'), sp.Rational(1,5))
        self.assertEqual(scalar('E + N + S'), sum(map(sp.Symbol, ['E','N','S'])))


if __name__ == '__main__': unittest.main()
