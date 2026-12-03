"""Internal hard masses require explicit values or declared approximations."""
from copy import deepcopy
import unittest

from tools.planning_validation import _propagator_parameter_checks


def fixture():
    plan={'kinematics':{'states':[]},'calculation':{},'output':{'numeric_parameters':{'symbols':{}}}}
    graphs=[{'id':'test_graph','nodes':{'a':{'kind':'quark_gluon'},
        'b':{'kind':'operator'},'external':{'kind':'external'}},'edges':[
            {'kind':'fermion','field':'s','source':'a','target':'b'},
            {'kind':'fermion','field':'u','source':'a','target':'external'}]}]
    return plan,graphs


class PropagatorParameterTests(unittest.TestCase):
    def test_missing_internal_mass_is_reported_without_requiring_external_leg_mass(self):
        plan,graphs=fixture();before=deepcopy(plan)
        rows=_propagator_parameter_checks(plan,graphs,{})
        self.assertEqual(len(rows),1)
        self.assertEqual(rows[0]['status'],'fail')
        self.assertEqual(rows[0]['unbound_symbols'],['m_s'])
        self.assertEqual(plan,before)

    def test_numerator_massless_limit_does_not_bind_denominator_mass(self):
        plan,graphs=fixture();plan['calculation']['approximations']=['numerator: m_s=0']
        self.assertEqual(_propagator_parameter_checks(plan,graphs,{})[0]['status'],'fail')
        plan['calculation']['approximations'].append('denominator: m_s=0')
        self.assertEqual(_propagator_parameter_checks(plan,graphs,{})[0]['status'],'pass')

    def test_numeric_zero_and_explicit_nonzero_mass_are_both_valid(self):
        for value in [0,.095]:
            with self.subTest(value=value):
                plan,graphs=fixture();plan['output']['numeric_parameters']['symbols']['m_s']=value
                self.assertEqual(_propagator_parameter_checks(plan,graphs,{})[0]['status'],'pass')

    def test_ordered_approximations_resolve_against_explicit_parameters(self):
        plan,graphs=fixture()
        plan['calculation']['approximations']=['numerator: m_s=mass; denominator: m_s=mass',
                                              'numerator: mass=chosen; denominator: mass=chosen']
        plan['output']['numeric_parameters']['symbols']['chosen']=.1
        self.assertEqual(_propagator_parameter_checks(plan,graphs,{})[0]['status'],'pass')


if __name__=='__main__':unittest.main()
