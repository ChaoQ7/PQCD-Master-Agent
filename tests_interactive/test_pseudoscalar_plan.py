"""The optional representation filler derives inputs rather than copying a channel."""
from copy import deepcopy
import unittest

import bridge
from tools.pseudoscalar_plan import build_plan
from tools.planning_validation import inspect_plan
from tools.task_contract import parse_process_answer


class PseudoscalarPlanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.library=bridge.context(states=['B','pi','K_minus'])

    def contract(self,process='B- to pi-',massless=True,observables=None):
        return {'process':parse_process_answer(process),'observables':observables or ['Fplus','F0','FT'],
            'q2_points_GeV2':[0], 'massless_states':['final1'] if massless else [],
            'hard_approximations':{'numerator_transverse_zero':True,'numerator_initial_fraction_zero':True,
                'heavy_mass_equal_hadron':True,'massless_quark_flavors':['d'] if 'pi' in process else ['s'],
                'denominator_transverse_retained':True}}

    def build(self,contract,**options):
        return build_plan('B','pi' if 'pi' in contract['process']['finals'][0]['name'] else 'K_minus',
            contract,self.library,twists=[2,3,'twist-unclassified'],**options)

    def test_canonical_inputs_are_constructed_from_actual_library_and_host(self):
        contract=self.contract();result=self.build(contract)
        self.assertEqual(result['status'],'constructed')
        report=inspect_plan(result['plan'],result['strategy'],task_contract=contract)
        self.assertEqual(report['status'],'pass',report['checks'])
        self.assertEqual(report['topology']['graph_count'],4)
        self.assertEqual(result['plan']['output']['numeric_parameters']['symbols']['mP'],.14)
        self.assertEqual(result['plan']['output']['numeric_parameters']['symbols']['mPkin'],0)
        self.assertIn('7/50',result['strategy']['matrix_element_definitions'][1]['basis'][0])
        self.assertEqual(result['strategy']['pqcd_reduction'],{'enabled':True,'exchange_topologies':True})

    def test_massive_kaon_and_opposite_frame_are_consistent(self):
        contract=self.contract('B- to K-',massless=False)
        result=self.build(contract,direction='plus')
        self.assertEqual(result['plan']['output']['numeric_parameters']['symbols']['mPkin'],.494)
        report=inspect_plan(result['plan'],result['strategy'],task_contract=contract)
        self.assertEqual(report['status'],'pass',report['checks'])
        self.assertTrue(any(v['id']=='n_ref' for v in result['plan']['kinematics']['vectors']))
        parameters=result['plan']['output']['numeric_parameters']['symbols']
        self.assertNotIn('pPplus',parameters);self.assertNotIn('pPminus',parameters)
        final=result['plan']['kinematics']['states'][1]['partons']
        self.assertTrue(all('M' in str(p['components'][:2]) for p in final))
        self.assertTrue(all('mPkin' in str(p['components'][:2]) for p in final))

    def test_only_requested_observables_and_currents_are_constructed(self):
        for requested,current in [(['F0'],'vector_current'),(['FT'],'tensor_current')]:
            result=self.build(self.contract(observables=requested))
            self.assertEqual(result['plan']['interaction']['names'],[current])
            actual={n for d in result['strategy']['matrix_element_definitions'] for n in d['observables']}
            self.assertEqual(actual,set(requested))

    def test_generic_request_constructs_the_fixed_group_without_a_subset_answer(self):
        contract=self.contract();contract.pop('observables')
        result=self.build(contract)
        self.assertEqual(result['status'],'constructed')
        self.assertEqual(result['plan']['interaction']['names'],['vector_current','tensor_current'])
        actual={n for d in result['strategy']['matrix_element_definitions'] for n in d['observables']}
        self.assertEqual(actual,{'Fplus','F0','FT'})
        report=inspect_plan(result['plan'],result['strategy'],task_contract=contract)
        self.assertEqual(report['status'],'pass',report['checks'])
        self.assertNotIn('observables',contract)
        missing_q2=deepcopy(contract);missing_q2.pop('q2_points_GeV2')
        report=inspect_plan(result['plan'],result['strategy'],task_contract=missing_q2)
        self.assertTrue(any(c['kind']=='task.confirmation' and c['location'].endswith('q2_points_GeV2') for c in report['checks']))
        custom=deepcopy(result['strategy']);custom['matrix_element_definitions'][0]['observables']['Fplus']='a+b'
        report=inspect_plan(result['plan'],custom,task_contract=contract)
        self.assertEqual(report['status'],'fail')

    def test_both_fraction_coordinates_belong_to_the_unchanged_spectator(self):
        for process in ['B- to K-','B- to pi-']:
            with self.subTest(process=process):
                result=self.build(self.contract(process))
                for state in result['plan']['kinematics']['states']:
                    chart=state['convolution']['independents'][0]
                    part=next(p for p in state['partons'] if p['momentum']==chart['independent_parton'])
                    self.assertEqual(part['constituent'],'anti_u')
                    self.assertEqual(part['components'][2:],chart['transverse_components'])

    def test_unconfirmed_hard_approximations_cannot_be_inserted(self):
        contract=self.contract();contract['hard_approximations']={}
        with self.assertRaisesRegex(ValueError,'not confirmed'):
            self.build(contract,hard_approximations={'numerator_initial_fraction_zero':True})
        result=self.build(contract)
        self.assertEqual(result['plan']['calculation']['approximations'],[])
        with self.assertRaisesRegex(ValueError,'arbitrary approximation strings'):
            self.build(contract,approximations=['numerator: xB=0'])

    def test_task_identity_is_never_replaced_to_make_a_channel_work(self):
        with self.assertRaisesRegex(ValueError,'unique unchanged spectator'):
            self.build(self.contract('Bbar0 to K-'))

    def test_non_pseudoscalar_records_retain_the_generic_path(self):
        library=deepcopy(self.library)
        record=next(p for p in library['selected_projectors'] if p['name']=='pi')
        record['twist-2']=['GS(eps)*GS(p)*phi']
        result=build_plan('B','pi',self.contract(),library,twists=[2,3,'twist-unclassified'])
        self.assertEqual(result['status'],'unsupported')
        self.assertIn('generic structured',result['next'])

    def test_constructed_kinematic_symbols_cannot_be_overridden(self):
        with self.assertRaisesRegex(ValueError,'Do not override constructed'):
            self.build(self.contract(),symbols={'M':100})


if __name__=='__main__':unittest.main()
