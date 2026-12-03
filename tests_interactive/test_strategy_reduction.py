"""Physical definition recovery, frozen host handoff and real graph matching."""
from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest

import sympy as sp
import yaml

from tools.strategy_reduction import build, _pair_maps, _dot, _epsilon
from tools.planning_kinematics import Expressions, _vectors
from tools.planning_validation import inspect_plan
from planning_host import canonical_drafts
from pipeline_fixture import FIXTURE_PLAN, public_fixture_plan


def plan():return yaml.safe_load(FIXTURE_PLAN)


def pair_plan(q2=0):
    value=plan();value['task']['description']['process']['finals'][0]['name']='pipi_P_L'
    value['task']['description']['observable']='P-wave seven form factors'
    value['interaction']['names']=['vector_current','axial_current','tensor_current','pseudotensor_current']
    value['kinematics']={'coordinates':'cartesian','component_order':['t','x','y','z'],
        'vectors':[{'id':'daughter1','components':['(E+k*h)/2','d/2',0,'(k+E*h)/2']},
                   {'id':'daughter2','components':['(E-k*h)/2','-d/2',0,'(k-E*h)/2']}],
        'states':[{'state':'initial','momentum':'pb','partons':[
            {'constituent':'b','momentum':'b','components':['M',0,0,0]},
            {'constituent':'anti_d','momentum':'spectator','components':[0,0,0,0]}]},
            {'state':'final1','momentum':'pair','lcda_symbols':{'p1':'daughter1','p2':'daughter2'},'partons':[
                {'constituent':'d','momentum':'d1','components':['E',0,0,'k']},
                {'constituent':'anti_d','momentum':'d2','components':[0,0,0,0]}]}]}
    E=(sp.Integer(40)-q2)/12;k=sp.sqrt(E**2-4)
    value['output']['numeric_parameters']['symbols']={'M':6,'E':float(E),'k':float(k),'h':.25,'d':1,'q2':q2}
    return value


class StrategyReductionTests(unittest.TestCase):
    def test_original_plan_is_unchanged_and_pp_definition_is_verified(self):
        value=plan();before=deepcopy(value)
        result=build(value)
        self.assertEqual(value,before)
        self.assertEqual(result['form_factors']['names'],['Fplus','F0'])
        self.assertEqual(result['strategy']['pqcd_reduction'],{'enabled':True,'exchange_topologies':True})
        report=inspect_plan(value,result['strategy'])
        self.assertNotEqual(report['status'],'fail',report['checks'])
        self.assertTrue(any(c['kind']=='form_factor.definition' and c['status']=='pass' for c in report['checks']))

    def test_currents_determine_all_targets_when_no_subset_was_named(self):
        value=plan();value['task']['description']['observable']='transition form factors'
        value['interaction']['names'].append('tensor_current')
        result=build(value)
        self.assertEqual(result['form_factors']['names'],['Fplus','F0','FT'])

    def test_legacy_description_cannot_narrow_targets_with_or_without_contract(self):
        value=plan();value['task']['description']['observable']='Fplus'
        self.assertEqual(build(value)['form_factors']['names'],['Fplus','F0'])
        contract={'q2_points_GeV2':[0]}
        result=build(value,task_contract=contract)
        self.assertEqual(result['form_factors']['names'],['Fplus','F0'])
        contract['observables']=['Fplus']
        self.assertEqual(build(value,task_contract=contract)['form_factors']['names'],['Fplus'])

    def test_explicit_subset_and_physical_tensor_normalization(self):
        value=plan();value['interaction']['names']=['tensor_current']
        value['task']['description']['observable']='FT'
        result=build(value);entry=result['strategy']['matrix_element_definitions'][0]
        vectors,_=_vectors(value);reader=Expressions(vectors)
        actual=reader.read(entry['basis'][0]);q=vectors['p']-vectors['p_prime']
        expected=sp.I*((vectors['p']+vectors['p_prime'])*q.T-q*(vectors['p']+vectors['p_prime']).T)/(sp.Symbol('M')+sp.Rational('0.14'))
        # In this frame sqrt(M²) is evaluated with the real positive mass.
        self.assertEqual((actual-expected).subs(sp.Symbol('M'),sp.Rational('5.28')).applyfunc(sp.simplify),sp.zeros(4))

    def test_weak_hamiltonian_keeps_amplitude_and_enables_existing_reducer(self):
        value=yaml.safe_load((Path(__file__).resolve().parents[1]/'examples/b0-pipi/plan.yaml').read_text())
        before=deepcopy(value);result=build(value)
        self.assertIsNone(result['strategy']['matrix_element_definitions']);self.assertIsNone(result['form_factors'])
        self.assertTrue(result['strategy']['pqcd_reduction']['exchange_topologies']);self.assertEqual(value,before)

    def test_existing_reducer_matches_actual_pp_graphs_and_skips_current_transition(self):
        from diagram_engine import enumerate_plan,documents
        from tools.planning_validation import selected_library
        from tools.pqcd_reduction import analyze
        root=Path(__file__).resolve().parents[1]
        pp=yaml.safe_load((root/'examples/b0-pipi/plan.yaml').read_text())
        for value,applicable in [(pp,True),(plan(),False)]:
            with self.subTest(applicable=applicable):
                before=deepcopy(value);top=enumerate_plan(yaml.safe_dump(value))
                records={r['name']:r for r in selected_library(value)['projectors']}
                report=analyze(value,top,records,build(value)['strategy']['pqcd_reduction'],documents=list(documents(top)))
                self.assertEqual(report['applicable'],applicable)
                self.assertEqual(bool(report['pairs']),applicable)
                self.assertEqual(report['symmetry_factor'],1)
                self.assertEqual(value,before)

    def test_model_cannot_supply_strategy_or_change_the_saved_run_inputs(self):
        with self.assertRaisesRegex(ValueError,'不能由 AI 提交'):
            canonical_drafts({'plan':plan(),'strategy':{'pqcd_reduction':{'enabled':False}}})
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory);drafts=canonical_drafts({'plan':public_fixture_plan()})
            for name in ('plan','strategy'):(path/(name+'.draft.yaml')).write_text(drafts[name+'_yaml'])
            (path/'strategy-reduction.json').write_text(json.dumps(drafts['strategy_reduction']))
            (path/'flavor-selection.json').write_text(json.dumps(drafts['flavor_selection']))
            self.assertEqual(canonical_drafts({},path)['strategy_yaml'],drafts['strategy_yaml'])
            with self.assertRaisesRegex(ValueError,'不能重新提交 plan'):canonical_drafts({'plan':public_fixture_plan()},path)
            record=drafts['strategy_reduction'];record['sources']['tools/strategy_reduction.py']='changed'
            (path/'strategy-reduction.json').write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError,'已更新'):canonical_drafts({},path)

    def test_pure_currents_with_an_unregistered_representation_do_not_become_a_decay_amplitude(self):
        value=plan();value['task']['description']['process']['finals'][0]['name']='pipi_P_L'
        with self.assertRaisesRegex(ValueError,'daughter'):build(value)

    def test_pair_zero_point_selects_regular_seven_outputs(self):
        value=pair_plan();before=deepcopy(value);result=build(value)
        names={n for e in result['strategy']['matrix_element_definitions'] for n in e['observables']}
        self.assertEqual(names,{'F_perp','F_parallel','F_0_prime','F_t_prime','F_perp_T','F_parallel_T','F_0_T_prime'})
        self.assertEqual(value,before)
        self.assertTrue(all(not sp.sympify(expression).has(sp.zoo,sp.nan) for e in result['strategy']['matrix_element_definitions'] for expression in e['observables'].values()))

    def test_pair_maps_recover_paper_definitions_and_the_zero_limit(self):
        for Q in (sp.Integer(1),sp.Integer(0)):
            with self.subTest(Q=Q):
                M=sp.Integer(6);s=sp.Integer(4);E=(M*M+s-Q)/(2*M);k=sp.sqrt(E*E-s)
                p=sp.Matrix([E,0,0,k]);q=sp.Matrix([M-E,0,0,-k]);pbar=sp.Matrix([k/4,1,0,E/4])
                maps,_=_pair_maps(p,q,pbar);R=_dot(p,q);S=_dot(q,pbar);lam=4*(R**2-s*Q)
                vp=-2*sp.I*_epsilon(q,p,pbar)/(sp.sqrt(s)*sp.sqrt(lam))
                JV=-sp.I*sp.Integer(2)*vp
                self.assertEqual(sp.simplify(maps['vector_current']['F_perp'].subs(dict(zip(sp.symbols('a0:4'),JV)))),2)
                a,b,c=sp.Integer(2),sp.Integer(3),sp.Integer(5)
                JA=sp.I*(a*p+b*q+c*pbar);values=dict(zip(sp.symbols('a0:4'),JA))
                self.assertEqual(sp.simplify(maps['axial_current']['F_parallel'].subs(values)),sp.sqrt(s)*c)
                self.assertEqual(sp.simplify(maps['axial_current']['F_t_prime'].subs(values)-(R*a+Q*b+S*c)),0)
                self.assertEqual(sp.simplify(maps['axial_current']['F_0_prime'].subs(values)-sp.sqrt(lam)*(a+4*R*S*c/lam)/2),0)
                wedge=lambda x,y:x*y.T-y*x.T
                tensor=a*wedge(p,q)+b*wedge(pbar,q)+c*wedge(p,pbar)
                values={sp.Symbol('t'+str(i)+str(j)):tensor[i,j] for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]}
                self.assertEqual(sp.simplify(maps['pseudotensor_current']['F_parallel_T'].subs(values)-sp.sqrt(s)*(Q*b-R*c)),0)
                expected=sp.sqrt(lam)*(a+4*S*(R*b-s*c)/lam)/2
                self.assertEqual(sp.simplify(maps['pseudotensor_current']['F_0_T_prime'].subs(values)-expected),0)


if __name__=='__main__':unittest.main()
