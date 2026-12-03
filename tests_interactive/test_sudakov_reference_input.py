"""The same explicit LCDA reference pair must work in preparation and stage four."""
from copy import deepcopy
from pathlib import Path
import json
import subprocess
import sys
import textwrap
import unittest
import yaml

from tools.planning_validation import _evolution_reference_checks

ROOT=Path(__file__).resolve().parents[1]


def massive_initial():
    plan=yaml.safe_load((ROOT/'examples/btok/plan.yaml').read_text())
    state=plan['kinematics']['states'][0]
    state['partons'][0]['components'][1]='m*x1/Sqrt(2)'
    state['partons'][1]['components'][1]='m*(1-x1)/Sqrt(2)'
    state.setdefault('lcda_symbols',{}).update(n='n_ref',v='v_ref')
    plan['kinematics'].setdefault('vectors',[]).extend([
        dict(id='n_ref',components=[1,0,0,0]),
        dict(id='v_ref',components=[0,1,0,0])])
    return plan


class SudakovReferenceInputTests(unittest.TestCase):
    def test_runtime_coordinates_retain_reference_and_build_all_light_parton_terms(self):
        code=textwrap.dedent('''
            import json,sys
            from copy import deepcopy
            from pathlib import Path
            root=Path(sys.argv[1])
            sys.path[:0]=[str(root),str(root/'tools/public/src')]
            from tools.apply_sudakov.assembly import PlanCoordinates
            from tools.apply_sudakov.engine import ConvolutionStage
            from symbolic.engine_api import scalar as sp
            plan=json.load(sys.stdin);before=deepcopy(plan)
            coordinates=PlanCoordinates(plan,{'amplitudes':[]})
            assert coordinates.states[0]['lcda_symbols']==plan['kinematics']['states'][0]['lcda_symbols']
            stage=ConvolutionStage();stage.definitions=coordinates
            profile=json.loads((root/'resources/configs/sudakov_source.json').read_text())
            terms,counts=stage._external_partons(profile,{'state_impact_parameters':{
                'initial':sp.Symbol('b_initial'),'final1':sp.Symbol('b_final')}})
            assert counts=={'initial':1,'final1':2},counts
            initial=next(t for t in terms if t['state']=='initial')
            assert initial['axis']==0
            assert initial['reference_direction']['evidence'][0]['source']=='explicit YAML LCDA reference pair'
            assert sp.factor(initial['scale']-coordinates.read('m*x1/Sqrt(2)'))==0
            assert all(not t['hard_momentum_modified'] for t in terms)
            assert plan==before
        ''')
        result=subprocess.run([sys.executable,'-B','-c',code,str(ROOT)],
            input=json.dumps(massive_initial()),capture_output=True,text=True,timeout=60)
        self.assertEqual(result.returncode,0,result.stderr)

    def test_explicit_pair_is_used_for_massive_valence_fractions(self):
        plan=massive_initial();before=deepcopy(plan)
        checks=_evolution_reference_checks(plan,True)
        initial=next(c for c in checks if '.initial.' in c['location'])
        self.assertEqual(initial['status'],'pass');self.assertEqual(initial['axis'],0)
        self.assertEqual(initial['evidence'][0]['source'],'explicit YAML LCDA reference pair')
        self.assertEqual(plan,before)

    def test_ambiguous_nonlocal_reference_fails_before_stage_four(self):
        plan=massive_initial();state=plan['kinematics']['states'][0]
        state['lcda_symbols'].pop('n');state['lcda_symbols'].pop('v')
        checks=_evolution_reference_checks(plan,True)
        initial=next(c for c in checks if '.initial.' in c['location'])
        self.assertEqual(initial['status'],'fail')
        self.assertIn('unambiguous LCDA light-cone reference',initial['detail'])

    def test_invalid_explicit_pair_is_not_used_as_a_direction_hint(self):
        plan=massive_initial();plan['kinematics']['vectors'][-1]['components']=[0,'1/2',0,0]
        initial=next(c for c in _evolution_reference_checks(plan,True) if '.initial.' in c['location'])
        self.assertEqual(initial['status'],'fail');self.assertIn('n.v',initial['detail'])

    def test_explicit_pair_cannot_contradict_the_null_chart_direction(self):
        plan=massive_initial();state=plan['kinematics']['states'][0]
        state['partons'][0]['components'][1]=0
        state['partons'][1]['components'][1]='m/Sqrt(2)'
        plan['kinematics']['vectors'][-2]['components']=[0,1,0,0]
        plan['kinematics']['vectors'][-1]['components']=[1,0,0,0]
        initial=next(c for c in _evolution_reference_checks(plan,True) if '.initial.' in c['location'])
        self.assertEqual(initial['status'],'fail');self.assertIn('conflicts',initial['detail'])


if __name__=='__main__':unittest.main()
