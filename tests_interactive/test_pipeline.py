import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock,patch

from agent_dialogue import Dialogue, Session, ToolBox, TOOL_SCHEMAS
from calculation_pipeline import CalculationPipeline
from pipeline_fixture import FakeBridge, REQUEST, RUN_REQUEST, seed_review
from workflow import STAGES


class PipelineTests(unittest.TestCase):
    def test_submission_runs_all_five_and_publishes_every_step(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);session=Session(Path(d)/'chat');output=[]
            seed_review(session)
            result=ToolBox(session,bridge=bridge,emit=output.append).call('run_calculation',RUN_REQUEST)
            self.assertEqual(bridge.calls,list(STAGES));self.assertEqual(result['status'],'ok')
            self.assertFalse(bridge.settings['analytic_only'])
            self.assertIn('numerical_result',bridge.plan['output']['items'])
            self.assertEqual(len(result['steps']),5)
            for step in result['steps']:
                saved=json.loads(Path(step['result']).read_text())
                self.assertEqual(saved['stage'],step['stage']);self.assertEqual(saved['result']['status'],'ok')
            self.assertEqual(result['observables']['test_value']['real'],0.25)
            # Every published result must be the durable record returned to the user.
            for step in result['steps']:
                self.assertEqual(Path(step['result']).parent,Path(result['result_directory']))
            self.assertEqual(session.state['pipeline_status'],'complete')

    def test_failure_stops_later_steps_and_keeps_prior_results(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);bridge.fail_at='X-simplify';session=Session(Path(d)/'chat');seed_review(session)
            result=ToolBox(session,bridge=bridge,emit=lambda _:None).call('run_calculation',RUN_REQUEST)
            self.assertEqual(bridge.calls,list(STAGES[:3]));self.assertEqual(result['status'],'error')
            self.assertEqual(result['stopped_at'],'X-simplify')
            self.assertTrue(Path(result['steps'][0]['result']).exists())
            self.assertTrue(Path(result['steps'][2]['result']).exists())

    def test_resume_uses_completed_steps_without_recomputing(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);bridge.fail_at='X-simplify';session=Session(Path(d)/'chat')
            tools=ToolBox(session,bridge=bridge,emit=lambda _:None);seed_review(session)
            tools.call('run_calculation',RUN_REQUEST)
            bridge.calls.clear();bridge.fail_at=None
            result=tools.call('resume_calculation',{'run_id':'run_fixture'})
            self.assertEqual(bridge.calls,list(STAGES[2:]));self.assertEqual(result['status'],'ok')

    def test_interrupt_is_saved_and_resume_continues(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);bridge.interrupt_at='X-amplitude';session=Session(Path(d)/'chat')
            seed_review(session)
            result=ToolBox(session,bridge=bridge,emit=lambda _:None).call('run_calculation',RUN_REQUEST)
            self.assertEqual(result['status'],'interrupted')
            restored=Session.resume(session.directory);bridge.interrupt_at=None;bridge.calls.clear()
            result=CalculationPipeline(bridge,restored,lambda _:None).run('run_fixture')
            self.assertEqual(result['status'],'ok');self.assertEqual(bridge.calls,list(STAGES[1:]))

    def test_no_actual_integral_cannot_be_reported_complete(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);bridge.omit_numeric=True;output=[];session=Session(Path(d)/'chat');seed_review(session)
            result=ToolBox(session,bridge=bridge,emit=output.append).call('run_calculation',RUN_REQUEST)
            self.assertEqual(result['status'],'error')
            self.assertFalse(any('五步计算完成' in line for line in output))

    def test_old_partial_plan_is_not_modified_or_extended(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);bridge.prepare(REQUEST['plan_yaml'],REQUEST['strategy_yaml'],engine='native',algebra_backend='helicity')
            bridge.record['required_stages']=list(STAGES[:3]);bridge.save()
            result=CalculationPipeline(bridge,Session(Path(d)/'chat'),lambda _:None).run('run_fixture')
            self.assertEqual(result['status'],'error');self.assertEqual(bridge.calls,[])
            self.assertEqual(bridge.record['required_stages'],list(STAGES[:3]))

    def test_model_has_no_single_step_or_partial_execution_tools(self):
        names={s['function']['name'] for s in TOOL_SCHEMAS}
        self.assertTrue({'run_calculation','resume_calculation'}<=names)
        self.assertFalse(set(STAGES)&names)
        self.assertFalse({'pqcd_prepare','pqcd_algebra','pqcd_reduction'}&names)
        with tempfile.TemporaryDirectory() as d:
            tools=ToolBox(Session(d),bridge=Mock())
            for stage in STAGES:
                with self.assertRaisesRegex(ValueError,'未知工具'):tools.call(stage,{'run_id':'x'})

    def test_model_need_only_submit_once_for_complete_execution(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);session=Session(Path(d)/'chat');seed_review(session)
            model=Mock(return_value={'role':'assistant','content':None,'tool_calls':[{'id':'full','type':'function','function':{'name':'run_calculation','arguments':json.dumps(RUN_REQUEST)}}]})
            result=Dialogue(session,model,ToolBox(session,bridge=bridge,emit=lambda _:None),emit=lambda _:None).turn('计算结果')
            self.assertEqual(result,'ready');self.assertEqual(model.call_count,1)
            self.assertEqual(bridge.calls,list(STAGES))

    def test_modulus_is_a_display_choice_for_completed_complex_results(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);session=Session(Path(d)/'chat');output=[]
            seed_review(session)
            session.messages.append({'role':'user','content':'计算形状因子，只给出其绝对值。'})
            step=bridge.step

            def complex_step(run_id, stage):
                status=step(run_id, stage)
                if stage=='X-numerical':
                    path=bridge.directory/'exec/numeric.json'
                    numeric=json.loads(path.read_text())
                    numeric['observables']['test_value']={'real':3.0,'imag':4.0}
                    path.write_text(json.dumps(numeric))
                return status

            with patch.object(bridge,'step',side_effect=complex_step):
                tools=ToolBox(session,bridge=bridge,emit=output.append)
                report=tools.call('run_calculation',RUN_REQUEST)
            self.assertEqual(report['observables'],{'test_value':{'modulus':5.0}})
            self.assertNotIn('observable_transform',bridge.plan['output']['numeric_parameters'])
            self.assertNotIn('result_format',bridge.settings['task_contract'])
            self.assertEqual(json.loads(Path(report['numerical_result']).read_text())['observables'],
                             {'test_value':{'real':3.0,'imag':4.0}})
            self.assertIn('| 形状因子 | 绝对值 |', '\n'.join(output))
            self.assertNotIn('虚部', '\n'.join(output))
            model=Mock()
            output.clear()
            bridge.calls.clear()
            self.assertEqual(Dialogue(session,model,tools,emit=output.append).turn('我要绝对值'),'ready')
            model.assert_not_called()
            self.assertEqual(bridge.calls,[])
            self.assertIn('| test_value | 5 |', '\n'.join(output))

    def test_cli_rejects_removed_execution_modes(self):
        import pqcd_master
        for option in ['--plan-only','--analytic-only','--plan','--strategy']:
            with self.subTest(option=option),patch('sys.stderr'),patch.object(pqcd_master,'Session') as sessions:
                with self.assertRaises(SystemExit) as e:pqcd_master.main([option])
                self.assertEqual(e.exception.code,2);sessions.create.assert_not_called()

    def test_cli_resume_continues_pipeline_before_connecting_model(self):
        import pqcd_master
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);bridge.interrupt_at='X-amplitude';session=Session(Path(d)/'chat');seed_review(session)
            ToolBox(session,bridge=bridge,emit=lambda _:None).call('run_calculation',RUN_REQUEST)
            bridge.interrupt_at=None;bridge.calls.clear()
            def tools(restored,**kwargs):return ToolBox(restored,bridge=bridge,emit=lambda _:None)
            with patch.dict('os.environ',{},clear=False),patch.object(pqcd_master,'ToolBox',side_effect=tools),patch.object(pqcd_master,'model_completion') as model,patch('builtins.print'):
                code=pqcd_master.main(['--resume',str(session.directory)])
            self.assertEqual(code,0);model.assert_not_called()
            self.assertEqual(bridge.calls,list(STAGES[1:]))

if __name__=='__main__':unittest.main()
