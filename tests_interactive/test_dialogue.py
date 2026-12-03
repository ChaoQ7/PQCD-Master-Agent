"""Host workflow tests with real preflight and simulated five-stage execution."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch
import yaml

from agent_dialogue import Dialogue, Session, ToolBox, TOOL_SCHEMAS
from pipeline_fixture import FakeBridge, REQUEST, RUN_REQUEST, FIXTURE_TASK, seed_review, public_fixture_plan


def reply(*calls, text=None):
    return {'role':'assistant','content':text,'tool_calls':[
        {'id':str(i),'type':'function','function':{'name':name,'arguments':json.dumps(args,ensure_ascii=False)}}
        for i,(name,args) in enumerate(calls)]}


def verdict(decision='pass', findings=None):
    return json.dumps({'decision':decision,'summary':'review result','findings':findings or [],
        'checks':[{'item':i,'object':'physical check','evidence':'fixture','conclusion':'checked'} for i in range(1,7)]})


def session_at(path):
    session=Session(path)
    session.messages.append({'role':'user','content':FIXTURE_TASK})
    return session


def structured():
    return {'plan':public_fixture_plan()}


class DialogueTests(unittest.TestCase):
    def test_generic_form_factor_task_is_reviewed_without_a_subset_question(self):
        with tempfile.TemporaryDirectory() as directory:
            session=Session(Path(directory)/'chat')
            session.messages.append({'role':'user','content':'计算 B- -> pi- 的形状因子，q²=0'})
            def unexpected_question(_):self.fail('The fixed form-factor group needs no user choice')
            captured={}
            def reviewer(payload):captured.update(payload);return verdict()
            tools=ToolBox(session,bridge=FakeBridge(directory),reader=unexpected_question,reviewer=reviewer,emit=lambda _:None)
            result=tools.call('save_plan_draft',structured())
            self.assertEqual(result['decision'],'pass')
            self.assertNotIn('observables',captured['task_contract'])
            self.assertEqual(result['strategy_reduction']['form_factors']['names'],['Fplus','F0','FT'])

    def test_program_failure_stops_before_reviewer_or_computation(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);reviewer=Mock(return_value=verdict());session=session_at(Path(d)/'chat')
            request=structured();request['plan']['calculation']['numeric_parameters']={'symbols':{}}
            with self.assertRaisesRegex(ValueError,'numeric_parameters'):
                ToolBox(session,bridge=bridge,reviewer=reviewer,emit=lambda _:None).call('save_plan_draft',request)
            reviewer.assert_not_called()
            self.assertEqual(bridge.calls,[])

    def test_draft_uses_structured_objects_and_freezes_actual_user_task(self):
        with tempfile.TemporaryDirectory() as d:
            captured={};session=session_at(Path(d)/'chat');bridge=FakeBridge(d)
            def reviewer(payload):captured.update(payload);return verdict()
            result=ToolBox(session,bridge=bridge,reviewer=reviewer,emit=lambda _:None).call('save_plan_draft',structured())
            self.assertEqual(result['decision'],'pass');self.assertNotIn('messages',captured)
            self.assertEqual(captured['task_contract']['process']['initial']['constituents'],['b','anti_u'])
            self.assertEqual(captured['task_contract']['q2_points_GeV2'],[0.0])
            self.assertEqual(yaml.safe_load((session.directory/'plan.draft.yaml').read_text())['output']['items'],
                             ['amplitude','coefficients','convolution_formula','numerical_result'])
            self.assertEqual(bridge.calls,[])

    def test_run_uses_reviewed_host_draft_without_resubmitting_plan(self):
        with tempfile.TemporaryDirectory() as d:
            session=session_at(Path(d)/'chat');bridge=FakeBridge(d)
            tools=ToolBox(session,bridge=bridge,reviewer=lambda _:verdict(),emit=lambda _:None)
            tools.call('save_plan_draft',structured())
            session.state.update(engine='native',algebra_backend='general')
            result=tools.call('run_calculation',{'review_notes':'Physical definitions checked.','engine':'native','algebra_backend':'general'})
            self.assertEqual(result['status'],'ok');self.assertEqual(len(bridge.calls),5)
            self.assertEqual(bridge.settings['task_contract']['q2_points_GeV2'],[0.0])
            self.assertTrue((session.directory/'planning-review.md').read_text().startswith('# 独立审查'))

    def test_wrong_physical_state_cannot_be_hidden_by_lcda_name(self):
        with tempfile.TemporaryDirectory() as d:
            session=session_at(Path(d)/'chat');reviewer=Mock(return_value=verdict())
            request=structured();request['plan']['task']['process']['initial']='Bbar0'
            with self.assertRaisesRegex(ValueError,'confirmed physical process'):
                ToolBox(session,bridge=FakeBridge(d),reviewer=reviewer,emit=lambda _:None).call('save_plan_draft',request)
            reviewer.assert_not_called()

    def test_missing_real_task_facts_are_not_filled_from_draft(self):
        with tempfile.TemporaryDirectory() as d:
            reviewer=Mock(return_value=verdict());session=Session(Path(d)/'chat')
            result=ToolBox(session,bridge=FakeBridge(d),reviewer=reviewer,emit=lambda _:None).call('save_plan_draft',structured())
            self.assertEqual(result['decision'],'revise');reviewer.assert_not_called()

    def test_blocking_finding_is_preserved_with_inaccurate_location(self):
        issue={'location':'strategy.no.such.field','reason':'Physical normalization needs correction','blocking':True}
        with tempfile.TemporaryDirectory() as d:
            tools=ToolBox(session_at(d),bridge=FakeBridge(d),reviewer=lambda _:verdict('revise',[issue]),emit=lambda _:None)
            result=tools.call('save_plan_draft',structured())
            self.assertEqual(result['decision'],'revise');self.assertTrue(result['blocking'])
            self.assertFalse(result['findings'][0]['location_resolved'])

    def test_late_discovered_real_error_does_not_disappear(self):
        first={'location':'strategy.matrix_element_definitions','quote':'matrix_element_definitions','reason':'old issue','blocking':True}
        later={'location':'plan.output.items','quote':'items','reason':'new physical error','blocking':True}
        with tempfile.TemporaryDirectory() as d:
            session=session_at(d);reviewer=Mock(side_effect=[verdict('revise',[first])]*3+[verdict('revise',[later])])
            tools=ToolBox(session,bridge=FakeBridge(d),reviewer=reviewer,emit=lambda _:None)
            for _ in range(4):result=tools.call('save_plan_draft',structured())
            self.assertEqual(session.state['plan_review']['round'],4)
            self.assertEqual(result['decision'],'revise');self.assertEqual(result['blocking'][0]['reason'],'new physical error')

    def test_revise_or_needs_human_is_not_automatically_pass(self):
        for decision in ['revise','needs_human']:
            with self.subTest(decision=decision),tempfile.TemporaryDirectory() as d:
                tools=ToolBox(session_at(d),bridge=FakeBridge(d),reviewer=lambda _:verdict(decision),emit=lambda _:None)
                result=tools.call('save_plan_draft',structured())
                self.assertEqual(result['decision'],decision)
                with self.assertRaises(ValueError):tools.call('run_calculation',{'review_notes':'x','engine':'native','algebra_backend':'general'})

    def test_malformed_review_does_not_start_computation(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=FakeBridge(d);tools=ToolBox(session_at(d),bridge=bridge,reviewer=lambda _:'not JSON',emit=lambda _:None)
            with self.assertRaisesRegex(ValueError,'JSON'):tools.call('save_plan_draft',structured())
            self.assertEqual(bridge.calls,[])

    def test_a_change_after_pass_requires_recheck(self):
        with tempfile.TemporaryDirectory() as d:
            tools=ToolBox(session_at(d),bridge=FakeBridge(d),reviewer=lambda _:verdict(),emit=lambda _:None)
            tools.call('save_plan_draft',structured())
            request=structured();request['plan']['output']['numeric_parameters']['symbols']['M']=5.3
            with self.assertRaisesRegex(ValueError,'不能重新提交 plan'):
                tools.call('run_calculation',{**request,'review_notes':'x','engine':'native','algebra_backend':'general'})

    def test_each_amended_plan_is_checked_again(self):
        with tempfile.TemporaryDirectory() as d:
            reviewer=Mock(return_value=verdict());tools=ToolBox(session_at(d),bridge=FakeBridge(d),reviewer=reviewer,emit=lambda _:None)
            tools.call('save_plan_draft',structured())
            amended=structured();amended['plan']['kinematics']['states'][0]['partons'][0]['components'][0]='M*(2-x1)/Sqrt(2)'
            with self.assertRaisesRegex(ValueError,'fixed rest frame'):
                tools.call('save_plan_draft',amended)
            self.assertEqual(reviewer.call_count,1)

    def test_ask_records_physical_fact_from_user_answer(self):
        with tempfile.TemporaryDirectory() as d:
            session=Session(d)
            result=ToolBox(session,reader=lambda _:'B̄⁰ → π⁺',emit=lambda _:None).ask('具体通道？',setting='process')
            self.assertEqual(result['confirmed_facts']['process']['initial']['constituents'],['b','anti_d'])
            self.assertEqual(session.state['task_contract']['process']['finals'][0]['constituents'],['u','anti_d'])

    def test_empty_answer_does_not_choose_default(self):
        with tempfile.TemporaryDirectory() as d:
            answers=iter(['','/exit']);session=Session(d)
            result=ToolBox(session,reader=lambda _:next(answers),emit=lambda _:None).ask('引擎？',setting='engine')
            self.assertEqual(result['status'],'awaiting_user');self.assertIsNone(session.state['engine'])

    def test_unanswered_setting_survives_resume(self):
        with tempfile.TemporaryDirectory() as d:
            session=Session(d);model=Mock(return_value=reply(('ask_user',{'question':'引擎？','setting':'engine'})))
            tools=ToolBox(session,reader=Mock(side_effect=EOFError),emit=lambda _:None)
            self.assertEqual(Dialogue(session,model,tools,emit=lambda _:None).turn('先选择引擎'),'awaiting_user')
            restored=Session.resume(d)
            dialogue=Dialogue(restored,Mock(),ToolBox(restored,reader=lambda _:'SymPy',emit=lambda _:None),emit=lambda _:None)
            self.assertTrue(dialogue.answer_pending());self.assertEqual(restored.state['engine'],'sympy')

    def test_multiple_questions_read_only_one_answer(self):
        with tempfile.TemporaryDirectory() as d:
            reader=Mock(return_value='B-');session=Session(d)
            model=Mock(side_effect=[reply(('ask_user',{'question':'初态？'}),('ask_user',{'question':'数值点？'})),{'role':'assistant','content':'已记录'}])
            Dialogue(session,model,ToolBox(session,reader=reader,emit=lambda _:None),emit=lambda _:None).turn('先讨论')
            self.assertEqual(reader.call_count,1)

    def test_all_engine_and_dirac_choices_reach_pipeline(self):
        for engine in ['native','sympy']:
            for backend in ['general','helicity']:
                with self.subTest(engine=engine,backend=backend),tempfile.TemporaryDirectory() as d:
                    bridge=FakeBridge(d);session=Session(d);seed_review(session)
                    session.state.update(engine=engine,algebra_backend=backend)
                    result=ToolBox(session,bridge=bridge,emit=lambda _:None).call('run_calculation',{**RUN_REQUEST,'engine':engine,'algebra_backend':backend})
                    self.assertEqual(result['status'],'ok');self.assertEqual(bridge.settings['engine'],engine)
                    self.assertEqual(bridge.settings['algebra_backend'],backend)

    def test_missing_settings_prevents_pipeline(self):
        with tempfile.TemporaryDirectory() as d:
            session=Session(d);seed_review(session);session.state.update(engine=None,algebra_backend=None);bridge=FakeBridge(d)
            with self.assertRaisesRegex(ValueError,'代数引擎'):
                ToolBox(session,bridge=bridge,emit=lambda _:None).call('run_calculation',{'review_notes':'x'})
            self.assertEqual(bridge.calls,[])

    def test_structured_model_tools_cannot_resubmit_yaml_on_run(self):
        tools={s['function']['name']:s['function'] for s in TOOL_SCHEMAS}
        self.assertEqual(tools['save_plan_draft']['parameters']['required'],['plan'])
        self.assertNotIn('strategy',tools['save_plan_draft']['parameters']['properties'])
        self.assertIn('strategy_reduction',tools)
        self.assertNotIn('plan_yaml',tools['run_calculation']['parameters']['properties'])

    def test_artifact_access_cannot_leave_run(self):
        with tempfile.TemporaryDirectory() as d:
            bridge=Mock();bridge.run_directory.return_value=Path(d)
            with self.assertRaisesRegex(ValueError,'只能访问'):
                ToolBox(Session(Path(d)/'chat'),bridge=bridge).call('read_artifact',{'run_id':'x','relative_path':'../.env'})

    def test_credentials_do_not_reach_computation_worker(self):
        import bridge
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{'OPENAI_API_KEY':'private-test','OPENAI_REVIEW_API_KEY':'private-review','OPENAI_BASE_URL':'https://private.invalid'}):
            with patch.object(bridge.subprocess,'run',return_value=Mock(stdout='{"status":"ok"}',stderr='',returncode=0)) as process:
                bridge.worker('prepare',Path(d),'native')
            self.assertFalse(any(k.startswith('OPENAI_') for k in process.call_args.kwargs['env']))

    def test_model_error_does_not_expose_private_exception(self):
        with tempfile.TemporaryDirectory() as d:
            session=Session(d)
            result=Dialogue(session,Mock(side_effect=RuntimeError('private-token')),ToolBox(session,emit=lambda _:None),emit=lambda _:None).turn('先讨论')
            self.assertEqual(result,'model_error');self.assertNotIn('private-token',session.path.read_text())


if __name__=='__main__':unittest.main()
