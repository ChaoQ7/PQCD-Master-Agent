"""Real SDK against a local deterministic HTTP fixture; no external model call."""
import importlib.util
import json
import os
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import sys
import subprocess
import tempfile
import threading
import unittest
from unittest.mock import patch,Mock

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from agent_dialogue import Session,Dialogue,ToolBox
from pipeline_fixture import FIXTURE_PLAN,FIXTURE_STRATEGY,FIXTURE_TASK,public_fixture_plan


@unittest.skipUnless(importlib.util.find_spec('openai'),'Run this test in an environment containing the OpenAI SDK')
class ModelProtocolTests(unittest.TestCase):
    def test_cli_eof_and_resume_preserve_question_and_user_choice(self):
        requests=[]
        class Handler(BaseHTTPRequestHandler):
            def log_message(self,*_):pass
            def do_POST(self):
                requests.append(json.loads(self.rfile.read(int(self.headers['Content-Length']))))
                if len(requests)==1:
                    message=dict(role='assistant',content=None,tool_calls=[dict(id='choose',type='function',function=dict(name='ask_user',
                        arguments=json.dumps(dict(question='先选择策略',choices=['原路由','标准约化']),ensure_ascii=False)))])
                else:
                    self.server.answer=json.loads(requests[-1]['messages'][-1]['content'])['answer']
                    message=dict(role='assistant',content='已记录标准约化，仍停在策略讨论。')
                data=json.dumps(dict(id='cli-test',object='chat.completion',created=0,model='local-test',
                    choices=[dict(index=0,message=message,finish_reason='tool_calls' if len(requests)==1 else 'stop')]),ensure_ascii=False).encode()
                self.send_response(200);self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(data)));self.end_headers();self.wfile.write(data)
        server=ThreadingHTTPServer(('127.0.0.1',0),Handler);thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
        try:
            with tempfile.TemporaryDirectory() as directory:
                env=dict(os.environ,OPENAI_API_KEY='local-test-key',OPENAI_BASE_URL=f'http://127.0.0.1:{server.server_port}/v1',
                         OPENAI_MODEL='local-test',PYTHONDONTWRITEBYTECODE='1')
                first=subprocess.run([sys.executable,'-B',str(ROOT/'pqcd_master.py'),'先讨论策略','--data-dir',directory],
                    input='',capture_output=True,text=True,env=env,timeout=30)
                self.assertEqual(first.returncode,2,first.stdout+first.stderr)
                path=next((Path(directory)/'conversations').glob('chat_*/conversation.json'))
                self.assertEqual(json.loads(path.read_text())['status'],'awaiting_user')
                second=subprocess.run([sys.executable,'-B',str(ROOT/'pqcd_master.py'),'--resume',str(path.parent)],
                    input='2\n/exit\n',capture_output=True,text=True,env=env,timeout=30)
                self.assertEqual(second.returncode,0,second.stdout+second.stderr)
                self.assertIn('先选择策略',second.stdout)
                self.assertEqual(server.answer,'标准约化')
                self.assertEqual(len(requests),2)
                self.assertEqual(json.loads(path.read_text())['runs'],[])
        finally:server.shutdown();server.server_close();thread.join()

    def test_tool_question_and_answer_cross_actual_sdk_protocol(self):
        requests=[]
        class Handler(BaseHTTPRequestHandler):
            def log_message(self,*_):pass
            def do_POST(self):
                requests.append(json.loads(self.rfile.read(int(self.headers['Content-Length']))))
                if len(requests)==1:
                    message=dict(role='assistant',content=None,tool_calls=[dict(id='strategy_question',type='function',
                        function=dict(name='ask_user',arguments=json.dumps(dict(question='q² 取哪个点？',choices=['0','4'],setting='q2'),ensure_ascii=False)))])
                else:
                    self.server.answer=json.loads(requests[-1]['messages'][-1]['content'])
                    message=dict(role='assistant',content='已记录数值点，继续确定矩阵元。')
                payload=dict(id='local',object='chat.completion',created=0,model='local-test',choices=[dict(index=0,message=message,finish_reason='tool_calls' if len(requests)==1 else 'stop')])
                data=json.dumps(payload,ensure_ascii=False).encode();self.send_response(200)
                self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(data)));self.end_headers();self.wfile.write(data)
        server=ThreadingHTTPServer(('127.0.0.1',0),Handler);thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
        try:
            with tempfile.TemporaryDirectory() as directory,patch.dict('os.environ',dict(OPENAI_API_KEY='local-test-key',OPENAI_BASE_URL=f'http://127.0.0.1:{server.server_port}/v1',OPENAI_MODEL='local-test')),patch('dotenv.load_dotenv'):
                import pqcd_master
                session=Session(directory);tools=ToolBox(session,bridge=Mock(),reader=lambda _:'1',emit=lambda _:None)
                d=Dialogue(session,pqcd_master.model_completion(),tools,emit=lambda _:None)
                self.assertEqual(d.turn('先确定策略'),'ready')
                self.assertEqual(server.answer['answer'],'0')
                self.assertEqual(server.answer['confirmed_facts']['q2_points_GeV2'],[0.0])
                self.assertEqual(len(requests),2)
                self.assertFalse(requests[0]['parallel_tool_calls'])
                self.assertNotIn('local-test-key',session.path.read_text())
        finally:server.shutdown();server.server_close();thread.join()


    def test_plan_and_review_use_two_prompts_and_clean_review_context(self):
        """AI A 与 AI B 是两次调用：不同 system prompt，审查侧只有 JSON 证据。"""
        import subprocess, tempfile, os, json, threading
        from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
        requests=[]
        review_reply=json.dumps({'decision':'pass','summary':'ok','findings':[],
            'checks':[{'item':number,'object':'item%d'%number,'evidence':'x','conclusion':'ok'}
                      for number in range(1,7)]})
        class Handler(BaseHTTPRequestHandler):
            def log_message(self,*_):pass
            def do_POST(self):
                body=json.loads(self.rfile.read(int(self.headers['Content-Length'])))
                requests.append(body)
                system=body['messages'][0]['content']
                if body.get('model')=='local-review':
                    message=dict(role='assistant',content=review_reply)
                    finish='stop'
                elif any(m.get('role')=='tool' for m in body['messages']):
                    message=dict(role='assistant',content='审查通过，等待计算指令。')
                    finish='stop'
                else:
                    import yaml
                    arguments={'plan':public_fixture_plan()}
                    call={'id':'draft','type':'function','function':{'name':'save_plan_draft',
                          'arguments':json.dumps(arguments)}}
                    message={'role':'assistant','content':None,'tool_calls':[call]}
                    finish='tool_calls'
                payload=dict(id='local',object='chat.completion',created=0,model='local-test',
                             choices=[dict(index=0,message=message,finish_reason=finish)])
                data=json.dumps(payload).encode()
                self.send_response(200);self.send_header('Content-Type','application/json')
                self.send_header('Content-Length',str(len(data)));self.end_headers();self.wfile.write(data)
        server=ThreadingHTTPServer(('127.0.0.1',0),Handler);thread=threading.Thread(target=server.serve_forever,daemon=True);thread.start()
        try:
            with tempfile.TemporaryDirectory() as directory:
                env=dict(os.environ,OPENAI_API_KEY='local-test-key',
                         OPENAI_BASE_URL=f'http://127.0.0.1:{server.server_port}/v1',OPENAI_MODEL='local-plan',
                         OPENAI_REVIEW_BASE_URL=f'http://127.0.0.1:{server.server_port}/v1',OPENAI_REVIEW_MODEL='local-review',
                         PYTHONDONTWRITEBYTECODE='1')
                run=subprocess.run([sys.executable,'-B',str(ROOT/'pqcd_master.py'),FIXTURE_TASK,'--data-dir',directory],
                    input='',capture_output=True,text=True,env=env,timeout=30)
                self.assertEqual(run.returncode,0,run.stdout+run.stderr)
                self.assertEqual(len(requests),3)          # 计划 -> 审查 -> 计划（读取审查结果后收尾）
                self.assertTrue(requests[0]['messages'][0]['content'].startswith('# PQCD 独立智能体：规划'))
                self.assertTrue(requests[1]['messages'][0]['content'].startswith('# PQCD 独立审查'))
                evidence=json.loads(requests[1]['messages'][1]['content'])
                self.assertEqual(set(evidence),{'stage','task','plan_yaml','strategy_yaml','settings','decisions','binder_rules','task_contract','spec_check','review_mode','round','previous','library','strategy_reduction','flavor_selection','calculation_reduction'})
                self.assertNotIn('messages',evidence)
                self.assertEqual(requests[1]['model'],'local-review')
                session=next((Path(directory)/'conversations').glob('chat_*/conversation.json'))
                review=json.loads((session.parent/'planning-review.json').read_text())
                self.assertEqual(review['decision'],'pass')
                self.assertIn('local-review',review['reviewer'])
        finally:server.shutdown();server.server_close();thread.join()

if __name__=='__main__':unittest.main()
