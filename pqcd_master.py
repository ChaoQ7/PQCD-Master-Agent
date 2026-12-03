#!/usr/bin/env python3
"""PQCD Master：可交互、可续接；AI A 计划/修改，AI B 用另一份提示词独立审查，复用当前插件五工具。"""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import sys
from agent_dialogue import BACKENDS, ENGINES, ROOT, Dialogue, Session, ToolBox
from calculation_pipeline import CalculationPipeline

HERE = ROOT

def system_prompt():
    """AI A：计划与修改提示词 + 计算规范。"""
    text = (HERE/'prompts/agent_plan.md').read_text(encoding='utf-8')
    text += '\n\n# 当前计算规范\n'+(HERE/'skills/pqcd-master/SKILL.md').read_text(encoding='utf-8')
    return text

def repair_prompt():
    path = HERE/'prompts/agent_repair.md'
    return path.read_text(encoding='utf-8') if path.is_file() else None

def load_env():
    from dotenv import load_dotenv
    load_dotenv(HERE/'.env',override=False)
    load_dotenv(HERE.parent/'demo_code/.env',override=False)

def model_settings(role='main'):
    """main -> AI A（计划/修改）；review -> AI B（独立审查，未单独配置时退回主模型）。"""
    prefix = 'OPENAI_REVIEW_' if role == 'review' else 'OPENAI_'
    def pick(name, default=None):
        return os.environ.get(prefix+name) or os.environ.get('OPENAI_'+name) or default
    return {'api_key': pick('API_KEY'), 'base_url': pick('BASE_URL') or None,
            'model': pick('MODEL', 'deepseek-chat')}

def model_identity(role='main'):
    settings = model_settings(role)
    return (settings['base_url'] or 'default')+' :: '+str(settings['model'])

def model_completion(role='main'):
    load_env()
    from openai import OpenAI
    settings = model_settings(role)
    client = OpenAI(api_key=settings['api_key'], base_url=settings['base_url'], timeout=120, max_retries=0)
    model = settings['model']
    def complete(messages, tools):
        response = client.chat.completions.create(model=model,messages=messages,tools=tools,parallel_tool_calls=False)
        value = response.choices[0].message
        result = dict(role='assistant',content=value.content)
        if value.tool_calls:
            result['tool_calls']=[dict(id=c.id,type='function',function=dict(name=c.function.name,arguments=c.function.arguments)) for c in value.tool_calls]
        reasoning = getattr(value,'reasoning_content',None)
        if reasoning is not None: result['reasoning_content']=reasoning
        return result
    return complete

def reviewer_completion():
    """AI B：另一份提示词 + 只含任务与草稿的干净上下文，不带起草对话。"""
    load_env()
    from openai import OpenAI
    settings = model_settings('review')
    client = OpenAI(api_key=settings['api_key'], base_url=settings['base_url'], timeout=120, max_retries=0)
    prompt = (HERE/'prompts/agent_review.md').read_text(encoding='utf-8')
    model = settings['model']
    def review(payload):
        response = client.chat.completions.create(model=model,
            messages=[dict(role='system',content=prompt),
                      dict(role='user',content=json.dumps(payload,ensure_ascii=False))])
        return response.choices[0].message.content or ''
    return review

def reviewer_factory():
    """只在第一次送审时建立审查客户端；主流程启动不受审查服务影响。"""
    cached={}
    def review(payload):
        if 'call' not in cached: cached['call']=reviewer_completion()
        return cached['call'](payload)
    return review

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('task',nargs='?',help='初始任务；省略时进入对话')
    parser.add_argument('--resume',type=Path,help='续接会话目录或 conversation.json')
    parser.add_argument('--data-dir',type=Path,default=Path(os.environ.get('PQCD_DATA_DIR') or Path.home()/'PQCD_Master_Data'))
    parser.add_argument('--max-rounds',type=int,default=200)
    parser.add_argument('--engine', choices=ENGINES, help='本次明确选择的代数引擎；交互模式省略时逐项询问')
    parser.add_argument('--algebra-backend', choices=BACKENDS, help='本次明确选择的 Dirac 模式；交互模式省略时逐项询问')
    args=parser.parse_args(argv)
    if not (3,10) <= sys.version_info[:2] < (3,15): parser.error('需要 Python 3.10–3.14')
    if not 1 <= args.max_rounds <= 2000: parser.error('--max-rounds 必须在 1–2000 之间')
    if args.resume and args.task: parser.error('--resume 不与新的初始任务混用')
    data=args.data_dir.expanduser().resolve()
    os.environ.update(PQCD_DATA_DIR=str(data),PQCD_RUNS_DIR=str(data/'runs'))
    session=Session.resume(args.resume) if args.resume else Session.create(data/'conversations')
    if args.resume:
        if session.state.get('data_dir'):
            data=Path(session.state['data_dir']);os.environ.update(PQCD_DATA_DIR=str(data),PQCD_RUNS_DIR=str(data/'runs'))
    session.state.pop('options',None)
    session.state.update(data_dir=str(data),execution_policy='complete_five_stage_calculation')
    for key in ('engine', 'algebra_backend'):
        value=getattr(args,key)
        if value is not None:session.state[key]=value
    prompt=system_prompt()
    if session.messages and session.messages[0]['role']=='system':session.messages[0]['content']=prompt
    else:session.messages.insert(0,dict(role='system',content=prompt))
    session.save()
    load_env()
    if str(os.environ.get('PQCD_REQUIRE_DISTINCT_REVIEW_MODEL') or '').lower() in {'1','true','yes','on'} \
            and model_identity('main')==model_identity('review'):
        print('AI A 与 AI B 必须使用不同的 base_url/model（PQCD_REQUIRE_DISTINCT_REVIEW_MODEL=1）。')
        return 2
    print(f'会话目录：{session.directory}\n计划模型（AI A）：{model_identity("main")}\n'
          f'审查模型（AI B）：{model_identity("review")}\n'
          f'代数引擎：{session.state.get("engine") or "待选择"}；Dirac 模式：{session.state.get("algebra_backend") or "待选择"}')
    tools=ToolBox(session,reviewer=reviewer_factory(),review_identity=model_identity('review'),
                  repair_prompt=repair_prompt())
    if args.resume and session.state.get('active_run') and session.state.get('pipeline_status') in {'running','interrupted'}:
        result=CalculationPipeline(tools.bridge,session,tools.emit).run(session.state['active_run'])
        return 0 if result['status']=='ok' else 2
    try: complete=model_completion()
    except Exception as exc:
        print(f'模型配置不可用（{type(exc).__name__}）。检查本项目 .env 和 requirements.txt；会话已保留。');return 2
    def configured_completion(messages,schemas):
        current={key:session.state.get(key) for key in ('engine','algebra_backend')}
        info='\n\n# 本会话已明确的计算设置\n'+json.dumps(current,ensure_ascii=False)+'\nnull 表示尚未选择；关联已有运行时沿用该运行设置。'
        request=[dict(m) for m in messages]
        request[0]['content']+=info
        return complete(request,schemas)
    dialogue=Dialogue(session,configured_completion,tools,max_rounds=args.max_rounds)
    dialogue.recover_interrupted()
    if not dialogue.answer_pending(): return 2
    if args.resume and session.messages[-1]['role'] in {'tool','user'}:
        if dialogue.turn()!='ready': return 2
    text=args.task
    while True:
        if text is None:
            try: text=input('你（/exit 退出，/status 查看运行）：').strip()
            except (EOFError,KeyboardInterrupt): session.save();return 0
        if text.lower() in {'/exit','/quit'}: session.save();return 0
        if text=='/status':
            for run in session.state['runs']: print(json.dumps(tools.call('pqcd_status',dict(run_id=run)),ensure_ascii=False,indent=2))
            text=None;continue
        if not text: text=None;continue
        if dialogue.turn(text)!='ready': return 2
        text=None

if __name__=='__main__': sys.exit(main())
