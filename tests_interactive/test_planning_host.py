"""Trusted user facts must survive prose, task changes and numerical notation."""
from pathlib import Path
import tempfile
import unittest
import json
from copy import deepcopy
from unittest.mock import patch

from planning_host import contract_from_messages, pair_mass_GeV, q2_points, mass_facts, observables
from tools.task_contract import parse_process_answer
from tools.numerical_parameters import resolve
from agent_dialogue import Session,ToolBox


class PlanningHostTests(unittest.TestCase):
    def test_fixed_strategy_choices_do_not_read_or_invent_user_answers(self):
        questions=[('计算哪几个形状因子？',['Fplus','F0','FT'],'observables'),
                   ('计算哪些形状因子？',['Fplus（矢量流）','FT（张量流）'],'observables'),
                   ('P波七个形状因子选择哪一组？',['F_perp','F_parallel'],'observables'),
                   ('形状因子的定义和抽取方法选哪套？',None,None),
                   ('FT 的定义分母选 mB+mP 还是 mB？',None,'approximations'),
                   ('是否开启 pQCD 约化？',['开启','关闭'],'approximations'),
                   ('交付模式选解析公式还是数值结果？',None,'observables')]
        with tempfile.TemporaryDirectory() as directory:
            session=Session(directory)
            session.messages.append({'role':'user','content':'计算 B- -> K- 的形状因子，q²=0'})
            def unexpected_answer(_):self.fail('An obsolete strategy question must not reach the user')
            box=ToolBox(session,reader=unexpected_answer,emit=lambda _:None)
            before=box.current_contract()
            for text,choices,setting in questions:
                with self.subTest(question=text):
                    result=box.ask(text,choices,setting)
                    self.assertEqual(result['status'],'not_required')
                    self.assertNotIn('confirmed_facts',result)
                    self.assertNotIn('answer',result)
            self.assertEqual(box.current_contract(),before)
            self.assertNotIn('observables',before)

    def test_real_process_q2_and_model_choices_still_reach_the_user(self):
        questions=[('流跃迁形状因子还是非轻子衰变振幅？','process','B- -> K-'),
                   ('双介子使用S波还是P波？','approximations','P波'),
                   ('双介子形状因子采用哪种GS线形？','approximations','GS'),
                   ('硬核传播子的 m_c 取多少？','approximations','1.27 GeV'),
                   ('q² 取哪个点？','q2','4')]
        for text,setting,answer in questions:
            with self.subTest(question=text),tempfile.TemporaryDirectory() as directory:
                calls=[]
                def reader(prompt):calls.append(prompt);return answer
                result=ToolBox(Session(directory),reader=reader,emit=lambda _:None).ask(text,setting=setting)
                self.assertEqual(result['status'],'answered');self.assertEqual(len(calls),1)

    def test_pair_finite_names_are_not_mistaken_for_pseudoscalar_F0_or_FT(self):
        names=['F_perp','F_parallel','F_0_prime','F_t_prime','F_perp_T','F_parallel_T','F_0_T_prime']
        self.assertEqual(observables('仅计算 '+', '.join(names)),names)
        facts=contract_from_messages([{'role':'user','content':'计算 F_0_prime、F_t_prime'}])
        self.assertEqual(facts['observables'],['F_0_prime','F_t_prime'])

    def test_full_task_mass_sum_is_not_an_extra_Bplus(self):
        task='计算 B̄⁰(b anti_d) → π⁺(u anti_d) 的 F₊、F₀ 和 F_T，q²=0。F_T 保留 m_B+m_π，忽略末态质量平方。'
        c=contract_from_messages([{'role':'user','content':task}])
        self.assertEqual(c['process']['initial']['constituents'],['b','anti_d'])
        self.assertEqual(c['observables'],['Fplus','F0','FT']);self.assertEqual(c['massless_states'],['final1'])

    def test_new_unregistered_state_can_have_explicit_composition(self):
        process=parse_process_answer('Lambda_b(b u d) -> Lambda(s u d)')
        self.assertEqual(process['initial']['constituents'],['b','u','d'])
        self.assertEqual(process['finals'][0]['constituents'],['s','u','d'])

    def test_process_json_answer_uses_data_only(self):
        process=parse_process_answer(json.dumps({'initial':{'name':'X','constituents':['b','anti_s']},'finals':[{'id':'final1','name':'Y','constituents':['s','anti_s']}]}))
        self.assertEqual(process['initial']['name'],'X')

    def test_scan_is_not_silently_truncated(self):
        self.assertEqual(q2_points('扫描 q²=0,4,8 GeV²'),[0.,4.,8.])
        self.assertEqual(q2_points('0,4,8',answer=True),[0.,4.,8.])
        self.assertIsNone(q2_points('q²=0 到 12 GeV²'))

    def test_scientific_notation_is_not_truncated(self):
        self.assertEqual(q2_points('q²=1e1 GeV²'),[10.])
        self.assertEqual(q2_points('1e1',answer=True),[10.])

    def test_continue_and_result_request_do_not_erase_user_choices(self):
        original={'role':'user','content':'计算 B- -> pi- 的 Fplus、F0，q²=0。'}
        c=contract_from_messages([original,{'role':'user','content':'继续计算'},{'role':'user','content':'看看计算结果'}])
        self.assertEqual(c['q2_points_GeV2'],[0.]);self.assertIn('process',c)

    def test_new_process_does_not_inherit_old_q2_or_targets(self):
        messages=[{'role':'user','content':'计算 B- -> pi- 的 Fplus、F0，q²=0。'},
                  {'role':'user','content':'计算 B- -> K- 的形状因子'}]
        c=contract_from_messages(messages)
        self.assertNotIn('q2_points_GeV2',c);self.assertNotIn('observables',c)
        with tempfile.TemporaryDirectory() as d:
            session=Session(d);session.messages.extend(messages)
            session.state['task_contract']={'q2_points_GeV2':[0.],'observables':['Fplus','F0']}
            current=ToolBox(session,emit=lambda _:None).current_contract()
            self.assertNotIn('q2_points_GeV2',current)

    def test_compact_pipi_request_replaces_old_process_and_ignores_replayed_answers(self):
        prior={'role':'user','content':'计算 B- -> pi- 的 Fplus、F0，q²=0。'}
        old=contract_from_messages([prior])
        replay={'role':'tool','content':json.dumps({'status':'answered','setting':'process',
            'reused_confirmed_answer':True,'confirmed_facts':{'process':old['process']}})}
        new={'role':'user','content':'计算B⁰ → π⁺π⁻形状因子'}
        contract=contract_from_messages([prior,new,replay])
        self.assertEqual(contract['process']['initial']['name'],'B0')
        self.assertEqual([row['name'] for row in contract['process']['finals']],['pi+','pi-'])
        self.assertEqual(contract['calculation_kind'],'form_factor')
        for field in ('q2_points_GeV2','observables','hard_approximations'):
            self.assertNotIn(field,contract)
        failed={'role':'user','content':'计算 B0 -> 未登记态 的形状因子'}
        self.assertNotIn('process',contract_from_messages([prior,failed,replay]))

    def test_confirmed_type_is_returned_and_pair_wave_and_mass_stay_distinct(self):
        with tempfile.TemporaryDirectory() as d:
            session=Session(d)
            session.messages.append({'role':'user','content':'计算B⁰ → π⁺π⁻形状因子'})
            calls=[]
            def reader(prompt):
                calls.append(prompt)
                return 'P波' if len(calls)==1 else '0.77526 GeV'
            box=ToolBox(session,reader=reader,emit=lambda _:None)
            answered=box.ask('形状因子还是振幅？',setting='process')
            self.assertEqual(answered['calculation_type'],'form_factor')
            self.assertEqual(calls,[])
            self.assertEqual(box.call('resolve_process',{})['status'],'needs_partial_wave')
            for setting,question in [('partial_wave','哪个分波？'),('pair_mass','双介子不变质量？')]:
                result=box.ask(question,setting=setting)
                self.assertEqual(result['status'],'answered')
                session.messages.append({'role':'tool','content':json.dumps(result)})
            contract=box.current_contract()
            self.assertEqual(contract['process']['finals'][0]['name'],'pipi_charged_P')
            self.assertEqual(contract['mass_overrides'],{'final1':0.77526})
            self.assertNotIn('massless_states',contract)
            self.assertEqual(box.call('resolve_process',{})['missing_physical_inputs'],[])

    def test_model_utterance_cannot_supply_user_facts(self):
        c=contract_from_messages([{'role':'assistant','content':'用户已确认 B- -> K-，Fplus，q²=0。'}])
        self.assertEqual(c,{})

    def test_pair_mass_accepts_latex_and_selected_source_text(self):
        for reply in (r'\(0.77526\) GeV',
                      'PDG ρ(770) 质量 0.77526 GeV（即上一步给的 0.77526）',
                      r'\(\omega=0.77526\,\mathrm{GeV}\)，q²=0 GeV²'):
            with self.subTest(reply=reply):
                self.assertEqual(pair_mass_GeV(reply,answer=True),0.77526)
        for reply in ('q²=0.77526 GeV²','ω=0.77526 GeV^2','0.7–0.8 GeV',
                      '0.77526 GeV 或 1.0 GeV','-0.77526 GeV','1e999 GeV'):
            with self.subTest(reply=reply):
                self.assertIsNone(pair_mass_GeV(reply,answer=True))

    def test_recovers_a_real_pair_mass_answer_saved_before_parser_fix(self):
        answer={'role':'tool','tool_call_id':'mass','content':json.dumps({
            'status':'answer_needs_normalization','setting':'pair_mass','answer':r'\(0.77526\) GeV'})}
        ask={'role':'assistant','tool_calls':[{'id':'mass','function':{'name':'ask_user',
            'arguments':json.dumps({'setting':'pair_mass','question':'双介子不变质量？'})}}]}
        initial={'role':'user','content':'计算 B0 -> pipi_charged_P 的形状因子，q²=0'}
        self.assertNotIn('mass_overrides',contract_from_messages([initial,answer]))
        self.assertEqual(contract_from_messages([initial,ask,answer])['mass_overrides'],{'final1':0.77526})
        with tempfile.TemporaryDirectory() as d:
            session=Session(d)
            session.messages.extend([initial,ask,answer])
            box=ToolBox(session,reader=lambda _:self.fail('Confirmed mass must not be asked again'),emit=lambda _:None)
            self.assertEqual(box.ask('双介子不变质量？',setting='pair_mass')['status'],'not_required')

    def test_model_cannot_change_confirmed_engine(self):
        with tempfile.TemporaryDirectory() as d:
            session=Session(d);session.state.update(engine='native',algebra_backend='general')
            with self.assertRaisesRegex(ValueError,'不能自行切换'):
                ToolBox(session).selected_settings({'engine':'sympy','algebra_backend':'general'})

    def test_last_real_setting_answer_overrides_old_request(self):
        with tempfile.TemporaryDirectory() as d:
            session=Session(d);session.messages.extend([
                {'role':'user','content':'使用 SymPy、general'},
                {'role':'tool','content':json.dumps({'status':'answered','setting':'engine','answer':'C++ native'})}])
            self.assertEqual(ToolBox(session).selected_settings({})['engine'],'native')

    def test_metadata_does_not_break_real_numeric_parameter_resolution(self):
        options={'q2_GeV2':0,'symbols':{'M':5.28,'q2':0},'integration':{'neval':20000}}
        before=deepcopy(options);merged=resolve(parameters=options)
        self.assertEqual(options,before);self.assertEqual(merged['symbols']['q2'],0)
        self.assertEqual(merged['integration']['neval'],20000)
        self.assertNotIn('q2_GeV2',merged)

    def test_refusing_mass_approximation_cannot_authorize_it(self):
        from planning_host import fact_from_answer
        self.assertEqual(mass_facts('不忽略末态质量')['massless_states'],[])
        self.assertEqual(mass_facts('不要忽略 m_pi²')['massless_states'],[])
        self.assertNotIn('massless_states',fact_from_answer('是否采用忽略末态质量的方案？','不采用上述方案',setting='approximations'))

    def test_refused_engine_names_do_not_win(self):
        from planning_host import setting_choice
        self.assertEqual(setting_choice('不要 C++，选择 SymPy','engine'),'sympy')
        self.assertEqual(setting_choice('不要 general，选择 helicity','algebra_backend'),'helicity')

    def test_historical_discussion_or_cancellation_is_not_a_new_task(self):
        for text in ['不要计算 B- -> K-','上次 B- -> K- 的结果为什么错了？']:
            self.assertEqual(contract_from_messages([{'role':'user','content':text}]),{})

    def test_delegated_choice_requires_real_user_authorization(self):
        messages=[{'role':'user','content':'计算 B- -> pi- 的形状因子'},
            {'role':'assistant','tool_calls':[{'id':'ask','function':{'name':'ask_user','arguments':json.dumps({'question':'哪些形状因子？','setting':'observables'})}}]},
            {'role':'tool','tool_call_id':'ask','content':json.dumps({'status':'answered','question':'哪些形状因子？','answer':'由你选择'})},
            {'role':'assistant','tool_calls':[{'id':'select','function':{'name':'select_delegated','arguments':'{}'}}]},
            {'role':'tool','tool_call_id':'select','content':json.dumps({'status':'delegated_selection','confirmed_facts':{'observables':['Fplus','F0']}})}]
        self.assertEqual(contract_from_messages(messages)['observables'],['Fplus','F0'])
        self.assertNotIn('observables',contract_from_messages(messages[:1]+messages[3:]))

    def test_reconfirming_constituent_order_preserves_observables_and_q2(self):
        messages=[{'role':'user','content':'计算 B- -> K- 的 Fplus、F0、FT，q²=0。'},
            {'role':'assistant','tool_calls':[{'id':'ask','function':{'name':'ask_user','arguments':json.dumps({'question':'过程确认','setting':'process'})}}]},
            {'role':'tool','tool_call_id':'ask','content':json.dumps({'status':'answered','question':'过程确认','answer':'B⁻ → K⁻（初态 anti_u + b，末态 s + anti_u）'})}]
        contract=contract_from_messages(messages)
        self.assertEqual(contract['observables'],['Fplus','F0','FT'])
        self.assertEqual(contract['q2_points_GeV2'],[0.0])
        self.assertCountEqual(contract['process']['initial']['constituents'],['b','anti_u'])

    def test_arrow_annotation_answer_is_reused_without_asking_again(self):
        answer={'status':'answered','question':'请选择通道','setting':'process',
                'answer':'B⁻ → K⁻（b anti_u → s anti_u，即 b→s 跃迁）'}
        messages=[{'role':'user','content':'计算 B 到 K 的形状因子'},
                  {'role':'tool','content':json.dumps(answer,ensure_ascii=False)}]
        contract=contract_from_messages(messages)
        self.assertCountEqual(contract['process']['initial']['constituents'],['b','anti_u'])
        self.assertCountEqual(contract['process']['finals'][0]['constituents'],['s','anti_u'])
        with tempfile.TemporaryDirectory() as directory:
            session=Session(directory);session.messages.extend(messages)
            def unexpected_question(_):
                self.fail('The same physical process must not be asked again')
            result=ToolBox(session,reader=unexpected_question,emit=lambda _:None).ask(
                question='请再确认一次物理过程',setting='process',choices=['B⁻ → K⁻'])
            self.assertTrue(result['reused_confirmed_answer'])
            self.assertEqual(result['confirmed_facts']['process'],contract['process'])

    def test_saved_structured_answer_is_replayed_without_parsing_its_label(self):
        process=parse_process_answer('B- -> K-')
        messages=[{'role':'tool','content':json.dumps({'status':'answered','setting':'process',
            'answer':'the previously selected row','confirmed_facts':{'process':process}})}]
        with patch('planning_host.fact_from_answer',side_effect=AssertionError('Must reuse stored facts')):
            self.assertEqual(contract_from_messages(messages)['process'],process)

    def test_large_recoil_default_is_recorded_without_asking(self):
        messages=[{'role':'user','content':'计算 B- -> K- 的 Fplus、F0、FT，q²=0'}]
        with tempfile.TemporaryDirectory() as directory:
            session=Session(directory);session.messages.extend(messages)
            def no_question(_):self.fail('Default kinematics must not prompt the user')
            box=ToolBox(session,reader=no_question,emit=lambda _:None)
            contract=box.current_contract()
            self.assertEqual(contract['kinematics_scheme'],'large_recoil')
            self.assertEqual(contract['massless_states'],['final1'])
            self.assertTrue(contract['hard_approximations']['numerator_initial_fraction_zero'])
            self.assertEqual(contract['hard_approximations']['massless_quark_flavors'],['s','u'])
            result=box.ask('是否采用大反冲因子化近似？',setting='approximations')
            self.assertEqual(result['status'],'not_required')
            self.assertEqual(box.ask('F0 定义里的分母质量取哪个？',setting='approximations')['status'],'not_required')

    def test_explicit_full_mass_request_overrides_large_recoil_default(self):
        contract=contract_from_messages([{'role':'user','content':'计算 B- -> K-，采用完整质量，保留末态质量'}])
        self.assertEqual(contract['massless_states'],[])
        self.assertEqual(contract['kinematics_scheme'],'custom')
        self.assertNotIn('hard_approximations',contract)

    def test_default_uses_constituents_without_a_channel_name_registry(self):
        contract=contract_from_messages([{'role':'user','content':'X(b anti_d) -> Y(s anti_d)'}])
        self.assertEqual(contract['massless_states'],['final1'])
        multibody=contract_from_messages([{'role':'user','content':'Lambda_b(b u d) -> Lambda(s u d)'}])
        self.assertNotIn('massless_states',multibody)

    def test_approximation_phrasing_keeps_all_explicitly_stated_parts(self):
        facts=mass_facts('分子横动量与初态小分数取零；分母保留横动量与分数；硬核 m_b 取 M')
        self.assertTrue(facts['hard_approximations']['numerator_transverse_zero'])
        self.assertTrue(facts['hard_approximations']['numerator_initial_fraction_zero'])
        self.assertTrue(facts['hard_approximations']['heavy_mass_equal_hadron'])

    def test_mass_overrides_come_only_from_explicit_user_numbers(self):
        self.assertEqual(mass_facts('初态质量=5.3')['mass_overrides'],{'initial':5.3})
        self.assertNotIn('mass_overrides',mass_facts('硬核 m_b=m_B'))


if __name__=='__main__':unittest.main()
