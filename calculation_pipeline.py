"""Single complete calculation flow, with durable results after every stage."""
from __future__ import annotations

import json
from math import hypot
from pathlib import Path

from workflow import STAGES, normalize_record

LABELS = {
    'X-diagram': '生成费曼图',
    'X-amplitude': '构造振幅',
    'X-simplify': '化简振幅',
    'X-resummation': '组装 Fourier、Sudakov 和卷积',
    'X-numerical': '数值积分',
}


class CalculationPipeline:
    def __init__(self, bridge, session, emit=print):
        self.bridge, self.session, self.emit = bridge, session, emit

    def _write(self, path, value):
        temporary = path.with_suffix(path.suffix + '.tmp')
        temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n', encoding='utf-8')
        temporary.replace(path)

    @staticmethod
    def _moduli(observables):
        return {name: {'modulus': hypot(value['real'], value.get('imag', 0.0))}
                for name, value in observables.items()}

    @staticmethod
    def _table(observables, *, modulus=False):
        if modulus:
            rows = ['| 形状因子 | 绝对值 |', '|---|---:|']
            rows.extend(f"| {name} | {value['modulus']:.6g} |" for name, value in observables.items())
            return '\n'.join(rows)
        lines = ['| 观测量 | 实部 | 统计误差 | 虚部 |', '|---|---|---|---|']
        for name, value in (observables or {}).items():
            real = float(value.get('real', 0.0))
            error = float(value.get('real_error', 0.0))
            imag = float(value.get('imag', 0.0))
            imag_text = '0' if abs(imag) < 1e-12 else format(imag, '.3g')
            lines.append('| ' + str(name) + ' | ' + format(real, '.6g') + ' | ' + format(error, '.3g') + ' | ' + imag_text + ' |')
        return '\n'.join(lines)

    def show_saved_moduli(self, run_id):
        path = self.bridge.run_directory(run_id)/'exec/numeric.json'
        numeric = json.loads(path.read_text(encoding='utf-8'))
        self.emit(self._table(self._moduli(numeric['observables']), modulus=True))

    def _publish(self, directory, status, index, stage, *, existing=False):
        record = normalize_record(json.loads((directory/'execution.json').read_text(encoding='utf-8')))
        entry = next((e for e in reversed(record.get('stages', [])) if e['stage']==stage), None)
        if entry is None:
            raise ValueError('计算工具未保存本步结果：'+stage)
        path = directory/'results'/f'{index:02d}_{stage}.json'
        result = {'step': index, 'stage': stage, 'label': LABELS[stage],
                  'run_id': directory.name, 'status': entry['status'],
                  'result': entry, 'artifacts': dict(status.get('artifacts', {}))}
        self._write(path, result)
        detail = []
        if entry['status']=='ok':
            if 'graph_count' in entry: detail.append(str(entry['graph_count'])+' 张图')
            if 'n_amplitudes' in entry: detail.append(str(entry['n_amplitudes'])+' 个振幅')
        state_text = '已保存，继续使用' if existing else ('完成' if entry['status']=='ok' else '失败')
        self.emit(f'[{index}/5] {LABELS[stage]}：'+state_text+(('（'+'，'.join(detail)+'）') if detail else ''))
        return str(path)

    def run(self, run_id):
        directory = self.bridge.run_directory(run_id)
        output = directory/'results';output.mkdir(exist_ok=True)
        state = self.session.state
        if run_id not in state['runs']: state['runs'].append(run_id)
        state.update(active_run=run_id, pipeline_status='running')
        self.session.save()
        report = {'run_id': run_id, 'status': 'running', 'steps': [], 'result_directory': str(output)}
        report_path = output/'calculation.json'
        current_stage = None
        try:
            status = self.bridge.status(run_id)
            if tuple(status.get('required_stages', [])) != tuple(STAGES):
                raise ValueError('此旧计划没有完整五步，请以完整数值目标重新提交计划；不会改写旧输入。')
            for index, stage in enumerate(STAGES, 1):
                current_stage = stage
                already = any(e['stage']==stage and e['status']=='ok' for e in status.get('stages', []))
                if not already:
                    self.emit(f'[{index}/5] 正在{LABELS[stage]}……')
                    status = self.bridge.step(run_id, stage)
                success = any(e['stage']==stage and e['status']=='ok' for e in status.get('stages', []))
                if success:
                    path = self._publish(directory, status, index, stage, existing=already)
                    report['steps'].append({'stage': stage, 'status': 'ok', 'result': path})
                    self._write(report_path, report)
                else:
                    try:
                        path = self._publish(directory, status, index, stage)
                    except ValueError:
                        path = None
                    report['steps'].append({'stage': stage, 'status': 'error', 'result': path})
                    raise RuntimeError(status.get('error') or '计算步骤未成功保存：'+stage)
            numeric_path = directory/'exec/numeric.json'
            if status.get('integration_performed') is not True or not numeric_path.is_file():
                raise RuntimeError('第五步未交付实际数值积分结果，不能标记计算完成。')
            numeric = json.loads(numeric_path.read_text(encoding='utf-8'))
            if numeric.get('status') not in {'ok', 'evaluated'} or not numeric.get('observables'):
                raise RuntimeError('数值结果无有效物理量，不能标记计算完成。')
            json.dumps(numeric['observables'], allow_nan=False)
            from planning_host import contract_from_messages
            display = contract_from_messages(self.session.messages, include_result_format=True)
            modulus = display.get('result_format') == 'modulus'
            observables = self._moduli(numeric['observables']) if modulus else numeric['observables']
            report.update(status='ok', observables=observables, numerical_result=str(numeric_path),
                          artifacts=dict(status.get('artifacts', {})),
                          error_meaning='误差为积分统计误差，不包括模型参数和理论截断误差。')
            self.emit('\n五步计算完成（'+directory.name+'）。数值结果：')
            self.emit(self._table(observables, modulus=modulus))
            if modulus:
                report['result_format'] = 'modulus'
            else:
                self.emit(report['error_meaning'])
            self.emit('结果文件：'+str(numeric_path))
            state['pipeline_status'] = 'complete'
        except (KeyboardInterrupt, EOFError):
            report.update(status='interrupted', stopped_at=current_stage,
                          error='计算已中断，成功步骤已保留；续接时从未完成步骤继续。')
            state['pipeline_status'] = 'interrupted'
            self.emit(report['error'])
        except Exception as exc:
            report.update(status='error', stopped_at=current_stage, error=str(exc))
            state['pipeline_status'] = 'error'
            self.emit('计算停止：'+str(exc))
        self._write(report_path, report)
        state['pipeline_report'] = str(report_path)
        self.session.save()
        self.emit('完整结果记录：'+str(report_path))
        return report
