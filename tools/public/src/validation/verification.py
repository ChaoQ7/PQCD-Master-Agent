from __future__ import annotations

from utils.contracts import schema_errors
from utils.revisions import fingerprint


class VerificationRunner:
    """VERIFY dispatches fixed checks; preserves requests and actual execution evidence."""

    def __init__(self, registry: dict, schema: dict, executor):
        self.registry, self.schema, self.executor = registry['checks'], schema, executor

    def defaults(self):
        return [{'id': 'default_' + name, 'kind': name, 'targets': [],
                 'reason': rule['description']}
                for name, rule in self.registry.items() if rule['required']]

    def run(self, requests: list, artifacts: dict, spec: dict, context: dict,
            previous: dict | None = None) -> dict:
        results = list(previous.get('results', [])) if previous else []
        for request in requests:
            errors = schema_errors(request, self.schema)
            if errors:
                raise ValueError('无效验证请求：' + '; '.join(errors))
            kind = request['kind']
            if kind not in self.registry:
                raise ValueError(f'未知验证类型：{kind}')
            graph_ids = {g['id'] for g in spec['graphs']}
            if not set(request['targets']) <= graph_ids:
                raise ValueError('验证请求引用了不存在的图')
            request_key = fingerprint({'kind': kind, 'targets': sorted(request['targets'])})
            cached = next((r for r in results if r['request_key'] == request_key), None)
            if cached is not None:
                # Same immutable inputs/check implementation cannot create new evidence
                # just because a model asks the same question again.
                continue
            if kind == 'artifact_integrity':
                passed = all(a.get('context') == context for a in artifacts.values())
                result = {'status': 'pass' if passed else 'fail', 'executed': True,
                          'evidence': [{'contexts_match': passed}], 'executor': 'python'}
            elif kind == 'graph_coverage':
                selected = set(request['targets']) or graph_ids
                stage_fields = {'build': 'graphs', 'amplitude': 'amplitudes',
                                'algebra': 'coefficients', 'fourier': 'kernels', 'assembly': 'terms'}
                coverage = {stage: {item['graph_id'] for item in artifacts[stage].get(field, [])}
                            for stage, field in stage_fields.items()}
                missing_by_stage = {stage: sorted(selected - ids) for stage, ids in coverage.items()}
                missing = sorted(set().union(*(set(ids) for ids in missing_by_stage.values())))
                extra = sorted(set().union(*coverage.values()) - graph_ids)
                result = {'status': 'pass' if not missing and not extra else 'fail', 'executed': True,
                          'evidence': [{'missing_graphs': missing, 'missing_by_stage': missing_by_stage,
                                        'unknown_graphs': extra}], 'executor': 'python'}
            else:
                result = self.executor.verify(request, artifacts, context)
                if result.get('context') != context:
                    raise ValueError('独立验证结果没有绑定当前版本')
                if result.get('status') == 'pass' and (result.get('executed') is not True or not result.get('evidence')):
                    raise ValueError('独立验证宣称通过，但没有实际执行证据')
            result.update({'request': request, 'request_key': request_key,
                           'context': context, 'kind': kind, 'targets': request['targets']})
            results.append(result)
        mandatory = {name for name, item in self.registry.items() if item['required']}
        fulfilled = {r['kind'] for r in results if not r['targets'] and r['executed'] and r['status'] == 'pass'}
        failures = [r for r in results if r['status'] == 'fail']
        pending = [r for r in results if not r['executed'] or r['status'] not in {'pass', 'fail'}]
        return {'status': 'fail' if failures else ('pass' if mandatory <= fulfilled and not pending else 'incomplete'),
                'context': context, 'results': results, 'required_missing': sorted(mandatory - fulfilled),
                'note': 'AI B cannot override failed, unavailable or unexecuted mandatory checks.'}
