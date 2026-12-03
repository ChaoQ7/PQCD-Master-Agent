"""simplify_amplitudes 工具：读取原规划 YAML 和上游 Python 振幅，在原符号引擎内化简。"""
from __future__ import annotations
import json

from ..common import SANDBOX, _safe, output_path as resolve_output
from ..expressions import read_expression


def simplify_amplitudes(plan: str, amplitudes: str, output: str | None = None) -> str:
    generic_reduction = False
    try:
        source = _safe(amplitudes)
        plan_path = _safe(plan)
        if source.suffix != '.py' or plan_path.suffix not in ('.yaml', '.yml'):
            raise ValueError('Stage three requires planning YAML and amplitude Python')
        if output:
            target = resolve_output(output)
        else:
            target = (source.with_name(source.stem + (".simplified.py" if source.suffix == ".py" else ".simplified.json"))
                      if source.is_relative_to(SANDBOX)
                      else SANDBOX / f"{source.stem}.simplified.json")
            target = _safe(str(target))
            if not target.is_relative_to(SANDBOX):
                raise PermissionError("输出必须放在 PQCD_Master/runs 下")
    except Exception as exc:
        return json.dumps({"status": "error", "tool": "simplify_amplitudes",
                           "error": f"{type(exc).__name__}: {exc}"}, ensure_ascii=False)
    if not source.is_file():
        return json.dumps({"status": "error", "tool": "simplify_amplitudes",
                           "error": f"输入不存在：{source}"}, ensure_ascii=False)
    if target.exists():
        return json.dumps({"status": "error", "tool": "simplify_amplitudes",
                           "error": f"输出已存在，拒绝覆盖：{target}"}, ensure_ascii=False)
    try:
        from tools.python_artifact import load_artifact, read_stage_input
        read_stage_input(plan_path, source)
        payload, objects = load_artifact(source)
        element=payload.get('matrix_element')
        if payload.get('representation') == 'momentum_space_tensor_amplitudes':
            if objects is None:
                objects = {e['graph_id']: {'expression': e['expression']} for e in payload['amplitudes']}
            import yaml
            def progress(completed,total,graph,rows,row_count,component):
                path=source.with_name('simplify.progress.json')
                temporary=path.with_suffix('.tmp')
                temporary.write_text(json.dumps(dict(phase='lcda_combination_contraction',
                    completed_graphs=completed,total_graphs=total,current_graph=graph,
                    completed_components=rows,total_components=row_count,current_component=component))+'\n',encoding='utf-8')
                temporary.replace(path)
            from tools.shared_simplify import simplify_shared
            return json.dumps(simplify_shared(yaml.safe_load(plan_path.read_text(encoding='utf-8')),
                source, target, payload, objects, progress), ensure_ascii=False)
    except (OSError, ValueError, TypeError) as exc:
        return json.dumps({"status": "error", "tool": "simplify_amplitudes",
                           "error": f"无法读取或收缩振幅：{type(exc).__name__}: {exc}"},
                          ensure_ascii=False)
    entries = payload.get("amplitudes")
    if not isinstance(entries, list) or not entries:
        return json.dumps({"status": "error", "tool": "simplify_amplitudes",
                           "error": "amplitudes 列表为空或缺失"}, ensure_ascii=False)
    if objects is not None:
        from symbolic.engine_api import scalar as sp, NAME
        from symbolic.reporting.calculation_record import expression as record_expression
    else:
        import sympy as sp
    output_objects = {}
    simplified_entries = []
    errors = []
    for entry in entries:
        graph_id = entry.get("graph_id") if isinstance(entry, dict) else None
        expression = entry.get("expression") if isinstance(entry, dict) else None
        srepr = expression.get("srepr") if isinstance(expression, dict) else None
        component_sum = isinstance(expression, dict) and expression.get('representation')=='lcda_component_sum'
        if not component_sum and (not isinstance(srepr, str) or not srepr):
            errors.append({"graph_id": graph_id, "error": "缺少 expression.srepr"})
            continue
        try:
            value = objects[graph_id]['expression'] if objects is not None else read_expression(srepr).doit()
            separate = generic_reduction and bool(objects[graph_id].get('lcda_components'))
            if not separate:
                factor = sp.factor_terms if generic_reduction else sp.factor
                value = value.applyfunc(factor) if isinstance(value, sp.MatrixBase) else factor(value)
            entry_copy = dict(entry)
            if objects is not None:
                for key, part in objects[graph_id].get('lcda_components', {}).items():
                    coefficient = part['coefficient']
                    if not separate or NAME == 'sympy':
                        part['coefficient'] = coefficient.applyfunc(sp.factor_terms) if isinstance(coefficient, sp.MatrixBase) else sp.factor_terms(coefficient)
                        part['open_spinor_coefficients'] = {name: matrix.applyfunc(sp.factor_terms)
                            for name, matrix in part['open_spinor_coefficients'].items()}
                    coefficient = part['coefficient']
                    entry_copy['lcda_decomposition']['components'][key]['zero'] = (
                        all(x == 0 for x in coefficient) if isinstance(coefficient, sp.MatrixBase) else coefficient == 0)
                if separate:
                    # Simplify each stored CQ row. The total is derived from
                    # these rows and is never factored and split again.
                    parts=objects[graph_id]['lcda_components']
                    zero=sp.zeros(*value.shape) if isinstance(value,sp.MatrixBase) else sp.S.Zero
                    value=sum((p['distribution_product']*p['coefficient'] for p in parts.values()),zero)
                    chains=objects[graph_id].get('open_spinor_coefficients',{})
                    for name,matrix in list(chains.items()):
                        chains[name]=sum((p['distribution_product']*p['open_spinor_coefficients'][name]
                                          for p in parts.values()),sp.zeros(*matrix.shape))
                        entry_copy['open_spinor_chains'][name]['coefficient']=dict(
                            representation='lcda_component_sum',component_ids=list(parts),open_chain=name)
            entry_copy["changed"] = True if separate else sp.srepr(value) != srepr
            entry_copy["simplified"] = dict(representation='lcda_component_sum',component_ids=list(parts)) if separate else record_expression(value) if objects is not None else {
                "srepr": sp.srepr(value), "plain": str(value), "latex": sp.latex(value)}
            entry_copy["expression"] = entry_copy["simplified"]
            simplified_entries.append(entry_copy)
            if objects is not None:
                output_objects[graph_id] = dict(objects[graph_id], expression=value)
        except Exception as exc:
            errors.append({"graph_id": graph_id,
                           "error": f"{type(exc).__name__}: {exc}"})
    if not simplified_entries:
        return json.dumps({"status": "error", "tool": "simplify_amplitudes",
                           "errors": errors}, ensure_ascii=False)
    result_payload = {
        "status": "simplified",
        "representation": payload.get("representation", "momentum_space_amplitudes"),
        "source": str(source),
        "input_hashes": payload.get("input_hashes", {}),
        "algebra_backend": payload.get("algebra_backend", "general"),
        "algebra_simplified": True,
        "matrix_element": element,
        "hard_tensor_reuse": payload.get('hard_tensor_reuse'),
        "amplitudes": simplified_entries,
    }
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.suffix == '.py':
        from tools.python_artifact import write_simplified_artifact
        write_simplified_artifact(target, result_payload, output_objects)
    else:
        target.write_text(json.dumps(result_payload, ensure_ascii=False, indent=2), encoding="utf-8")
    try:
        from tools.stage_note import write_simplified_note
        note = write_simplified_note(result_payload, output_objects, target)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return json.dumps({'status': 'error', 'tool': 'simplify_amplitudes',
            'output': str(target), 'error': 'Cannot generate stage-three TeX: '+str(exc)}, ensure_ascii=False)
    record = {"status": "partial" if errors else "ok",
              "tool": "simplify_amplitudes", "output": str(target),
              "artifacts": {"simplified": str(target), "note_tex": note['note_tex'],
                            "simplified_note_tex": note['note_tex']},
              "n_amplitudes": len(simplified_entries),
              "n_changed": sum(1 for item in simplified_entries if item["changed"]),
              "graph_ids": [item["graph_id"] for item in simplified_entries],
              "hard_tensor_reuse": payload.get('hard_tensor_reuse'),
              "errors": errors}
    return json.dumps(record, ensure_ascii=False)
