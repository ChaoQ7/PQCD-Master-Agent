"""Data-only adapter between Codex/MCP and the existing fixed computation tools."""
from __future__ import annotations

from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import uuid

import yaml

PLUGIN = Path(__file__).resolve().parent
if str(PLUGIN) not in sys.path:
    sys.path.insert(0, str(PLUGIN))
from tools.feynman_rules import get_rules
from workflow import STAGES, normalize_record, stage_mapping
from tools.platform_support import compiler_command
RUNTIME = PLUGIN


def data_root():
    return Path(os.environ.get("PQCD_DATA_DIR", str(Path.home() / "PQCD_Master_Data"))).expanduser().resolve()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def calculation_environment():
    """Reuse configured plugin computation Python independently of model SDK Python."""
    path = data_root() / 'config.json'
    settings = read_json(path) if path.is_file() else {}
    interpreter = os.environ.get('PQCD_PYTHON') or settings.get('python') or sys.executable
    if not Path(interpreter).is_file():
        raise ValueError('配置的计算 Python 不存在，请修复 PQCD_DATA_DIR/config.json 或 PQCD_PYTHON。')
    environment = os.environ.copy()
    environment.update(settings.get('runtime_env') or {})
    environment['PATH'] = os.pathsep.join(dict.fromkeys([str(Path(interpreter).parent),
        *settings.get('path_entries', []), *environment.get('PATH', '').split(os.pathsep)]))
    environment.update(PQCD_DATA_DIR=str(data_root()), PYTHONDONTWRITEBYTECODE='1', PYTHONUTF8='1')
    for name in list(environment):
        if name.startswith(('OPENAI_', 'DEEPSEEK_', 'ANTHROPIC_')):environment.pop(name,None)
    return interpreter, environment


def doctor():
    interpreter, environment = calculation_environment()
    if os.path.normcase(os.path.abspath(interpreter)) != os.path.normcase(os.path.abspath(sys.executable)):
        completed = subprocess.run([interpreter, '-B', str(PLUGIN/'server.py'), '--doctor'], env=environment,
            stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=60)
        if not completed.stdout.strip():
            raise ValueError('配置的计算环境检查未返回结果：' + completed.stderr[-1000:])
        return json.loads(completed.stdout)
    modules = ("mcp", "yaml", "sympy", "symengine", "flint", "numpy", "scipy", "vegas", "gvar")
    missing = [name for name in modules if importlib.util.find_spec(name) is None]
    formatter = Path(sys.executable).parent / ("clang-format.exe" if os.name == "nt" else "clang-format")
    binaries = {"c++": shutil.which(compiler_command()[0]), "pkg-config": shutil.which("pkg-config"),
                "clang-format": str(formatter) if formatter.is_file() else shutil.which("clang-format")}
    errors = ["缺少 Python 包：" + ", ".join(missing)] if missing else []
    if not (3, 10) <= sys.version_info[:2] < (3, 15):
        errors.append("需要 Python 3.10–3.14")
    for name, binary in binaries.items():
        if not binary:
            errors.append("缺少系统工具：" + name)
    if binaries["pkg-config"]:
        check = subprocess.run([binaries["pkg-config"], "--modversion", "gsl"], capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=20)
        gsl = check.stdout.strip()
        if check.returncode:
            errors.append("未找到 GSL；macOS 可安装 brew install gsl pkg-config")
    else:
        gsl = None
    if binaries["clang-format"]:
        check = subprocess.run([binaries["clang-format"], "--version"], capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=20)
        if check.returncode or not re.search(r"\b21\.1\.8\b", check.stdout):
            errors.append("需要 clang-format 21.1.8")
    data = data_root()
    data.mkdir(parents=True, exist_ok=True)
    try:
        probe = data / (".write-check-" + uuid.uuid4().hex)
        probe.write_bytes(b"")
        probe.unlink()
    except OSError as exc:
        errors.append("数据目录不可写：" + str(exc))
    return {"status": "error" if errors else "ok", "python": sys.executable,
            "python_version": sys.version.split()[0], "tools": binaries, "gsl_version": gsl,
            "data_dir": str(data), "runs_dir": str(data / "runs"), "errors": errors,
            "planning": "standalone_agent", "requires_model_api_key": False}


def context(states=None, two_meson=False):
    library = Path(os.environ.get("PQCD_LCDA_LIBRARY", str(RUNTIME / "library/lcda"))).expanduser().resolve()
    projectors = []
    numerical = []
    from tools.lcda_context import PROJECTOR_FILES
    for name in PROJECTOR_FILES:
        projectors.extend(read_json(library / name))
    for path in sorted(library.glob("NLCDA_*.cq")):
        numerical.extend(read_json(path))
    mixing = read_json(library / "FLAVOR_MIXING.cq")
    catalog = [{"name": entry["name"], "state": entry.get("state"), "type": entry.get("type"),
                "twists": [key for key in entry if key.startswith("twist-")],
                "numerical_model_available": any(n["name"] == entry["name"] for n in numerical),
                "selectable_for_new_plans": entry.get('field_convention',{}).get('selection_status') != 'legacy_generic',
                "physical_state": entry.get('field_convention',{}).get('physical_state')} for entry in projectors]
    requested = set(states or [])
    known = {entry["name"] for entry in projectors} | set(mixing["physical_states"])
    unknown = requested - known
    if unknown:
        raise ValueError("库中没有这些名称：" + ", ".join(sorted(unknown)))
    selected_names = set(requested)
    for name in requested & set(mixing["physical_states"]):
        # Include all flavor-basis candidates; Codex must choose by current/spectator.
        selected_names.update(mixing["basis_states"])
    configs = RUNTIME / "resources/configs"
    result = {"status": "ok", "planning": "standalone_agent", "catalog": catalog,
              "flavor_mixing": mixing,
              "plan_template": (RUNTIME / "plan_template.yaml").read_text(encoding="utf-8"),
              "strategy_template": (RUNTIME / "strategy_template.yaml").read_text(encoding="utf-8"),
              "interface_rules": (PLUGIN / "skills/pqcd-master/references/planner-tool-interface.md").read_text(encoding="utf-8"),
              "matrix_element_rules": (PLUGIN / "skills/pqcd-master/references/matrix-element-decomposition.md").read_text(encoding="utf-8"),
              "selected_projectors": [e for e in projectors if e["name"] in selected_names],
              "selected_numerical_models": [e for e in numerical if e["name"] in selected_names],
              "feynman_rules": get_rules(),
              "configs": {name.removesuffix(".json"): read_json(configs / name) for name in (
                  "backend_capabilities.json", "sudakov_source.json", "numerical_defaults.json", "numerical_inputs.json")},
              "default_engine": None, "default_algebra_backend": None,
              "computation_options": {
                  "engine": {"native": "C++ algebra engine (SymEngine/FLINT)", "sympy": "SymPy algebra engine"},
                  "algebra_backend": {"general": "Symbolic Clifford algebra", "helicity": "Explicit four-dimensional Dirac matrices"},
                  "selection": "Ask for missing engine (native/sympy) and Dirac mode (general/helicity) choices one question per turn; reuse explicit current-session choices only. Pass both explicitly for new calculations and inherit frozen choices for existing runs. Do not treat examples or API defaults as user choices."},
              "data_dir": str(data_root())}
    result['kaon_charge_state_rules'] = (library / 'KAON_CHARGE_STATES.md').read_text(encoding='utf-8')
    hdir=RUNTIME / 'library/hamiltonian'
    result['hamiltonian_catalog'] = read_json(hdir / 'Hamiltonian_catalog.txt')
    result['operator_names'] = [o['name'] for f in ('Hamiltonian.txt','Hamiltonian_hc.txt') for o in read_json(hdir/f)]
    result['tool_interface'] = (PLUGIN / 'skills/pqcd-master/references/tool-interfaces.md').read_text(encoding='utf-8')
    result['algebra_interface'] = (PLUGIN / 'skills/pqcd-master/references/algebra-interface.md').read_text(encoding='utf-8')
    if two_meson:
        result["s_wave_form_factors"] = read_json(library / "TWO_MESON_FORM_FACTORS_S.cq")
        result["s_wave_conventions"] = read_json(library / "S_WAVE_CONVENTIONS.cq")
        result["s_wave_charge_channels"] = read_json(library / "PAIR_CHARGE_CHANNELS_S.cq")
        result["s_wave_rules"] = (library / "S_WAVE_LCDA.md").read_text(encoding="utf-8")
        result["two_meson_rules"] = (PLUGIN / "skills/pqcd-master/references/two-meson-interface.md").read_text(encoding="utf-8")
    return result


def parse_plan(text, strategy_text, analytic_only):
    """Parse once, then apply the same structure contract used by both hosts."""
    if len(text) + len(strategy_text) > 1024 * 1024:
        raise ValueError("计划和策略超过 1 MiB")
    plan = yaml.safe_load(text)
    strategy = yaml.safe_load(strategy_text)
    from tools.plan_schema import validate_schema
    from tools.strategy import validate_strategy, decomposed
    from tools.matrix_element import declaration
    validate_schema(plan, strategy)
    strategy = validate_strategy(strategy)
    declaration(plan)
    selected = decomposed(strategy)
    items = plan['output']['items']
    if 'coefficients' in items and not selected:
        raise ValueError("请求分解系数必须填写策略定义和抽取方法")
    if selected and 'coefficients' not in items:
        raise ValueError("已填写分解策略，请在 output.items 中明确请求 coefficients")
    if items == ['diagrams'] and selected:
        raise ValueError("只画图时策略两项均应为 null")
    if 'diagrams' in items and items != ['diagrams']:
        raise ValueError("diagrams 仅用于只画图；完整计算使用 amplitude 等既有输出项")
    if analytic_only:
        items = [item for item in items if item != 'numerical_result']
        if not items:
            raise ValueError("只做解析时必须指定 amplitude、coefficients 或 convolution_formula")
        plan['output']['items'] = items
    return plan, strategy


def run_directory(run_id):
    if not re.fullmatch(r"run_[0-9]{8}_[0-9]{6}_[a-f0-9]{12}", run_id):
        raise ValueError("无效 run_id；请使用 pqcd_prepare 返回的值")
    root = (data_root() / "runs").resolve()
    path = (root / run_id).resolve()
    if path.parent != root or not path.is_dir():
        raise ValueError("运行目录不存在或越界")
    return path


@contextmanager
def run_lock(directory):
    path = directory / ".running.lock"
    try:
        handle = path.open("x", encoding="utf-8")
    except FileExistsError as exc:
        raise ValueError("这个运行已有工具在执行；请等待当前步骤完成") from exc
    try:
        with handle:
            handle.write(str(os.getpid()))
        yield
    finally:
        path.unlink(missing_ok=True)


def worker(action, directory, engine, timeout=3550):
    interpreter, environment = calculation_environment()
    environment.update(PQCD_RUNS_DIR=str(data_root() / "runs"), PQCD_DATA_DIR=str(data_root()),
                       PQCD_LCDA_LIBRARY=environment.get("PQCD_LCDA_LIBRARY", str(RUNTIME / "library/lcda")),
                       CPQCD_SYMBOL_ENGINE=engine, PYTHONDONTWRITEBYTECODE="1", PQCD_TIMEOUT=str(min(3500, max(1, timeout-5))))
    for name in list(environment):
        if name.startswith(('OPENAI_', 'DEEPSEEK_', 'ANTHROPIC_')):environment.pop(name,None)
    logs = directory / "logs"
    logs.mkdir(exist_ok=True)
    log = logs / (action + ".log")
    try:
        completed = subprocess.run([interpreter, "-B", str(PLUGIN / "scripts/worker.py"), action, str(directory)],
                                   env=environment, capture_output=True, text=True, timeout=timeout, stdin=subprocess.DEVNULL)
        log.write_text(completed.stdout + "\n" + completed.stderr, encoding="utf-8")
        lines = completed.stdout.strip().splitlines()
        value = json.loads(lines[-1]) if lines else {"status": "error", "error": "计算子进程没有返回结果"}
        if completed.returncode:
            value.update(status="error")
            value.setdefault("error", completed.stderr.strip()[-2000:] or "子进程执行失败")
    except subprocess.TimeoutExpired:
        log.write_text(f"工具执行超过 {timeout} 秒。\n", encoding="utf-8")
        value = {"status": "error", "error": "工具执行超时"}
    except (OSError, ValueError) as exc:
        value = {"status": "error", "error": str(exc)}
        log.write_text(str(exc), encoding="utf-8")
    value["log"] = str(log)
    return value


def validate(plan_yaml, strategy_yaml, task_contract=None, engine="native", algebra_backend="general"):
    """Run the same deterministic gate as preparation without creating a run."""
    if engine not in ("native", "sympy") or algebra_backend not in ("general", "helicity"):
        raise ValueError("Explicit engine and algebra_backend must be valid calculation choices")
    try:
        plan, strategy = parse_plan(plan_yaml, strategy_yaml, analytic_only=False)
    except (ValueError, TypeError, KeyError) as error:
        return {"version":"pqcd.planning-validation.v1", "status":"fail", "counts":{"fail":1},
                "checks":[{"kind":"plan.schema", "status":"fail", "location":"plan/strategy", "detail":str(error)}]}
    import tempfile
    with tempfile.TemporaryDirectory(prefix='pqcd_validation_') as temporary:
        directory=Path(temporary)
        (directory/'plan.yaml').write_text(yaml.safe_dump(plan,allow_unicode=True,sort_keys=False),encoding='utf-8')
        (directory/'strategy.yaml').write_text(yaml.safe_dump(strategy,allow_unicode=True,sort_keys=False),encoding='utf-8')
        if task_contract is not None:write_json(directory/'task_contract.json',task_contract)
        write_json(directory/'execution.json',dict(engine=engine,algebra_backend=algebra_backend))
        result=worker('validate',directory,engine,timeout=120)
        if result.get('planning_validation') is not None:return result['planning_validation']
        return {"version":"pqcd.planning-validation.v1", "status":"fail", "counts":{"fail":1},
                "checks":[{"kind":"validation.runtime", "status":"fail", "location":"validation", "detail":result.get('error','Validation worker failed')}]}


def prepare(plan_yaml, strategy_yaml, engine="native", analytic_only=False, algebra_backend="helicity", task_contract=None):
    if engine not in ("native", "sympy"):
        raise ValueError("engine 只能为 native（C++解析）或 sympy（Python解析）")
    if algebra_backend not in ("general", "helicity"):
        raise ValueError("algebra_backend 只能为 general 或 helicity")
    plan, strategy = parse_plan(plan_yaml, strategy_yaml, analytic_only)
    directory = data_root() / "runs" / ("run_" + datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S_") + uuid.uuid4().hex[:12])
    directory.mkdir(parents=True)
    (directory / "plan.yaml").write_text(yaml.safe_dump(plan, allow_unicode=True, sort_keys=False), encoding="utf-8")
    (directory / "strategy.yaml").write_text(yaml.safe_dump(strategy, allow_unicode=True, sort_keys=False), encoding="utf-8")
    if task_contract is not None:write_json(directory/'task_contract.json',task_contract)
    items = plan["output"]["items"]
    count = 1 if items == ["diagrams"] else 5 if set(items) & {'numerical_program','numerical_result'} else 4 if (set(items) & {'coefficients','convolution_formula'}) else 3
    from tools.matrix_element import declaration
    record = {"status": "preparing", "run_id": directory.name, "engine": engine,
              "algebra_backend": algebra_backend, "planning": "standalone_agent",
              "analytic_only": analytic_only, "required_stages": list(STAGES[:count]), "stages": [],
              "matrix_element": declaration(plan),
              "artifacts": {"plan": str(directory / "plan.yaml"), "strategy": str(directory / "strategy.yaml")},
              "physical_validation": "requires_review"}
    write_json(directory / "execution.json", record)
    with run_lock(directory):
        result = worker("prepare", directory, engine)
        record["preparation"] = result
        record["planning_validation"] = result.get("planning_validation")
        record["status"] = "prepared" if result.get("status") == "ok" else "error"
        if record["status"] == "prepared":
            frozen = result.get("frozen_files", ["plan.yaml", "strategy.yaml", "input.yaml", "selected.lcda.cq", "selected.nlcda.cq"])
            record["input_hashes"] = {name: digest(directory / name) for name in frozen}
            record["capabilities"] = result.get("capabilities", {name: True for name in STAGES})
            record['capability_reasons']=result.get('capability_reasons',{})
            record["artifacts"]["input"] = str(directory / "input.yaml")
        write_json(directory / "execution.json", record)
    return status(directory.name)


def run_capabilities(record):
    # Tool availability must not be inferred from an external-state category.
    # Concrete operation requirements are checked by the consuming stage.
    return {name:True for name in STAGES}


def status(run_id):
    directory = run_directory(run_id)
    record = normalize_record(read_json(directory / "execution.json"))
    result = {key: record[key] for key in ("status", "run_id", "engine", "required_stages", "artifacts")}
    result["algebra_backend"] = record.get("algebra_backend", "general")
    if record.get("planning_validation") is not None:result["planning_validation"]=record["planning_validation"]
    if record.get('matrix_element'): result['matrix_element']=record['matrix_element']
    result['capability_policy']='operation-driven; tool availability does not certify a future expression'
    result["stages"] = [{"stage": entry["stage"], "status": entry["status"]} for entry in record["stages"]]
    result["capabilities"] = run_capabilities(record)
    result["next_stage"] = next((n for n in record['required_stages'] if n not in {e['stage'] for e in record['stages'] if e['status']=='ok'}), None)
    if record.get('preparation', {}).get('interaction_path'):
        result['artifacts']['interaction'] = record['preparation']['interaction_path']
    for entry in record['stages']:
        if entry['stage'] == 'X-diagram' and entry['status'] == 'ok':
            for key in ('graph_count', 'enumeration', 'qualification', 'amplitude_compatible', 'image_pages'):
                if key in entry: result[key] = entry[key]
        if entry['stage'] == 'X-numerical' and entry['status'] == 'ok':
            for key in ('operation', 'integration_performed', 'compiled'):
                if key in entry: result[key] = entry[key]
    result["execution_log"] = str(directory / "execution.json")
    if record["status"] == "error":
        failure = record["stages"][-1] if record["stages"] else record.get("preparation", {})
        result["error"] = failure.get("error") or failure.get("stderr") or "请查看运行日志"
        result["failure_log"] = failure.get("log")
    numeric = directory / "exec/numeric.json"
    if record["status"] == "ok" and numeric.is_file():
        values = read_json(numeric)
        result["numeric_method"] = values.get("method")
        result["observables"] = values.get("observables", {})
        result["numerical_point"] = values.get("config", {}).get("symbols", {})
        result["integration"] = values.get("config", {}).get("integration", {})
        result["error_meaning"] = "数值积分统计误差；未包含 LCDA、参数及截断误差"
    return result


def pqcd_reduction(run_id):
    """Plan the optional identical-PP reuse without advancing the five stages."""
    directory=run_directory(run_id)
    with run_lock(directory):
        record=normalize_record(read_json(directory/'execution.json'))
        if not any(s['stage']=='X-diagram' and s['status']=='ok' for s in record['stages']):
            raise ValueError('pqcd_reduction requires the saved X-diagram output')
        for filename,expected in record.get('input_hashes',{}).items():
            if not (directory/filename).is_file() or digest(directory/filename)!=expected:
                raise ValueError('Frozen inputs changed; prepare a new run: '+filename)
        result=worker('pqcd_reduction',directory,record['engine'])
        record['artifact_hashes']=read_json(directory/'execution.json').get('artifact_hashes',{})
        if result.get('status')=='ok':
            record['artifacts'].update(result.get('artifacts',{}))
        record['pqcd_reduction']=result
        write_json(directory/'execution.json',record)
    return result


def algebra(code, engine=None, algebra_backend=None, run_id=None, timeout_seconds=60):
    if not isinstance(code, str) or not code.strip() or len(code.encode('utf-8')) > 1024*1024:
        raise ValueError('代数代码须为非空 Python 文本，大小不超过 1 MiB')
    compile(code, '<pqcd_algebra>', 'exec')
    if not isinstance(timeout_seconds, int) or not 1 <= timeout_seconds <= 3500:
        raise ValueError('timeout_seconds 须在 1–3500 秒之间')
    upstream = None
    if run_id is not None:
        record = read_json(run_directory(run_id) / 'execution.json')
        saved_engine, saved_backend = record['engine'], record.get('algebra_backend', 'general')
        if engine not in (None, saved_engine) or algebra_backend not in (None, saved_backend):
            raise ValueError('关联已有运行时须沿用它的引擎和模式；独立运算请省略 run_id')
        engine, algebra_backend = saved_engine, saved_backend
        upstream = {'run_id': run_id, 'artifacts': record['artifacts']}
    if engine not in ('native', 'sympy') or algebra_backend not in ('general', 'helicity'):
        raise ValueError('请先选择 engine=native/sympy 和 algebra_backend=general/helicity')
    name = 'algebra_' + datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S_') + uuid.uuid4().hex[:12]
    directory = data_root() / 'runs' / name
    directory.mkdir(parents=True)
    source = directory / 'calculation.py'
    source.write_text(code, encoding='utf-8')
    settings = {'kind': 'algebra', 'status': 'running', 'engine': engine,
                'algebra_backend': algebra_backend, 'upstream': upstream,
                'script_sha256': digest(source), 'timeout_seconds': timeout_seconds}
    write_json(directory / 'execution.json', settings)
    result = worker('algebra', directory, engine, timeout=timeout_seconds)
    settings = read_json(directory / 'execution.json')
    settings['status'] = result.get('status', 'error')
    write_json(directory / 'execution.json', settings)
    result.update(calculation_id=name, engine=engine, algebra_backend=algebra_backend)
    result.setdefault('artifacts', {'script': str(source)})
    return result


def step(run_id, name):
    if name not in STAGES:
        raise ValueError("未知计算步骤")
    directory = run_directory(run_id)
    with run_lock(directory):
        record = normalize_record(read_json(directory / "execution.json"))
        if record["status"] == "error" and not (record.get('stages') and
                record['stages'][-1]['stage']==name and record['stages'][-1]['status']!='ok'):
            raise ValueError("这个运行已失败；修正 YAML 后请创建新运行，详见 " + str(directory / "execution.json"))
        for filename, expected in record.get("input_hashes", {}).items():
            # Stage three consumes only the original plan and stage-two Python.
            # Other frozen files remain required by their own consumers.
            if name == 'X-simplify' and filename != 'plan.yaml':
                continue
            if not (directory / filename).is_file() or digest(directory / filename) != expected:
                raise ValueError("准备后的输入被修改，请创建新运行：" + filename)
        completed = [entry["stage"] for entry in record["stages"] if entry["status"] == "ok"]
        if name in completed:
            return status(run_id)
        remaining = [entry for entry in record["required_stages"] if entry not in completed]
        if not remaining or name != remaining[0]:
            raise ValueError("步骤顺序不正确；下一步应为 " + (remaining[0] if remaining else "无（运行已完成）"))
        record['capabilities']=run_capabilities(record)
        record["status"] = "running"
        write_json(directory / "execution.json", record)
        result = worker(name, directory, record["engine"])
        # Python artifact writers update this record from the isolated worker.
        # Preserve their hashes when saving the stage result in the parent.
        record['artifact_hashes'] = read_json(directory / 'execution.json').get('artifact_hashes', {})
        record["stages"].append({"stage": name, **result})
        if result.get("status") != "ok":
            record["status"] = "error"
        else:
            record["artifacts"].update(result.get("artifacts", {}))
            record["status"] = "ok" if name == record["required_stages"][-1] else "running"
        write_json(directory / "execution.json", record)
    return status(run_id)


