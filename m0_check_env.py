#!/usr/bin/env python3
"""PQCD_Master 环境自检；默认离线，--test-api 才发送模型请求。"""
import argparse
import importlib
from importlib.metadata import version
import os
from pathlib import Path
import re
import sys
from urllib.parse import urlparse

HERE = Path(__file__).resolve().parent
MODULES = {"python-dotenv": "dotenv", "PyYAML": "yaml", "python-flint": "flint"}


def requirement_lines(path):
    """Read this project's requirements, resolving -r relative to each file."""
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line.startswith("-r "):
            yield from requirement_lines(path.parent / line[3:].strip())
        elif line:
            yield line


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test-api", action="store_true", help="发送一次真实模型请求，可能计费")
    args = parser.parse_args()
    problems = []

    def check(condition, message):
        print(f"  {'✅' if condition else '❌'} {message}")
        if not condition:
            problems.append(message)

    print("=" * 60)
    print("PQCD_Master 环境自检")
    print(f"项目：{HERE}\nPython：{sys.executable}")
    print("=" * 60)
    check((3, 10) <= sys.version_info[:2] < (3, 15),
          f"Python {sys.version.split()[0]}（要求 3.10–3.14）")
    check(sys.prefix != sys.base_prefix or (Path(sys.prefix) / 'conda-meta').is_dir(),
          "使用独立 Python 环境（venv 或安装器配置的 conda 环境）")

    # pip 自带版本规则解析器，无须增加项目依赖。
    try:
        from pip._vendor.packaging.requirements import Requirement
    except ImportError:
        try:
            from packaging.requirements import Requirement
        except ImportError:
            Requirement = None
            check(False, "缺少版本检查工具，请执行 python -m ensurepip --upgrade")

    requirements = HERE / "requirements.txt"
    check(requirements.is_file(), "requirements.txt 存在")
    if requirements.is_file():
        for line in requirement_lines(requirements):
            name = re.split(r"[<>=!~;\[\s]", line)[0]
            # The host needs model/YAML packages; computation may use the saved
            # dedicated Python and compiler environment reported by bridge.
            if name.lower() not in {'openai', 'python-dotenv', 'pyyaml'}:
                continue
            try:
                req = Requirement(line) if Requirement else None
                if req and req.marker and not req.marker.evaluate():
                    continue
                installed = version(name)
                importlib.import_module(MODULES.get(name, name.replace("-", "_")))
                check(req is None or req.specifier.contains(installed),
                      f"{name} {installed}（要求 {line}；可导入）")
            except Exception as exc:
                # 不输出异常正文，避免意外显示敏感配置。
                check(False, f"{name} 缺失或无法加载（{type(exc).__name__}）")

    try:
        import bridge
        computation = bridge.doctor()
        check(computation.get('status') == 'ok', '计算环境及 C++/GSL 检查通过')
        print('  ℹ️ 计算 Python：' + computation.get('python', '未知'))
        for error in computation.get('errors', []):
            print('  ❌ ' + error)
    except Exception as exc:
        check(False, '计算环境无法检查（' + type(exc).__name__ + '）')

    for relative in (
        "pqcd_master.py", "plan_template.yaml", "strategy_template.yaml",
        "agent_dialogue.py", "bridge.py", "spec_check.py",
        "prompts/agent_plan.md", "prompts/agent_review.md", "prompts/agent_repair.md",
        "skills/pqcd-master/SKILL.md",
        "tools/plan_input.py", "tools/strategy.py",
        "library/lcda/LCDA.cq", "tools/feynman_rules.py",
        "library/hamiltonian/Hamiltonian_catalog.txt",
        "resources/configs/sudakov_source.json",
        "resources/configs/numerical_defaults.json",
    ):
        check((HERE / relative).is_file(), f"项目文件：{relative}")

    # 自检仅使用进程环境和本项目 .env，不读取项目外的配置。
    try:
        from dotenv import load_dotenv
        path = HERE / ".env"
        if path.is_file():
            load_dotenv(path, override=False)
            print(f"  ℹ️ 已读取配置文件：{path}")
    except ImportError:
        print("  ℹ️ dotenv 不可用，仅检查进程环境变量。")

    def configured(value):
        return bool(value.strip()) and not value.startswith("sk-xxx") and "填写" not in value

    key = os.getenv("OPENAI_API_KEY", "")
    base = os.getenv("OPENAI_BASE_URL", "")
    model = os.getenv("OPENAI_MODEL", "deepseek-chat")
    check(configured(key), "OPENAI_API_KEY 已填写且非示例值（不显示密钥）")
    if base:
        try:
            parsed = urlparse(base)
            valid = parsed.scheme in ("https", "http") and bool(parsed.hostname)
        except ValueError:
            valid = False
        check(valid and configured(base), "OPENAI_BASE_URL 格式有效（不显示地址）")
    else:
        print("  ℹ️ OPENAI_BASE_URL 未设置，将使用 SDK 默认地址；如用第三方服务请填写。")
    check(configured(model), "模型名称已设置（未配置时与主程序一样使用 deepseek-chat）")

    if args.test_api and not problems:
        print("正在发送一次模型请求（60 秒超时，不自动重试）……")
        try:
            from openai import OpenAI
            with OpenAI(api_key=key, base_url=base or None, timeout=60, max_retries=0) as client:
                response = client.chat.completions.create(
                    model=model,
                    messages=[{"role": "user", "content": "Reply with one word: ready"}],
                )
                check(bool(response.choices and response.choices[0].message.content),
                      "模型请求返回非空文本（不显示回复内容）")
        except Exception as exc:
            status = getattr(exc, "status_code", None)
            check(False, f"模型请求失败：{type(exc).__name__}，HTTP 状态码：{status or '无'}")
    elif args.test_api:
        print("本地检查未通过，跳过模型请求。")

    print("=" * 60)
    if problems:
        print(f"❌ 共 {len(problems)} 项未通过，请按上方提示修复。")
        print("依赖问题可运行：python -m pip install -r requirements.txt")
        return 1
    print("✅ Environment ready：本地环境自检通过。")
    if not args.test_api:
        print("尚未验证 API 连接；如需测试：python m0_check_env.py --test-api")
    print("此检查不验证物理计划、库内容完整性或数值结果的正确性。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
