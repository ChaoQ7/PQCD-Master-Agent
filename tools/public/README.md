# PQCD shared runtime

这是拆包后的共享运行库，不是完整 CPQCD。

振幅、化简与重求和的子进程入口集中在：

```text
../subprocesses/
  generate_amplitudes.py
  simplify_amplitudes.py
  apply_sudakov.py
```

本目录只保留共享代码（代数、任务定义、读取与报告）；规则/schema/skills 在 ../../resources。

## 不包含

```text
draw_diagrams.py
src/pqcd_console/
run.py
pqcd_terminal.py
VSCODE_GUIDE.md
完整 AI 调度/审查工作流
```

这些不再属于生产运行链。

## 资源

```text
../../resources/configs/      backend_capabilities.json, config.json, skills.json
../../resources/schemas/      channel_spec / graph_process
../../library/feynman/        standard_diagram / template.cxz (rules built into tools/feynman_rules.py)
../../resources/skills/       pqcd-calculation skill
../../resources/input/        task_spec.json
../../resources/environment/  依赖说明
../../resources/factorization/ Sudakov / threshold-jet / coupling 约定；LCDA 在 ../../library/lcda
```

B→K 验证输入、参考推导和专用对照源码在：

```text
../../library/pqcd/
```

它们只用于 B→K 回归验证，不是默认生产输入。

## 约束

- 不在这里新增数值积分算法；
- 不把 B→K 验证脚本当通用后端；
- `X-diagram` 通过同包 worker 直接调用通用 `diagram_engine.write`；其他阶段使用 `tools/subprocesses/`；
- 原始 CPQCD README 保留在 `README_CPQCD.md`，仅作来源参考。
