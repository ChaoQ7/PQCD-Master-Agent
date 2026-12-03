# CPQCD 来源说明

此文件保存拆包前的项目说明。当前画图使用原规划 YAML 和 `X-diagram`；旧画图命令行已移除，当前调用方式见同目录 README.md 及同包 codex/tools.py。

任务定义驱动的 PQCD 符号计算与审查工作流。

费曼图生成、振幅和绘图共用外置 `feynman.cxz`：UTF-8 YAML 文本，多张图用 `---`
分隔，每张图只有 `states / vertices / rules`。生成器省略输出参数时默认保存这个文件；
振幅和绘图只需指定该路径，自动读取配套图集清单、物理配置和外置 LCDA。
历史 YAML/JSON 图输入继续兼容。
接口说明与命令见 [三部分费曼图标准](../../library/feynman/standard_diagram.md)。
以下振幅和绘图命令仅为原始项目的历史接口记录。

LCDA 外置文件统一为 `feynman.lcda.cq`：UTF-8 JSON 数组，每个外态一条记录，
同一 twist 的多项放入数组，投影公式用 `GA / GS / SP` 等 Python 表达式保存。
旧 LCDA JSON 格式已停用。格式与符号绑定见 [CQ 标准](resources/factorization/lcda/README.md)。

```sh
python generate_amplitudes.py feynman.cxz
python draw_diagrams.py feynman.cxz
```

项目也提供手写计算的 **CPQCD 图形交互终端**：在
`src/pqcd_algebra_PY` 目录双击 `启动CPQCD终端.cmd`，或在本目录执行
`python pqcd_terminal.py`／`python run.py --console`。
窗口中可以直接输入 Python 代码，并通过顶部按钮切换 `general` 和 `helicity`。
终端直接使用本项目的 `src/pqcd_algebra_PY`，详细操作见
[人工计算接口说明](src/pqcd_console/README.md)。

在 VS Code 中手写四维 Dirac 代数计算，见 [VS Code 使用说明](VSCODE_GUIDE.md)
和 [可直接运行的示例](src/pqcd_algebra_PY/examples/vscode_quickstart.py)。

## 输入费曼图，单独生成振幅

真实运行拆出的图文件是 [resources/input/BtoK/channel_spec.json](resources/input/BtoK/channel_spec.json)。
它只保存图、粒子、动量基矢和指标；物理定义、规划、后续计算配置及来源分别存放。

```powershell
python -B -X utf8 generate_amplitudes.py resources/input/BtoK/channel_spec.json
```

只需指定这个输入路径，程序自动读取配套物理定义，输出化简后的逐图动量空间振幅。
支持 `--algebra-backend general`；默认结果写到 `artifacts/amplitudes/<本次时间>/amplitudes.json`。
这个入口不调用 AI，也不执行图枚举、形状因子提取、Fourier 或卷积。
详见 [费曼图输入说明](resources/input/BtoK/README.md)。

## 三类目录

```text
CPQCD/
  run.py                       工作流入口；--console 打开人工计算终端
  generate_amplitudes.py        只指定图文件，独立生成振幅
  pqcd_terminal.py              人工计算终端入口
  src/                         计算、调度与检查代码
    pqcd_algebra_PY/               旋量、矩阵、颜色、传播子与投影等基础运算
      启动CPQCD终端.cmd         Windows 双击启动人工计算终端
    pqcd_console/               图形交互终端、独立计算进程与中英文说明
    symbolic/                  任务定义、图到振幅、符号计算及报告生成
    core_architecture/         规划、图生成、执行、审查、修复与调度
    numerical/                 现有专用数值后端
    validation/                输入、图及阶段产物的结构检查
    utils/                     模型连接、文件读写、路径、快照和日志
  resources/                   配置与输入
    environment/               依赖清单；安装入口默认读取这里
    configs/                   模型与工作流配置、能力清单
    input/                     通用任务草稿及兼容输入
    rules/                     机器可读的费曼规则登记表
    schemas/                   JSON 接口规范
    prompts/                   模型提示词
    skills/                    项目计算方法与审查要求
  artifacts/                   资料与运行产物
    runs/                      每次正式运行及修订记录
    test/                      回归输入、原文献、作者程序、note 与对照报告
    review/                    开发审查、测试证据和人工审查模板
    references/                文献索引与接口说明
    cleanup_pending/           删除被环境策略拦截的缓存与系统元数据
```

`test_*.py` 测试代码统一存放在 `artifacts/test/unit`，运行命令为
`python -B -X utf8 artifacts/test/unit/run_tests.py`。`artifacts/test/fixtures` 中的
B→K 输入仅用于回归；默认计算输入由本次任务确定。

## 人工计算终端

源代码版需要 Python 3.10–3.13、Tkinter 和 SymPy 1.14.x；Windows 官方
Python 通常包含 Tkinter。缺少 SymPy 时，在运行终端所用的 Python 环境中执行：

```powershell
python -m pip install "sympy>=1.14,<1.15"
python pqcd_terminal.py
```

也可运行 `python run.py --console`，两种入口均直接加载本项目 `src` 下的包，
无需安装本地项目。人工终端不执行工作流环境预检，不读取模型配置，不调用 API，
也不需要 `xelatex`。启动后的计算工作目录为 `CPQCD`；窗口会自动导入
`import sympy as sp` 和 `from pqcd_algebra_PY import *`，变量在当前会话中保留。
更完整的操作说明见 [终端 README](src/pqcd_console/README.md)。

## 工作流安装与运行

在 CPQCD 目录中执行：

```powershell
python -X utf8 run.py --install
python -X utf8 run.py --check
python -X utf8 run.py
```

`--check` 只检查环境与配置，不发送模型请求。正常启动后在 `任务 >` 输入需求，
也可传入 `--task "本次计算需求"` 或 `--task-file resources/input/task.txt`。
模型配置位于 `resources/configs/ai_config.env`；PDF 导出需要 `xelatex`。
计算后端开关为 `--algebra-backend helicity`（默认显式矩阵）或
`--algebra-backend general`（四维 Clifford 规则）；配置文件也支持 algebra_backend。
后端选择随本次运行保存，续跑使用原选择。公共包手写计算可用
`SetBackend('general')` 或 `with AlgebraBackend('general'):`，见
[公共代数包](src/pqcd_algebra_PY/README.md)。
入口直接加载 `src`，不依赖启动时的工作目录；`python -m ...` 模块命令需先完成可编辑安装。
若项目旁存在 `.venv-cpqcd`，入口会切换到该环境，依赖也应安装到该环境。

`python -X utf8 run.py --install` 默认安装完整依赖，并以可编辑方式安装本项目。
仅需要符号计算时使用 `python -X utf8 run.py --install symbolic`。
安装入口以 run.py 所在位置解析绝对路径，不依赖终端当前目录，不读取模型配置或调用 AI。
两份 requirements 文件存放在 resources/environment，是给 pip 读取的依赖清单，
不是计算程序，也不是库本身。完整清单自动包含符号清单。安装通常只在新建环境或
依赖变化时执行，不需要每次计算都安装；具体版本范围写在清单中。

离线准备（不调用模型）：

```powershell
python -X utf8 run.py --prepare-only --task "本次计算需求"
```

对显式任务输入直接进行符号计算与报告导出：

```powershell
python -X utf8 -m symbolic.reporting.process_report --spec <本次任务JSON路径> --output-dir <报告目录> --compile
```

这条命令不调用 AI，也不代替输入的物理审查。

## 输出与能力范围

正式运行保存在 `artifacts/runs/<运行编号>/`，现场计算结果位于
`revisions/<修订编号>/computed/`，包括报告 PDF/TeX、振幅、形状因子和图数据。
AI A 生成任务定义，程序和 AI B 审查后执行计算；模型审查通过仍保留人工审阅环节。

当前通用接口支持已实现的四维 SU(3)、qqbar 介子、三种不同味道、
矢量/张量流及 LO 两张硬胶子树图，并非任意过程或 NLO 圈图。
`src/numerical` 仍是专用数值程序，尚未自动消费通用符号输出。

## 2026-09-19 目录迁移

已删除旧 Mathematica 草稿、早期未计算的公式文件，以及 `symbolic` 根目录下
7 个已被子目录版本取代的重复实现；已移除启动与审查对旧笔记本的依赖。
仍被数值计算和回归测试使用的 B→K 专用后端保留，不属于无用副本。

`src/utils/layout.py` 将已有逻辑资源名称解析到上述三类目录；旧根目录没有兼容副本或链接。
运行内部的 `engine/rules`、`schemas` 等快照格式不变。
历史运行和文献内容没有重写；旧运行记录的源码路径及哈希不适用于新布局，请新建运行。
源码校验只跟踪当前 `src`、入口、打包配置和必需 schema，不把历史产物当作运行源码。

验证记录见 [目录整理验证](artifacts/review/layout_20260919/README.md)。
缓存及系统元数据删除命令被环境策略拦截，已隔离到 `artifacts/cleanup_pending`，
不能将其视为已删除。Python 今后正常运行仍可能重新生成字节码缓存。


Notebook 和人工终端的 Windows 启动按钮统一在 `src/pqcd_algebra_PY`：
`启动CPQCDNotebook.cmd` 打开单元式界面，`启动CPQCD终端.cmd` 打开终端式界面。
两者的界面、运行入口及说明统一在 `src/pqcd_console`；根目录不再放 Notebook 专用入口。
