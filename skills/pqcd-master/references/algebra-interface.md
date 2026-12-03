# 独立代数程序

`pqcd_algebra` 开放已有的 CPQCD 代数包，供 AI 编写 Python 代码直接调用。
它独立于五步流程，无需 YAML、费曼图、LCDA 或已有衰变运行；原五个工具继续保留。

```python
pqcd_algebra(code, engine="sympy", algebra_backend="general",
             run_id=None, timeout_seconds=60)
```

首次运算前询问尚未指定的引擎与模式，沿用会话内明确选择。独立调用须显式传入
`engine` 和 `algebra_backend`。关联已有 `run_id` 时两项可省略，沿用该运行设置。
单次调用有独立进程和工作目录，变量不自动传到下次；脚本和结果保存供继续使用。

## 已有 API 和能力

| 选择 | 实际程序 | 典型运算 |
|---|---|---|
| `engine=native` | `pqcd_algebra_C`，SymEngine／FLINT | 精确标量化简、展开、因式分解、矩阵、四维 Dirac 运算 |
| `engine=sympy` | `pqcd_algebra_PY` 及 SymPy | 上述运算，以及求导、积分、方程求解、颜色和旋量等已实现 API |
| `general` | 符号 Clifford 代数 | 保留符号矩阵／指标并进行代数运算 |
| `helicity` | 显式四维 Dirac 矩阵 | 通过矩阵乘法、取迹等进行运算 |

这里提供类似 Mathematica 的程序化符号运算方式，不声称实现 Mathematica 的全部功能。
两种引擎的 API 并不完全相同；native 不会为了完成不支持的运算暗中切换到 SymPy。
helicity 选择不自动指定物理外态螺旋度或进行自旋求和。

执行环境预导入所选包公开名称，可直接用 `Symbols`、`Factor`、`DiracTrace`、`GA` 等。
`A` 是所选代数包，`sp` 是所选标量引擎，`ENGINE` 是引擎名称，`WORKDIR` 是本次目录。
Python 循环、函数、条件和显式导入均可使用；无终端键盘交互或额外模型 API。
用 `print` 输出过程，或赋值 `RESULT` 返回结果。`RESULT` 可以是表达式、矩阵、列表或字典；
返回结构保留 plain／LaTeX 和矩阵维度，并记录 stdout／stderr。代码异常或超时明确返回错误。

SymPy 示例：

```python
x = Symbols('x')
RESULT = {
    'factor': Factor(x**2 - 1),
    'derivative': D(Sin(x), x),
    'integral': Integrate(x**2, (x, 0, 1)),
    'roots': Solve(x**2 - 1, x),
    'dirac_trace': DiracTrace(GA(0) * GA(0)),
}
```

两种引擎都可运行：

```python
x = Symbols('x')
RESULT = {'factor': Factor(x**2 - 1), 'trace': DiracTrace(GA(0) * GA(0))}
```

## 读取振幅

关联 `run_id` 后，`LoadAmplitudes()` 从第二工具 Python 的直接导出构造并返回 `(record, objects)`，这两个对象只在读取时建立，不要求文件中存在 PAYLOAD／OBJECTS；
`LoadAmplitudes('simplified')` 从第三工具直接导出的 AMPLITUDES、DENOMINATORS 和 GRAPH_RECORDS 返回相同形式的 `(record, objects)`。文件哈希先从原运行的
`execution.json.artifact_hashes` 校验，直接读取 Python 文件，不需要配套振幅 JSON。
也可用 `ReadPayload(path)`、`LoadArtifact(path)` 读取已登记的 Python 产物。
`WriteArtifact(path, payload, objects)` 可保存满足原振幅结构的符号计算结果，并登记哈希。

```python
record, objects = LoadAmplitudes()
RESULT = {'representation': record['representation'], 'graph_ids': list(objects)}
```

第二工具当前的张量对象仍是带指标连接的结构，不能直接把整份字典传给标量 `Factor`。
AI 应调用对应张量／Dirac／颜色 API 处理所需表达式；开放程序不会自动补全尚未实现的
通用张量化简。独立代数调用不改写原振幅或标记任何五步阶段完成，也不绕过后续工具的
来源与等价性校验。每次调用保存 `calculation.py`、`result.json`、日志和独立运行记录。
