"""Serialize actual SymPy objects for reporting without evaluating JSON text."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
from pathlib import Path

from symbolic.engine_api import scalar as sp, algebra, NAME as SYMBOL_ENGINE
FormatExpression = algebra.FormatExpression

SCHEMA = 'cpqcd.symbolic_report.v1'


def expression(value, label_latex=''):
    if not isinstance(value, (sp.Basic, sp.MatrixBase)):
        raise TypeError('Report expressions must be engine objects, not formula strings')
    latex = sp.latex(value, mat_delim='', mat_str='pmatrix')
    if isinstance(value, sp.MatrixBase) and all(entry == 0 for entry in value):
        latex = rf'\mathbf{{0}}_{{{value.rows}\times {value.cols}}}'
    return {'label_latex': label_latex, 'latex': latex,
            'plain': FormatExpression(value).replace('Besselk','besselk').replace('Besseli','besseli'), 'srepr': sp.srepr(value)}


def item(identifier, title, value, *, label_latex='', method='', kind='computed', graph_id=None):
    record = {'id': identifier, 'title': title, 'kind': kind, 'method': method,
              'expressions': [expression(value, label_latex)]}
    if graph_id is not None:
        record['graph_id'] = graph_id
    return record


def zero_check(identifier, title, residual, *, method='精确符号化简'):
    # Unknown is not a pass: unevaluated symbolic expressions remain visible.
    entries = list(residual) if isinstance(residual, sp.MatrixBase) else [residual]
    entries = [sp.simplify(entry) for entry in entries]
    states = [True if entry == 0 else entry.is_zero for entry in entries]
    status = 'pass' if all(state is True for state in states) else (
        'fail' if any(state is False for state in states) else 'unresolved')
    return {'id': identifier, 'title': title, 'status': status, 'method': method,
            'residual': expression(residual, r'\Delta')}


def source_record(path, base):
    path = Path(path).resolve()
    return {'path': path.relative_to(base).as_posix(),
            'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}


def helicity_calculation():
    """Run the current four-dimensional algebra and retain its review record."""
    import pqcd_algebra_PY as h

    energy, mass, rho = sp.symbols('E m rho', positive=True)
    theta, phi = sp.symbols('theta phi', real=True)
    on_shell = {energy: sp.sqrt(mass**2 + rho**2)}
    symbols_for_print = {sp.sqrt(mass**2 + rho**2): energy}
    momentum = h.P(energy, theta, phi, rho)

    def simplify(value, shell=False):
        if shell:
            value = value.subs(on_shell)
        operation = lambda x: sp.simplify(sp.expand_complex(x))
        return value.applyfunc(operation) if isinstance(value, sp.MatrixBase) else operation(value)

    matrices = [item('metric', 'Minkowski 度规', h.DG, label_latex=r'g^{\mu\nu}', kind='definition')]
    for mu in (0, 1, 2, 3, 5):
        matrices.append(item(f'gamma{mu}', f'Gamma 矩阵 {mu}', h.GA(mu),
                             label_latex=rf'\gamma^{{{mu}}}', kind='definition',
                             method=f'读取 helicity.g({mu}) 的精确矩阵。'))
    matrices.append(item('sigma01', '张量流矩阵示例', h.Sigma(0, 1),
                         label_latex=r'\sigma^{01}', method='i[gamma^0,gamma^1]/2'))

    spinors, states, checks = [], {}, []
    for name, constructor, sign in [('u', h.U, 1), ('v', h.V, -1)]:
        states[name] = []
        for suffix, spin in [('plus', h.oh), ('minus', -h.oh)]:
            label = '+' if spin == h.oh else '-'
            state = constructor(spin, energy, mass, theta, phi, rho)
            states[name].append(state)
            spinors.append(item(f'{name}-{suffix}', f'{name} 旋量，标签 {label}1/2', state,
                                label_latex=rf'{name}_{{{label}}}(p)',
                                method=f'调用 helicity.{name.upper()}，保留原 helicity.m 的半角相位。'))
            residual = simplify((h.GS(momentum) - sign * mass * h.UU) * state, shell=True)
            checks.append(zero_check(f'{name}-{suffix}-dirac', f'{name}_{label} 的 Dirac 方程', residual,
                                     method='(slash(p) - m)u 或 (slash(p) + m)v；代入 E=sqrt(m²+rho²)。'))

    completeness = []
    for name, sign in [('u', 1), ('v', -1)]:
        actual = simplify(h.ExplicitSpinSum(states[name]), shell=True)
        expected = (h.GS(momentum) + sign * mass * h.UU).subs(on_shell)
        completeness.append(item(f'{name}-sum', f'{name} 的自旋求和', actual.xreplace(symbols_for_print),
                                  label_latex=rf'\sum_s {name}_s\bar{{{name}}}_s',
                                  method='逐个计算列旋量乘其 Dirac 共轭，再对 s=±1/2 求和；最后以 E 记 sqrt(m²+rho²)。'))
        checks.append(zero_check(f'{name}-completeness', f'{name} 完备性：自旋和减去传播子分子',
                                 simplify(actual - expected)))
        norms = sp.ImmutableMatrix(2, 2, lambda a, b: simplify(
            (h.DiracBar(states[name][a]) * states[name][b])[0], shell=True))
        completeness.append(item(f'{name}-norm', f'{name} 的归一化与自旋正交性', norms,
                                  label_latex=rf'\left(\bar{{{name}}}_s {name}_t\right)_{{s,t}}',
                                  method='行列标签顺序均为 +1/2、-1/2。'))
        checks.append(zero_check(f'{name}-norm', f'{name} 归一化矩阵减去预期的 ±2m 单位矩阵',
                                 simplify(norms - sign * 2 * mass * sp.eye(2))))

    px, py, pz = sp.symbols('p_x p_y p_z', real=True)
    cartesian = sp.ImmutableMatrix([energy, px, py, pz])
    numerator = h.GS(cartesian) + mass * h.UU
    products = [numerator * h.GA(mu) for mu in range(4)]
    current = sp.ImmutableMatrix([sp.simplify(sp.trace(product)) for product in products])
    steps = [item('momentum', '球坐标四动量', momentum, label_latex=r'p^\mu', kind='definition'),
             item('slash', '斜杠动量的显式矩阵', h.GS(cartesian), label_latex=r'\not p',
                  method='按 (+---) 度规收缩 p_mu gamma^mu，未施加壳上近似。'),
             item('numerator', '自旋求和对应的分子矩阵', numerator, label_latex=r'N=\not p+m\mathbf 1_4')]
    for mu in range(4):
        steps.append(item(f'product{mu}', f'取迹前的矩阵，分量 {mu}', products[mu],
                          label_latex=rf'A^{{{mu}}}=N\gamma^{{{mu}}}',
                          method='按显示的乘法顺序计算；这是实际矩阵乘积。'))
    steps.append(item('vector-current', '四个分量的最终符号结果', current,
                      label_latex=r'J^\mu=\operatorname{Tr}(N\gamma^\mu)',
                      method='对上述四个矩阵分别取迹并化简，结果仍为解析表达式。'))
    checks.append(zero_check('vector-current', '矩阵迹结果减去 4p', simplify(current - 4 * cartesian)))
    direct = sp.ImmutableMatrix([simplify(sum(
        (h.Bilinear(state, h.GA(mu), state) for state in states['u']), sp.S.Zero), shell=True)
        for mu in range(4)])
    checks.append(zero_check('direct-spinor-current', '直接旋量求和与矩阵迹两条路径一致',
                             simplify(direct - 4 * momentum.subs(on_shell)),
                             method='直接计算 sum_s bar(u_s) gamma^mu u_s，再与 4p^mu 比较。'))
    checks.append(zero_check('gamma5', 'gamma5 与四个 Gamma 矩阵乘积一致',
                             h.GA(5) - sp.I * h.GA(0) * h.GA(1) * h.GA(2) * h.GA(3)))
    clifford = sp.ImmutableMatrix.vstack(*[
        h.GA(mu)*h.GA(nu) + h.GA(nu)*h.GA(mu) - 2*h.DG[mu, nu]*h.UU
        for mu in range(4) for nu in range(4)])
    checks.append(zero_check('clifford', '全部 16 对 Gamma 反对易关系', clifford,
                             method='16 个 4×4 残差矩阵按行堆叠保存。'))

    workspace = Path(__file__).resolve().parents[4]
    for step in steps[:-1]:
        step['role'] = 'diagnostic'
    return {
        'schema': SCHEMA, 'title': '基础模块自检：自由旋量代数',
        'created_at': datetime.now(timezone.utc).isoformat(), 'sympy_version': sp.__version__,
        'scope': '四维旋量代数与自由矢量流；本次报告不包含 B→K 的逐图振幅或因子化公式。',
        'assumptions': [
            '度规为 (+---)，四动量排列 (E,px,py,pz)，Gamma 矩阵使用上指标，ik=I。',
            '旋量部分 m>0、rho>0、theta/phi 为实角度；rho 为三动量模，E=sqrt(m²+rho²)。',
            '显式旋量用 E 记能量；验证 Dirac 方程和完备性时实际代入上述壳上关系。',
            '笛卡尔斜杠矩阵与迹计算不需要壳上约束；解释为自由旋量自旋和时需加上 E² = m² + px² + py² + pz²。',
            '保留原反粒子标签：螺旋度矩阵对 U(s) 的本征值为 s，对 V(s) 为 -s。',
            'Dirac 共轭为 psi 的共轭转置乘 gamma0；自旋求和不做平均。'],
        'symbols': [{'latex': tex, 'meaning': meaning} for tex, meaning in [
            ('m', '自由费米子质量'), ('E', '正能量'), (r'\rho', '三动量模'),
            (r'\theta,\phi', '三动量方向的极角与方位角，弧度'),
            (r'p_x,p_y,p_z', '笛卡尔三动量分量'), ('s,t', '旋量基底标签 ±1/2')]],
        'sections': [
            {'id': 'matrices', 'title': '矩阵定义与张量流', 'items': matrices, 'role': 'diagnostic'},
            {'id': 'spinors', 'title': '程序生成的旋量', 'items': spinors, 'role': 'diagnostic'},
            {'id': 'sums', 'title': '归一化与自旋求和', 'items': completeness, 'role': 'diagnostic'},
            {'id': 'current', 'title': '矢量流计算的中间步骤与结果', 'items': steps}],
        'checks': checks,
        'pending': ['人工核对相位、指标和约定；程序检查通过不等于人工审阅通过。',
                    'B/K 的 LCDA 投影、颜色收缩、两图胶子传播子及因子化组装属于后续后端工作。'],
        'sources': [source_record(Path(h.__file__), workspace), source_record(__file__, workspace),
                    source_record(workspace / '工作流/helicity.m', workspace)],
    }
