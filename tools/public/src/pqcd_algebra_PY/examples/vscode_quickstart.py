"""在 VS Code 中选择 Python 解释器后，点击“运行 Python 文件”即可运行。

也可以在终端执行：python -m pqcd_algebra_PY.examples.vscode_quickstart
"""

from pqcd_algebra_PY import Latex

from pqcd_algebra_PY import *

from pqcd_algebra_PY import (
    Contract,
    DiracSimplify,
    DiracTrace,
    GA,
    GS,
    Identity4,
    SP,
    Fv,
    SetBackend,
)


def main():
    # 必须在构造 GA、GS 和算符链之前选择后端。
    # general：四维抽象 Dirac 代数；度规为 (+---)。
    SetBackend("general")
    p, q, r, s = Symbols("p q r s")
    mu, nu = Symbols("mu nu")
    m = Symbol("m", real=True)

    # 1. 四动量是 4x1 列向量，依次为 (E, px, py, pz)。
    # SP(p, q) 是标量内积；doit() 将它展开成分量。
    print("p =", p)
    print("p.q =", SP(p, q))
    print("p.q in components =", SP(p, q).doit())

    # 2. 用 * 按顺序连接 gamma 矩阵；GS(p) 表示 slash(p)。
    trace2 = DiracTrace(GS(p) * GS(q))
    print("Tr[slash(p) slash(q)] =", trace2)  # 4*SP(p, q) in general mode
    print("Tr[slash(p) slash(q) slash(r) slash(s)] =",
          DiracTrace(GS(p) * GS(q) * GS(r) * GS(s)))

    # 3. 自由指标保留。结果 4*p^mu 是带指标的标量分量，不是 Dirac 矩阵。
    current = DiracTrace(GA(mu) * GS(p))
    print("Tr[gamma^mu slash(p)] =", current)
    print("LaTeX =", Latex(current))
    p_vector = Fv(p)
    print("mu=0, p_0=5 =>", current.subs(p_vector[0], 5).subs(mu, 0))  # 20

    # 4. 同一项中重复两次的符号指标自动按度规缩并。
    # GA(0)..GA(3) 是固定分量，不求和；GA(5) 是 gamma5。
    print("gamma^mu slash(p) gamma_mu =",
          DiracSimplify(GA(mu) * GS(p) * GA(mu)))  # (-2)*GS(p)
    print("gamma^mu gamma^nu gamma_mu gamma_nu =",
          Contract(GA(mu) * GA(nu) * GA(mu) * GA(nu)))  # (-8)*Identity4

    # 5. 质量项用 m*Identity4；质量壳条件需要明确代入。
    massive_trace = DiracTrace((GS(p) + m * Identity4) ** 2)
    print("Tr[(slash(p)+m)^2] =", massive_trace)
    print("with p^2=m^2 =>", massive_trace.subs(SP(p, p), m**2))  # 8*m**2

    # 6. 动量守恒 p=q+r：逐个替换四个分量，再化简。
    momentum_rule = dict(zip(Fv(p), Fv(q) + Fv(r)))
    print("slash(p)-slash(q)-slash(r), p=q+r =>",
          DiracSimplify(GS(p).subs(momentum_rule) - GS(q) - GS(r)))  # 0

    # 7. 代入具体四动量：p=(5,0,0,3)，q=(2,1,0,0)。
    numeric_rule = dict(zip(Fv(p), (5, 0, 0, 3)))
    numeric_rule.update(zip(Fv(q), (2, 1, 0, 0)))
    print("numeric trace =>", trace2.subs(numeric_rule).doit())  # 40


if __name__ == "__main__":
    main()
