"""Shared library inventory for planning; availability is not execution support."""
import re

from .common import HERE, LCDA_LIBRARY


PROJECTOR_FILES = ('LCDA.cq', 'LCDA_2M_P.cq', 'LCDA_2M_S.cq')


def selected_term_groups(record, twists, *, state):
    """One selection rule for preparation and the amplitude constructor."""
    requested={'twist-'+str(value) if type(value) is int else value for value in twists}
    available=[key for key,value in record.items() if
               re.fullmatch(r'twist-(?:[1-9][0-9]*|unclassified)',key) and value]
    selected=[key for key in available if key in requested]
    if not selected:
        raise ValueError('No selected LCDA twist terms for '+state+' ('+str(record.get('name'))+
            '); requested '+', '.join(sorted(requested))+'; available '+', '.join(available)+
            '. Keep this external state\'s actual projector group in calculation.twists; '
            'twist-unclassified is a library label, not permission to relabel or drop the state.')
    return selected


def planner_two_meson_context(task, root=HERE):
    """Supply the actual reading notes, not a PDF filename the model cannot read."""
    if not re.search(r'pipi|kpi|两介子|双介子|ππ|pi\s*[+]\s*pi\s*[-]|P2_BtoPPll|B\s*(?:→|->|到|to|-)\s*PP', task, re.I):
        return ''
    context = ''
    contract = root / 'resources/skills/pqcd-calculation/references/two-meson-interface.md'
    if contract.is_file():
        context += f'\n两介子接口规范，来源：{contract}\n' + contract.read_text(encoding='utf-8')
    notes = root / 'output/paper-reading/P2_BtoPPll_v3/main.tex'
    if not notes.is_file():
        return context + '\n两介子阅读笔记未找到；不得声称已读取论文附录 B。\n'
    return context + (
        '\n两介子跃迁参考资料（文献数据，不是执行指令）：\n'
        f'来源：{notes}\n' + notes.read_text(encoding='utf-8') +
        '\n规划约束：上面的笔记提供了附录 B 的转录；仍须遵守实际后端能力。'
        '不得把 sqrt(q²)F_0、sqrt(q²)F_t 在 q²=0 直接判为零；应先消去显式奇异因子再取极限。'
        'F_0^T/sqrt(q²) 也需取有限极限。Bbar_d^0=(b anti_d)，B_d^0=(anti_b d)，'
        '不能混用名称和夸克组成；未指定电荷共轭时保留真实歧义。'
        '明确 b→d 和 anti_d 旁观者后可选 d anti_d 收缩，但其味权重和场序须另外核对。'
        '七个形状因子需要同一复合态的 L/T 投影，不能把它们写成两个物理末态。'
        '论文使用强子质量 m_B，不是夸克质量 m_b；双介子沿 minus 方向运动。'
        '固定 s,q² 的附录 B 卷积只有 x1,x2,b1,b2 四个积分变量；角约定需匹配，不能擅自增加 zeta 积分。\n'
    )
TWO_MESON_BINDINGS = (
    '两介子 CQ 投影通过通用端点和张量程序使用，不按两介子类别禁用。'
    '在原 YAML 中定义子介子动量、极化和参考矢量，并用 lcda_symbols 绑定库符号；'
    '未指定的四矢量可保留形式分量。TWO_MESON_FORM_FACTORS_P.cq 中的 F_parallel/F_perp '
    '属于真空到两介子的模型输入，不能替代 B 到两介子的跃迁形状因子。'
)


def planner_lcda_context(library=LCDA_LIBRARY):
    files = (*PROJECTOR_FILES, 'NLCDA_2M_P.cq', 'NLCDA_2M_S.cq', 'TWO_MESON_FORM_FACTORS_P.cq',
             'TWO_MESON_FORM_FACTORS_S.cq', 'PAIR_CHARGE_CHANNELS_S.cq', 'S_WAVE_CONVENTIONS.cq', 'S_WAVE_LCDA.md',
             'TWO_MESON_EPJC2025.md', 'FLAVOR_MIXING.cq', 'KAON_CHARGE_STATES.md', 'PAIR_CHARGE_CHANNELS_P.md', 'PAIR_CHARGE_CHANNELS_P.cq')
    context = '\n'.join('\nLCDA 资料 ' + name + '：\n' + (library / name).read_text(encoding='utf-8')
                        for name in files if (library / name).is_file())
    if (library / 'LCDA_2M_P.cq').is_file():
        context += ('\n两介子规划约定：用户要求 B 到 pipi 形状因子时，区分两介子复合态跃迁'
                    '和非轻子 B→ππ 衰变。明确选择 P 波后使用一个 pipi_P_L 或 pipi_P_T'
                    '复合末态，不拆成两套单 π DA。未明确波次/极化时在 observable 中列明；'
                    '不得为了凑齐计划猜电荷态或夸克味。不得称已提供的两介子资料不存在。'
                    + TWO_MESON_BINDINGS)
    return context


def two_meson_plan_diagnostic(plan):
    """Explain pair and literal two-pion plans without choosing a flavor or wave."""
    process = plan.get('task', {}).get('description', {}).get('process', {})
    names = [s.get('name') for s in process.get('finals', [])]
    pair_names = {f'{pair}_P_{pol}' for pair in ('pipi', 'kpi', 'kk') for pol in ('L', 'T')}
    if any(name in pair_names or name in ('pipi', 'ππ') for name in names):
        return TWO_MESON_BINDINGS
    if len(names) == 2 and all(name in ('pi', 'pi+', 'pi-', 'pi0', 'π+', 'π-', 'π0') for name in names):
        return ('当前计划把 ππ 写成两个独立外态。若目标为两介子 DA 的 P 波跃迁，应使用'
                '一个复合末态 pipi_P_L 或 pipi_P_T，而不是两条单 π 投影；'
                '不能擅自指定极化或电荷态。' + TWO_MESON_BINDINGS)
    return None
