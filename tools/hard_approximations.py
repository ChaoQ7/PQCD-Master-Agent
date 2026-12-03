"""Shared parsing and scoped application of the existing YAML approximations.

Rules are ordered lists of simultaneous scalar substitutions. Distribution
functions are opaque during hard-kernel substitutions, including their args.
No process-dependent approximation is inferred here.
"""
import re


def propagator_mass(plan, flavor):
    return plan.get('calculation', {}).get('propagator_mass_symbols', {}).get(flavor, 'm_'+flavor)


def parse(plan, *, aliases=None, translate=None):
    aliases = {'m_'+flavor:name for flavor, name in
               plan['calculation'].get('propagator_mass_symbols', {}).items()} | (aliases or {})
    translate = translate or (lambda text: text)
    result = {'numerator': [], 'denominator': []}
    for approximation in plan['calculation'].get('approximations', []):
        for part in str(approximation).split(';'):
            match = re.fullmatch(r'\s*(numerator|denominator)\s*:\s*(.+)', part)
            if match is None:
                if re.match(r'\s*(?:numerator|denominator)\b',part):
                    raise ValueError('硬核替换没有使用可执行格式：'+part+
                        '；请写为 numerator: 变量=表达式 或 denominator: 变量=表达式。'
                        'substitutions 等说明文字不会执行。')
                continue
            text = match[2]
            if '=' not in text and re.search(r'\b(?:retained|keep|preserved)\b|保留', text, re.I):
                continue
            mapping = {}
            for assignment in text.split(','):
                item = re.fullmatch(r'\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+?)\s*', assignment)
                if item is None:
                    raise ValueError('近似替换须写为变量=表达式；说明文字请单列：' + part)
                key, value = item.groups()
                mapping[aliases.get(key, key)] = translate(value)
            result[match[1]].append(mapping)
    return result


def bind(operations, read):
    from symbolic.engine_api import scalar as sp
    result = []
    for operation in operations:
        mapping = {read(key): read(value) for key, value in operation.items()}
        if any(not isinstance(key, sp.Symbol) or isinstance(value, sp.MatrixBase)
               for key, value in mapping.items()):
            raise ValueError('Hard approximations require scalar variables and expressions')
        result.append(mapping)
    return result


def _protect(value, distributions, reserved=()):
    from symbolic.engine_api import scalar as sp, substitute
    protected = {}
    used = {str(symbol) for symbol in value.free_symbols} | set(reserved)
    names = set(distributions)

    def visit(node):
        name = str(node) if isinstance(node, sp.Symbol) else getattr(node, 'get_name', lambda: None)()
        if name is None:
            name = getattr(getattr(node, 'func', None), '__name__', None)
        if name in names:
            if node not in protected:
                token = '_hard_lcda_' + str(len(protected))
                while token in used:
                    token += '_'
                used.add(token)
                protected[node] = sp.Symbol(token)
            return
        for argument in getattr(node, 'args', ()):
            visit(argument)

    for component in list(value) if isinstance(value, sp.MatrixBase) else [value]:
        visit(component)
    return (substitute(value, protected) if protected else value), {token: node for node, token in protected.items()}


def free_symbols(value, *, distributions=()):
    """Symbols outside opaque distribution factors, for hard-kernel checks."""
    masked, restore = _protect(value, distributions)
    return masked.free_symbols - set(restore)


def apply(value, operations, *, distributions=()):
    from symbolic.engine_api import substitute
    if not operations:
        return value
    reserved = {str(symbol) for operation in operations for left, right in operation.items()
                for symbol in left.free_symbols | right.free_symbols}
    result, restore = _protect(value, distributions, reserved)
    for operation in operations:
        result = substitute(result, operation)
    return substitute(result, restore) if restore else result
