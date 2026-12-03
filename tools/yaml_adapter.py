"""Identifier renaming for restricted arithmetic data; no physics compiler."""
import ast


def rename(expression, aliases):
    """Rename identifiers in arithmetic data, never execute the expression."""
    if type(expression) is int:
        return str(expression)
    if not isinstance(expression, str):
        raise ValueError('动量和策略表达式必须是字符串或整数')
    expression = expression.replace('^', '**')
    tree = ast.parse(expression, mode='eval')
    allowed = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Name, ast.Load, ast.Constant,
               ast.Call, ast.Attribute, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.USub, ast.UAdd)
    if any(not isinstance(n, allowed) for n in ast.walk(tree)):
        raise ValueError('不支持的算术表达式：' + expression)
    for node in ast.walk(tree):
        if isinstance(node,ast.Attribute) and node.attr!='T':raise ValueError('Only matrix transpose is allowed')
        if isinstance(node, ast.Call) and (not isinstance(node.func, ast.Name) or node.keywords):
            raise ValueError('不支持的函数表达式：' + expression)
        if isinstance(node, ast.Name):
            node.id = aliases.get(node.id, node.id)
    return ast.unparse(tree)

