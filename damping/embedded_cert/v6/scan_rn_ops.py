"""Flag up()/dn() calls whose argument contains >= 2 inexact arithmetic operations not wrapped in a directed call."""
import ast, sys
DIRECTED = {"up", "dn", "sqrt_up", "sqrt_dn", "fup", "fdn", "log1p_up", "p32_up", "p32_dn"}
EXACT_CONST = {2.0, 0.5, 4.0, 8.0, 64.0, 0.25, 16.0, 2, 4, 8, 1.0, 1}
def fname(f):
    if isinstance(f, ast.Name): return f.id
    if isinstance(f, ast.Attribute): return f.attr
    return ""
def count(n):
    """inexact BinOps in n, not descending into directed calls"""
    if isinstance(n, ast.Call) and fname(n.func) in DIRECTED:
        return 0
    c = 0
    if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.MatMult)):
        exact = False
        if isinstance(n.op, ast.Mult):
            for s in (n.left, n.right):
                if isinstance(s, ast.Constant) and s.value in EXACT_CONST: exact = True
        if isinstance(n.op, ast.Pow) and isinstance(n.left, ast.Constant): exact = True   # 2.0 ** -40 etc
        if isinstance(n.op, ast.Sub) and isinstance(n.left, ast.Constant) and n.left.value == 1: exact = False
        c += 0 if exact else 1
    for ch in ast.iter_child_nodes(n):
        c += count(ch)
    return c
for fn in sys.argv[1:]:
    src = open(fn).read()
    try:
        tree = ast.parse(src)
    except SyntaxError as e:
        print(fn, "SYNTAX", e); continue
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and fname(node.func) in ("up", "dn") and node.args:
            k = count(node.args[0])
            if k >= 2:
                print("%s:%d: %d ops: %s" % (fn, node.lineno, k, ast.get_source_segment(src, node)[:150]))
