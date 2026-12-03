"""List float arithmetic BinOps that are NOT inside a directed call (candidates for an undirected bound)."""
import ast, sys
DIRECTED = {"up", "dn", "sqrt_up", "sqrt_dn", "fup", "fdn", "log1p_up", "p32_up", "p32_dn", "Fr", "Fraction", "range", "log", "print", "dict", "float", "int", "str"}
def fname(f):
    if isinstance(f, ast.Name): return f.id
    if isinstance(f, ast.Attribute): return f.attr
    return ""
out = []
def walk(n, src, fn, inside):
    if isinstance(n, ast.Call) and fname(n.func) in DIRECTED:
        inside = True
    if isinstance(n, (ast.Subscript,)):
        # index arithmetic is integer
        walk(n.value, src, fn, inside); return
    if isinstance(n, ast.BinOp) and not inside and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.MatMult)):
        out.append((fn, n.lineno, ast.get_source_segment(src, n)[:110]))
        return
    for ch in ast.iter_child_nodes(n):
        walk(ch, src, fn, inside)
for fn in sys.argv[1:]:
    src = open(fn).read()
    walk(ast.parse(src), src, fn, False)
seen = set()
for fn, ln, s in out:
    if (fn, ln) in seen: continue
    seen.add((fn, ln))
    print("%s:%d: %s" % (fn, ln, s))
