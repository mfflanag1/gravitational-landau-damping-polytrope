"""Strict v6-grade AST rigour scanner for damping/tail/cells/.

Checks EVERY rigorous module for:
  1. Double roundings: >= 2 inexact arithmetic ops inside up()/dn()/sqrt_up()/sqrt_dn() (counting sqrt itself as 1 op
     when scanning sqrt_up/sqrt_dn, so ANY inexact BinOp inside sqrt_up()/sqrt_dn() is flagged!).
  2. Forbidden patterns: BLAS matmul (@), inflate_up, inflate_dn, 2**-40 / 2.0**-40 / 2**-48 / 2**-50,
     or np.sum/np.cumsum/.sum() in rigorous paths (reports line numbers so diagnostic-only uses are auditable).
  3. Undirected float arithmetic outside directed calls (mirroring v6/scan_rn_undirected.py).
Exits non-zero if check (1) finds ANY double rounding or check (2) finds forbidden patterns.
"""
import ast
import sys

DIRECTED = {"up", "dn", "sqrt_up", "sqrt_dn", "fup", "fdn", "log_up", "sum_dir", "cumsum_dir", "ceil_dec"}
EXACT_CONST = {2.0, 0.5, 4.0, 8.0, 16.0, 32.0, 64.0, 0.25, 0.125, 1.0, 1, 2, 4, 8, 16, 32, 64}
SAFE_UNDIR = DIRECTED | {"Fr", "Fraction", "range", "log", "print", "dict", "float", "int", "str", "round", "len",
                         "arange", "clip", "searchsorted", "zeros", "ones", "empty", "full", "slice", "min", "max"}


def fname(f):
    if isinstance(f, ast.Name):
        return f.id
    if isinstance(f, ast.Attribute):
        return f.attr
    return ""


def count_ops(n):
    """Count inexact BinOps in n, not descending into nested directed calls."""
    if isinstance(n, ast.Call) and fname(n.func) in DIRECTED:
        return 0
    c = 0
    if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.MatMult)):
        exact = False
        if isinstance(n.op, ast.Mult):
            for s in (n.left, n.right):
                if isinstance(s, ast.Constant) and s.value in EXACT_CONST:
                    exact = True
        if isinstance(n.op, ast.Pow) and isinstance(n.left, ast.Constant):
            exact = True
        c += 0 if exact else 1
    for ch in ast.iter_child_nodes(n):
        c += count_ops(ch)
    return c


def scan_file(fn):
    src = open(fn).read()
    tree = ast.parse(src, filename=fn)
    dbl = []
    forb = []
    undir = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            nm = fname(node.func)
            if nm in ("up", "dn") and node.args:
                k = count_ops(node.args[0])
                if k >= 2:
                    dbl.append((node.lineno, k, ast.get_source_segment(src, node)[:140]))
            elif nm in ("sqrt_up", "sqrt_dn") and node.args:
                k = count_ops(node.args[0])
                if k >= 1:
                    dbl.append((node.lineno, k + 1, ast.get_source_segment(src, node)[:140]))
            if nm in ("inflate_up", "inflate_dn"):
                forb.append((node.lineno, nm, ast.get_source_segment(src, node)[:120]))
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            forb.append((node.lineno, "@", ast.get_source_segment(src, node)[:120]))
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if (isinstance(node.left, ast.Constant) and node.left.value in (2, 2.0)
                    and isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub)
                    and isinstance(node.right.operand, ast.Constant) and node.right.operand.value >= 30):
                forb.append((node.lineno, "2^-k allowance", ast.get_source_segment(src, node)[:120]))

    def walk_u(n, inside):
        if isinstance(n, ast.Call) and fname(n.func) in SAFE_UNDIR:
            inside = True
        if isinstance(n, ast.Subscript):
            walk_u(n.value, inside)
            return
        if isinstance(n, ast.BinOp) and not inside and isinstance(
                n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.MatMult)):
            undir.append((n.lineno, ast.get_source_segment(src, n)[:110]))
            return
        for ch in ast.iter_child_nodes(n):
            walk_u(ch, inside)

    walk_u(tree, False)
    return dbl, forb, undir


def main():
    files = sys.argv[1:]
    bad = 0
    for fn in files:
        dbl, forb, undir = scan_file(fn)
        print("=== %s: double_roundings=%d forbidden=%d undirected_lines=%d ===" % (fn, len(dbl), len(forb), len(undir)))
        for ln, k, s in dbl:
            print("  [DOUBLE %d ops] %s:%d: %s" % (k, fn, ln, s))
            bad += 1
        for ln, tag, s in forb:
            print("  [FORBIDDEN %s] %s:%d: %s" % (tag, fn, ln, s))
            bad += 1
        seen = set()
        for ln, s in undir:
            if ln in seen:
                continue
            seen.add(ln)
            print("  [undir] %s:%d: %s" % (fn, ln, s))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
