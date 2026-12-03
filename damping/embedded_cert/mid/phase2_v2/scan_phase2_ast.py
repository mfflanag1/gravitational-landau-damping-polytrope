"""AST & hygiene auditor for Phase 2 v2 production scripts (`nc_strip.py`, `one_lambda_cell.py`, `phase2_sweep.py`, `verify_phase2_tiling.py`).

Checks:
  1. Zero double roundings inside up()/dn() (exact v6/scan_rn_ops.py rules);
  2. Zero BLAS '@' (ast.MatMult) anywhere in production scripts;
  3. Zero '2^-40' / '2 ** -40' / 'inflate_' allowances;
  4. Zero undirected float reductions (np.sum / np.cumsum / np.dot / np.matmul / np.einsum);
  5. Exact 64-hex SHA-256 match of all 5 frozen dependencies (4 Track A v4 modules + phase2_v2/nc_strip.py).
"""
import ast
import json
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import one_lambda_cell as olc  # noqa: E402
from nc_strip import PINNED_V4, ROOT, sha  # noqa: E402

DIRECTED = {"up", "dn", "sqrt_up", "sqrt_dn", "fup", "fdn", "log1p_up", "p32_up", "p32_dn"}
EXACT_CONST = {2.0, 0.5, 4.0, 8.0, 64.0, 0.25, 16.0, 2, 4, 8, 1.0, 1}
TARGETS = [
    os.path.join(HERE, "nc_strip.py"),
    os.path.join(HERE, "one_lambda_cell.py"),
    os.path.join(HERE, "phase2_sweep.py"),
    os.path.join(HERE, "verify_phase2_tiling.py"),
]


def _fname(f):
    if isinstance(f, ast.Name):
        return f.id
    if isinstance(f, ast.Attribute):
        return f.attr
    return ""


def _count_ops(n):
    if isinstance(n, ast.Call) and _fname(n.func) in DIRECTED:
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
        if isinstance(n.op, ast.Sub) and isinstance(n.left, ast.Constant) and n.left.value == 1:
            exact = False
        c += 0 if exact else 1
    for ch in ast.iter_child_nodes(n):
        c += _count_ops(ch)
    return c


def audit_file(fn):
    src = open(fn).read()
    tree = ast.parse(src)
    double_round = []
    matmul = []
    forbidden_red = []
    allowances = []
    for ln, line in enumerate(src.splitlines(), 1):
        code = line.split("#", 1)[0]
        if ("2.0 ** -40" in code) or ("2**-40" in code) or ("inflate_" in code):
            allowances.append("%s:%d: %s" % (os.path.basename(fn), ln, line.strip()))
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and _fname(node.func) in ("up", "dn") and node.args:
            k = _count_ops(node.args[0])
            if k >= 2:
                double_round.append("%s:%d: %d ops: %s" % (
                    os.path.basename(fn), node.lineno, k, ast.get_source_segment(src, node)[:120]
                ))
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            matmul.append("%s:%d: %s" % (os.path.basename(fn), node.lineno, ast.get_source_segment(src, node)[:120]))
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            if _fname(node.func.value) == "np" and node.func.attr in ("sum", "cumsum", "dot", "matmul", "einsum"):
                forbidden_red.append("%s:%d: np.%s" % (os.path.basename(fn), node.lineno, node.func.attr))
    return dict(
        file=os.path.basename(fn),
        double_roundings=double_round,
        blas_matmul=matmul,
        forbidden_np_reductions=forbidden_red,
        allowances_2m40=allowances,
        issues=len(double_round) + len(matmul) + len(forbidden_red) + len(allowances),
    )


def main():
    per_file = [audit_file(fn) for fn in TARGETS]
    dep_checks = {}
    for rel, exp in PINNED_V4.items():
        actual = sha(os.path.join(ROOT, rel))
        dep_checks[rel] = dict(expected=exp, actual=actual, ok=(actual == exp))
    nc_rel = "damping/embedded_cert/mid/phase2_v2/nc_strip.py"
    nc_act = sha(os.path.join(ROOT, nc_rel))
    dep_checks[nc_rel] = dict(expected=olc.PINNED_NC_STRIP_SHA256, actual=nc_act, ok=(nc_act == olc.PINNED_NC_STRIP_SHA256))
    total_issues = sum(r["issues"] for r in per_file) + sum(0 if v["ok"] else 1 for v in dep_checks.values())
    res = dict(ok=(total_issues == 0), total_issues=total_issues, files=per_file, pinned_deps=dep_checks)
    print(json.dumps(res, indent=1))
    out_p = os.path.join(HERE, "logs", "scan_phase2_ast.json")
    os.makedirs(os.path.dirname(out_p), exist_ok=True)
    json.dump(res, open(out_p, "w"), indent=1)
    if total_issues != 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
