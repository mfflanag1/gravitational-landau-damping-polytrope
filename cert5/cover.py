"""cert5 cover: certify the oscillator-convexity criterion that implies d_L T < 0 (Psi > 0).

Usage:
  python3 cover.py KNUM KDEN STEADY.json INIT_EXP SA_UNITS MAXDEPTH WORKERS OUTPREFIX

Region A (x0, s) in [0, Xtop] x [0, S_A]:   N''_{x0}(s) > 0, or box excluded because
          V_{x0}(s) > V_{x0}(0) on the whole box (then s >= s_max(x0): not needed).
Region B (x0, b) in [0, Xtop] x [S_A, Btop]: either V_{x0}(b) >= V_{x0}(0) on the box (no
          pair with this outer turning point), or N'_{x0}(b) > N'_{x0}(a_hi) where a_hi is
          certified to satisfy V_{x0}(a_hi) <= V_{x0}(b) (so a <= a_hi).
Box corners are integers in units NU = H/2^LEV.  INIT_EXP: initial box side 2^-INIT_EXP.
S_A = SA_UNITS * side.  Records: OUTPREFIX_A.jsonl, OUTPREFIX_B.jsonl, OUTPREFIX_summary.json.
"""
import sys, os, json, time, hashlib, multiprocessing as mp
from flint import arb, ctx
import core

SRC = ['steady.py', 'core.py', 'cover.py']
D = None
CFG = {}


def sha_sources():
    here = os.path.dirname(os.path.abspath(__file__))
    return {f: hashlib.sha256(open(os.path.join(here, f), 'rb').read()).hexdigest() for f in SRC}


def ceil_int(x):
    return int(x.upper().ceil().unique_fmpz())


def split(box):
    a, b, c, d = box
    if (b - a) >= (d - c) and b - a > 1:
        m = (a + b) // 2
        return [(a, m, c, d), (m, b, c, d)]
    if d - c > 1:
        m = (c + d) // 2
        return [(a, b, c, m), (a, b, m, d)]
    return None


def procA(box0):
    ctx.prec = core.PREC_COVER
    out = []
    stack = [(box0, 0)]
    while stack:
        box, dep = stack.pop()
        a, b, c, d = box
        if c >= b:
            Vs = core.V_lo_right(D, a, b, c, d)
            V0 = core.V_hi_left(D, a, b, 0)
            if Vs > V0:
                out.append(dict(r='A', box=box, st='excl', dep=dep, lb=str((Vs - V0).lower())))
                continue
        I = D.box_avgs(a, b, c, d)
        num, mono = core.N2_num_mono(I)
        if num > 0:
            out.append(dict(r='A', box=box, st='cert', dep=dep, mono=mono, lb=str(num.lower())))
            continue
        ch = split(box) if dep < CFG['maxdepth'] else None
        if ch is None:
            out.append(dict(r='A', box=box, st='FAIL', dep=dep, lb=str(num.lower())))
            continue
        for x in ch:
            stack.append((x, dep + 1))
    return out


def ahi_search(a, b, Vb_lo):
    """largest node index n (multiple of D.cell) in [0, a] with V_hi(n) <= Vb_lo; else None."""
    lo, hi = 0, a // D.cell
    if not (core.V_hi_left(D, a, b, 0) <= Vb_lo):
        return None
    while lo < hi:
        m = (lo + hi + 1) // 2
        if core.V_hi_left(D, a, b, m * D.cell) <= Vb_lo:
            lo = m
        else:
            hi = m - 1
    return lo * D.cell


def procB(box0):
    ctx.prec = core.PREC_COVER
    out = []
    stack = [(box0, 0)]
    while stack:
        box, dep = stack.pop()
        a, b, c, d = box
        Vb = core.V_lo_right(D, a, b, c, d)
        V0 = core.V_hi_left(D, a, b, 0)
        if Vb >= V0:
            out.append(dict(r='B', box=box, st='excl', dep=dep, lb=str((Vb - V0).lower())))
            continue
        Vb_lo = arb(Vb.lower())
        n_ahi = ahi_search(a, b, Vb_lo)
        if n_ahi is not None:
            # re-verify the a_hi inequality explicitly
            assert core.V_hi_left(D, a, b, n_ahi) <= Vb_lo
        else:
            n_ahi = b
        Nb = core.N1_parts(D.box_avgs(a, b, c, d))
        Na = core.N1_parts(D.box_avgs(a, b, n_ahi, n_ahi))
        marg = Nb - Na
        if marg > 0 and Nb.lower() > Na.upper():
            out.append(dict(r='B', box=box, st='cert', dep=dep, ahi=n_ahi, lb=str(marg.lower())))
            continue
        ch = split(box) if dep < CFG['maxdepth'] else None
        if ch is None:
            out.append(dict(r='B', box=box, st='FAIL', dep=dep, ahi=n_ahi, lb=str(marg.lower())))
            continue
        for x in ch:
            stack.append((x, dep + 1))
    return out


def main():
    global D, CFG
    knum, kden, steady_path, init_exp, sa_units, maxdepth, workers, outp = sys.argv[1:9]
    knum, kden, init_exp, sa_units, maxdepth, workers = map(int, (knum, kden, init_exp, sa_units, maxdepth, workers))
    sha0 = sha_sources()
    sha_steady = hashlib.sha256(open(steady_path, 'rb').read()).hexdigest()
    t0 = time.time()
    D = core.Data(steady_path, init_exp)
    assert D.k == [knum, kden]
    CFG = dict(maxdepth=maxdepth)
    side = D.side
    # Xtop: first node with F'(t_j) < 0 certified, rounded up to a multiple of side
    jx = next(j for j in range(D.K + 1) if D.Fp[j] < 0)
    n_xtop = ((jx * D.cell + side - 1) // side) * side
    n_sa = sa_units * side
    assert n_sa > n_xtop, "S_A must exceed Xtop"
    assert n_sa < D.nK, "S_A must lie below the last ODE node"
    log = open(outp + '.log', 'a')

    def L(msg):
        line = "[%7.1fs] %s" % (time.time() - t0, msg)
        print(line, flush=True); log.write(line + "\n"); log.flush()

    L("k=%d/%d H=2^-%d K=%d NU=2^-%d side=2^-%d  Xtop=%s (node %d, F'<0)  S_A=%s  Btop=%s  R2_hi=%s" % (
        knum, kden, D.HEXP, D.K, D.NU_EXP, init_exp, n_xtop * D.NU, jx, n_sa * D.NU, D.Btop, D.R2_hi))
    boxesA = [(i, i + side, j, j + side) for i in range(0, n_xtop, side) for j in range(0, n_sa, side)]
    boxesB = [(i, i + side, j, j + side) for i in range(0, n_xtop, side) for j in range(n_sa, D.n_btop, side)]
    counts = {}
    ctxmp = mp.get_context('fork')
    for region, boxes, fn in (('A', boxesA, procA), ('B', boxesB, procB)):
        fout = open(outp + '_%s.jsonl' % region, 'w')
        n = 0
        cnt = dict(cert=0, excl=0, FAIL=0)
        with ctxmp.Pool(workers) as pool:
            for recs in pool.imap_unordered(fn, boxes, chunksize=1):
                for r in recs:
                    cnt[r['st']] += 1
                    fout.write(json.dumps(r) + "\n")
                n += 1
                if n % 50 == 0 or n == len(boxes):
                    fout.flush()
                    L("region %s: %d/%d initial boxes done; %s" % (region, n, len(boxes), cnt))
        fout.close()
        counts[region] = cnt
    sha1 = sha_sources()
    certified = all(counts[r]['FAIL'] == 0 for r in counts) and sha0 == sha1
    summ = dict(k=[knum, kden], steady=steady_path, sha_steady=sha_steady, HEXP=D.HEXP, LEV=core.LEV,
                NU_EXP=D.NU_EXP, PREC_COVER=core.PREC_COVER, init_exp=init_exp, side_units=side,
                n_xtop=n_xtop, jx=jx, n_sa=n_sa, n_btop=D.n_btop, R2_hi=str(D.R2_hi), maxdepth=maxdepth,
                workers=workers, counts=counts, certified=certified, sha_start=sha0, sha_end=sha1,
                runtime_s=round(time.time() - t0, 1), cmd=" ".join(sys.argv))
    json.dump(summ, open(outp + '_summary.json', 'w'), indent=1)
    L("SUMMARY %s" % json.dumps(summ))


if __name__ == "__main__":
    main()
