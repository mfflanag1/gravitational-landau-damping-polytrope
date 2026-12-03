"""cert5 coverage / consistency checker.

Usage: python3 check_cover.py OUTPREFIX [REPLAY_FRACTION]

Checks, without trusting cover.py's bookkeeping:
 1. sources: SHA-256 of steady.py, core.py, cover.py equal the summary's start/end hashes;
    SHA-256 of the steady-state file equals the summary's.
 2. parameters, re-derived from the steady-state enclosure:
    F'(t_jx) < 0 (so s* < t_jx <= Xtop), Xtop < S_A <= t_K, R2_hi < Btop, and
    Btop equals the envelope top recomputed by core.Data.
 3. tiling: region A boxes are exactly the leaves of bisection trees of the regular grid
    of initial boxes covering [0,Xtop] x [0,S_A]; region B likewise for
    [0,Xtop] x [S_A,Btop].  (Recursive check: a box set tiles R iff it is {R} or it splits
    into the two halves of R under the split rule and each half is tiled.  This also
    proves disjointness.)  Independent of cover.py: the split rule is re-implemented.
 4. every record has status 'cert' or 'excl' (no 'FAIL').
 5. replay: every exclusion inequality is re-evaluated; a random fraction of the
    certified boxes is re-certified (same core.py arithmetic, fresh process).
"""
import sys, os, json, hashlib, random
from flint import arb, ctx

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import core


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def halves(R):
    a, b, c, d = R
    if (b - a) >= (d - c) and b - a > 1:
        m = (a + b) // 2
        return (a, m, c, d), (m, b, c, d)
    if d - c > 1:
        m = (c + d) // 2
        return (a, b, c, m), (a, b, m, d)
    return None


def inside(B, R):
    return R[0] <= B[0] and B[1] <= R[1] and R[2] <= B[2] and B[3] <= R[3]


def tiles(R, boxes):
    """boxes: list of tuples, all inside R."""
    if len(boxes) == 1 and boxes[0] == R:
        return True
    if not boxes:
        return False
    hv = halves(R)
    if hv is None:
        return False
    L, U = hv
    bl = [B for B in boxes if inside(B, L)]
    bu = [B for B in boxes if inside(B, U)]
    if len(bl) + len(bu) != len(boxes):
        return False          # a box straddles the split: not a leaf of this tree
    return tiles(L, bl) and tiles(U, bu)


def main():
    outp = sys.argv[1]
    frac = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    S = json.load(open(outp + '_summary.json'))
    ok = True

    def report(name, cond):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + name, flush=True)
        ok = ok and bool(cond)

    srcs = {f: sha(os.path.join(here, f)) for f in ('steady.py', 'core.py', 'cover.py')}
    report("source hashes = summary start hashes", srcs == S['sha_start'])
    report("summary start hashes = end hashes", S['sha_start'] == S['sha_end'])
    report("steady-state file hash", sha(S['steady']) == S['sha_steady'])
    report("summary says certified", S['certified'] is True)

    D = core.Data(S['steady'], S['init_exp'])
    ctx.prec = core.PREC_COVER
    side = S['side_units']
    report("side recomputed", D.side == side)
    jx = S['jx']
    report("F'(t_jx) < 0 certified  (=> s* < t_jx)", D.Fp[jx] < 0)
    report("Xtop >= t_jx, multiple of side", S['n_xtop'] >= jx * D.cell and S['n_xtop'] % side == 0)
    report("Xtop < S_A <= t_K", S['n_xtop'] < S['n_sa'] <= D.nK)
    report("Btop recomputed and > R2_hi", D.n_btop == S['n_btop'] and D.Btop > D.R2_hi)
    report("Btop > t_K", D.n_btop > D.nK)

    nx, nsa, nbt = S['n_xtop'], S['n_sa'], S['n_btop']
    for region, ylo, yhi in (('A', 0, nsa), ('B', nsa, nbt)):
        recs = [json.loads(l) for l in open(outp + '_%s.jsonl' % region)]
        st = {}
        for r in recs:
            st[r['st']] = st.get(r['st'], 0) + 1
        report("region %s statuses %s contain no FAIL" % (region, st), set(st) <= {'cert', 'excl'})
        report("region %s summary counts match records" % region,
               all(S['counts'][region].get(kk, 0) == st.get(kk, 0) for kk in ('cert', 'excl', 'FAIL')))
        init = [(i, i + side, j, j + side) for i in range(0, nx, side) for j in range(ylo, yhi, side)]
        groups = {R: [] for R in init}
        stray = 0
        for r in recs:
            B = tuple(r['box'])
            R = (B[0] // side * side, B[0] // side * side + side, (B[2] - ylo) // side * side + ylo,
                 (B[2] - ylo) // side * side + ylo + side)
            if R in groups and inside(B, R):
                groups[R].append(B)
            else:
                stray += 1
        report("region %s: all boxes inside an initial box" % region, stray == 0)
        bad = [R for R in init if not tiles(R, groups[R])]
        report("region %s: %d initial boxes exactly tiled by %d leaves" % (region, len(init), len(recs)), not bad)
        # replay
        random.seed(12345)
        nre = 0
        badre = 0
        for r in recs:
            a, b, c, d = r['box']
            if r['st'] == 'excl':
                Vs = core.V_lo_right(D, a, b, c, d)
                V0 = core.V_hi_left(D, a, b, 0)
                good = (Vs > V0) if region == 'A' else (Vs >= V0)
                if region == 'A':
                    good = good and c >= b
                nre += 1
                badre += (not good)
            elif r['st'] == 'cert' and random.random() < frac:
                nre += 1
                if region == 'A':
                    num, _ = core.N2_num_mono(D.box_avgs(a, b, c, d))
                    badre += (not (num > 0))
                else:
                    n_ahi = r['ahi']
                    Vb_lo = arb(core.V_lo_right(D, a, b, c, d).lower())
                    g1 = (n_ahi <= a and core.V_hi_left(D, a, b, n_ahi) <= Vb_lo) or n_ahi == b
                    Nb = core.N1_parts(D.box_avgs(a, b, c, d))
                    Na = core.N1_parts(D.box_avgs(a, b, n_ahi, n_ahi))
                    badre += (not (g1 and Nb.lower() > Na.upper() and n_ahi <= nsa))
        report("region %s: replayed %d boxes (all exclusions + %.0f%% of certified), failures %d" % (
            region, nre, 100 * frac, badre), badre == 0)
    print("CHECK", "PASSED" if ok else "FAILED")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
