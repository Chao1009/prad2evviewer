#!/usr/bin/env python
"""LMS batch gain correction for the 2.24 GeV H2 runs (plan_v4_calibration D6/D7, slice 3).

Sign convention: `factors_for` returns the ENERGY MULTIPLIER F, matching the C++ replay
(gain_factor.h:27 `new_adc2mev = old_adc2mev * corr.ModuleGain(...)`, and :370-376 corr =
ref_gain_W / gain_W). Hence F = <gain_W>_run / gain_W(batch): a batch where the LMS says the
module reads high (gain_W above its run mean) gets F < 1. split_job multiplies member energies by F.
Reference PMTs: ref_PMT digits 1-3 -> LMS index d-1 (gain_factor.h:178-187; default 23 = LMS2,3);
here REF_PMT = 12 (LMS1,2, plan D6). The reference channels are averaged first (zeros dropped), then
divided into the run mean (D6); the C++ averages the per-channel ratios instead (second order).
gain_W == 0 = failed fit -> F = 1 for that (batch, module). Rows: W number n is gain_W row n-1.

CLI: drift | coverage | verdict <v3 root> <lms root> [<v3 batch root> <lms batch root>] | --selftest
Verdict rows go to V4/lms_verdict_20261219.tsv (separate from the drift table).
"""
import os, sys, re, glob, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PY = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DB = os.path.abspath(os.path.join(PY, "..", "..", "database"))
LMS_DIR_DEFAULT = os.path.join(DB, "gain_factor", "gain_correction")
SCAN = os.path.join(PY, "output", "energy_resolution", "scan", "2p24GeV_H2")
RUNS = (25228, 25257, 25260, 25299, 25320)
REF_PMT = 12
SIG_EV = 1.746      # sigma/E at 2.24 GeV, percent
DRIFT_TSV = os.path.join(HERE, "lms_drift_20261219.tsv")
VERDICT_TSV = os.path.join(HERE, "lms_verdict_20261219.tsv")


_CACHE = {}


def _load(run, lms_dir=None):
    path = os.path.join(lms_dir or LMS_DIR_DEFAULT, "prad_%06d_gain_corr.root" % run)
    if path not in _CACHE:
        _CACHE[path] = _load_file(path)
    return _CACHE[path]


def _load_file(path):
    if not os.path.exists(path):
        return None
    import uproot
    with uproot.open(path) as f:
        t = f["gain_corr"]
        a = t.arrays(["event_num_start", "event_num_end", "gain_W"], library="np")
    o = np.argsort(a["event_num_start"], kind="stable")
    return (a["event_num_start"][o].astype(np.int64), a["event_num_end"][o].astype(np.int64),
            np.asarray(a["gain_W"], dtype=np.float64)[o])      # [nb, 1156, 3]


def ref_average(gw, ref_pmt=REF_PMT):
    """gw [nb,nrow,3] -> [nb,nrow] mean over the ref PMTs with gain>0; 0 where none is valid."""
    idx = [int(c) - 1 for c in str(ref_pmt) if c in "123"]
    sel = gw[:, :, idx]
    ok = sel > 0
    n = ok.sum(-1)
    return np.where(n > 0, np.where(ok, sel, 0).sum(-1) / np.maximum(n, 1), 0.0)


def factor_matrix(g):
    """g [nb,nrow] averaged gain (0 = failed) -> energy multiplier F [nb,nrow]."""
    ok = g > 0
    cnt = ok.sum(0)
    mean = np.where(cnt > 0, np.where(ok, g, 0).sum(0) / np.maximum(cnt, 1), 1.0)
    return np.where(ok, mean[None, :] / np.where(ok, g, 1.0), 1.0)


def _row(name):
    m = re.fullmatch(r"W(\d+)", str(name))
    return int(m.group(1)) - 1 if m else -1


def factors_for(run, names, lms_dir=None):
    d = _load(run, lms_dir)
    if d is None:
        return None
    starts, _, gw = d
    if not len(names):
        return starts, np.ones((len(starts), 0))
    Fm = factor_matrix(ref_average(gw))
    F = np.ones((len(starts), len(names)))
    for j, n in enumerate(names):
        r = _row(n)
        if 0 <= r < Fm.shape[1]:
            F[:, j] = Fm[:, r]
    return starts, F


def batch_index(starts, ev_number):
    """Last batch with event_num_start <= ev; before the first -> 0 (gain_factor.h:219-227)."""
    starts = np.asarray(starts)
    i = np.searchsorted(starts, np.asarray(ev_number), side="right") - 1
    return np.clip(i, 0, len(starts) - 1)


def wilson(k, n, z=1.0):
    if n <= 0:
        return float("nan"), float("nan"), float("nan")
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, max(0.0, c - h), min(1.0, c + h)


def _pwo4_rows(run):
    z = np.load(os.path.join(SCAN, "run_%d.npz" % run))
    nm, pw = z["mod_name"], z["mod_pwo4"]
    return sorted({_row(n) for n, p in zip(nm, pw) if p and _row(n) >= 0})


def cmd_drift():
    out = ["# LMS within-run drift of the energy multiplier F (lms_corr.py drift, 20261219)",
           "# inputs: %s/prad_<run>_gain_corr.root (gain_W, LMS%s averaged), PbWO4 W modules listed in SCAN run_<run>.npz mod_pwo4"
           % (LMS_DIR_DEFAULT, REF_PMT),
           "# drift = per-module std over valid batches of F (percent); quad = sqrt(s^2+d^2)-s with s=%.3f %%, d = median or p99 drift;"
           % SIG_EV,
           "# zero_frac = fraction of (batch, W module) entries whose ref-averaged gain_W is 0 (failed fit), Wilson 68 %",
           "run\tn_batches\tn_modules\tdrift_med_pct\tdrift_p90_pct\tdrift_p99_pct\tzero_frac\tzero_lo\tzero_hi\tquad_med_pct\tquad_p99_pct"]
    for run in RUNS:
        d = _load(run)
        if d is None:
            out.append("%d\tNA" % run); continue
        starts, _, gw = d
        g = ref_average(gw)
        F = factor_matrix(g)
        rows = [r for r in _pwo4_rows(run) if r < g.shape[1]]
        gs, Fs = g[:, rows], F[:, rows]
        ok = gs > 0
        n_ok = ok.sum(0)
        use = n_ok >= 2
        rms = np.array([np.std(Fs[ok[:, j], j]) for j in np.where(use)[0]]) * 100
        k, n = int((~ok).sum()), ok.size
        p, lo, hi = wilson(k, n)
        q = lambda d_: math.sqrt(SIG_EV ** 2 + d_ ** 2) - SIG_EV
        m, p90, p99 = np.percentile(rms, [50, 90, 99])
        out.append("%d\t%d\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.5f\t%.5f" %
                   (run, len(starts), int(use.sum()), m, p90, p99, p, lo, hi, q(m), q(p99)))
    open(DRIFT_TSV, "w").write("\n".join(out) + "\n")
    print("\n".join(out))


def cmd_coverage(quiet=False):
    res = []
    for run in RUNS:
        d = _load(run)
        z = np.load(os.path.join(SCAN, "run_%d.npz" % run))
        ev, sp = z["ev_number"], z["ev_split"]
        s, e = d[0], d[1]
        typ = int(np.median(e - s))
        lo, hi = s[0], max(s[-1] + typ, e[-1])
        inside = (ev >= lo) & (ev <= hi)
        line = "run %d: batches %d, first start %d, last end %d, typical len %d, SCAN ev [%d, %d]; inside %.4f %%" % (
            run, len(s), s[0], e[-1], typ, ev.min(), ev.max(), 100 * inside.mean())
        per = []
        for u in np.unique(sp):
            m = sp == u
            per.append("%d:%.2f" % (u, 100 * inside[m].mean()))
        if not quiet:
            print(line); print("   per split (%): " + " ".join(per))
        res.append((run, inside.mean(), int(inside.sum()), inside.size, min(inside[sp == u].mean() for u in np.unique(sp))))
    return res


def _splits(root):
    p = os.path.join(root, "2p24GeV_H2", "splits.tsv")
    L = [l.rstrip("\n").split("\t") for l in open(p)]
    h = L[0]
    return {(r[h.index("run")], r[h.index("split")]): (float(r[h.index("res_cb_oos")]), float(r[h.index("mu_ep_oos")]))
            for r in L[1:] if r[h.index("path")] == "g16" and r[h.index("variant")] == "all"}


def paired(a_root, b_root):
    A, B = _splits(a_root), _splits(b_root)
    keys = sorted(set(A) & set(B))
    d = np.array([[B[k][0] - A[k][0], B[k][1] - A[k][1]] for k in keys])
    n = len(d)
    mean, se = d.mean(0), d.std(0, ddof=1) / math.sqrt(n)
    return n, mean, se


def cmd_verdict(args):
    pairs = [("even_odd_cross_fit", args[0], args[1])]
    if len(args) >= 4:
        pairs.append(("batch_split", args[2], args[3]))
    out = ["# D7 verdict rows (lms_corr.py verdict): LMS minus v3, paired per (run, split), path g16 variant all, columns res_cb_oos / mu_ep_oos",
           "# accept if dsig <= 0 within SE (dsig <= SE) and |dmu| <= 2 SE; se = sd/sqrt(n) of paired differences",
           "kind\tn_pairs\tdsig_oos\tdsig_se\tdmu_oos\tdmu_se\taccept"]
    for kind, a, b in pairs:
        n, m, se = paired(a, b)
        acc = (m[0] <= se[0]) and (abs(m[1]) <= 2 * se[1])
        out.append("%s\t%d\t%.5f\t%.5f\t%.5f\t%.5f\t%s" % (kind, n, m[0], se[0], m[1], se[1], "yes" if acc else "no"))
    print("\n".join(out))
    open(VERDICT_TSV, "a").write("\n".join(out) + "\n")


def selftest():
    fails = 0
    def chk(name, ok, msg=""):
        nonlocal fails
        print(("PASS " if ok else "FAIL ") + name + (" " + msg if msg else ""))
        fails += (not ok)
    st = np.array([100, 200, 300])
    chk("test_lookup", list(batch_index(st, [50, 100, 250, 999999])) == [0, 0, 1, 2])
    gw = np.zeros((3, 4, 3)); gw[:, 0, :2] = [[1.0], [1.01], [0.99]]; gw[1, 1, :2] = 1.0; gw[0, 1, :2] = 0.0
    F = factor_matrix(ref_average(gw))
    chk("test_zero_gain", F[0, 1] == 1.0 and F[1, 1] == 1.0 and F[0, 2] == 1.0 and abs(F[1, 0] - 1 / 1.01) < 1e-12,
        "F[:,0]=%s" % F[:, 0])
    if all(os.path.exists(os.path.join(SCAN, "run_%d.npz" % r)) for r in RUNS) and all(_load(r) is not None for r in RUNS):
        c = cmd_coverage(quiet=True)
        worst = min(x[1] for x in c)
        chk("test_join", worst > 0.99, "worst run coverage %.4f %% (%s)" % (100 * worst, ", ".join("%d:%.3f" % (x[0], 100 * x[1]) for x in c)))
    else:
        chk("test_join", False, "SCAN npz or LMS files missing")
    return fails


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a or a[0] == "--selftest":
        sys.exit(1 if selftest() else 0)
    {"drift": lambda: cmd_drift(), "coverage": lambda: cmd_coverage(),
     "verdict": lambda: cmd_verdict(a[1:])}[a[0]]()
