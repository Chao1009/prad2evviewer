#!/usr/bin/env python3
"""period_gains.py -- V3 of plan_v4_calibration_20261219 (D8, D9, D11): per-run vs period-pooled vs all-pooled 2.24 GeV H2 gains.

    cd pyscripts; source setup_env.sh; MPLBACKEND=Agg python3 waveform_analysis/energy_resolution/v4/period_gains.py analyse \
        --run <root> --period <root> --all <root>          # roots hold 2p24GeV_H2/{gains,summary,splits}.tsv; --set GAIN_PERIODS in BM
    python3 .../period_gains.py periods                    # period map with rcdb times and the exact --set strings
    python3 .../period_gains.py --selftest

Arms: run = BM per-run solve (v3 default), period = runs of one general.json period pooled, all = all five runs pooled.
Gains g are gains.tsv rows with moller = 0, nonlinear = 0.  Rings = BM.REGION_NAMES via BM.module_regions on the hycal_map.json geometry
(le2_gain_consistency.geometry, PbWO4 only).  Run 24937 never enters.  Fractions carry Wilson 68 % intervals.
L2 bound: le2_gain_consistency.bound_tables method, imported helpers (mad, _mad_boot, ratio_table, normalise, run_G, load_calib, const_chi2),
cross ratio R = G(2.24)/G(3.49) with G(2.24) the 1/sigma^2-weighted average over le2.RUNS['2p24GeV_H2'] of factor x g of the ARM; the 3.49 side and its
run-pair baseline are the le2 ones (energy_resolution/3p49GeV_H2/gains.tsv, tag 'raw'); noise baseline = the arm's own 25228/25257 pair
(for pooled arms the pair differs only by calibration factors/period solves, so the subtracted noise shrinks and the bound is an upper bound).
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WA = HERE.parents[1]
PYS = WA.parent
LE = WA / "pileup_analysis" / "low_energy"
for p in (WA, PYS, LE):
    sys.path.insert(0, str(p))
import energy_resolution_benchmark as BM              # noqa: E402
import le2_gain_consistency as L2                     # noqa: E402

STAMP = "20261219"
GENERAL = PYS.parent.parent / "database" / "runinfo" / "general.json"
RCDB = PYS / "notes" / "rcdb_runs_prad2_20261117.tsv"
RT = "2p24GeV_H2"
RUNS5 = (25228, 25257, 25260, 25299, 25320)
EXCLUDE = {24937}
GATE = "g16"
NSEED_MIN = 1000
PMAX = 0.5                                            # data-constrained modules only in spreads (prior_frac)
NB = 2000
SEED = 20261219


# ---- periods ------------------------------------------------------------------------------------------------------------------------

def period_starts(path=GENERAL):
    """Sorted from_run of the configurations entries of general.json."""
    d = json.load(open(path))
    return sorted(int(c.get("from_run", c.get("run_number"))) for c in d["configurations"] if ("from_run" in c or "run_number" in c))


def period_map(runs, path=GENERAL):
    """{run: period id}; id = largest configurations from_run <= run (general.json trigger key)."""
    st = period_starts(path)
    return {r: max(s for s in st if s <= r) for r in runs}


def run_times(runs):
    """{run: (start, end)} strings from the rcdb table."""
    out = {}
    for line in open(RCDB):
        f = line.rstrip("\n").split("\t")
        if f[0].isdigit() and int(f[0]) in runs:
            out[int(f[0])] = (f[1], f[2])
    return out


def groups(runs, mode):
    """Run groups with at least two runs: mode 'period' (by period id) or 'all'."""
    runs = sorted(r for r in runs if r not in EXCLUDE)
    if mode == "all":
        return [tuple(runs)] if len(runs) > 1 else []
    pm = period_map(runs)
    g = {}
    for r in runs:
        g.setdefault(pm[r], []).append(r)
    return [tuple(v) for v in g.values() if len(v) > 1]


def periods_set_string(runs=RUNS5):
    """(period arm, all arm) exact `--set` values for BM."""
    f = lambda gs: "GAIN_PERIODS=(" + "".join(f"({', '.join(map(str, g))}),".replace(",)", ",)") + " " for g in gs).rstrip() + ")"
    return f(groups(runs, "period")), f(groups(runs, "all"))


def cmd_periods():
    pm, tm = period_map(RUNS5), run_times(set(RUNS5))
    print("run  period  start  end")
    for r in RUNS5:
        print(r, pm[r], *tm.get(r, ("?", "?")))
    a, b = periods_set_string()
    print(f'period arm: --set "{a}"')
    print(f'all arm:    --set "{b}"')


# ---- inputs -------------------------------------------------------------------------------------------------------------------------

def load_root(root):
    """{run: {module: (g, sigma_g, prior_frac, n_seed)}} of <root>/2p24GeV_H2/gains.tsv, moller = 0 and nonlinear = 0."""
    out = {}
    with open(Path(root) / RT / "gains.tsv") as fh:
        ix = {h: i for i, h in enumerate(fh.readline().split())}
        for line in fh:
            f = line.split()
            if int(f[ix["moller"]]) or int(f[ix["nonlinear"]]):
                continue
            r = int(f[ix["run"]])
            if r not in EXCLUDE:
                out.setdefault(r, {})[f[ix["module"]]] = (float(f[ix["g"]]), float(f[ix["sigma_g"]]), float(f[ix["prior_frac"]]), int(f[ix["n_seed"]]))
    return out


def load_summary(root, gate=GATE):
    """(res_cb_oos, se, n_used) pooled over runs and splits from summary.tsv, path = gate."""
    with open(Path(root) / RT / "summary.tsv") as fh:
        ix = {h: i for i, h in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ix["path"]] == gate:
                return float(f[ix["res_cb_oos"]]), float(f[ix["res_cb_oos_se"]]), int(float(f[ix["n_used"]]))
    return np.nan, np.nan, 0


def load_splits(root, gate=GATE):
    """{run: (mean res_cb_oos, SE = std/sqrt(n), n splits)} from splits.tsv, path = gate, variant all."""
    vals = {}
    with open(Path(root) / RT / "splits.tsv") as fh:
        ix = {h: i for i, h in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ix["path"]] == gate and f[ix["variant"]] == "all" and int(f[ix["run"]]) not in EXCLUDE:
                v = float(f[ix["res_cb_oos"]])
                if np.isfinite(v):
                    vals.setdefault(int(f[ix["run"]]), []).append(v)
    return {r: (float(np.mean(v)), float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else np.nan, len(v)) for r, v in vals.items()}


# ---- statistics ---------------------------------------------------------------------------------------------------------------------

def rsigma(x):
    """Robust sigma = 1.4826 x MAD (le2.mad)."""
    return 1.4826 * L2.mad(np.asarray(x, float))


def rsigma_err(x, rng, nb=NB):
    """Bootstrap std of rsigma over the entries."""
    x = np.asarray(x, float)
    return float(1.4826 * np.std(L2._mad_boot(x, rng, nb))) if len(x) > 2 else np.nan


def bound_from(Rc, xa, xb, rng, nb=NB):
    """(bound, bootstrap err, mad_cross, mad_a, mad_b) = sqrt(max(0, MAD_c^2 - (MAD_a^2 + MAD_b^2)/4)) as le2.bound_tables (raw MADs)."""
    f = lambda c, a_, b_: np.sqrt(np.maximum(0.0, c ** 2 - (a_ ** 2 + b_ ** 2) / 4.0))
    mc, ma, mb = L2.mad(Rc), L2.mad(xa), L2.mad(xb)
    bs = f(L2._mad_boot(Rc, rng, nb), L2._mad_boot(xa, rng, nb), L2._mad_boot(xb, rng, nb))
    return float(f(mc, ma, mb)), float(np.std(bs)), mc, ma, mb


def wilson(k, n):
    """(p, lo, hi), 68 %."""
    return L2.wilson(k, n)


# ---- analysis -----------------------------------------------------------------------------------------------------------------------

def arm_run_G(gains, runs):
    """{run: {module: (G/median, sigma)}} factor x g per run through le2.run_G (no nl, per-run median normalisation)."""
    return {r: L2.run_G(RT, r, {r: {m: v[:3] for m, v in gains[r].items()}}, L2.load_calib(r)[0], False, (), True) for r in runs}


def l2_arm(gains, geo):
    """Per ring rows of the L2 bound of one arm, R = G(2.24)/G(3.49)."""
    runs = L2.RUNS[RT]
    Gr = arm_run_G(gains, runs)
    num, den = {}, {}
    for r in runs:
        for nm, (G, sG) in Gr[r].items():
            num[nm] = num.get(nm, 0.0) + G / sG ** 2
            den[nm] = den.get(nm, 0.0) + 1 / sG ** 2
    Gn = {nm: (num[nm] / den[nm], den[nm] ** -0.5) for nm in num}
    Gd, _ = L2.effective_G(L2.DEN, L2.RUNS[L2.DEN], False, None, True)
    R0, s0, ok = L2.ratio_table(Gn, Gd, list(geo["name"]))
    Rn, sn, _ = L2.normalise(R0, s0, ok)
    pa = L2.ratio_table(Gr[runs[0]], Gr[runs[1]], list(geo["name"]))
    pb = L2.pair_arrays(L2.DEN, geo, "raw")
    pop0 = ok & pa[2] & pb[2]
    rows = []
    for k, nm in enumerate(L2.RINGS):
        sel = pop0 & (geo["code"] == k)
        n = int(sel.sum())
        if n < 3:
            rows.append(dict(ring=nm, n=n, bound=np.nan, err=np.nan, mad_cross=np.nan, mad_a=np.nan, mad_b=np.nan))
            continue
        xa = pa[0][sel] / np.median(pa[0][sel])
        xb = pb[0][sel] / np.median(pb[0][sel])
        b, e, mc, ma, mb = bound_from(Rn[sel], xa, xb, np.random.default_rng(SEED + 100 * k))
        rows.append(dict(ring=nm, n=n, bound=b, err=e, mad_cross=mc, mad_a=ma, mad_b=mb))
    return rows


def spreads(arms, geo):
    """Per ring robust sigma of g_arm(run)/g_all - 1 over (module, run) for arms run and period; data-constrained modules (prior_frac <= PMAX
    in every arm and run), plus median sigma_g/g of the per-run arm. Rows (arm, ring, n, sigma, err)."""
    names = [str(n) for n in geo["name"]]
    code = dict(zip(names, geo["code"]))
    runs = [r for r in RUNS5 if all(r in a for a in arms.values())]
    mods = [m for m in names if all(m in a[r] and a[r][m][2] <= PMAX for a in arms.values() for r in runs)]
    out = []
    for arm in ("run", "period"):
        for k, nm in enumerate(L2.RINGS):
            ms = [m for m in mods if code[m] == k]
            d = np.array([arms[arm][r][m][0] / arms["all"][r][m][0] - 1 for m in ms for r in runs])
            rel = np.array([arms["run"][r][m][1] / arms["run"][r][m][0] for m in ms for r in runs])
            if len(d) < 3:
                out.append((arm, nm, len(ms), np.nan, np.nan, np.nan))
                continue
            out.append((arm, nm, len(ms), rsigma(d), rsigma_err(d, np.random.default_rng(SEED + k)), float(np.median(rel))))
    return out


def test_pooled_solve(run_g, pooled, runs=(25257, 25260)):
    """Modules with n_seed >= NSEED_MIN in both runs (per-run arm): pooled g within 2 sigma_g (per-run) of each per-run g; (k, n)."""
    mods = [m for m in run_g[runs[0]] if all(m in run_g[r] and run_g[r][m][3] >= NSEED_MIN for r in runs) and all(m in pooled[r] for r in runs)]
    k = sum(all(abs(pooled[r][m][0] - run_g[r][m][0]) <= 2 * run_g[r][m][1] for r in runs) for m in mods)
    return k, len(mods)


def analyse(roots, out):
    geo = L2.geometry()
    arms = {a: load_root(p) for a, p in roots.items()}
    rows, hdr = [], "table\tarm\tkey\tquantity\tvalue\tvalue_err\tn"
    add = lambda t, a, k, q, v, e, n: rows.append(f"{t}\t{a}\t{k}\t{q}\t{v:.6g}\t{e:.6g}\t{n}")
    for a, g in arms.items():
        for r in sorted(g):
            for nm, ring in zip(L2.RINGS, range(5)):
                gg = np.array([v[0] for m, v in g[r].items() if m in set(map(str, geo["name"][geo["code"] == ring])) and v[2] <= PMAX])
                if len(gg):
                    add("gain_ring", a, f"{r}/{nm}", "median_g", np.median(gg), 1.4826 * L2.mad(gg) / np.sqrt(len(gg)), len(gg))
    for arm, nm, n, s, e, rel in spreads(arms, geo):
        add("spread", arm, nm, "rsigma_vs_all_pct", 100 * s, 100 * e, n)
        add("spread", arm, nm, "median_sigma_g_over_g_pct", 100 * rel, np.nan, n)
    for a in ("period", "all"):
        k, n = test_pooled_solve(arms["run"], arms[a])
        p, lo, hi = wilson(k, n)
        add("pooled_solve", a, "25257+25260", "within_2sigma_pct", 100 * p, 100 * (hi - lo) / 2, n)
    for a in arms:
        for r in l2_arm(arms[a], geo):
            add("l2_bound", a, r["ring"], "bound_pct", 100 * r["bound"], 100 * r["err"], r["n"])
            add("l2_bound", a, r["ring"], "mad_cross_pct", 100 * r["mad_cross"], np.nan, r["n"])
    ref = None
    for a, p in roots.items():
        v, e, n = load_summary(p)
        ref = (v, e) if ref is None else ref
        add("sigma_over_E", a, "pool_g16", "res_cb_oos_pct", v, e, n)
        add("sigma_over_E", a, "pool_g16", "delta_vs_run_pct_quad", v - ref[0], float(np.hypot(e, ref[1])), n)
        for r, (m, se, ns) in sorted(load_splits(p).items()):
            add("sigma_over_E", a, str(r), "res_cb_oos_pct", m, se, ns)
    head = ["# period_gains.py " + STAMP + " (V3, plan_v4_calibration_20261219 D8): 2.24 GeV H2 gains per run / per period / all pooled",
            "# inputs: " + "; ".join(f"{a}={p}" for a, p in roots.items()),
            f"# switches: runs {RUNS5}; 24937 excluded; PbWO4 only; control gate {GATE}, variant all, res_cb_oos; spread/gain_ring modules prior_frac <= {PMAX};"
            f" pooled_solve n_seed >= {NSEED_MIN} in 25257 and 25260, |g_pool-g_run| <= 2 sigma_g(run); Wilson 68 % half-width as value_err; bootstrap nb={NB} seed={SEED}",
            "# l2_bound: le2_gain_consistency.bound_tables method (R=G(2.24)/G(3.49), tag raw, per-run median norm); noise from the arm's own 25228/25257 pair",
            "# sigma_over_E delta: quadrature of SEs (arms share events, so an upper bound on the SE of the difference)",
            hdr]
    Path(out).write_text("\n".join(head + rows) + "\n")
    print("\n".join(r for r in rows if r.startswith(("pooled_solve", "l2_bound", "sigma_over_E")) and ("pool_g16" in r or "bound_pct" in r or "pooled" in r)))
    print("wrote", out)


# ---- tests --------------------------------------------------------------------------------------------------------------------------

def selftest():
    pm = period_map([25228, 25257, 25260, 25299, 25320])
    assert pm[25257] == pm[25260] == 25255 and pm[25228] == 25200 and pm[25299] == 25292 and pm[25320] == 25311, pm
    assert len({pm[25228], pm[25257], pm[25299], pm[25320]}) == 4
    print("test_period_map ok", pm)
    a, b = periods_set_string()
    assert a == "GAIN_PERIODS=((25257, 25260),)" and b == "GAIN_PERIODS=((25228, 25257, 25260, 25299, 25320),)", (a, b)
    print("test_set_strings ok", a, b)
    rng = np.random.default_rng(1)
    x = rng.normal(0, 1, 20000)
    assert abs(rsigma(x) - 1) < 0.03, rsigma(x)
    n, s0, sn = 400, 0.02, 0.01                       # intrinsic scatter 2 %, run-pair noise: x = 1 + sqrt(2) sn z
    t = rng.normal(0, s0, n)
    xa = 1 + np.sqrt(2) * sn * rng.normal(size=n)
    xb = 1 + np.sqrt(2) * sn * rng.normal(size=n)
    Rc = 1 + t + sn / np.sqrt(2) * rng.normal(size=n) + sn / np.sqrt(2) * rng.normal(size=n)   # run-average noise sn/sqrt2 each side
    b, e, mc, ma, mb = bound_from(Rc, xa, xb, rng, 500)
    assert abs(b / (0.6745 * s0) - 1) < 0.25 and e > 0, (b, e)            # MAD of a gaussian = 0.6745 sigma
    print(f"test_bound ok bound {b:.4f} (expect {0.6745 * s0:.4f}) +- {e:.4f}")
    k, n_ = 17, 20
    p, lo, hi = wilson(k, n_)
    assert lo < p < hi and abs(p - 0.85) < 1e-9
    print("test_wilson ok", round(lo, 3), round(hi, 3))
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", nargs="?", choices=["analyse", "periods"], default="periods")
    ap.add_argument("--run"), ap.add_argument("--period"), ap.add_argument("--all")
    ap.add_argument("--out", default=str(HERE / f"period_gains_{STAMP}.tsv"))
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if a.cmd == "periods":
        return cmd_periods()
    analyse({"run": a.run, "period": a.period, "all": a.all}, a.out)


if __name__ == "__main__":
    main()
