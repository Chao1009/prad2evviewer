#!/usr/bin/env python3
"""red_energy.py -- energy reducer of farm_scan (D6): reduces a BM report directory made with BM.THR_DUMP = True at the control gate.

Input : report_dir = <report root>/<bm_rt>/ holding splits.tsv, regions_splits.tsv and thr_clusters.npz (keys hz, ebeam, run, split, seed,
        e, e_oos, used, used_oos, ref, ref_oos, x, y, ...; seed = module index of hycal_map.json, all modules incl. lead glass).
Output: energy_reduce(report_dir, run, rt) -> (mod, rows); run None = every run in the report (stage 2).  Never raises: a missing or empty
        report gives labelled rows (status no_ep) and zero histograms.
  mod  (energy_mod.npz, additive over runs of one run type; module axis = fs_io.pbwo4_modules()):
       modules [1152]; ep_mod [1152] E'_M (elastic energy of the module centre, MeV); edges_mod [nb+1] axis x = E - E'_M (MeV, bin BIN kS,
       covering the prefit range +- 0.05 E'); hist_mod / hist_mod_oos [1152, nb] pool clusters of the seed module (in sample e / out of
       sample e_oos); under_mod, over_mod, under_mod_oos, over_mod_oos [1152] counts outside the axis (hist + under + over = n_pool_mod);
       n_pool_mod [1152]; edges_pool [nbp+1] axis x = E - E' (E' = the split's legacy-pool mean E', ref / ref_oos), +-FIT_HALF kE, bin BIN kS;
       hist_pool / hist_pool_oos [nbp] clusters of the used modules (used / used_oos flags, e / e_oos); n_pool, kE, kS scalars.
  rows (energy_run.tsv), kind = split | run | module (columns COLS):
       split: the control-gate pool row of splits.tsv (n_pool, n_used, eprime, res_cb, res_g2, mu_ep, *_oos, yield_n, yield_legacy_n) plus the
              separation columns of regions_splits.tsv (kind ep, region pool: sep_pi, tail_*, eff_cut, leak_cut, in sample and *_oos).
       run  : mean and standard error over the run's splits (BM.mean_se, the estimator of summary.tsv), yield_pct = 100 sum yield_n /
              sum yield_legacy_n (BM.summarize), n_range summed.
       module: mu_M, sigma_M (window centre and half width / WINDOW_NSIGMA of BM.module_set on the run's pool, in sample), N pool
              clusters, n_win inside the window; NaN for a module the set does not use.
  status: ok | sparse (summed n_range < BM.REGION_MIN_N) | no_ep (empty-target rt, or no usable report / no finite res_cb).
Reused BM (energy_resolution_benchmark.py): CONTROL_GATE, E_REF, BIN, FIT_HALF, PREFIT_RANGE, REGION_MIN_N, WINDOW_NSIGMA, SEP_Q, pool_mass,
theta_deg, e_elastic, module_set, mean_se, tsv_rows.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_io  # noqa: E402

WA = fs_io.WA
COLS = ("kind", "run", "split", "path", "module", "status", "n_splits", "n_pool", "n_used", "n_range", "eprime", "res_cb", "res_cb_se",
        "res_g2", "res_g2_se", "mu_ep", "mu_ep_se", "res_cb_oos", "res_cb_oos_se", "res_g2_oos", "res_g2_oos_se", "mu_ep_oos",
        "mu_ep_oos_se", "sep_pi", "sep_pi_se", "sep_pi_oos", "sep_pi_oos_se", "tail_lo3", "tail_hi3", "tail_lo_f", "tail_hi_f", "eff_cut",
        "leak_cut", "tail_lo3_oos", "tail_hi3_oos", "tail_lo_f_oos", "tail_hi_f_oos", "eff_cut_oos", "leak_cut_oos", "yield_n",
        "yield_legacy_n", "yield_pct", "mu_M", "sigma_M", "N", "n_win")
SPLIT_Q = ("res_cb", "res_g2", "mu_ep", "res_cb_oos", "res_g2_oos", "mu_ep_oos")          # splits.tsv columns (mean +- SE in the run row)
SEP_COLS = ("sep_pi", "tail_lo3", "tail_hi3", "tail_lo_f", "tail_hi_f", "eff_cut", "leak_cut")  # regions_splits.tsv, in sample and *_oos
EMPTY_PREFIX = "empty_"
NAN = float("nan")


def _bm():
    """The benchmark module (imported on first use: it needs prad2py)."""
    if str(WA) not in sys.path:
        sys.path.insert(0, str(WA))
    import energy_resolution_benchmark as BM
    return BM


def analysis_rt(rt: str, report_dir=None) -> str:
    """BM run type of rt: the report directory name when it is a BM run type, else empty_<E> -> the H2 type of that energy."""
    BM = _bm()
    if report_dir is not None and Path(report_dir).name in BM.RUN_TYPES:
        return Path(report_dir).name
    if rt in BM.RUN_TYPES:
        return rt
    if rt.startswith(EMPTY_PREFIX):
        return f"{rt[len(EMPTY_PREFIX):]}GeV_H2"
    return rt


def _f(v) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return NAN


def _geometry(hz: float, ebeam: float) -> dict:
    """Module geometry of the benchmark's module_set from hycal_map.json (index = file order); PbWO4 positions -> the fs_io axis."""
    db = Path(os.environ.get("PRAD2_DATABASE_DIR", "") or (fs_io.PYS.parent.parent / "database"))
    mp = json.loads((db / "hycal_map.json").read_text())
    pbwo4 = np.array([m["t"] == "PbWO4" for m in mp])
    pos = np.full(len(mp), -1, np.int64)
    pos[pbwo4] = np.arange(int(pbwo4.sum()))
    return dict(x=np.array([m["geo"]["x"] for m in mp], float), y=np.array([m["geo"]["y"] for m in mp], float), pos=pos,
                name=np.array([m["n"] for m in mp]), hz=float(hz), ebeam=float(ebeam))


def _axes(BM, geo, kE, kS, mass, n_mod):
    """E'_M of the PbWO4 modules, the per-module axis and the pooled axis (fixed by ebeam, target and the BM constants)."""
    bw = BM.BIN * kS
    sel = np.flatnonzero(geo["pos"] >= 0)
    ep = np.zeros(n_mod)
    ep[geo["pos"][sel]] = BM.e_elastic(BM.theta_deg(geo["x"][sel], geo["y"][sel], geo["hz"]), geo["ebeam"], mass)
    epmax = float(ep.max())
    lo = -(0.15 / kS + 0.05) * epmax
    hi = (0.10 / kS + 0.05) * epmax
    edges_mod = bw * np.arange(math.floor(lo / bw), math.ceil(hi / bw) + 1)
    edges_pool = np.arange(-BM.FIT_HALF * kE, BM.FIT_HALF * kE + bw, bw)
    return ep, edges_mod, edges_pool


def _fill(pos, x, edges, n_mod):
    """[n_mod, nb] counts of x per module position, plus under / over counts [n_mod]."""
    nb = edges.size - 1
    k = np.searchsorted(edges, x, side="right") - 1
    ok = np.isfinite(x) & (k >= 0) & (k < nb) & (pos >= 0)
    h = np.bincount(pos[ok] * nb + k[ok], minlength=n_mod * nb).reshape(n_mod, nb)
    fin = np.isfinite(x) & (pos >= 0)
    under = np.bincount(pos[fin & (k < 0)], minlength=n_mod)
    over = np.bincount(pos[fin & (k >= nb)], minlength=n_mod)
    return h, under, over


def _empty_mod(modules, nb=0, nbp=0) -> dict:
    n = len(modules)
    z = lambda *s: np.zeros(s, np.int64)   # noqa: E731
    return dict(modules=np.array(modules), ep_mod=np.zeros(n), edges_mod=np.zeros(nb + 1 if nb else 0), hist_mod=z(n, nb),
                hist_mod_oos=z(n, nb), under_mod=z(n), over_mod=z(n), under_mod_oos=z(n), over_mod_oos=z(n), n_pool_mod=z(n),
                edges_pool=np.zeros(nbp + 1 if nbp else 0), hist_pool=z(nbp), hist_pool_oos=z(nbp), n_pool=np.array(0), kE=np.array(NAN),
                kS=np.array(NAN))


def _rows_for_run(BM, run, rt_status, sp, rg, path, n_used_mod):
    """split rows and the run row of one run from the splits.tsv rows sp and the regions_splits.tsv pool rows rg (control path)."""
    rows = []
    for r in sorted(sp, key=lambda r: int(r["split"])):
        s = dict(kind="split", run=run, split=int(r["split"]), path=path, n_pool=int(_f(r["n_pool"])), n_used=int(_f(r["n_used"])),
                 eprime=_f(r["eprime"]), yield_n=int(_f(r["yield_n"])), yield_legacy_n=int(_f(r["yield_legacy_n"])))
        s["yield_pct"] = 100.0 * s["yield_n"] / s["yield_legacy_n"] if s["yield_legacy_n"] else NAN
        s |= {q: _f(r.get(q)) for q in SPLIT_Q}
        g = rg.get(int(r["split"]), {})
        s["n_range"] = int(_f(g.get("n_range", 0)))
        s |= {c: _f(g.get(c)) for c in SEP_COLS} | {f"{c}_oos": _f(g.get(f"{c}_oos")) for c in SEP_COLS}
        rows.append(s)
    n_range = sum(r["n_range"] for r in rows)
    fin = any(math.isfinite(r["res_cb_oos"]) or math.isfinite(r["res_cb"]) for r in rows)
    status = "no_ep" if (rt_status or not fin) else "sparse" if n_range < BM.REGION_MIN_N else "ok"
    run_row = dict(kind="run", run=run, path=path, n_splits=len(rows), n_pool=sum(r["n_pool"] for r in rows),
                   n_used=sum(r["n_used"] for r in rows), n_range=n_range, yield_n=sum(r["yield_n"] for r in rows),
                   yield_legacy_n=sum(r["yield_legacy_n"] for r in rows))
    run_row["yield_pct"] = 100.0 * run_row["yield_n"] / run_row["yield_legacy_n"] if run_row["yield_legacy_n"] else NAN
    for q in SPLIT_Q + ("sep_pi", "sep_pi_oos"):
        run_row[q], run_row[f"{q}_se"] = BM.mean_se([r[q] for r in rows])
    for c in SEP_COLS[1:] + tuple(f"{c}_oos" for c in SEP_COLS[1:]):
        run_row[c] = BM.mean_se([r[c] for r in rows])[0]
    run_row["eprime"] = BM.mean_se([r["eprime"] for r in rows])[0]
    for r in rows + [run_row]:
        r["status"] = status
    return rows + [run_row], status


def _module_rows(BM, d, geo, kE, kS, mass, run, status, modules):
    """mu_M, sigma_M, N, n_win per PbWO4 module from BM.module_set on the run's pool (in sample)."""
    seed, E = d["seed"].astype(np.int64), d["e"]
    N = np.bincount(geo["pos"][seed][geo["pos"][seed] >= 0], minlength=len(modules))
    used, _, w = BM.module_set(seed, E, geo, mass, kE, kS)
    out = []
    for j, name in enumerate(modules):
        row = dict(kind="module", run=run, module=name, status=status, N=int(N[j]), mu_M=NAN, sigma_M=NAN, n_win=0)
        out.append(row)
    for s, (lo, hi) in w["win"].items():
        row = out[int(geo["pos"][s])]
        v = E[seed == s]
        row |= dict(mu_M=0.5 * (lo + hi), sigma_M=0.5 * (hi - lo) / BM.WINDOW_NSIGMA, n_win=int(((v >= lo) & (v <= hi)).sum()))
    return out


def energy_reduce(report_dir, run, rt):
    """(mod, rows): see the module docstring.  run None = all runs of the report."""
    modules = fs_io.pbwo4_modules()
    report_dir = Path(report_dir)
    empty_rt = rt.startswith(EMPTY_PREFIX)
    try:
        BM = _bm()
        art = analysis_rt(rt, report_dir)
        splits = [r for r in BM.tsv_rows(report_dir / "splits.tsv") if r["variant"] == "all"]
        reg = [r for r in BM.tsv_rows(report_dir / "regions_splits.tsv") if r["kind"] == "ep" and r["region"] == "pool"]
        dump = np.load(report_dir / "thr_clusters.npz", allow_pickle=False)
        d_all = {k: dump[k] for k in ("run", "split", "seed", "e", "e_oos", "used", "used_oos", "ref", "ref_oos")}
        hz, ebeam = float(dump["hz"]), float(dump["ebeam"])
    except (OSError, KeyError, ValueError, SystemExit) as exc:
        print(f"[energy_reduce] {rt} run {run}: report unusable ({exc!r}); no_ep rows", flush=True)
        return _empty_mod(modules), [dict(kind="run", run=-1 if run is None else int(run), status="no_ep", n_splits=0, n_pool=0)]
    pp = f"g{BM.CONTROL_GATE.get(art, 0):g}"
    paths = {r["path"] for r in splits}
    pp = pp if pp in paths else (sorted(paths - {"legacy"})[-1] if paths - {"legacy"} else "legacy")
    runs = sorted({int(r["run"]) for r in splits} | set(np.unique(d_all["run"]).tolist()))
    runs = runs if run is None else [int(run)]
    kE, kS, mass = round(ebeam / BM.E_REF, 6), round(math.sqrt(ebeam / BM.E_REF), 6), BM.pool_mass(art)
    geo = _geometry(hz, ebeam)
    n_mod = len(modules)
    ep, edges_mod, edges_pool = _axes(BM, geo, kE, kS, mass, n_mod)
    nb, nbp = edges_mod.size - 1, edges_pool.size - 1
    sel = np.isin(d_all["run"], runs)
    d = {k: v[sel] for k, v in d_all.items()}
    pos = geo["pos"][d["seed"].astype(np.int64)]
    mod = _empty_mod(modules, nb, nbp)
    mod |= dict(ep_mod=ep, edges_mod=edges_mod, edges_pool=edges_pool, kE=np.array(kE), kS=np.array(kS), n_pool=np.array(int(sel.sum())),
                n_pool_mod=np.bincount(pos[pos >= 0], minlength=n_mod))
    xm = d["e"] - ep[np.maximum(pos, 0)]
    mod["hist_mod"], mod["under_mod"], mod["over_mod"] = _fill(pos, xm, edges_mod, n_mod)
    xo = d["e_oos"] - ep[np.maximum(pos, 0)]
    mod["hist_mod_oos"], mod["under_mod_oos"], mod["over_mod_oos"] = _fill(pos, xo, edges_mod, n_mod)
    for key, e, ref, used in (("hist_pool", d["e"], d["ref"], d["used"]), ("hist_pool_oos", d["e_oos"], d["ref_oos"], d["used_oos"])):
        x = (e - ref)[used]
        mod[key] = np.histogram(x[np.isfinite(x)], bins=edges_pool)[0].astype(np.int64)
    rows = []
    for r_ in runs:
        sp = [r for r in splits if int(r["run"]) == r_ and r["path"] == pp]
        rg = {int(r["split"]): r for r in reg if int(r["run"]) == r_ and r["path"] == pp}
        rr, status = _rows_for_run(BM, r_, empty_rt, sp, rg, pp, None)
        rows += rr
        m = d["run"] == r_
        if m.any():
            try:
                rows += _module_rows(BM, {k: v[m] for k, v in d.items()}, geo, kE, kS, mass, r_, status, modules)
            except (ValueError, KeyError, IndexError) as exc:
                print(f"[energy_reduce] run {r_}: module fits failed ({exc!r})", flush=True)
    return mod, rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("report_dir")
    ap.add_argument("--rt", required=True)
    ap.add_argument("--run", type=int, default=None)
    a = ap.parse_args(argv)
    mod, rows = energy_reduce(a.report_dir, a.run, a.rt)
    print({k: getattr(v, "shape", v) for k, v in mod.items()})
    print(len(rows), "rows")


if __name__ == "__main__":
    main()
