#!/usr/bin/env python3
"""compare_farm_local.py -- farm-vs-local validation of farm_scan (package F4, plan_farm_scan_20261219.md D12 / F4 acceptance).

Mode `local` (F4, Mac): job outputs <out-root>/<rt>/run_<run>/ (energy_run.tsv, events.tsv, pileup_mod.npz, time_run.tsv; manifest.json = complete)
  against the local chain, all read-only:
  energy  per split: energy_run.tsv split rows of the control-gate pool path vs $PYS/output/energy_resolution/control_phase2_v3_20261114/
          v3_defaults/<rt>/splits.tsv (run, split, path, variant all): res_cb, res_g2, mu_ep (+ _oos), eprime, counts; |diff| <= 1e-6.
          Per run: mean +- SE (BM.mean_se) vs the same estimator on the local rows (tol 1e-6 when the job used every local split, else the
          stride check |diff| <= 2 combined SE).
  exotic  per split: n_kept, n_cand (events.tsv) and, with --work-root, the candidate rows and the per-module f1..f5 exclusive counts
          (candidates.npz) vs the local exotic_full/run_<run>_s<split>.p4.pkl reduced with p4.flags_of(.., p4.UNI); per module: pileup_mod.npz
          n_kept, f1..f5 vs the pkl sum over the job's splits; per run: exotic rate with its Wilson 68 % interval (p4.wilson).
  pileup  per module cut / big / lone / keep / array-wide / k counts of pileup_mod.npz vs pileup_rates.load (PR) on the local per-run scan
          output/pileup_rates/scan/run_<run>.npz (identical expected when the job used every local split; else the stride check of the
          cut-pile-up and k >= 2 fractions).  A mismatch prints the code drift since the scan file was written.  The slice tables of
          pileup_analysis/pileup_rates_out pool runs, so they are not comparable per run and are not used.
  time    time_run.tsv run_all / run_ep sig_core vs cluster_time/ct_seed_resolution[_ep]_20261219.tsv (|diff| <= 0.1 ps; stride 2 SE), and the
          per-split RF period vs the local rf dump.
  Output: --tsv (default FS/validation_20261219.tsv: run, rt, quantity, scope, farm, local, diff, tol, pass, note) and a PASS/FAIL summary;
          exit 1 on any FAIL.
Mode `farm` (D12, F0 smoke test): two out trees (farm, Mac) of the same (rt, run, splits): every key of every *_mod.npz and every events.tsv
  column identical (except wall seconds; host and created live in the headers), candidates.npz identical if both work roots are given,
  res_cb per split within 1e-6, sigma_core within 0.1 ps; prints PASS/FAIL, exit 1 on FAIL.
Mode `reference` (user-run ifarm smoke test; *.npz cannot go to git): `reference --make TREE RT RUN --ref-dir D` writes a small reference of
  one out tree (copies of energy_run.tsv, time_run.tsv, events.tsv and mod_digest.tsv: per (file, key) of every *_mod.npz dtype, shape, sum,
  min, max and a sha1 of the array bytes (integer arrays) or of np.round(a, 9) (float arrays)); `--check` recomputes the digest and compares:
  integer arrays identical sha1, float sums within 1e-6 relative, TSV counters identical, floats within 1e-6, *_ps columns within 0.1 ps,
  wall seconds ignored (host / created / git live in the headers).
Mode `v4` (stage-2 v4 rows, `stage2_report.py --chain v4`): per run type with <out-root>/<rt>/report_<K>_v4 chunks (Ta excluded: always v3), the stage-2
  split rows (energy_run.tsv, control-gate path) vs the BM v4 report of the same runs (energy_resolution/v4/cache/v4, or v4_lms when the chunk
  header carries LMS_CORR) splits.tsv: res_cb, res_g2, mu_ep (+ _oos), eprime, counts, |diff| <= 1e-6; and the run-type mean +- SE over splits (BM.mean_se)
  of res_cb_oos / mu_ep_oos vs the `table21` rows `v4|<gate>` / `v4+LMS|<gate>` of energy_resolution/v4/v4_calibration_20261219.tsv (6 significant figures).
  `--make-stage2 SCAN_DIR --work-root W` first runs the v4 stage 2 over the BM scan files of the local runs (the runs of the reference splits.tsv
  present in SCAN_DIR, 24937 excluded) into --out-root.  Output --tsv (default FS/validation_v4_20261219.tsv), exit 1 on any FAIL.
Needs the environment of setup_env.sh (prad2py).  No analysis code is copied: PR, BM, exotic_p4_module_rates and ts_common are imported.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("PILEUP_EXOTIC", "1")             # before pileup_rates is imported (by red_pileup)
import numpy as np

sys.dont_write_bytecode = True
FS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(FS / "job"))
import fs_io                                            # noqa: E402

PYS, WA = fs_io.PYS, fs_io.WA
LOCAL_ENERGY = PYS / "output" / "energy_resolution" / "control_phase2_v3_20261114" / "v3_defaults"
LOCAL_EXOTIC = PYS / "output" / "pileup_rates" / "exotic_full"
LOCAL_SCAN = PYS / "output" / "pileup_rates" / "scan"
LOCAL_RF = PYS / "output" / "timing_states" / "rf"
LOCAL_TIME = {"all": WA / "cluster_time" / "ct_seed_resolution_20261219.tsv", "ep": WA / "cluster_time" / "ct_seed_resolution_ep_20261219.tsv"}
DEFAULT_OUT = FS / "out" / "mac_20261219"
DEFAULT_TSV = FS / "validation_20261219.tsv"
COLS = ("run", "rt", "quantity", "scope", "farm", "local", "diff", "tol", "pass", "note")
NAN = float("nan")
TOL_ENERGY, TOL_TIME_PS, TOL_RF_NS = 1e-6, 0.1, 1e-6
SPLIT_Q = ("res_cb", "res_g2", "mu_ep", "res_cb_oos", "res_g2_oos", "mu_ep_oos")
SPLIT_EXACT = ("n_pool", "n_used", "yield_n", "yield_legacy_n")
CAND_COLS = ("db", "tail", "w50", "k", "nm", "c2s", "c2k", "nclip", "trunc", "s4")
COUNT_KEYS = ("n_kept", "n_keep_veto", "n_big", "n_cut", "n_lone", "n_arr", "n_sat_nclip", "n_bad_fit", "k_counts")
FLAGS = (1, 2, 3, 4, 5)


# ------------------------------------------------------------------------------------------------------------- table rows
def _f(v) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return NAN


def rec(rows, run, rt, quantity, scope, farm, local, tol, note="", info=False):
    """Append one validation row: diff = farm - local, pass = |diff| <= tol (both NaN = pass; one NaN = fail); info = reported, not graded."""
    farm, local, tol = _f(farm), _f(local), _f(tol)
    if math.isnan(farm) and math.isnan(local):
        diff, ok = NAN, True
    elif math.isnan(farm) or math.isnan(local):
        diff, ok = NAN, False
    else:
        diff = farm - local
        ok = abs(diff) <= tol + 1e-12 * max(abs(farm), abs(local), 1.0)
    rows.append(dict(run=run, rt=rt, quantity=quantity, scope=scope, farm=farm, local=local, diff=diff, tol=tol, **{"pass": "INFO" if info else "PASS" if ok else "FAIL"},
                     note=note))
    return ok or info


def se2(a, b) -> float:
    """Combined standard error 2 sqrt(a^2 + b^2) of two estimates (the stride-check tolerance)."""
    return 2.0 * math.hypot(a, b) if math.isfinite(a) and math.isfinite(b) else NAN


def binom_se(c, n) -> float:
    p = c / n if n else NAN
    return math.sqrt(p * (1 - p) / n) if n else NAN


def summarize(rows) -> bool:
    """Print PASS / FAIL per (run, quantity); True when nothing failed."""
    groups = {}
    for r in rows:
        groups.setdefault((r["run"], r["rt"], r["quantity"]), []).append(r)
    ok_all = True
    for (run, rt, q), g in groups.items():
        bad = [r for r in g if r["pass"] == "FAIL"]
        ok_all &= not bad
        tag = "FAIL" if bad else "INFO" if g[0]["pass"] == "INFO" else "PASS"
        worst = max((abs(r["diff"]) for r in g if math.isfinite(r["diff"])), default=NAN)
        print(f"{tag}  run {run} {rt:11s} {q:34s} rows {len(g):3d}  max|diff| {worst:.3g}" + (f"  ({len(bad)} failing)" if bad else ""))
    n_fail = sum(r["pass"] == "FAIL" for r in rows)
    print(f"{'PASS' if not n_fail else 'FAIL'}: {len(rows)} rows, {n_fail} failing")
    return not n_fail


# ------------------------------------------------------------------------------------------------------------- readers
def read_plain_tsv(path: Path, comment="#") -> list[dict]:
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith(comment)]
    return list(csv.DictReader(lines, delimiter="\t"))


def load_job(d: Path) -> dict:
    """The small outputs of one job directory (complete = manifest.json present)."""
    d = Path(d)
    hdr, erows = fs_io.read_tsv(d / "energy_run.tsv")
    ev = fs_io.read_tsv(d / "events.tsv")[1]
    _, trows = fs_io.read_tsv(d / "time_run.tsv")
    _, pm = fs_io.load_npz(d / "pileup_mod.npz")
    return dict(dir=d, header=hdr, splits=[int(s) for s in hdr["splits"]], run=int(hdr["run"]), rt=hdr["rt"],
                energy=erows, events=[r for r in ev if r["split"] != "total"], time=trows, pm=pm)


def _bm():
    sys.path.insert(0, str(WA))
    import energy_resolution_benchmark as BM
    return BM


def _p4():
    for p in (WA / "pileup_analysis" / "exotic_events", WA / "pileup_analysis"):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    import exotic_p4_module_rates as p4
    return p4


# ------------------------------------------------------------------------------------------------------------- energy
def local_energy_rows(rt: str, run: int, path: str) -> dict:
    """{split: row} of the v3 splits.tsv (variant all) of one run and path."""
    f = LOCAL_ENERGY / rt / "splits.tsv"
    return {int(r["split"]): r for r in read_plain_tsv(f) if int(r["run"]) == run and r["path"] == path and r["variant"] == "all"}


def ring_note(rt: str) -> str:
    """Diagnosis attached to a failing energy row: the job's single-run report trains the position correction on one run, the local chain on
    the run type (the skipped ring calibration changes ring rows only; out/local_pass1_20261219_ring_skip_test_20261230.md)."""
    pc = _bm().PC_SETTING.get(rt, ("none",))[0]
    return (f"job report is single-run: position correction ({pc}) and shape factor trained on one run, "
            f"local Table 21 pools the run type") if pc == "hybrid" else ""


def check_energy(job, rows) -> None:
    run, rt = job["run"], job["rt"]
    srows = [r for r in job["energy"] if r["kind"] == "split"]
    if not srows:
        print(f"[energy] run {run}: no split rows"); return
    path = srows[0]["path"]
    loc = local_energy_rows(rt, run, path)
    if not loc:
        print(f"[energy] run {run}: no local rows for path {path}"); return
    BM = _bm()
    full = set(job["splits"]) >= set(loc)
    # the module set / windows of a split row come from the run's pool: with a subset of the local splits the per-split rows are expected to
    # differ (diagnosed in the summary), so they are reported but not graded; the run-level stride check grades them
    note = "" if full else "N_s subset: module set is fixed by the run's pool, per-split rows not expected identical"
    for r in srows:
        s = int(r["split"])
        if s not in loc:
            rec(rows, run, rt, "energy_split_present", "split", 0, 1, 0, f"split {s} not in the local splits.tsv"); continue
        for q in SPLIT_Q:
            rec(rows, run, rt, q, f"split {s}", r[q], loc[s][q], TOL_ENERGY, note, info=not full)
        rec(rows, run, rt, "eprime", f"split {s}", r["eprime"], loc[s]["eprime"], TOL_ENERGY, note, info=not full)
        for q in SPLIT_EXACT:
            rec(rows, run, rt, q, f"split {s}", r[q], loc[s][q], 0, note, info=not full)
    runrow = next(r for r in job["energy"] if r["kind"] == "run")
    for q in SPLIT_Q:
        m, se = BM.mean_se([_f(loc[s][q]) for s in sorted(loc)])
        if full:
            rec(rows, run, rt, f"{q}_mean", "run", runrow[q], m, TOL_ENERGY)
            rec(rows, run, rt, f"{q}_se", "run", runrow[f"{q}_se"], se, TOL_ENERGY)
        else:
            rec(rows, run, rt, f"{q}_mean_stride", "run", runrow[q], m, se2(_f(runrow[f"{q}_se"]), se),
                f"N_s subset {len(job['splits'])}/{len(loc)} local splits: 2 combined SE")
    for r in rows:
        if r["run"] == run and r["pass"] == "FAIL" and not r["note"]:
            r["note"] = ring_note(rt) if full else "N_s subset: module set / windows come from the 1/5 pool (stride check)"


# ------------------------------------------------------------------------------------------------------------- exotic
def _pw_map(names) -> np.ndarray:
    ax = {n: i for i, n in enumerate(fs_io.pbwo4_modules())}
    return np.array([ax.get(str(n), -1) for n in names], np.int64)


def local_split_exotic(run: int, split: int):
    """(n_kept per PbWO4 module, cand dict on the PbWO4 axis, exclusive category per candidate) of the local p4.pkl; None if absent."""
    import pickle
    fn = LOCAL_EXOTIC / f"run_{run}_s{split}.p4.pkl"
    if not fn.exists():
        return None
    p4 = _p4()
    with open(fn, "rb") as f:
        p = pickle.load(f)
    to_pw = _pw_map(p["names"])
    n = np.zeros(len(fs_io.pbwo4_modules()), np.int64)
    n[to_pw[to_pw >= 0]] = p["n"][to_pw >= 0]
    cat = p4.flags_of(p["cand"], p4.UNI)["cat"]
    return dict(n=n, cand=p["cand"], pw=to_pw[p["cand"]["midx"].astype(np.int64)], cat=cat, n_cand=int(p["cand"]["midx"].size))


def _cat_counts(pw, cat, n_pw):
    return {i: np.bincount(pw[cat == i], minlength=n_pw).astype(np.int64) for i in FLAGS}


def check_exotic(job, rows, work_root: Path | None) -> None:
    run, rt = job["run"], job["rt"]
    p4 = _p4()
    n_pw = len(fs_io.pbwo4_modules())
    ev = {int(r["split"]): r for r in job["events"]}
    cands = None
    if work_root is not None and (Path(work_root) / rt / f"run_{run}" / "candidates.npz").exists():
        cands = dict(np.load(Path(work_root) / rt / f"run_{run}" / "candidates.npz", allow_pickle=False))
    tot_n, tot_f = np.zeros(n_pw, np.int64), {i: np.zeros(n_pw, np.int64) for i in FLAGS}
    found = []
    for s in job["splits"]:
        L = local_split_exotic(run, s)
        if L is None:
            print(f"skip: no local exotic sample for split {s}"); continue
        found.append(s)
        tot_n += L["n"]
        for i, v in _cat_counts(L["pw"], L["cat"], n_pw).items():
            tot_f[i] += v
        rec(rows, run, rt, "exotic_n_kept", f"split {s}", ev[s]["n_kept"], L["n"].sum(), 0)
        rec(rows, run, rt, "exotic_n_cand", f"split {s}", ev[s]["n_cand"], L["n_cand"], 0)
        if cands is not None:
            m = cands["ch_split"] == s
            cj = {q: cands[f"ch_{q}"][m] for q in CAND_COLS}
            bad = sum(0 if (cj[q].shape == L["cand"][q].shape and np.array_equal(cj[q], L["cand"][q], equal_nan=cj[q].dtype.kind == "f")) else 1
                      for q in CAND_COLS)
            bad += 0 if np.array_equal(cands["ch_midx"][m].astype(np.int64), L["pw"]) else 1
            rec(rows, run, rt, "exotic_candidate_columns_differing", f"split {s}", bad, 0, 0)
            fj = p4.flags_of(cj, p4.UNI)["cat"]
            cj_f = _cat_counts(cands["ch_midx"][m].astype(np.int64), fj, n_pw)
            lc = _cat_counts(L["pw"], L["cat"], n_pw)
            for i in FLAGS:
                rec(rows, run, rt, f"exotic_f{i}_max_module_diff", f"split {s}", np.abs(cj_f[i] - lc[i]).max(), 0, 0)
    pm = job["pm"]
    cf, nf = sum(int(pm[f"f{i}"].sum()) for i in FLAGS), int(pm["n_kept"].sum())
    cl, nl = sum(int(tot_f[i].sum()) for i in FLAGS), int(tot_n.sum())
    if len(found) < len(job["splits"]) or not nl:     # module sums and rates need every production split's local sample and a nonzero local count
        print(f"skip: run-level exotic sums and rates of run {run} not compared ({len(found)}/{len(job['splits'])} production splits with a local sample, {nl} local kept)")
    else:
        rec(rows, run, rt, "exotic_n_kept", "module-sum", pm["n_kept"].sum(), tot_n.sum(), 0)
        rec(rows, run, rt, "exotic_n_kept_max_module_diff", "module", np.abs(pm["n_kept"] - tot_n).max(), 0, 0)
        for i in FLAGS:
            rec(rows, run, rt, f"exotic_f{i}", "module-sum", pm[f"f{i}"].sum(), tot_f[i].sum(), 0)
            rec(rows, run, rt, f"exotic_f{i}_max_module_diff", "module", np.abs(pm[f"f{i}"] - tot_f[i]).max(), 0, 0)
        (lof, hif), (lol, hil) = p4.wilson(cf, nf), p4.wilson(cl, nl)
        for q, a, b in (("rate_pct", cf / nf, cl / nl), ("rate_lo_pct", lof, lol), ("rate_hi_pct", hif, hil)):
            rec(rows, run, rt, f"exotic_{q}", "run", 100 * a, 100 * b, 1e-9)
    allsp = sorted(int(f.name.split("_s")[1].split(".")[0]) for f in LOCAL_EXOTIC.glob(f"run_{run}_s*.p4.pkl"))
    if set(allsp) - set(job["splits"]):                      # N_s subset: stride check of the exotic rate against every local split
        na, ca = 0, 0
        for s in allsp:
            L = local_split_exotic(run, s)
            na += int(L["n"].sum())
            ca += int((L["cat"] > 0).sum())
        rec(rows, run, rt, "exotic_rate_pct_stride", "run", 100 * cf / nf, 100 * ca / na, 100 * se2(binom_se(cf, nf), binom_se(ca, na)),
            f"N_s subset {len(job['splits'])}/{len(allsp)} local splits: 2 combined binomial SE; info (split-to-split spread exceeds binomial)", info=True)


# ------------------------------------------------------------------------------------------------------------- pile-up
def _pr_load_ro(fn: Path):
    """pileup_rates.load on one scan file without writing beside it (a one-file directory of symlinks under the system temp dir)."""
    import shutil
    import red_pileup as R
    d = Path(tempfile.mkdtemp(prefix="sup_prload_"))
    R.PR.clusters = R._clusters_or_empty
    try:
        os.symlink(Path(fn).resolve(), d / "run_x.npz")
        _, D, _, _ = R.PR.load(d)
    finally:
        R.PR.clusters = R._CLUSTERS
        shutil.rmtree(d, ignore_errors=True)
    (_, dd), = D.items()
    return dd


def drift_note(scan: Path) -> str:
    """Commits touching pileup_rates.py after the scan file was written (the scan carries no code_versions)."""
    import datetime as dt
    t = dt.datetime.fromtimestamp(scan.stat().st_mtime).strftime("%Y-%m-%d %H:%M:%S")
    pr = WA / "pileup_analysis" / "pileup_rates.py"
    try:
        out = subprocess.run(["git", "-C", str(PYS), "log", f"--since={t}", "--format=%h %cd %s", "--date=short", "--", str(pr)],
                             capture_output=True, text=True, timeout=60).stdout.strip().replace("\n", " | ")
    except (OSError, subprocess.SubprocessError):
        out = "git unavailable"
    return f"scan written {t} (no code_versions in the file); commits to pileup_rates.py since: {out or 'none'}"


def local_pileup(run: int):
    """Per PbWO4 module counts of the local scan through PR.load: dict(key -> array), plus the scan's split list."""
    import red_pileup as R
    fn = LOCAL_SCAN / f"run_{run}.npz"
    z = np.load(fn, allow_pickle=False)
    to_pw, _ = R._pw_axis(z)
    n_pw = len(fs_io.pbwo4_modules())
    midx, k = z["ch_midx"].astype(np.int64), z["ch_k"].astype(np.int64)
    pw = to_pw[midx]
    ok = pw >= 0
    out = dict(k_counts=np.stack([np.bincount(pw[ok & (np.minimum(k, R.KMAX) == kk)], minlength=n_pw) for kk in range(R.KMAX + 1)], 1))
    out["n_kept"] = out["k_counts"].sum(1)
    sat, bfit = z["ch_nclip"] >= R.PR.SAT_NCLIP, z["ch_chi2"] > R.PR.CHI2_MAX
    out["n_sat_nclip"] = np.bincount(pw[ok & sat], minlength=n_pw)
    out["n_bad_fit"] = np.bincount(pw[ok & bfit], minlength=n_pw)
    ch = _pr_load_ro(fn)["ch"]
    cpw = to_pw[ch["midx"].astype(np.int64)]
    for key, name in (("keep", "n_keep_veto"), ("big", "n_big"), ("cut", "n_cut"), ("veto", "n_lone"), ("arr", "n_arr")):
        out[name] = np.bincount(cpw[(cpw >= 0) & ch[key]], minlength=n_pw)
    return out, [int(s) for s in z["splits"]], fn


def check_pileup(job, rows) -> None:
    run, rt = job["run"], job["rt"]
    if not (LOCAL_SCAN / f"run_{run}.npz").exists():
        print(f"[pileup] run {run}: no local scan"); return
    loc, lsplits, fn = local_pileup(run)
    pm = job["pm"]
    if set(job["splits"]) >= set(lsplits):
        mism = []
        for q in COUNT_KEYS:
            d = np.abs(pm[q].astype(np.int64) - loc[q].astype(np.int64))
            ok = rec(rows, run, rt, f"pileup_{q}", "module-sum", pm[q].sum(), loc[q].sum(), 0)
            ok &= rec(rows, run, rt, f"pileup_{q}_max_module_diff", "module", d.max(), 0, 0)
            if not ok:
                mism.append(f"{q}: sum diff {int(pm[q].sum() - loc[q].sum())}, max module diff {int(d.max())}, {int((d > 0).sum() if d.ndim == 1 else (d > 0).any(1).sum())} modules differ")
        if mism:
            note = drift_note(fn)
            print(f"[pileup] run {run}: job != local scan: " + "; ".join(mism) + f"\n         {note}")
            for r in rows:
                if r["run"] == run and r["quantity"].startswith("pileup_") and r["pass"] == "FAIL":
                    r["note"] = note
    else:
        for name, c, n in (("cut_over_big", "n_cut", "n_big"), ("k2plus_over_kept", None, "n_kept")):
            if c:
                cj, nj, cl, nl = int(pm[c].sum()), int(pm[n].sum()), int(loc[c].sum()), int(loc[n].sum())
            else:
                cj, nj = int(pm["k_counts"][:, 2:].sum()), int(pm[n].sum())
                cl, nl = int(loc["k_counts"][:, 2:].sum()), int(loc[n].sum())
            rec(rows, run, rt, f"pileup_{name}_pct_stride", "run", 100 * cj / nj, 100 * cl / nl, 100 * se2(binom_se(cj, nj), binom_se(cl, nl)),
                f"N_s subset {len(job['splits'])}/{len(lsplits)} local splits: 2 combined binomial SE; info (split-to-split spread exceeds binomial)", info=True)


# ------------------------------------------------------------------------------------------------------------- time
def check_time(job, rows) -> None:
    run, rt = job["run"], job["rt"]
    locsp = set(local_energy_rows(rt, run, next((r["path"] for r in job["energy"] if r["kind"] == "split"), "")))
    for tag in ("all", "ep"):
        label = rt.replace("_", "").replace("p", ".")                  # 0p73GeV_H2 -> 0.73GeVH2 (the TSV's "0.73 GeV H2" without blanks)
        loc = next((r for r in read_plain_tsv(LOCAL_TIME[tag]) if r["table"] == "run" and r["run"] == str(run)
                    and r["run_type"].replace(" ", "") == label), None)
        jr = next((r for r in job["time"] if r["table"] == f"run_{tag}"), None)
        if loc is None or jr is None:
            print(f"[time] run {run} {tag}: missing row (local {loc is not None}, job {jr is not None})"); continue
        if set(job["splits"]) >= locsp:
            rec(rows, run, rt, f"time_{tag}_sig_core_ps", "run", jr["sig_core_ps"], loc["sig_core_ps"], TOL_TIME_PS)
            rec(rows, run, rt, f"time_{tag}_mu_ps", "run", jr["mu_ps"], loc["mu_ps"], TOL_TIME_PS)
            rec(rows, run, rt, f"time_{tag}_n", "run", jr["n"], loc["n"], 0, "e-p selection follows the energy chain: " + ring_note(rt) if tag == "ep" else "")
        else:
            rec(rows, run, rt, f"time_{tag}_sig_core_ps_stride", "run", jr["sig_core_ps"], loc["sig_core_ps"],
                se2(_f(jr["err_core_ps"]), _f(loc["err_core_ps"])), f"N_s subset {len(job['splits'])}/{len(locsp)} local splits: 2 combined SE")
    sys.path.insert(0, str(WA / "timing_states"))
    import ts_common as C
    for r in (r for r in job["time"] if r["table"] == "split"):
        s = int(r["split"])
        fn = LOCAL_RF / f"{run:06d}_{s:05d}.npz"
        if fn.exists():
            pr = C.period(dict(np.load(fn, allow_pickle=True)))
            rec(rows, run, rt, "rf_p_meas_ns", f"split {s}", r["p_meas_ns"], pr["P"], TOL_RF_NS)


# ------------------------------------------------------------------------------------------------------------- local mode
def discover(root: Path):
    return sorted((d.parent.parent.name, int(d.parent.name.split("_")[1])) for d in Path(root).glob("*/run_*/manifest.json"))


def run_local(a) -> int:
    rows = []
    todo = [tuple(x.split(":")) for x in a.runs.split(",")] if a.runs else discover(a.out_root)
    for rt, run in todo:
        d = Path(a.out_root) / rt / f"run_{run}"
        if not (d / "manifest.json").exists():
            print(f"[skip] {rt} run {run}: no manifest.json (job incomplete)"); continue
        if not (LOCAL_ENERGY / rt).is_dir():
            print(f"[skip] {rt} run {run}: no local reference for this run type"); continue
        job = load_job(d)
        print(f"== {rt} run {run}: splits {job['splits']}")
        check_energy(job, rows)
        check_exotic(job, rows, a.work_root)
        if not a.skip_pileup:
            check_pileup(job, rows)
        check_time(job, rows)
    if not rows:
        print("nothing compared"); return 1
    hdr = fs_io.make_header(None, "", [], None, tag="validation", mode="local", out_root=str(a.out_root), runs=[f"{r}:{n}" for r, n in todo])
    fs_io.write_tsv(Path(a.tsv), hdr, rows, list(COLS))
    print(f"wrote {a.tsv}")
    return 0 if summarize(rows) else 1


# ------------------------------------------------------------------------------------------------------------- farm mode
def _arrays_equal(x, y, rtol=1e-9) -> tuple[bool, float]:
    if x.shape != y.shape or x.dtype.kind != y.dtype.kind:
        return False, NAN
    if x.dtype.kind in "iub":
        return bool(np.array_equal(x, y)), float(np.abs(x.astype(np.int64) - y.astype(np.int64)).max()) if x.size else 0.0
    if x.dtype.kind == "f":
        with np.errstate(invalid="ignore"):
            d = float(np.nanmax(np.abs(x - y))) if x.size and np.isfinite(x).any() else 0.0
        return bool(np.allclose(x, y, rtol=rtol, atol=1e-12, equal_nan=True)), d
    return bool(np.array_equal(x, y)), 0.0


def run_farm(a) -> int:
    rows = []
    da, db = Path(a.farm) / a.rt / f"run_{a.run}", Path(a.mac) / a.rt / f"run_{a.run}"
    for d in (da, db):
        if not (d / "manifest.json").exists():
            print(f"FAIL: {d}: no manifest.json"); return 1
    ja, jb = load_job(da), load_job(db)
    run, rt = a.run, a.rt
    for k in ("run", "rt", "splits", "n_s"):
        rec(rows, run, rt, f"header_{k}", "run", float(ja["header"][k] == jb["header"][k]), 1, 0, f"farm {ja['header'][k]} vs mac {jb['header'][k]}")
    diff = sorted(k for k in set(ja["header"]["code_versions"]) | set(jb["header"]["code_versions"])
                  if ja["header"]["code_versions"].get(k) != jb["header"]["code_versions"].get(k))
    if diff:
        print(f"[note] code_versions differ (not a failure): {', '.join(diff)}")
    for name in ("energy_mod", "time_mod", "pileup_mod"):
        _, xa = fs_io.load_npz(da / f"{name}.npz")
        _, xb = fs_io.load_npz(db / f"{name}.npz")
        for k in sorted(set(xa) | set(xb)):
            if k not in xa or k not in xb:
                rec(rows, run, rt, f"{name}:{k}", "key", float(k in xa), float(k in xb), 0, "key present on one side only"); continue
            ok, d = _arrays_equal(xa[k], xb[k])
            rec(rows, run, rt, f"{name}:{k}", "array", 0.0 if ok else (d if math.isfinite(d) and d > 0 else 1.0), 0, 0, "" if ok else "differs")
    ea = {r["split"]: r for r in ja["events"]}
    eb = {r["split"]: r for r in jb["events"]}
    rec(rows, run, rt, "events_splits", "run", float(list(ea) == list(eb)), 1, 0)
    for s in ea.keys() & eb.keys():
        for c in ea[s]:
            if "wall" in c:
                continue
            same = ea[s][c] == eb[s].get(c) or (_f(ea[s][c]) == _f(eb[s].get(c)))
            rec(rows, run, rt, f"events:{c}", f"split {s}", float(same), 1, 0, "" if same else f"{ea[s][c]} vs {eb[s].get(c)}")
    sa = {r["split"]: r for r in ja["energy"] if r["kind"] == "split"}
    sb = {r["split"]: r for r in jb["energy"] if r["kind"] == "split"}
    for s in sa.keys() & sb.keys():
        for q in ("res_cb", "res_cb_oos"):
            rec(rows, run, rt, q, f"split {s}", sa[s][q], sb[s][q], TOL_ENERGY)
    for tag in ("run_all", "run_ep"):
        ta = next((r for r in ja["time"] if r["table"] == tag), None)
        tb = next((r for r in jb["time"] if r["table"] == tag), None)
        if ta and tb:
            rec(rows, run, rt, f"time_{tag}_sig_core_ps", "run", ta["sig_core_ps"], tb["sig_core_ps"], TOL_TIME_PS)
    if a.farm_work and a.mac_work:
        ca = np.load(Path(a.farm_work) / rt / f"run_{run}" / "candidates.npz", allow_pickle=False)
        cb = np.load(Path(a.mac_work) / rt / f"run_{run}" / "candidates.npz", allow_pickle=False)
        for k in sorted(set(ca.files) | set(cb.files)):
            ok = k in ca.files and k in cb.files and _arrays_equal(ca[k], cb[k])[0]
            rec(rows, run, rt, f"candidates:{k}", "array", 0.0 if ok else 1.0, 0, 0)
    bad = [r for r in rows if r["pass"] == "FAIL"]
    for r in bad:
        print(f"  FAIL {r['quantity']} {r['scope']}: farm {r['farm']:.6g} mac {r['local']:.6g} diff {r['diff']:.3g} {r['note']}")
    print(f"{'PASS' if not bad else 'FAIL'}: farm-vs-mac {rt} run {run} splits {ja['splits']}: {len(rows)} checks, {len(bad)} failing")
    return 0 if not bad else 1


# ------------------------------------------------------------------------------------------------------------- v4 mode
V4_DIR = WA / "energy_resolution" / "v4"
V4_CACHE = V4_DIR / "cache"
V4_TSV = V4_DIR / "v4_calibration_20261219.tsv"
DEFAULT_V4_TSV = FS / "validation_v4_20261219.tsv"
V4_EXCLUDE = (24937,)
TOL_V4_TSV = 1e-5                                       # the calibration tsv carries 6 significant figures


def v4_ref_root(sets: list) -> tuple[Path, str]:
    """(BM v4 report root, key label of v4_calibration_*.tsv) of a stage-2 chunk whose header lists the chain sets."""
    return (V4_CACHE / "v4_lms", "v4+LMS") if "LMS_CORR=True" in sets else (V4_CACHE / "v4", "v4")


def make_v4_stage2(a) -> None:
    """Stage 2 with --chain v4 over the BM scan files of the local runs, one chunk per run type (work layout of stage 1 by symlink)."""
    if not a.work_root:
        raise SystemExit("--make-stage2 needs --work-root")
    for rt_dir in sorted(p for p in V4_CACHE.joinpath("v4").iterdir() if (p / "splits.tsv").exists()):
        rt = rt_dir.name
        if fs_io.is_ta(rt) or rt.endswith(("_old", "_moller")):
            continue
        ref = {int(r["run"]) for r in read_plain_tsv(rt_dir / "splits.tsv")} - set(V4_EXCLUDE)
        runs = sorted(r for r in ref if (Path(a.make_stage2) / rt / f"run_{r}.npz").exists())
        for r in runs:
            dst = Path(a.work_root) / rt / f"run_{r}" / "bm" / rt / f"run_{r}.npz"
            dst.parent.mkdir(parents=True, exist_ok=True)
            if not (dst.is_symlink() or dst.exists()):
                dst.symlink_to((Path(a.make_stage2) / rt / f"run_{r}.npz").resolve())
        if runs:
            print(f"[v4] stage 2 {rt}: runs {runs}", flush=True)
            # one process per chunk as on the farm: BM carries state from one run type's report to the next (in-process runs differ)
            subprocess.run([sys.executable, str(FS / "job" / "stage2_report.py"), "--rt", rt, "--chunk", "0", "--runs", ",".join(map(str, runs)),
                            "--out-root", str(a.out_root), "--work-root", str(a.work_root), "--tag", "v4_compare", "--nproc", str(a.nproc),
                            "--chain", "v4"], check=True)


def run_v4(a) -> int:
    rows = []
    if a.make_stage2:
        make_v4_stage2(a)
    BM = _bm()
    tsv = {(r["run_type"], r["key"], r["quantity"]): r for r in read_plain_tsv(V4_TSV) if r["table"] == "table21"}
    n_chunk = 0
    for d in sorted(x for x in Path(a.out_root).glob("*/report_*_v4") if not x.name.startswith("report_c")):   # layout chunks report_c<N>_<k>_v4 excluded
        rt = d.parent.name
        if not (d / "manifest.json").exists() or fs_io.is_ta(rt):
            continue
        n_chunk += 1
        hdr, erows = fs_io.read_tsv(d / "energy_run.tsv")
        srows = [r for r in erows if r["kind"] == "split" and r.get("status", "ok") != "no_ep"]
        if not srows:
            print(f"[v4] {rt}: no split rows"); continue
        sets = hdr.get("chain_sets", [])
        root, label = v4_ref_root(sets)
        path = srows[0]["path"]
        scope = f"{rt} chunk {d.name[7:-3]}"
        ref = {(int(r["run"]), int(r["split"])): r for r in read_plain_tsv(root / rt / "splits.tsv") if r["path"] == path and r["variant"] == "all"}
        runs = {int(x) for x in hdr["runs"]}
        for r in srows:
            k = (int(r["run"]), int(r["split"]))
            if k not in ref:
                rec(rows, k[0], rt, "v4_split_present", f"split {k[1]}", 0, 1, 0, f"not in {root.name}/splits.tsv"); continue
            for q in SPLIT_Q + ("eprime",):
                rec(rows, k[0], rt, q, f"split {k[1]}", r[q], ref[k][q], TOL_ENERGY, label)
            for q in SPLIT_EXACT:
                rec(rows, k[0], rt, q, f"split {k[1]}", r[q], ref[k][q], 0, label)
        have = {(int(r["run"]), int(r["split"])) for r in srows}
        rec(rows, "all", rt, "n_splits_vs_reference", scope, len(have), sum(1 for k in ref if k[0] in runs), 0, label)
        if runs != {k[0] for k in ref}:
            print(f"[v4] {rt}: chunk runs {sorted(runs)} differ from the reference runs: run-type mean vs tsv skipped"); continue
        for q, tq in (("res_cb_oos", "res_cb_oos_pct"), ("mu_ep_oos", "mu_ep_oos_pct")):
            m, se = BM.mean_se([_f(r[q]) for r in srows])
            t = tsv.get((rt, f"{label}|{path}", tq))
            if t is None:
                print(f"[v4] {rt}: no {label}|{path} {tq} row in {V4_TSV.name}"); continue
            rec(rows, "all", rt, f"{q}_mean_vs_tsv", scope, m, t["value"], TOL_V4_TSV, f"{label}, tsv 6 sig. fig.")
            rec(rows, "all", rt, f"{q}_se_vs_tsv", scope, se, t["value_err"], TOL_V4_TSV, f"{label}, tsv 6 sig. fig.")
            rec(rows, "all", rt, f"{q}_n_vs_tsv", scope, len(srows), t["n"], 0, label)
    if not rows:
        print(f"nothing compared ({n_chunk} v4 chunks under {a.out_root})"); return 1
    hdr = fs_io.make_header(None, "", [], None, tag="validation_v4", mode="v4", out_root=str(a.out_root), reference=str(V4_TSV))
    fs_io.write_tsv(Path(a.tsv), hdr, rows, list(COLS))
    print(f"wrote {a.tsv}")
    return 0 if summarize(rows) else 1


# ------------------------------------------------------------------------------------------------------------- reference mode
REF_TSVS = ("energy_run.tsv", "time_run.tsv", "events.tsv")
DIGEST_COLS = ("file", "key", "dtype", "shape", "sum", "min", "max", "sha1")
# --platform mode (smoke test on another CPU / BLAS than the reference, 2026-12-26): two tiers.
#   exact tier : every integer array NOT listed below, every TSV cell that is an integer or a string (sha1 + shape, as in strict mode).
#   fit tier   : (a) histograms / axis counts of fitted quantities, FIT_HISTS: same shape and same total, and, when the reference holds
#                fit_hists.npz (written by --make), L1 distance <= max(4, 1e-3 * total);
#                (b) float TSV cells (fit parameters): passes the strict rule or |a - b| <= 1e-3 * max(|a|, |b|).
#   energy_mod.npz  hist_mod, hist_mod_oos, hist_pool, hist_pool_oos, under_mod, over_mod, under_mod_oos, over_mod_oos
#                   (E - E' histograms: E' and the axes come from least-squares fits)
#   pileup_mod.npz  core_h_db, core_h_tail, core_h_w50, core_h_chi2 (P4 core-fit histograms: fitted db, tail, width, chi2)
# Float npz arrays keep the strict-mode sum rule (rel 1e-6) in both modes.  Measured ifarm (Linux x86, OpenBLAS) vs Mac (arm64, Accelerate),
# run 24590 split 10: CHANGES_20261225.md "ifarm smoke 2026-12-26".
FIT_HISTS = {"energy_mod.npz": ("hist_mod", "hist_mod_oos", "hist_pool", "hist_pool_oos", "under_mod", "over_mod", "under_mod_oos", "over_mod_oos"),
             "pileup_mod.npz": ("core_h_db", "core_h_tail", "core_h_w50", "core_h_chi2")}
PLAT_REL, PLAT_L1_MIN, PLAT_L1_REL = 1e-3, 4, 1e-3     # L1 rel 1e-3: measured worst case 1.7e-4 (core_h_chi2), margin 5.9
FIT_HIST_NPZ = "fit_hists.npz"


def is_fit_hist(fname: str, key: str) -> bool:
    return key in FIT_HISTS.get(fname, ())


def l1_limit(total: float) -> float:
    return max(PLAT_L1_MIN, PLAT_L1_REL * abs(total))


def digest_rows(d: Path) -> list[dict]:
    """One row per (file, key) of every *_mod.npz of a job directory."""
    import hashlib
    out = []
    for f in sorted(Path(d).glob("*_mod.npz")):
        for k, v in sorted(fs_io.load_npz(f)[1].items()):
            r = dict(file=f.name, key=k, dtype=str(v.dtype), shape="x".join(map(str, v.shape)), sum="", min="", max="")
            if v.dtype.kind in "iufb":
                a = v.astype(np.float64) if v.dtype.kind == "f" else v.astype(np.int64)
                r["sum"] = repr(float(np.nansum(a))) if v.dtype.kind == "f" else str(int(a.sum()))
                if a.size:
                    r["min"], r["max"] = repr(float(np.nanmin(a))), repr(float(np.nanmax(a)))
                b = np.round(v.astype(np.float64), 9).tobytes() if v.dtype.kind == "f" else np.ascontiguousarray(v).tobytes()
            else:
                b = "\n".join(map(str, v.ravel())).encode()
            r["sha1"] = hashlib.sha1(b).hexdigest()
            out.append(r)
    return out


def _cell_ok(col: str, x: str, y: str, platform: bool = False) -> tuple[bool, str]:
    if x == y:
        return True, ""
    fx, fy = _f(x), _f(y)
    if math.isnan(fx) or math.isnan(fy):
        return False, f"{x!r} vs {y!r}"
    isint = lambda t: t.lstrip("-").isdigit()           # noqa: E731
    if isint(x) and isint(y):
        return False, f"{x} vs {y}"                      # counters: identical
    tol = TOL_TIME_PS if col.endswith("_ps") else TOL_ENERGY * max(1.0, abs(fx), abs(fy)) if col.startswith(("res_", "mu_", "eprime")) else \
        1e-6 * max(1.0, abs(fx), abs(fy))
    if abs(fx - fy) <= tol:
        return True, ""
    if platform:
        rel = abs(fx - fy) / max(abs(fx), abs(fy), 1e-300)
        return rel <= PLAT_REL, f"{x} vs {y} (rel {rel:.2e}, platform tol {PLAT_REL:g})"
    return False, f"{x} vs {y} (tol {tol:g})"


def run_reference(a) -> int:
    d = Path(a.tree) / a.rt / f"run_{a.run}"
    ref = Path(a.ref_dir)
    if not (d / "manifest.json").exists():
        print(f"FAIL: {d}: no manifest.json"); return 1
    dig = digest_rows(d)
    if a.make:
        ref.mkdir(parents=True, exist_ok=True)
        for n in REF_TSVS:
            (ref / n).write_bytes((d / n).read_bytes())
        fs_io.write_tsv(ref / "mod_digest.tsv", fs_io.read_header(d / "energy_run.tsv"), dig, list(DIGEST_COLS))
        fh = {f"{fn}:{k}": v for fn, ks in FIT_HISTS.items() for k, v in fs_io.load_npz(d / fn)[1].items() if k in ks}
        np.savez_compressed(ref / FIT_HIST_NPZ, **fh)       # for the L1 tier of --platform checks
        print(f"wrote reference {ref}: {len(dig)} digest rows, {sum(f.stat().st_size for f in ref.iterdir())} bytes")
        return 0
    plat = bool(getattr(a, "platform", False))
    mode = "platform" if plat else "strict"
    lab = (lambda t: f"platform:{t}") if plat else (lambda t: "strict")     # tier label of a FAIL line
    bad = 0
    tol_n = 0
    fh = {}
    if plat and (ref / FIT_HIST_NPZ).exists():
        with np.load(ref / FIT_HIST_NPZ) as z:
            fh = {k: z[k] for k in z.files}
    refd = {(r["file"], r["key"]): r for r in fs_io.read_tsv(ref / "mod_digest.tsv")[1]}
    for r in dig:
        e = refd.pop((r["file"], r["key"]), None)
        tier = "exact"
        if e is None:
            ok, msg = False, "key not in the reference"
        elif plat and is_fit_hist(r["file"], r["key"]):
            tier = "fit-hist"
            ok, msg = r["shape"] == e["shape"] and r["sum"] == e["sum"], f"shape {r['shape']} vs {e['shape']}, total {r['sum']} vs {e['sum']}"
            ref_arr = fh.get(f"{r['file']}:{r['key']}")
            if ok and ref_arr is not None:
                cur = fs_io.load_npz(d / r["file"])[1][r["key"]]
                l1 = float(np.abs(cur.astype(np.int64) - ref_arr.astype(np.int64)).sum())
                lim = l1_limit(float(ref_arr.sum()))
                ok, msg = l1 <= lim, f"L1 {l1:g} > limit {lim:g}" if l1 > lim else f"L1 {l1:g} <= {lim:g}"
                tol_n += ok and l1 > 0
            elif ok and r["sha1"] != e["sha1"]:
                tol_n += 1
                print(f"  note {r['file']}:{r['key']}: sha1 differs, shape and total equal; reference has no {FIT_HIST_NPZ}: L1 not checked")
        elif r["dtype"].startswith(("int", "uint", "bool")) or r["dtype"].startswith("<U"):
            ok, msg = (r["sha1"] == e["sha1"] and r["shape"] == e["shape"]), "sha1/shape differ"
        else:
            tier = "float-sum"
            sa, sb = _f(r["sum"]), _f(e["sum"])
            ok = r["shape"] == e["shape"] and (sa == sb or abs(sa - sb) <= 1e-6 * max(abs(sb), 1e-300))
            msg = f"sum {r['sum']} vs {e['sum']}"
        if not ok:
            bad += 1
            print(f"  FAIL [{lab(tier)}] {r['file']}:{r['key']}: {msg}")
    for (f, k) in refd:
        bad += 1
        print(f"  FAIL [{lab('exact')}] {f}:{k}: missing in the tree")
    print(f"{'PASS' if not bad else 'FAIL'}: digest {len(dig)} arrays" + (f" ({tol_n} fit histograms differ within the platform bound)" if plat else ""))
    for n in REF_TSVS:
        _, xa = fs_io.read_tsv(d / n)
        _, xb = fs_io.read_tsv(ref / n)
        nb = 0
        if len(xa) != len(xb):
            nb += 1
            print(f"  FAIL [{lab('exact')}] {n}: {len(xa)} rows vs {len(xb)}")
        for i, (ra, rb) in enumerate(zip(xa, xb)):
            for c in ra:
                if "wall" in c:
                    continue
                ok, msg = _cell_ok(c, ra[c], rb.get(c, ""), plat)
                if not ok:
                    nb += 1
                    both_int = ra[c].lstrip("-").isdigit() and rb.get(c, "").lstrip("-").isdigit()
                    print(f"  FAIL [{lab('exact' if both_int or math.isnan(_f(ra[c])) else 'fit-float')}] {n} row {i} {c}: {msg}")
        print(f"{'PASS' if not nb else 'FAIL'}: {n} ({len(xa)} rows)")
        bad += nb
    print(f"{'PASS' if not bad else 'FAIL'}{' (platform)' if plat and not bad else ''}: reference check {a.rt} run {a.run}")
    return 0 if not bad else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("local", help="job outputs vs the local chain (F4)")
    p.add_argument("--out-root", type=Path, default=DEFAULT_OUT)
    p.add_argument("--work-root", type=Path, default=None, help="job work root (candidates.npz): per-split candidate and flag checks")
    p.add_argument("--runs", default="", help="rt:run,rt:run (default: every complete job under --out-root)")
    p.add_argument("--tsv", type=Path, default=DEFAULT_TSV)
    p.add_argument("--skip-pileup", action="store_true", help="skip the slow PR.load of the local scan")
    p = sub.add_parser("v4", help="stage-2 v4 rows vs the v4 BM report and v4_calibration_20261219.tsv")
    p.add_argument("--out-root", type=Path, default=DEFAULT_OUT)
    p.add_argument("--work-root", type=Path, default=None, help="with --make-stage2: scratch work layout (symlinks to the scan files)")
    p.add_argument("--make-stage2", type=Path, default=None, metavar="SCAN_DIR", help="first run stage 2 --chain v4 over SCAN_DIR/<rt>/run_<run>.npz")
    p.add_argument("--nproc", type=int, default=1, help="with --make-stage2: BM worker processes")
    p.add_argument("--tsv", type=Path, default=DEFAULT_V4_TSV)
    p = sub.add_parser("farm", help="two out trees of the same job (D12)")
    p.add_argument("--farm", type=Path, required=True)
    p.add_argument("--mac", type=Path, required=True)
    p.add_argument("--rt", required=True)
    p.add_argument("--run", type=int, required=True)
    p.add_argument("--farm-work", type=Path, default=None)
    p.add_argument("--mac-work", type=Path, default=None)
    p = sub.add_parser("reference", help="git-friendly reference of one out tree (smoke test)")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--make", action="store_true")
    g.add_argument("--check", action="store_true")
    p.add_argument("tree", type=Path)
    p.add_argument("rt")
    p.add_argument("run", type=int)
    p.add_argument("--ref-dir", type=Path, required=True)
    p.add_argument("--platform", action="store_true", help="--check across CPU/BLAS platforms: exact for counters and integer arrays, tolerance for "
                   "fit-derived histograms and float TSV cells (FIT_HISTS, PLAT_*); default: strict")
    a = ap.parse_args(argv)
    return {"local": run_local, "v4": run_v4, "farm": run_farm, "reference": run_reference}[a.mode](a)


if __name__ == "__main__":
    sys.exit(main())
