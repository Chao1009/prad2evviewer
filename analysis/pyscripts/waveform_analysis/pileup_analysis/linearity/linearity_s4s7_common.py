#!/usr/bin/env python3
"""linearity_s4s7_common.py -- selection cuts and shared helpers of S4-S7 of the raw-peak vs fitted-integral linearity study (2026-11-19).

Selection (user decisions 2026-11-19, applied everywhere in S4-S7 and in the re-derived S3 baseline):
  cut A  'chi2'  : drop pulses with template-fit chi2/dof > 4 AND calibrated energy E < 100 MeV (potential cross-talk).  chi2/dof = ch_chi2 of the pile-up fitter (pileup_rates.fit,
                   sigma(t) variance, sigma_ref noise; stored in data_<rt>.npz as 'chi2').  E = integral x factor = A_main x factor x load_iint I_m (factor of the run's
                   runinfo calibration file), i.e. pileup_rates.module_gain x A_main (equal except for 3-4 invalid-bank modules per run type, where the fallback differs by <2 %), the energy that pileup_rates uses for its 0.1 E_beam cut.  No new calibration factor.
  cut B  'exo'   : drop pulses whose exclusive exotic category (exotic_p4_module_rates.flags_of: priority f4 > f5 > f1 > f2 > f3, uniform thresholds D1 = 8, T1 = -5, W2 = 3, LAM = 2) is
                   f1, f2, f3 or f4; category f5 (saturated single) and unflagged rows stay.  Flags for the cached rows: cache/exo_<rt>.npz (linearity_exo_flags.py).
  modes: 'none' (S1-S3 selection), 'chi2', 'exo', 'both' (the standing selection of S4-S7; 'both' removes the union).
Statistics: the data cache is a stratified sample (class x integral stratum); the population weight of a row is lc.row_weights.  Fractions of the population are weighted sums; the 68 %
Wilson interval uses the Kish effective sample size n_eff = (sum w)^2 / sum w^2 of the denominator rows (fractions from exact counts, where available, use the counts).
"""
from __future__ import annotations

import os
os.environ.setdefault("PRAD2_DATABASE_DIR", "/Users/L00338853/work/PRad/prad2evviewer/database")
import sys
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import linearity_common as lc                            # noqa: E402  (sets the PILEUP_* defaults, imports numpy)
import numpy as np                                       # noqa: E402

RTS, RT_LABEL, CACHE = lc.RTS, lc.RT_LABEL, lc.CACHE
STAMP = "20261119"
CHI2_CUT, E_CUT_MEV = 4.0, 100.0
MODES = ("none", "chi2", "exo", "both")
MODE_LABEL = {"none": "no cut (S1-S3)", "chi2": "chi2/dof > 4 & E < 100 MeV removed", "exo": "exotic f1-f4 removed", "both": "both cuts"}

_FAC = {}


def wilson(k, n, z=1.0):
    """(p, lo err, hi err) Wilson interval (68 % for z = 1) of k of n; n may be an effective (non-integer) sample size."""
    if n <= 0:
        return np.nan, np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, p - (c - h), (c + h) - p


def kish(w):
    w = np.asarray(w, float)
    return float(w.sum() ** 2 / max((w * w).sum(), 1e-300))


def wfrac(mask, w, base=None):
    """Weighted fraction (percent) of rows in mask among rows in base (all if None) with Wilson 68 % errors (percent) from the Kish n_eff of the base rows: (pct, lo, hi, n_rows, n_eff)."""
    base = np.ones(mask.size, bool) if base is None else base
    wb = w[base]
    if wb.size == 0:
        return (np.nan,) * 3 + (0, 0.0)
    f = float(w[base & mask].sum() / wb.sum())
    ne = kish(wb)
    _, lo, hi = wilson(f * ne, ne)
    return 100 * f, 100 * lo, 100 * hi, int(base.sum()), ne


def module_factor(run, names):
    """E / integral (MeV per integral unit) of each module name for a run: 'factor' of the run's calibration file (pileup_rates.run_config)."""
    pr = lc.pr_module()
    if run not in _FAC:
        cfg = pr.run_config(int(run))
        _FAC[run] = ({m["name"]: float(m.get("factor", 0.0)) for m in json.load(open(pr.DB_DIR / cfg["calib"]))}, cfg["calib"], cfg["beam"])
    fac = _FAC[run][0]
    return np.array([fac.get(str(n), 0.0) for n in names])


_NAMES = {}


def _names(rt, run):
    if run not in _NAMES:
        _NAMES[run] = np.load(lc.SAMPLE_DIR / f"run_{run}.npz")["mod_name"]
    return _NAMES[run]


def load_data(rt, with_exo=True):
    """Data cache of rt with extras: w (population weight), e_mev, rej_chi2, rej_exo (bool), cat (exotic category, 0 if no exo cache) and keep[mode] masks."""
    d = lc.load_cache("data", rt)
    d["w"] = lc.row_weights(rt, d)
    out = np.full(d["integral"].size, np.nan)
    for r in np.unique(d["run"]):
        f = module_factor(int(r), _names(rt, int(r)))
        m = d["run"] == r
        fm = f[d["midx"][m].astype(int)]
        out[m] = d["integral"][m] * np.where(fm > 0, fm, np.nan)
    d["e_mev"] = out
    d["rej_chi2"] = (d["chi2"] > CHI2_CUT) & (out < E_CUT_MEV)
    if with_exo and (CACHE / f"exo_{rt}.npz").exists():
        ex = lc.load_cache("exo", rt)
        d["cat"] = ex["cat"].astype(np.int8)
        d["w50"] = ex["w50"]
        d["rej_exo"] = np.isin(d["cat"], (1, 2, 3, 4))
    else:
        d["cat"] = np.zeros(d["integral"].size, np.int8)
        d["rej_exo"] = np.zeros(d["integral"].size, bool)
    d["keep"] = {"none": np.ones(d["integral"].size, bool), "chi2": ~d["rej_chi2"], "exo": ~d["rej_exo"], "both": ~(d["rej_chi2"] | d["rej_exo"])}
    return d


def subset(d, mask):
    """Row subset of every per-row array of d (dict values with leading dimension n); non-array entries are copied."""
    n = d["integral"].size
    out = {}
    for k, v in d.items():
        if isinstance(v, np.ndarray) and v.shape[:1] == (n,):
            out[k] = v[mask]
        elif k == "keep":
            out[k] = {m: x[mask] for m, x in v.items()}
        else:
            out[k] = v
    return out


def write_tsv(path, rows, header):
    """rows: list of tuples; floats are written with 6 significant digits."""
    def f(v):
        if isinstance(v, (float, np.floating)):
            return "nan" if not np.isfinite(v) else f"{v:.6g}"
        return str(v)
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(f(v) for v in r) + "\n")
