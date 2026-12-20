#!/usr/bin/env python3
"""le_common.py -- shared helpers of the low-energy energy-reconstruction packages L1-L4 (plan notes/plan_low_energy_reco_20261121.md, 2026-11-21).

    wilson(k, n)          -> (p, lo, hi)   Wilson 68 % interval (z = 1) of k of n, absolute bounds (lo, hi are probabilities, not errors)
    out_path(stem)        -> (pdf, tsv)    LE/<stem>_20261121.pdf and .tsv (a namedtuple: attributes .pdf, .tsv; out_path(stem, "pdf") gives one Path)
    ring_of(geo)          -> int[n mod]    BM.module_regions: index into RING_NAMES (I1, I2, I3, M, O, H, T), -1 lead glass
    seed_fraction(...)    per-cluster seed energy / cluster energy from flat member arrays
    v3_veto(clip, frac)   saturated-seed veto V3 of exotic_events/exotic_p10_yield_impact.py:75,119-145 (clipped seed, seed fraction > 0.95)
    write_tsv(path, rows) TSV with the linearity layout `table run_type key quantity value value_err n`
Never edit the signatures above: le1 .. le4 import them.
"""
from __future__ import annotations

import os
os.environ.setdefault("PRAD2_DATABASE_DIR", "/Users/L00338853/work/PRad/prad2evviewer/database")
import sys
from collections import namedtuple
from pathlib import Path

HERE = Path(__file__).resolve().parent                 # LE
WA = HERE.parent.parent                                # waveform_analysis
PYDIR = WA.parent                                      # analysis/pyscripts
sys.dont_write_bytecode = True
for _p in (str(WA), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np                                     # noqa: E402

STAMP = "20261121"
CACHE = HERE / "cache"                                 # gitignored (**/cache/)
SCAN_ROOT = PYDIR / "output" / "energy_resolution" / "scan"
TA_PAIRS = PYDIR / "output" / "energy_resolution" / "moller_x17" / "pairs_g4.npz"
REF_ROOT = PYDIR / "output" / "energy_resolution" / "control_phase2_v3_20261114" / "v3_defaults"   # control-v3 report root (gains, position corrections)
RING_NAMES = ("I1", "I2", "I3", "M", "O", "H", "T")    # BM.REGION_NAMES
RT_LABEL = {"0p73GeV_H2": "0.73 GeV H2", "2p24GeV_H2": "2.24 GeV H2", "3p49GeV_H2": "3.49 GeV H2", "2p24GeV_Ta_X17": "2.24 GeV Ta (X17)"}
# explicit run lists (never a directory glob; 24937 and the *_old / 26230 runs are not in the local set)
RUNS = {"0p73GeV_H2": (24590, 24603), "2p24GeV_H2": (25228, 25257), "3p49GeV_H2": (24698, 24911), "2p24GeV_Ta_X17": (25800, 26138)}
NONSHOWER_F = 0.95                                     # V3: seed energy fraction above this = not a normal shower
TSV_HEADER = ("table", "run_type", "key", "quantity", "value", "value_err", "n")


def wilson(k, n, z=1.0):
    """(p, lo, hi): Wilson interval (68 % for z = 1) of k of n; lo, hi are absolute bounds on the probability.  n = 0 gives (nan, nan, nan)."""
    if n <= 0:
        return float("nan"), float("nan"), float("nan")
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * np.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / d
    return float(p), float(max(c - h, 0.0)), float(min(c + h, 1.0))


def out_path(stem, ext=None):
    """LE/<stem>_20261121.{pdf,tsv}: with ext None the pair (pdf, tsv) as a namedtuple, else the single path of that extension."""
    P = namedtuple("OutPath", "pdf tsv")
    pair = P(HERE / f"{stem}_{STAMP}.pdf", HERE / f"{stem}_{STAMP}.tsv")
    return pair if ext is None else getattr(pair, ext.lstrip("."))


def ring_of(geo):
    """[n modules] index into RING_NAMES of every module of the geometry dict geo (BM.clusterers): I1, I2, I3, M, O, H, T; -1 for lead glass."""
    import energy_resolution_benchmark as BM
    return BM.module_regions(geo)


def seed_fraction(seed, cnt, mi, me):
    """Seed energy / cluster energy per cluster from flat member arrays (mi, me; cnt members per cluster; member energies as given).  A seed
    module counted twice (two pulses) adds up."""
    seed = np.asarray(seed, np.int64)
    cid = np.repeat(np.arange(seed.size), np.asarray(cnt, np.int64))
    me = np.asarray(me, float)
    tot = np.bincount(cid, weights=me, minlength=seed.size)
    es = np.bincount(cid, weights=me * (np.asarray(mi, np.int64) == seed[cid]), minlength=seed.size)
    return es / np.maximum(tot, 1e-12)


def v3_veto(clip, frac):
    """V3 of exotic_p10_yield_impact.py (veto_masks / veto_stage): saturated seed AND seed energy fraction > NONSHOWER_F (the 'fakes': 1-5-member
    clusters with a clipped seed).  Here the saturated seed is the benchmark's `clip` flag (PbWO4 seed hit from the WaveAnalyzer fallback, i.e. clipped
    waveform), because the exotic categories f4 / f5 are not in the scan.  Bool per cluster, True = vetoed."""
    return np.asarray(clip, bool) & (np.asarray(frac, float) > NONSHOWER_F)


def fmt(v):
    if isinstance(v, (float, np.floating)):
        return "nan" if not np.isfinite(v) else f"{v:.6g}"
    return str(v)


def write_tsv(path, rows, comment=None):
    """Tab-separated file with the header `table run_type key quantity value value_err n`; rows = iterables of the seven fields (a shorter row is
    padded with nan, n with 0).  comment: first line '# ...' (several lines allowed)."""
    path = Path(path)
    lines = []
    if comment:
        lines += [c if c.startswith("#") else "# " + c for c in str(comment).splitlines()]
    lines.append("\t".join(TSV_HEADER))
    for r in rows:
        r = list(r) + [float("nan")] * (6 - len(r)) + [0] * (7 - max(len(r), 6))
        lines.append("\t".join(fmt(x) for x in r[:7]))
    path.write_text("\n".join(lines) + "\n")
    return path
