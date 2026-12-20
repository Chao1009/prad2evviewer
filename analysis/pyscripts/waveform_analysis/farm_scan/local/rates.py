#!/usr/bin/env python3
"""rates.py -- exotic, pile-up and by-product rates with Wilson intervals (package F3, D8, D9).

Inputs : the out tree through fs_common: pileup_mod.npz per run (summed over runs per rt for the merged tables), manifest headers (splits).
Rates  : every percentage is c / n in % with the 68 % Wilson interval (exotic_p4_module_rates.wilson) as <name>_pct / _lo / _hi next to the count
         <name>_n.  small_n = 1 when the denominator is below exotic_p12 SMALL_N (100) kept channels.  No threshold is defined here (no "hot"
         cut): occupancy is given per pass event and relative to the median over the modules with kept channels (occ_rel_median).
  n_kept denominators: f1..f5 (exclusive exotic categories, f4 > f5 > f1 > f2 > f3; f4 / f5 are the saturation categories), f_any = f1+..+f5,
         cut (PR cut pile-up), k2 (k >= 2 pulses in the channel, from k_counts), sat_nclip (clipped pulses), bad_fit.
  n_pass denominator: occ (kept channels per pass event; a percentage of the pass events, NaN interval if kept > pass).
  per P12 slice (edges from the file): n = the slice's kept channels; k2, cut, f1..f5.
  pedestal: ped_mean = sum / n of b_ref, sig_ref = sum / n of sig_ref (the reducer's per-file sums); dead_splits = splits in which the module was dead.
Outputs (<out-dir>/farm_scan_<rt>_<kind>_<date>.tsv, fs_io header; the five watch-list modules W335 W613 W307 W457 W398 are always rows, watch = 1):
  rates_module  one row per module, merged over the runs of the rt
  rates_run     one row per run (kind run) and the merged rt (kind rt): totals over modules; kept per event, dead modules, median ped / sig_ref
  rates_modrun  one row per run and module (rows with no kept channel, not dead and not watch-list are omitted)
  rates_slice   per slice: kind module_rt (merged), run (totals per run), rt (merged totals), module_run (watch-list modules only)
  modrun_slice  <out-dir>/farm_scan_<rt>_modrun_slice_<date>.npz  counts [run, module, slice] of sl_kept, sl_k2, sl_cut, sl_f1..f5 (all modules, all runs)
Usage: rates.py <out tree> [--tag T] [--out-dir D]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402
import fs_io  # noqa: E402

FL = (1, 2, 3, 4, 5)
SL_FLAGS = tuple(f"sl_f{i}" for i in FL)


def _small_n():
    return fc.analysis()[1].SMALL_N


def stat_cols(P: dict, n_pass, n_splits) -> dict:
    """Rate columns of the per-module (or total, leading axis 1) arrays P of pileup_mod; n_pass scalar, n_splits scalar or array."""
    nk = np.asarray(P["n_kept"])
    c = {"n_kept": nk, "small_n": (nk < _small_n()).astype(int)}
    for i in FL:
        c |= fc.rate_cols(f"f{i}", P[f"f{i}"], nk)
    c |= fc.rate_cols("f_any", sum(P[f"f{i}"] for i in FL), nk)
    c |= fc.rate_cols("cut", P["n_cut"], nk)
    c |= fc.rate_cols("k2", np.asarray(P["k_counts"])[:, 2:].sum(1), nk)
    c |= fc.rate_cols("sat_nclip", P["n_sat_nclip"], nk)
    c |= fc.rate_cols("bad_fit", P["n_bad_fit"], nk)
    c |= fc.rate_cols("occ", nk, np.full(nk.shape, float(n_pass)))
    return c


def occ_rel(n_kept, n_pass) -> np.ndarray:
    occ = np.asarray(n_kept, float) / max(float(n_pass), 1.0)
    pos = np.asarray(n_kept) > 0
    return occ / np.median(occ[pos]) if pos.any() else np.full(occ.shape, fc.NAN)


def ped_cols(P: dict) -> dict:
    with np.errstate(invalid="ignore", divide="ignore"):
        return dict(ped_mean=np.where(P["b_ref_n"] > 0, P["b_ref_sum"] / np.maximum(P["b_ref_n"], 1), fc.NAN),
                    sig_ref=np.where(P["sig_ref_n"] > 0, P["sig_ref_sum"] / np.maximum(P["sig_ref_n"], 1), fc.NAN))


def _module_cols(P, n_pass, n_splits, names, watch) -> dict:
    return dict(module=names, watch=watch.astype(int), **stat_cols(P, n_pass, n_splits), occ_rel_median=occ_rel(P["n_kept"], n_pass),
                **ped_cols(P), dead_splits=P["dead_splits"], n_splits=n_splits)


def module_rows(rt: fc.RT) -> list[dict]:
    P = rt.merged("pileup")
    names = np.asarray(P["modules"]).astype(str)
    n_pass, n_spl = int(P["n_pass"][0]), sum(len(rt.run_splits(r)) for r in rt.runs)
    cols = _module_cols(P, n_pass, n_spl, names, fc.watch_flags(names))
    return fc.table_rows(dict(rt=rt.rt, n_runs=len(rt.runs), n_pass=n_pass, **cols), len(names))


def _totals(P):
    return {k: (v.sum(0, keepdims=True) if v.ndim and v.shape[0] == len(P["modules"]) else v) for k, v in P.items()
            if k not in ("modules", "slice_edges")}


def run_rows(rt: fc.RT) -> list[dict]:
    rows = []
    items = [("run", r, rt.run_mod(r, "pileup"), len(rt.run_splits(r))) for r in rt.runs]
    items.append(("rt", "", rt.merged("pileup"), sum(i[3] for i in items)))
    for kind, run, P, n_spl in items:
        n_pass = int(P["n_pass"][0])
        T = _totals(P)
        ped = ped_cols(P)
        cols = stat_cols(T, n_pass, n_spl)
        cols.pop("occ_n"), cols.pop("occ_pct"), cols.pop("occ_lo"), cols.pop("occ_hi")
        rows += fc.table_rows(dict(kind=kind, rt=rt.rt, run=run, n_splits=n_spl, n_pass=n_pass, **cols,
                                   kept_per_event=T["n_kept"] / max(n_pass, 1),
                                   n_dead_modules=int((P["dead_splits"] > 0).sum()), dead_splits_total=int(P["dead_splits"].sum()),
                                   ped_mean_median=float(np.nanmedian(ped["ped_mean"])), sig_ref_median=float(np.nanmedian(ped["sig_ref"]))), 1)
    return rows


def modrun_rows(rt: fc.RT) -> list[dict]:
    rows = []
    names = np.asarray(rt.merged("pileup")["modules"]).astype(str)
    watch = fc.watch_flags(names)
    for run in rt.runs:
        P = rt.run_mod(run, "pileup")
        n_spl = len(rt.run_splits(run))
        cols = _module_cols(P, int(P["n_pass"][0]), n_spl, names, watch)
        keep = (P["n_kept"] > 0) | watch | (P["dead_splits"] > 0)
        cols = {k: (v[keep] if isinstance(v, np.ndarray) else v) for k, v in cols.items()}
        rows += fc.table_rows(dict(rt=rt.rt, run=run, **cols), int(keep.sum()))
    return rows


def slice_cols(P: dict, sl_edges) -> dict:
    """Rate columns per slice of arrays with leading axis m and 10 slices: flattened [m * nsl] (module-major)."""
    kept = np.asarray(P["sl_kept"])
    m, nsl = kept.shape
    flat = lambda a: np.asarray(a).reshape(-1)   # noqa: E731
    c = dict(slice=np.tile(np.arange(nsl), m), e_lo_MeV=np.tile(sl_edges[:-1], m), e_hi_MeV=np.tile(sl_edges[1:], m),
             n_kept=flat(kept), small_n=(flat(kept) < _small_n()).astype(int))
    c |= fc.rate_cols("k2", flat(P["sl_k2"]), flat(kept))
    c |= fc.rate_cols("cut", flat(P["sl_cut"]), flat(kept))
    for i in FL:
        c |= fc.rate_cols(f"f{i}", flat(P[f"sl_f{i}"]), flat(kept))
    return c, m * nsl


def slice_rows(rt: fc.RT) -> list[dict]:
    P = rt.merged("pileup")
    edges = np.asarray(P["slice_edges"], float)
    names = np.asarray(P["modules"]).astype(str)
    watch = fc.watch_flags(names)
    nsl = len(edges) - 1
    rows = []

    def add(kind, run, Q, who, w):
        c, n = slice_cols(Q, edges)
        rows.extend(fc.table_rows(dict(kind=kind, rt=rt.rt, run=run, module=np.repeat(who, nsl), watch=np.repeat(w, nsl), **c), n))

    add("module_rt", "", P, names, watch.astype(int))
    add("rt", "", _totals(P), np.array(["ALL"]), np.zeros(1, int))
    for run in rt.runs:
        Q = rt.run_mod(run, "pileup")
        add("run", run, _totals(Q), np.array(["ALL"]), np.zeros(1, int))
        add("module_run", run, {k: Q[k][watch] for k in Q if k.startswith("sl_")}, names[watch], np.ones(int(watch.sum()), int))
    return rows


def write_modrun_slice(out_dir: Path, rt: fc.RT, tag: str, date=None) -> Path:
    keys = ("sl_kept", "sl_k2", "sl_cut") + SL_FLAGS
    P0 = rt.merged("pileup")
    arr = {k: np.stack([rt.run_mod(r, "pileup")[k] for r in rt.runs]).astype(np.int32) for k in keys}
    p = Path(out_dir) / fc.out_name(rt.rt, "modrun_slice", "npz", date)
    fs_io.save_npz(p, rt.header(tag, "modrun_slice"), runs=np.array(rt.runs), modules=P0["modules"], slice_edges=P0["slice_edges"], **arr)
    return p


def main():
    a = fc.cli_args(__doc__)
    try:
        rts = [r for r in fc.load_all(a.out_tree) if r.runs]
    except fc.ProvenanceError as e:
        sys.exit(f"refused: {e}")
    for rt in rts:
        for kind, fn in (("rates_module", module_rows), ("rates_run", run_rows), ("rates_modrun", modrun_rows), ("rates_slice", slice_rows)):
            print(fc.write_table(a.out_dir, rt, a.tag, kind, fn(rt)))
        print(write_modrun_slice(a.out_dir, rt, a.tag))
        for r in run_rows(rt):
            print(f"  {rt.rt} {r['kind']} {r['run']}: " + ", ".join(f"f{i} {r[f'f{i}_pct']:.4f} [{r[f'f{i}_lo']:.4f}, {r[f'f{i}_hi']:.4f}] %"
                                                                  for i in FL))


if __name__ == "__main__":
    main()
