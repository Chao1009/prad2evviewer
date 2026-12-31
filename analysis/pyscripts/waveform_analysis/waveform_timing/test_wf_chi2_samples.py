"""Tests of the wf_chi2_samples helpers (synthetic data only, no prad2py): python3 -m pytest test_wf_chi2_samples.py -q"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import wf_chi2_samples as W


def test_chi2_dof_of_pure_noise_is_one():
    rng = np.random.default_rng(1)
    n, ns, sig = 4000, 100, 2.0
    model = np.tile(100.0 + 50.0 * np.exp(-np.arange(ns) / 10.0), (n, 1))
    Y = model + rng.normal(0, sig, (n, ns))
    mask = np.zeros((n, ns), bool)
    mask[:, 20:52] = True                                   # one 32-sample window
    c, dof = W.chi2_dof(Y, model, mask, np.full((n, ns), sig ** 2), np.ones(n, int))
    assert (dof == 32 - 3).all()
    assert abs(np.mean(c) * 29 / 32 - 1.0) < 0.02            # model exact: chi2 / 32 samples ~ 1
    c0, _ = W.chi2_dof(Y[:2], model[:2], mask[:2], np.full((2, ns), 4.0), np.array([0, 1]))
    assert np.isnan(c0[0]) and np.isfinite(c0[1])          # no pulse: NaN


def test_summary_fraction_histogram_and_errors():
    x = np.r_[np.full(900, 1.0), np.full(90, 5.0), np.full(10, 500.0), np.nan]
    s = W.summary(x)
    assert s["n"] == 1000 and abs(s["good"] - 0.9) < 1e-12
    assert abs(s["good_err"] - np.sqrt(0.09 / 1000)) < 2e-4  # Wilson half-width ~ binomial error
    assert abs(s["gt100"] - 0.01) < 1e-12 and s["median"] == 1.0
    assert s["hist"].sum() == 1000
    assert W.binom(0, 50)[1] > 0 and W.binom(50, 50)[1] > 0  # never 0 at the edges
    assert W.summary(np.array([1e-9, 1e9]))["hist"][[0, -1]].tolist() == [1, 1]   # end bins hold under- and overflow


def test_classify_priority_and_dip():
    cat = W.classify(nclip=[1, 0, 0, 0, 0, 0], k=[2, 2, 1, 1, 1, 1], dip=[1, 1, 1, 0, 0, 0], far=[0, 0, 0, 1, 0, 0],
                     a_main=[10, 10, 10, 10, 10, 300])
    assert [W.CATS[c] for c in cat] == ["saturated", "pile-up", "pre-rise dip", "baseline", "low amplitude", "shape"]
    Y = np.full((2, 100), 100.0)
    Y[0, 39] = 90.0                                          # 10 ADC below baseline one sample before onset sample 40
    Y[1, 30] = 90.0                                          # far from the onset: no dip
    assert W.pre_rise_dip(Y, np.full(2, 100.0), np.full(2, 158.0), np.full(2, 2.0)).tolist() == [True, False]


def test_pick_is_reproducible_and_split():
    chi2 = np.r_[np.full(500, 1.0), np.full(40, 7.0)]
    g1, b1 = W.pick(chi2, 100)
    g2, b2 = W.pick(chi2, 100)
    assert (g1 == g2).all() and (b1 == b2).all()
    assert len(g1) == 100 and len(b1) == 40 and (chi2[g1] < W.GOOD_LT).all() and (chi2[b1] >= W.GOOD_LT).all()


def test_fmt_always_shows_an_uncertainty():
    assert W.fmt(0, 100) == "< 0.99 %" and W.fmt(100, 100).startswith("> 99.0")
    assert W.fmt(27950, 28060) == "99.61 ± 0.04 %" and W.fmt(0, 0) == "-"


def test_seed_sample_is_default_and_members_optional():
    n = 6
    d = dict(k=np.ones(n, int), chi2=np.arange(n, dtype=float), seed=np.array([1, 0, 0, 1, 1, 0], bool),
             ev=np.array([10, 10, 10, 11, 12, 12]), mod_name=np.array(["W1"] * n), tf=np.arange(n), run=1)
    (lab, s), = W.samples(d, members=False)
    assert s["chi2"].tolist() == [0.0, 3.0, 4.0] and s["seed"].all() and s["run"] == 1 and s["mod_name"].size == n
    sets = W.samples(d, members=True)
    assert len(sets) == 2 and sets[1][1]["ev"].tolist() == [10, 10, 10, 12, 12]   # members of clusters 10 and 12, seeds included
