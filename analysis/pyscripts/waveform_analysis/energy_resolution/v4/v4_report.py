#!/usr/bin/env python
"""v4_report.py: v3 vs v4 side by side (plan_v4_calibration_20261219, V4). Writes v4_calibration_20261219.{tsv,pdf}, table21_v4_draft.md.

  python v4_report.py [--v3 ROOT] [--v4 ROOT] [--out DIR] | --selftest
Roots default to V4/cache/ref_v3 and V4/cache/v4 (BM report roots, <root>/<run type>/{summary,splits,regions_splits,gains}.tsv;
<root>/2p24GeV_Ta_X17_moller/summary.tsv).  A missing root or file gives nan rows, never an error.
TSV layout: table, run_type, key, quantity, value, value_err, n (as l1_reclosure); every *_pct quantity carries a value_err cell
(nan only where the source table has no SE).  Table 21 check: sigma_v4/sigma_v3 = 1 - a'_r within 2 SE (D3, Q1).
"""
import os, sys, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATE = "20261219"
GATE = {"0p73GeV_H2": "g20", "2p24GeV_H2": "g16", "3p49GeV_H2": "g16", "3p49GeV_H2_old": "g16", "2p24GeV_Ta_X17": "g4"}
RTS = list(GATE)
RINGS = ["I1", "I2", "I3", "M", "O"]
POOL = ["I1", "I2", "I3"]
MOL = "2p24GeV_Ta_X17_moller"
P_L1, P_JSON, P_LMSD, P_LMSV, P_PER = [os.path.join(HERE, "%s_%s.%s" % (n, DATE, e)) for n, e in
    (("l1_reclosure", "tsv"), ("nonlin_v4", "json"), ("lms_drift", "tsv"), ("lms_verdict", "tsv"), ("period_gains", "tsv"))]
NAN = float("nan")


def read_tsv(path):
    """(comment lines, [dict]) ; ([], []) when the file is missing.  Repeated header lines (appended files) are skipped."""
    if not os.path.exists(path):
        return [], []
    com, rows, h = [], [], None
    for l in open(path):
        l = l.rstrip("\n")
        if l.startswith("#"):
            com.append(l); continue
        c = l.split("\t")
        if h is None:
            h = c
        elif c != h and len(c) == len(h):
            rows.append(dict(zip(h, c)))
    return com, rows


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def ok(*v):
    return all(math.isfinite(x) for x in v)


def summary_row(root, rt, path=None):
    for r in read_tsv(os.path.join(root, rt, "summary.tsv"))[1]:
        if r.get("path") == (path or GATE[rt]):
            return r
    return None


def split_vals(root, rt, col, table="splits", region=None):
    """{(run, split): value} at the control gate (variant all for splits.tsv; kind ep and region for regions_splits.tsv)."""
    out = {}
    for r in read_tsv(os.path.join(root, rt, table + ".tsv"))[1]:
        if r["path"] != GATE[rt]:
            continue
        if table == "splits" and r["variant"] != "all":
            continue
        if table == "regions_splits" and (r["kind"] != "ep" or r["region"] != region):
            continue
        v = f(r.get(col))
        if math.isfinite(v):
            out[(r["run"], r["split"])] = v
    return out


def paired_ratio(A, B):
    """(ratio sum B / sum A, SE, n, mean difference B - A, SE of the difference); paired over the common splits.
    ratio SE by linearisation of the paired differences: sd(b - r a) / (sqrt(n) mean(a))."""
    k = sorted(set(A) & set(B))
    n = len(k)
    if n < 3:
        return NAN, NAN, n, NAN, NAN
    a, b = np.array([A[x] for x in k]), np.array([B[x] for x in k])
    r = b.sum() / a.sum()
    return (r, np.std(b - r * a, ddof=1) / (math.sqrt(n) * a.mean()), n, (b - a).mean(), np.std(b - a, ddof=1) / math.sqrt(n))


def pull(ratio, se_r, ap, se_ap):
    return (ratio - (1 - ap)) / math.sqrt(se_r ** 2 + se_ap ** 2) if ok(ratio, se_r, ap, se_ap) and se_r ** 2 + se_ap ** 2 > 0 else NAN


def ring_counts(root, rt):
    """{ring: total ep-cluster count at the control gate over splits} from regions_splits.tsv."""
    out = dict.fromkeys(POOL, 0.0)
    for r in read_tsv(os.path.join(root, rt, "regions_splits.tsv"))[1]:
        if r["path"] == GATE[rt] and r["kind"] == "ep" and r["region"] in out:
            out[r["region"]] += f(r["n"]) if ok(f(r["n"])) else 0
    return out


def pooled_aprime(nl, rt, counts):
    """a'_pool = sum n_r a'_r / sum n_r; SE = sum n_r se_r / sum n_r (rings share fitted parameters through the fallbacks, so the
    SEs are taken as fully correlated: an upper bound)."""
    ap = nl["a_prime"].get(rt, {})
    w = np.array([counts[r] for r in POOL]); a = np.array([ap.get(r, [NAN, NAN])[0] for r in POOL]); s = np.array([ap.get(r, [NAN, NAN])[1] for r in POOL])
    if w.sum() <= 0 or not ok(*a, *s):
        return NAN, NAN
    return float((w * a).sum() / w.sum()), float((w * s).sum() / w.sum())


def table21(v3, v4, nl, q2_ta_adopt):
    """Rows per run type (dicts) and long-format TSV rows."""
    rows = []
    for rt in RTS:
        s3, s4 = summary_row(v3, rt), summary_row(v4, rt)
        sp3, sp4 = split_vals(v3, rt, "res_cb_oos"), split_vals(v4, rt, "res_cb_oos")
        m3, m4 = split_vals(v3, rt, "mu_ep_oos"), split_vals(v4, rt, "mu_ep_oos")
        ratio, se_r, n, _, _ = paired_ratio(sp3, sp4)
        _, _, _, dmu, dmu_se = paired_ratio(m3, m4)
        ap, ap_se = pooled_aprime(nl, rt, ring_counts(v4 if os.path.isdir(os.path.join(v4, rt)) else v3, rt))
        g = lambda s, c: f(s[c]) if s else NAN
        d = dict(rt=rt, n_splits=int(g(s3, "n_splits")) if s3 else 0, s3=g(s3, "res_cb_oos"), s3e=g(s3, "res_cb_oos_se"),
                 s4=g(s4, "res_cb_oos"), s4e=g(s4, "res_cb_oos_se"), m3=g(s3, "mu_ep_oos"), m3e=g(s3, "mu_ep_oos_se"),
                 m4=g(s4, "mu_ep_oos"), m4e=g(s4, "mu_ep_oos_se"), dmu=dmu, dmue=dmu_se, ap=ap, ape=ap_se, ratio=ratio, ratio_se=se_r,
                 npair=n, pull=pull(ratio, se_r, ap, ap_se))
        d["pass"] = (abs(d["pull"]) <= 2) if math.isfinite(d["pull"]) else None
        d["adopt"] = "v3" if (rt == "2p24GeV_Ta_X17" and not q2_ta_adopt) else "v4"
        rows.append(d)
    return rows


def ring_checks(v3, v4, nl):
    out = []
    for rt in RTS:
        for ring in POOL:
            ratio, se_r, n, _, _ = paired_ratio(split_vals(v3, rt, "res_cb_oos", "regions_splits", ring), split_vals(v4, rt, "res_cb_oos", "regions_splits", ring))
            ap, ape = nl["a_prime"].get(rt, {}).get(ring, [NAN, NAN])
            out.append(dict(rt=rt, ring=ring, ratio=ratio, se=se_r, n=n, ap=ap, ape=ape, pull=pull(ratio, se_r, ap, ape)))
    return out


def l1_tables(rows):
    cl = {}
    for r in rows:
        if r["table"] == "closure_odd_low_ge300":
            arm, ring = r["key"].split("|")
            cl.setdefault((r["run_type"], ring, arm), {})[r["quantity"]] = (f(r["value"]), f(r["value_err"]), f(r["n"]))
    es = {}
    for r in rows:
        if r["table"] == "esum" and r["quantity"] == "peak_minus_expected_pct":
            arm, sel = r["key"].split("|")
            es[(r["run_type"], arm, sel)] = (f(r["value"]), f(r["value_err"]), f(r["n"]))
    return cl, es


def q2_ta_passes(cl):
    ps = [v["pass_lt_1pct"][0] for (rt, ring, arm), v in cl.items() if rt == "2p24GeV_Ta_X17" and arm == "v4" and "pass_lt_1pct" in v]
    return bool(ps) and all(p == 1 for p in ps)


def gain_ratio(v3, v4):
    def load(root):
        return {(r["moller"], r["nonlinear"], r["run"], r["module"]): f(r["g"]) for r in read_tsv(os.path.join(root, "2p24GeV_H2", "gains.tsv"))[1]}
    a, b = load(v3), load(v4)
    k = [x for x in a if x in b and a[x] > 0 and b[x] > 0]
    return np.array([b[x] / a[x] for x in k])


def lms_rows():
    d = read_tsv(P_LMSD)[1]
    v = {}
    for r in read_tsv(P_LMSV)[1]:
        v[r["kind"]] = r  # last block wins (file is appended)
    return d, v


def lms_row(v3, v4lms):
    """2.24 GeV H2 'v4 + LMS' row (CHAIN v4 + LMS_CORR) against v3, paired over splits; nan when the root is missing."""
    rt, s = "2p24GeV_H2", summary_row(v4lms, "2p24GeV_H2")
    ratio, se_r, n, _, _ = paired_ratio(split_vals(v3, rt, "res_cb_oos"), split_vals(v4lms, rt, "res_cb_oos"))
    _, _, _, dmu, dmue = paired_ratio(split_vals(v3, rt, "mu_ep_oos"), split_vals(v4lms, rt, "mu_ep_oos"))
    g = lambda c: f(s[c]) if s else NAN
    return dict(s=g("res_cb_oos"), se=g("res_cb_oos_se"), m=g("mu_ep_oos"), me=g("mu_ep_oos_se"), ratio=ratio, ratio_se=se_r, npair=n, dmu=dmu, dmue=dmue)


def build(v3, v4, out, v4lms=None):
    nl = json.load(open(P_JSON))
    l1c, l1 = read_tsv(P_L1)
    cl, es = l1_tables(l1)
    q2 = q2_ta_passes(cl)
    lm = lms_row(v3, v4lms or os.path.join(HERE, "cache", "v4_lms"))
    t21, rc = table21(v3, v4, nl, q2), ring_checks(v3, v4, nl)
    T = []  # long-format rows: table, run_type, key, quantity, value, value_err, n
    add = lambda *a: T.append(tuple(a))
    for d in t21:
        rt = d["rt"]
        add("table21", rt, "v3|" + GATE[rt], "res_cb_oos_pct", d["s3"], d["s3e"], d["n_splits"])
        add("table21", rt, "v4|" + GATE[rt], "res_cb_oos_pct", d["s4"], d["s4e"], d["n_splits"])
        add("table21", rt, "v3|" + GATE[rt], "mu_ep_oos_pct", d["m3"], d["m3e"], d["n_splits"])
        add("table21", rt, "v4|" + GATE[rt], "mu_ep_oos_pct", d["m4"], d["m4e"], d["n_splits"])
        add("table21", rt, "v4-v3", "peak_shift_pct", d["dmu"], d["dmue"], d["npair"])
        add("table21", rt, "pool_I1I2I3", "a_prime_pct", 100 * d["ap"], 100 * d["ape"], d["n_splits"])
        add("table21", rt, "pool_I1I2I3", "sigma_ratio_v4_over_v3", d["ratio"], d["ratio_se"], d["npair"])
        add("table21", rt, "pool_I1I2I3", "pull_vs_1_minus_aprime", d["pull"], 1.0, d["npair"])
        add("table21", rt, "pool_I1I2I3", "pass_abs_pull_le_2", NAN if d["pass"] is None else int(d["pass"]), NAN, d["npair"])
        add("table21", rt, "adopt_" + d["adopt"], "adopt", 1, NAN, 0)
    add("table21", "2p24GeV_H2", "v4+LMS|g16", "res_cb_oos_pct", lm["s"], lm["se"], lm["npair"])
    add("table21", "2p24GeV_H2", "v4+LMS|g16", "mu_ep_oos_pct", lm["m"], lm["me"], lm["npair"])
    add("table21", "2p24GeV_H2", "v4+LMS-v3", "peak_shift_pct", lm["dmu"], lm["dmue"], lm["npair"])
    add("table21", "2p24GeV_H2", "v4+LMS/v3", "sigma_ratio_v4lms_over_v3", lm["ratio"], lm["ratio_se"], lm["npair"])
    for c in rc:
        add("ring_check", c["rt"], c["ring"], "sigma_ratio_v4_over_v3", c["ratio"], c["se"], c["n"])
        add("ring_check", c["rt"], c["ring"], "a_prime_pct", 100 * c["ap"], 100 * c["ape"], c["n"])
        add("ring_check", c["rt"], c["ring"], "pull_vs_1_minus_aprime", c["pull"], 1.0, c["n"])
    for (rt, ring, arm), v in sorted(cl.items()):
        for q in ("worst_bias_pct", "pooled_bias_pct", "bins_within_1pct_pct"):
            if q in v:
                add("l1_closure_odd_low_ge300", rt, arm + "|" + ring, q, v[q][0], v[q][1], v[q][2])
        add("l1_closure_odd_low_ge300", rt, arm + "|" + ring, "pass_lt_1pct", v.get("pass_lt_1pct", (NAN,))[0], NAN, v.get("pass_lt_1pct", (0, 0, 0))[2])
    for (rt, arm, sel), v in sorted(es.items()):
        add("esum_peak_minus_expected", rt, arm + "|" + sel, "peak_minus_expected_pct", v[0], v[1], v[2])
    for ring, (a, b) in nl["rings"].items():
        C = nl["cov"].get(ring)
        se = [math.sqrt(C[0][0]), math.sqrt(C[1][1])] if C else [NAN, NAN]
        fb = nl["fallback"].get(ring, "")
        add("nonlin_params", "H2_joint", "R_%s|fallback=%s" % (ring, fb or "none"), "a", a, se[0], 0)
        add("nonlin_params", "H2_joint", "R_%s|fallback=%s" % (ring, fb or "none"), "b", b, se[1], 0)
    for r in l1:
        if r["table"] == "odd_chi2":
            add("odd_chi2", r["run_type"], r["key"], r["quantity"], f(r["value"]), NAN, f(r["n"]))
    gr = gain_ratio(v3, v4)
    add("gain_map_ratio", "2p24GeV_H2", "v4/v3", "median_ratio", float(np.median(gr)) if gr.size else NAN, float(np.std(gr, ddof=1) / math.sqrt(gr.size)) if gr.size > 2 else NAN, gr.size)
    add("gain_map_ratio", "2p24GeV_H2", "v4/v3", "max_abs_dev_pct", 100 * float(np.max(np.abs(gr - 1))) if gr.size else NAN, 0.0, gr.size)
    dr, vd = lms_rows()
    for r in dr:
        add("lms_drift", "2p24GeV_H2", r["run"], "drift_med_pct", f(r["drift_med_pct"]), NAN, int(f(r["n_modules"])))
        add("lms_drift", "2p24GeV_H2", r["run"], "drift_p99_pct", f(r["drift_p99_pct"]), NAN, int(f(r["n_modules"])))
        add("lms_drift", "2p24GeV_H2", r["run"], "quad_p99_pct", f(r["quad_p99_pct"]), NAN, int(f(r["n_modules"])))
        add("lms_drift", "2p24GeV_H2", r["run"], "zero_frac_pct", 100 * f(r["zero_frac"]), 50 * (f(r["zero_hi"]) - f(r["zero_lo"])), int(f(r["n_modules"])))
    for k, r in vd.items():
        add("lms_verdict", "2p24GeV_H2", k, "dsig_oos_pct", f(r["dsig_oos"]), f(r["dsig_se"]), int(f(r["n_pairs"])))
        add("lms_verdict", "2p24GeV_H2", k, "dmu_oos_pct", f(r["dmu_oos"]), f(r["dmu_se"]), int(f(r["n_pairs"])))
        add("lms_verdict", "2p24GeV_H2", k, "accept", 1 if r["accept"] == "yes" else 0, NAN, int(f(r["n_pairs"])))
    for r in read_tsv(P_PER)[1]:
        if r["table"] in ("sigma_over_E", "spread", "pooled_solve", "l2_bound"):
            add("period_" + r["table"], "2p24GeV_H2", r["arm"] + "|" + r["key"], r["quantity"], f(r["value"]), f(r["value_err"]), int(f(r["n"])))
    mol = {}
    for tag, root in (("v3", v3), ("v4", v4)):
        for r in read_tsv(os.path.join(root, MOL, "summary.tsv"))[1]:
            if r["path"] == "g4" and r["protocol"] == "out-of-sample" and (r["quantity"] in ("cluster", "sum") or r["quantity"].startswith("cluster, E_pred bin")):
                k = "%s|%s" % (tag, r["quantity"])
                add("moller_ta", MOL, k, "res_pct", f(r["res"]), f(r["res_se"]), int(f(r["n"])))
                add("moller_ta", MOL, k, "peak_pct", f(r["peak"]), NAN, int(f(r["n"])))
                mol[(tag, r["quantity"])] = (f(r["res"]), f(r["res_se"]), f(r["peak"]))
    add("q2_decision", "2p24GeV_Ta_X17", "ta_v4_all_rings_pass_lt_1pct", "adopt_v4", int(q2), NAN, 0)
    return dict(nl=nl, t21=t21, rc=rc, cl=cl, es=es, l1=l1, gr=gr, dr=dr, vd=vd, T=T, q2=q2, mol=mol, l1com=l1c, lm=lm)


def write_tsv(R, v3, v4, path):
    sw = [read_tsv(os.path.join(r, "2p24GeV_H2", "regions_splits.tsv"))[0][:1] for r in (v3, v4)]
    hdr = ["# v4_report.py %s (V4 of plan_v4_calibration_20261219): v3 vs v4, long format table/run_type/key/quantity/value/value_err/n" % DATE,
           "# inputs: v3 root %s ; v4 root %s ; %s ; %s ; %s ; %s ; %s ; %s" % (v3, v4, P_L1, P_JSON, P_LMSD, P_LMSV, P_PER, "gains.tsv/summary.tsv/splits.tsv/regions_splits.tsv of both roots and <root>/%s/summary.tsv" % MOL),
           "# switches: control gates %s; variant all; res_cb_oos / mu_ep_oos; BM overrides v3 root %s, v4 root %s" % (GATE, sw[0], sw[1]),
           "# ratio = sum(v4)/sum(v3) over the common (run, split) pairs, SE by linearisation of the paired differences; pull = (ratio - (1 - a'))/sqrt(SE_ratio^2 + SE_a'^2), pass |pull| <= 2 (Q1)",
           "# a'_pool = pool I1+I2+I3 weighted by regions_splits kind ep counts; SE linear sum (rings share parameters: upper bound); pull value_err column = 1 (unit of the pull)",
           "# value_err nan = no SE in the source table (Moller peak: summary.tsv has no peak SE, only the shift is reported; drift spread over modules, L1 odd_chi2, flags); every *_pct value from a fit or a pair carries its SE",
           "# Q1, Q2 are supervisor defaults pending the user; Ta adopts v4 only if every Ta v4 L1 odd-low >= 300 MeV bin passes |bias| < 1 %: " + ("yes" if R["q2"] else "no (Ta keeps v3)"),
           "table\trun_type\tkey\tquantity\tvalue\tvalue_err\tn"]
    with open(path, "w") as fo:
        fo.write("\n".join(hdr) + "\n")
        for t in R["T"]:
            fo.write("\t".join(t[:4]) + "\t" + "\t".join("%.6g" % x if isinstance(x, float) else str(x) for x in t[4:]) + "\n")


def fmt(x, e=None, d=3):
    return "n/a" if not math.isfinite(x) else ("%.*f" % (d, x) if e is None or not math.isfinite(e) else "%.*f +- %.*f" % (d, x, d, e))


def t21_text(R):
    L = ["%-18s %6s %16s %16s %14s %17s %9s %5s %18s %6s" % ("run type", "splits", "sig_v3 (%)", "sig_v4 (%)", "a'_pool (%)", "ratio v4/v3", "pull", "pass", "peak shift (%)", "adopt")]
    for d in R["t21"]:
        L.append("%-18s %6d %16s %16s %14s %17s %9s %5s %18s %6s" % (d["rt"], d["n_splits"], fmt(d["s3"], d["s3e"]), fmt(d["s4"], d["s4e"]), fmt(100 * d["ap"], 100 * d["ape"], 2),
                 fmt(d["ratio"], d["ratio_se"], 4), fmt(d["pull"], None, 2), {True: "yes", False: "NO", None: "n/a"}[d["pass"]], fmt(d["dmu"], d["dmue"]), d["adopt"]))
    return L


def write_md(R, path):
    lm = R["lm"]
    L = ["# Draft Table 21-v4 (%s, v4_report.py)" % DATE, "",
         "Columns follow `tab:calibres` (Run type, Splits, sigma_E/E); sigma in percent, out of sample, control gate (0.73 GeV g20, 2.24/3.49 GeV g16, Ta g4), pool, `res_cb_oos` +- SE. "
         "No TeX is edited.", "",
         "| Run type | Splits | sigma_v3 (%) | sigma_v4 (%) | a'_r (pool I1-I3, %) | sigma_v4/sigma_v3 | pull vs 1 - a' | peak shift v4 - v3 (%) | adopt |", "|---|---|---|---|---|---|---|---|---|"]
    for d in R["t21"]:
        L.append("| `%s` | %d | %s | %s | %s | %s | %s (%s) | %s | %s |" % (d["rt"], d["n_splits"], fmt(d["s3"], d["s3e"]), (fmt(lm["s"], lm["se"]) + " (v4+LMS)" if d["rt"] == "2p24GeV_H2" and math.isfinite(lm["s"]) else fmt(d["s4"], d["s4e"]) + (" (info only)" if d["adopt"] == "v3" else "")), fmt(100 * d["ap"], 100 * d["ape"], 2),
                 fmt(d["ratio"], d["ratio_se"], 4), fmt(d["pull"], None, 2), {True: "pass", False: "fail", None: "n/a"}[d["pass"]], fmt(d["dmu"], d["dmue"]), d["adopt"]))
    w = {k: v for k, v in R["cl"].items() if k[2] == "v4" and k[0] != "2p24GeV_Ta_X17"}
    wt = {k: v for k, v in R["cl"].items() if k[2] == "v4" and k[0] == "2p24GeV_Ta_X17"}
    wst = lambda d: max(((v["worst_bias_pct"][0], k, v["worst_bias_pct"][1]) for k, v in d.items() if "worst_bias_pct" in v), key=lambda x: abs(x[0]), default=(NAN, ("-", "-", "-"), NAN))
    worst, worst_t = wst(w), wst(wt)
    npass = sum(1 for v in w.values() if v.get("pass_lt_1pct", (0,))[0] == 1)
    esf = {rt: R["es"].get((rt, "v4", "all")) for rt in ("0p73GeV_H2", "2p24GeV_H2", "3p49GeV_H2")}
    L += ["", "2.24 GeV H2 v4 + LMS vs v3 (paired over %s splits): sigma %s %%, ratio %s, peak shift %s %%. The Jacobian check uses the nonlinearity-only v4 root." % (lm["npair"], fmt(lm["s"], lm["se"]), fmt(lm["ratio"], lm["ratio_se"], 4), fmt(lm["dmu"], lm["dmue"])), "", "Notes", "",
          "- Rows adopting v4: the H2 run types. The Ta row keeps v3 (Q2 rule: the Ta v4 arm is adopted only if its L1 closure passes; here it %s)." % ("passes" if R["q2"] else "fails"),
          "- Q1 (quote sigma_v4 with a'_r as a column) and Q2 (Ta term) are supervisor defaults pending the user. The check is sigma_v4/sigma_v3 = 1 - a'_r within 2 SE (D3).",
          "- The V1 closure targets (D4) were NOT met: v4 odd-split low-cluster bins >= 300 MeV pass |bias| < 1 %% in %d of %d H2 (run type, ring) cells; worst H2 bin %s (%s ring %s); Ta worst %s (ring %s)."
          % (npass, len(w), fmt(worst[0], worst[2], 2) + " %", worst[1][0], worst[1][1], fmt(worst_t[0], worst_t[2], 2) + " %", worst_t[1][1]),
          "- Why the D4 targets fail: cause not established. The failing bins sit at ring edges and below the elastic peak; one R_r(E) per ring leaves a pooled fit chi2/ndf of 10.5 (7 to 18 per ring) (plan Risks: part of the L1 bias may be cluster-level, threshold loss and no position correction at 0.73 GeV, not module response; a'_r at the anchor comes from the quadratic extrapolated from the last populated L1 bin).",
          "- Percentages without an error (sources give none; a deviation from the intervals convention): the Moller peak_pct rows (MC summary.tsv has no peak SE) and the period-gain spread rows median_sigma_g_over_g_pct and mad_cross_pct.",
          "- E1+E2 peak minus expected (v4, all splits, %%): %s. Target |.| < 0.5 %%." % "; ".join("%s %s" % (k, fmt(v[0], v[1], 2) if v else "n/a") for k, v in esf.items()),
          "- Ta: regions_splits.tsv holds only the pool region, so the I1-I3 pooled a'_r (and the Jacobian check) is n/a; the Ta row keeps v3 anyway.",
          "- LMS: D7 verdict %s; per D9 the 2.24 GeV H2 row quotes v4 + LMS. %s" % ("; ".join("%s dsig %s, dmu %s, %s" % (k, fmt(f(r["dsig_oos"]), f(r["dsig_se"]), 5), fmt(f(r["dmu_oos"]), f(r["dmu_se"]), 4), "accept" if r["accept"] == "yes" else "reject") for k, r in R["vd"].items()) or "pending", " ".join(c[2:].strip() for c in read_tsv(P_LMSV)[0] if "note" in c)),
          "- Q2 Moller arm (Ta, out of sample cluster): v3 %s %%, peak %s %%; v4 %s %%, peak %s %%. The H2-derived term over-corrects the Moller-calibrated energies (per-bin peaks v3 %s -> v4 %s %%); Ta keeps v3. Peak SE is not in summary.tsv, so no peak significance is quoted."
          % (fmt(*R["mol"].get(("v3", "cluster"), (NAN, NAN, NAN))[:2]), fmt(R["mol"].get(("v3", "cluster"), (0, 0, NAN))[2], None, 2), fmt(*R["mol"].get(("v4", "cluster"), (NAN, NAN, NAN))[:2]), fmt(R["mol"].get(("v4", "cluster"), (0, 0, NAN))[2], None, 2),
             "/".join(fmt(R["mol"].get(("v3", "cluster, E_pred bin %d" % i), (0, 0, NAN))[2], None, 2) for i in range(1, 5)), "/".join(fmt(R["mol"].get(("v4", "cluster, E_pred bin %d" % i), (0, 0, NAN))[2], None, 2) for i in range(1, 5))),
          "- Gains are identical by construction (the term enters after the solve); the peak position is anchored, the width scales by 1 - a'_r."]
    open(path, "w").write("\n".join(L) + "\n")


def write_pdf(R, v3, v4, path):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    def page(pdf, title, lines, fs=6.2):
        fig = plt.figure(figsize=(11.7, 8.3)); fig.text(0.03, 0.96, title, fontsize=11, weight="bold", va="top")
        fig.text(0.03, 0.92, "\n".join(lines), family="monospace", fontsize=fs, va="top"); pdf.savefig(fig); plt.close(fig)
    cl, es, nl = R["cl"], R["es"], R["nl"]
    with PdfPages(path) as pdf:
        page(pdf, "v4 calibration %s: Table 21, v3 vs v4 (roots v3=%s, v4=%s)" % (DATE, os.path.relpath(v3, HERE), os.path.relpath(v4, HERE)), t21_text(R) + ["",
             "2.24 GeV H2 v4 + LMS (%s splits): sigma %s %%, ratio to v3 %s, peak shift %s %%" % (R["lm"]["npair"], fmt(R["lm"]["s"], R["lm"]["se"]), fmt(R["lm"]["ratio"], R["lm"]["ratio_se"], 4), fmt(R["lm"]["dmu"], R["lm"]["dmue"])),
             "ratio = paired over splits; pass if |pull| <= 2 (Q1/D3). Ta: adopt v4 only if its L1 closure passes (Q2): %s." % ("passes" if R["q2"] else "fails, Ta keeps v3"),
             "V1 closure targets (|bias| < 1 %, E1+E2 within 0.5 %, D4) were not met; see the closure pages. Q1 and Q2 are supervisor defaults pending the user.", "",
             "Per ring (regions_splits, kind ep)", "%-18s %-4s %5s %18s %14s %8s" % ("run type", "ring", "pairs", "ratio v4/v3", "a' (%)", "pull")] +
            ["%-18s %-4s %5d %18s %14s %8s" % (c["rt"], c["ring"], c["n"], fmt(c["ratio"], c["se"], 4), fmt(100 * c["ap"], 100 * c["ape"], 2), fmt(c["pull"], None, 2)) for c in R["rc"]])
        L = ["%-18s %-4s %-5s %24s %24s %5s" % ("run type", "ring", "arm", "worst odd bin >=300 (%)", "pooled bias (%)", "pass")]
        for (rt, ring, arm), v in sorted(cl.items()):
            L.append("%-18s %-4s %-5s %24s %24s %5s" % (rt, ring, arm, fmt(*v["worst_bias_pct"][:2], 2), fmt(*v["pooled_bias_pct"][:2], 2), {1: "yes", 0: "NO"}.get(v["pass_lt_1pct"][0], "n/a")))
        L += ["", "E1+E2 peak minus expected (%), arm | split set"] + ["%-18s %-10s %s" % (rt, "%s|%s" % (arm, sel), fmt(v[0], v[1], 2)) for (rt, arm, sel), v in sorted(es.items())]
        L += ["", "odd-split chi2 (>=200 / >=300 MeV bins), official nl1 arm included (g):"] + ["%-10s %-10s %8.1f (n=%s)" % (r["key"], r["quantity"], f(r["value"]), r["n"]) for r in R["l1"] if r["table"] == "odd_chi2"]
        page(pdf, "L1 closure before/after (v3, official nl1, v4); odd split, lower cluster, E_pred >= 300 MeV", L, 5.6)
        # figure bias vs E_pred
        bias, epr = {}, {}
        for r in R["l1"]:
            if r["table"] == "reclosure":
                arm, cls, half, ring, b = r["key"].split("|")
                (bias if r["quantity"] == "bias_pct" else epr)[(r["run_type"], ring, arm, cls, half, b)] = (f(r["value"]), f(r["value_err"]), f(r["n"]))
        rts = ["0p73GeV_H2", "2p24GeV_H2", "3p49GeV_H2", "2p24GeV_Ta_X17"]
        fig, ax = plt.subplots(len(rts), len(RINGS), figsize=(11.7, 8.3), sharey=True, squeeze=False)
        for i, rt in enumerate(rts):
            for j, ring in enumerate(RINGS):
                a = ax[i][j]; a.axhline(0, c="k", lw=.5); a.axhspan(-1, 1, color="0.9")
                for arm, col in (("v3", "C0"), ("nl1", "C1"), ("v4", "C3")):
                    P = sorted((epr[k][0], bias[k][0], bias[k][1]) for k in bias if k[:5] == (rt, ring, arm, "low", "odd") and bias[k][2] > 500 and k in epr)
                    if P:
                        x, y, e = zip(*P); a.errorbar(x, y, e, fmt="o-", ms=2.5, lw=.8, c=col, label=arm)
                a.set_title("%s %s" % (rt.replace("GeV", ""), ring), fontsize=6.5); a.tick_params(labelsize=6)
                if i == 1 and j == 3: a.legend(fontsize=6)
        fig.supxlabel("mean E_pred (MeV), odd splits, lower cluster, n > 500", fontsize=8); fig.supylabel("E_rec / E_pred - 1 (%)", fontsize=8); fig.tight_layout(); pdf.savefig(fig); plt.close(fig)
        L = ["R_r(E) = 1 + a_r u + b_r u^2, u = ln(E / %.0f MeV), form %s; SE from the fit covariance; fallbacks %s" % (nl["E0"], nl["form"], nl["fallback"]), "",
             "%-5s %20s %20s %s" % ("ring", "a", "b", "fallback")]
        for ring, (a_, b_) in nl["rings"].items():
            C = nl["cov"].get(ring); L.append("%-5s %20s %20s %s" % (ring, fmt(a_, math.sqrt(C[0][0]) if C else NAN, 4), fmt(b_, math.sqrt(C[1][1]) if C else NAN, 4), nl["fallback"].get(ring, "-")))
        L += ["", "a'_r = dlnR/dlnE at the anchor (%, +- SE)"] + ["%-18s " % rt + " ".join("%s %s" % (r_, fmt(100 * v_[0], 100 * v_[1], 2)) for r_, v_ in nl["a_prime"][rt].items()) for rt in nl["a_prime"]]
        L += ["", "odd-split validation (v4, |bias| < 1 % for every bin >= 300 MeV): " + "; ".join("%s %s %s" % (k[0].replace("GeV", ""), k[1], "pass" if v["pass_lt_1pct"][0] == 1 else "FAIL") for k, v in sorted(cl.items()) if k[2] == "v4")]
        page(pdf, "Per-ring R_r(E), a'_r and odd-split validation (V1 fit log: %s)" % "; ".join(nl.get("log", [])[:2])[:150], L)
        gr = R["gr"]; fig, ax = plt.subplots(1, 2, figsize=(11.7, 4.5))
        if gr.size:
            ax[0].hist(gr - 1, bins=60); ax[0].set_xlabel("g_v4 / g_v3 - 1"); ax[1].plot(np.sort(gr), ".", ms=2); ax[1].set_xlabel("module (sorted)"); ax[1].set_ylabel("g_v4 / g_v3")
        fig.suptitle("2.24 GeV H2 gain maps v3 vs v4: n=%d, max |ratio-1| = %s%%; identical by construction (the term enters after the solve)" % (gr.size, "%.2g" % (100 * np.abs(gr - 1).max()) if gr.size else "n/a"), fontsize=9)
        pdf.savefig(fig); plt.close(fig)
        L = ["drift = per-module std of F over batches (%); quad = sqrt(s^2 + d^2) - s, s = 1.746 %; spread over modules has no SE", "%-6s %6s %10s %10s %10s %12s" % ("run", "batch", "med", "p99", "quad p99", "zero frac %")]
        L += ["%-6s %6s %10s %10s %10s %12s" % (r["run"], r["n_batches"], r["drift_med_pct"], r["drift_p99_pct"], r["quad_p99_pct"], fmt(100 * f(r["zero_frac"]), 50 * (f(r["zero_hi"]) - f(r["zero_lo"])), 3)) for r in R["dr"]]
        L += ["", "D7 verdict (LMS minus v3, paired; accept if dsig <= SE and |dmu| <= 2 SE)"]
        L += ["%-20s pairs %4s dsig %s dmu %s accept %s" % (k, r["n_pairs"], fmt(f(r["dsig_oos"]), f(r["dsig_se"]), 4), fmt(f(r["dmu_oos"]), f(r["dmu_se"]), 4), r["accept"]) for k, r in R["vd"].items()] or ["verdict rows not yet written (lms_corr.py verdict)"]
        q = max((f(r["quad_p99_pct"]) for r in R["dr"]), default=NAN)
        L += ["", "Bound: the within-run LMS drift adds at most %s %% in quadrature to sigma/E (p99 module, worst run)." % fmt(q, None, 4)]
        L += [("D7 accepted (%s): per D9 the 2.24 GeV H2 row of Table 21-v4 uses v4 + LMS." % ", ".join(R["vd"])) if R["vd"] and all(r["accept"] == "yes" for r in R["vd"].values()) else "D7 not (fully) accepted: LMS stays off in v4."]
        L += [c[2:] for c in read_tsv(P_LMSV)[0] if "note" in c]
        page(pdf, "LMS V2: drift and out-of-sample verdict (2.24 GeV H2)", L)
        pr = [r for r in read_tsv(P_PER)[1]]
        L = ["%-14s %-8s %-12s %-26s %12s %10s %6s" % ("table", "arm", "key", "quantity", "value", "err", "n")] + ["%-14s %-8s %-12s %-26s %12.5g %10.3g %6s" % (r["table"], r["arm"], r["key"], r["quantity"], f(r["value"]), f(r["value_err"]), r["n"])
              for r in pr if r["table"] in ("sigma_over_E", "pooled_solve", "l2_bound") or (r["table"] == "spread" and r["quantity"] == "rsigma_vs_all_pct")]
        L += ["", "Ring O has no modules in the L2 bound population (nan rows); pooled_solve rows: fraction of modules within 2 sigma_g of the per-run gain."]
        page(pdf, "Periods V3: sigma/E per arm, gain spread, pooled solve, L2 bound per ring and arm (period_gains_%s.tsv)" % DATE, L, 5.2)
        L = ["out-of-sample, path g4; peak = CB peak / E - 1 (%); summary.tsv has no peak SE, so only the shift v4 - v3 is quoted", "%-6s %-26s %16s %9s %12s" % ("root", "quantity", "res (%) +- SE", "peak (%)", "v4-v3 peak")]
        for k, v in sorted(R["mol"].items(), key=lambda kv: (kv[0][1], kv[0][0])):
            o = R["mol"].get(("v3", k[1]), (0, 0, NAN))[2]
            L.append("%-6s %-26s %16s %9s %12s" % (k[0], k[1], fmt(v[0], v[1], 3), fmt(v[2], None, 2), fmt(v[2] - o, None, 2) if k[0] == "v4" else ""))
        L += ["", "Q2: the Ta v4 arm is adopted only if the Ta L1 closure passes D4; it %s, so both are reported and Ta keeps v3." % ("passes" if R["q2"] else "fails")]
        page(pdf, "Ta Moller calibration v3 vs the Q2 v4 arm (%s/summary.tsv)" % MOL, L)


def selftest():
    import tempfile
    fails = 0

    def chk(n, c, m=""):
        nonlocal fails
        print(("PASS " if c else "FAIL ") + n + (" " + m if m else "")); fails += (not c)
    v3 = os.path.join(HERE, "cache", "ref_v3")
    if not os.path.isdir(v3):
        chk("test_report_rows", False, "ref_v3 missing"); return 1
    R = build(v3, v3, tempfile.gettempdir())
    for tag in ("v3", "v4"):
        n = [t for t in R["T"] if t[0] == "table21" and t[3] == "res_cb_oos_pct" and t[2].startswith(tag + "|g")]
        chk("test_report_rows[%s]" % tag, sorted(t[1] for t in n) == sorted(RTS) and all(ok(t[4], t[5]) for t in n), "%d rows with SE" % len(n))
    chk("test_report_rows[ratio]", all(abs(d["ratio"] - 1) < 1e-12 for d in R["t21"]), "ratio 1 on the same root")
    bad = [t for t in R["T"] if t[3].endswith("_pct") and (t[5] == "" or t[5] is None)]
    t21 = [t for t in R["T"] if t[0] in ("table21", "ring_check") and t[3].endswith("_pct") and math.isfinite(t[4])]
    chk("test_intervals", not bad and all(ok(t[5]) for t in t21), "%d pct rows, %d from fits all with SE" % (sum(t[3].endswith("_pct") for t in R["T"]), len(t21)))
    chk("test_paired_ratio", abs(paired_ratio({i: 1.0 + .01 * i for i in range(9)}, {i: .9 * (1.0 + .01 * i) for i in range(9)})[0] - .9) < 1e-12)
    return fails


def main():
    a, kw = sys.argv[1:], {}
    if "--selftest" in a:
        sys.exit(selftest())
    for i in range(0, len(a) - 1, 2):
        kw[a[i]] = a[i + 1]
    v3, v4, out = kw.get("--v3", os.path.join(HERE, "cache", "ref_v3")), kw.get("--v4", os.path.join(HERE, "cache", "v4")), kw.get("--out", HERE)
    R = build(v3, v4, out, kw.get("--v4lms"))
    write_tsv(R, v3, v4, os.path.join(out, "v4_calibration_%s.tsv" % DATE))
    write_md(R, os.path.join(out, "table21_v4_draft.md"))
    write_pdf(R, v3, v4, os.path.join(out, "v4_calibration_%s.pdf" % DATE))
    print("\n".join(t21_text(R)))


if __name__ == "__main__":
    main()
