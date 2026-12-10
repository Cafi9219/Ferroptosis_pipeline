#!/usr/bin/env python
"""Re-draws the paper figures from saved pipeline results (results/csv) into new_images/ as EPS (+PNG preview).
Needs only numpy, pandas, scipy and matplotlib (no scikit-learn, no lifelines, no downloads).
Run from the project folder:  python make_paper_figures.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
CSV, PROC, OUT = ROOT / "results" / "csv", ROOT / "data" / "processed", ROOT / "new_images"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "font.family": "DejaVu Sans", "axes.spines.top": False,
                     "axes.spines.right": False, "ps.fonttype": 42, "pdf.fonttype": 42, "lines.linewidth": 1.1})
FULL_W, COL_W = 7.0, 3.4
RED, BLUE, GREY = "#d62728", "#2a7fba", "#bbbbbb"


def rd(name):
    p = CSV / name
    if not p.exists():
        print(f"  skipped: {name} not found")
        return None
    return pd.read_csv(p)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / f"{name}.eps", format="eps", bbox_inches="tight")
    fig.savefig(OUT / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  saved new_images/{name}.eps")


# ---------- small statistics helpers (replace lifelines / scikit-learn) ----------
def km_curve(t, e):
    t, e = np.asarray(t, float), np.asarray(e, int)
    xs, ys, s = [0.0], [1.0], 1.0
    for u in np.unique(t[e == 1]):
        n, d = (t >= u).sum(), ((t == u) & (e == 1)).sum()
        s *= 1 - d / n
        xs.append(u); ys.append(s)
    xs.append(t.max()); ys.append(s)
    return xs, ys


def logrank_p(t1, e1, t2, e2):
    t = np.r_[t1, t2].astype(float); e = np.r_[e1, e2].astype(int); g = np.r_[np.ones(len(t1)), np.zeros(len(t2))]
    O = E = V = 0.0
    for u in np.unique(t[e == 1]):
        at = t >= u
        n, n1 = at.sum(), (at & (g == 1)).sum()
        d = ((t == u) & (e == 1)).sum(); d1 = ((t == u) & (e == 1) & (g == 1)).sum()
        O += d1; E += d * n1 / n
        if n > 1:
            V += d * (n1 / n) * (1 - n1 / n) * (n - d) / (n - 1)
    return float(stats.chi2.sf((O - E) ** 2 / V, 1)) if V > 0 else np.nan


def roc(y, p):
    y, p = np.asarray(y, int), np.asarray(p, float)
    thr = np.r_[np.inf, np.unique(p)[::-1]]
    tpr = [((p >= th) & (y == 1)).sum() / max(y.sum(), 1) for th in thr]
    fpr = [((p >= th) & (y == 0)).sum() / max((1 - y).sum(), 1) for th in thr]
    auc = (stats.rankdata(p)[y == 1].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (1 - y).sum())
    return np.array(fpr), np.array(tpr), auc


def km_panels(panels, name):
    fig, axs = plt.subplots(1, len(panels), figsize=(FULL_W, 2.3), squeeze=False)
    for ax, (title, d) in zip(axs[0], panels):
        for grp, col in (("low", BLUE), ("high", RED)):
            g = d[d.grp == grp]
            if len(g):
                x, y = km_curve(g.time, g.event)
                ax.step(x, y, where="post", color=col, label=f"{grp.capitalize()} (n={len(g)})")
        h, l = d[d.grp == "high"], d[d.grp == "low"]
        p = logrank_p(h.time, h.event, l.time, l.event) if len(h) > 4 and len(l) > 4 else np.nan
        ptxt = "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
        ax.set_title(f"{title}\nlog-rank {ptxt}", fontsize=7.5)
        ax.set_xlabel("Months"); ax.set_ylim(0, 1.02); ax.legend(loc="lower left", frameon=False)
    axs[0][0].set_ylabel("Survival probability")
    save(fig, name)


def cohort_label(c):
    c = str(c)
    return "TCGA-COAD (CV)" if "(CV" in c else ("TCGA-COAD (in-sample)" if "in-sample" in c else c)


# ---------- figures ----------
def fig_km():
    s = rd("prognosis_patient_scores.csv")
    if s is None:
        return
    panels = []
    for c in dict.fromkeys(s.cohort):
        d = s[s.cohort == c].dropna(subset=["time", "event"])
        tag = "training, in-sample" if str(d.split.iloc[0]).startswith("training") else "external, frozen"
        panels.append((f"{c} ({d.endpoint.iloc[0]})\n{tag}", d.assign(grp=d.risk_group)))
    km_panels(panels, "fig06_kaplan_meier")


def fig_subtype_km():
    pat, cl = rd("ferroptosis_subtype_patients.csv"), rd("clinical_data_clean.csv")
    if pat is None or cl is None:
        return
    cl["sample_id"] = cl.sample_id.astype(str); pat["sample_id"] = pat.sample_id.astype(str)
    dp = PROC / "overlap_drop.csv"
    drop = set(pd.read_csv(dp, dtype=str).apply(lambda r: (r.cohort, r.sample_id), axis=1)) if dp.exists() and dp.stat().st_size > 5 else set()
    panels = []
    for n in dict.fromkeys(cl.cohort):
        v = cl[(cl.cohort == n) & (cl.time > 0) & cl.event.isin([0, 1])]
        v = v[[(n, s) not in drop for s in v.sample_id]]
        if len(v) < 20:
            continue
        g = pat[pat.cohort == n].set_index("sample_id").ferro_subtype
        d = pd.DataFrame(dict(time=v.time.values, event=v.event.values, grp=g.reindex(v.sample_id).values)).dropna()
        panels.append((f"{n} ({v.endpoint.iloc[0]})", d))
    km_panels(panels, "fig16_subtype_km")


def fig_perf():
    m = rd("prognosis_validation_metrics.csv")
    if m is None:
        return
    a = m[(m.model == "molecular") & m.cindex.notna()].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(COL_W, 2.4))
    y = np.arange(len(a))
    ax.errorbar(a.cindex, y, xerr=[(a.cindex - a.cindex_lo95).clip(lower=0).fillna(0), (a.cindex_hi95 - a.cindex).clip(lower=0).fillna(0)],
                fmt="o", color="k", ms=4, capsize=2, lw=1)
    ax.axvline(0.5, ls="--", c="grey", lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels([f"{cohort_label(r.cohort)}\n(n={int(r.n)}, events={int(r.events)})" for r in a.itertuples()])
    ax.set_xlabel("C-index (95% CI)")
    save(fig, "fig07_prognosis_performance")
    b = m[m.model.isin(["clinical", "molecular", "combined"]) & m.cindex.notna() & (m.scheme != "in_sample")].copy()
    b["cohort"] = b.cohort.map(cohort_label)
    pv = b.pivot_table(index="cohort", columns="model", values="cindex")
    pv = pv[[c for c in ("clinical", "molecular", "combined") if c in pv.columns]]
    pv.columns = [c.capitalize() for c in pv.columns]
    fig, ax = plt.subplots(figsize=(COL_W, 2.6))
    pv.plot(kind="bar", ax=ax, width=0.75, color=["#4c78a8", RED, "#7f7f7f"][:pv.shape[1]], edgecolor="none")
    ax.axhline(0.5, ls="--", c="grey", lw=0.8); ax.set_ylabel("C-index"); ax.set_xlabel(""); ax.set_ylim(0, 0.9)
    ax.set_xticklabels([str(i).replace(" (", "\n(") for i in pv.index], rotation=0)
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.12))
    save(fig, "fig08_clinical_vs_combined")


def fig_roc():
    p = rd("classification_predictions.csv")
    if p is None:
        return
    q = p[p.scheme == "oof_cv"]
    fig, ax = plt.subplots(figsize=(COL_W, 3.1))
    for k, lab, col in (("ferroptosis_panel_LR", "Ferroptosis panel", RED), ("proliferation_markers_LR", "Proliferation markers", "#4c78a8")):
        g = q[q.model == k]
        if len(g):
            f, t, auc = roc(g.y_true, g.prob)
            ax.plot(f, t, color=col, label=f"{lab} (AUC {auc:.3f})")
    ax.plot([0, 1], [0, 1], "k--", lw=0.7)
    ax.set_xlabel("1 - specificity"); ax.set_ylabel("Sensitivity"); ax.legend(loc="lower right", frameon=False)
    save(fig, "fig09_roc")


def fig_random():
    b, c, cls = rd("random_gene_set_benchmark.csv"), rd("signature_comparison.csv"), rd("classification_metrics.csv")
    if b is None:
        return
    order = {"mmr_classification": 0, "prognosis": 1}
    panels = sorted(b[b.set_label == "random"].groupby(["task", "cohort"]), key=lambda kv: (order.get(kv[0][0], 9), kv[0][1]))
    fig, axs = plt.subplots(1, len(panels), figsize=(FULL_W, 2.2), squeeze=False)
    for ax, ((task, coh), g) in zip(axs[0], panels):
        ax.hist(g.value, bins=20, color=GREY, edgecolor="#555555", lw=0.4)
        o = None
        if task == "prognosis" and c is not None:
            r = c[(c.cohort == coh) & (c.signature == "ferroptosis_panel_frozen")]
            if len(r):
                o, pe = r.cindex.iloc[0], r.empirical_p_one_sided.iloc[0]
        elif cls is not None:
            r = cls[(cls.cohort == coh) & (cls.model == "ferroptosis_panel_LR") & (cls.scheme == "oof_cv_patient_level")]
            if len(r):
                o, pe = r.auc.iloc[0], r.empirical_p_vs_random.iloc[0]
        if o is not None:
            ax.axvline(o, c=RED, lw=1.5, label=f"Panel {o:.3f}\np_emp = {pe:.3f}")
            ax.legend(frameon=False, loc="upper left")
        ax.set_title(("Prognosis" if task == "prognosis" else "dMMR classification") + f"\n{coh}")
        ax.set_xlabel("C-index" if task == "prognosis" else "AUC")
    axs[0][0].set_ylabel("Random gene sets")
    save(fig, "fig11_random_benchmark")


DRUG = {"fluorouracil": "5-Fluorouracil", "irinotecan": "Irinotecan", "oxaliplatin": "Oxaliplatin", "sn38": "SN-38", "gpx4crispr": "GPX4 CRISPR effect"}


def sig_label(s):
    s = str(s)
    for k, v in (("data-driven", "Data-driven ceiling (36 genes)"), ("EMT", "EMT"), ("proliferation", "Proliferation"), ("panel", "Ferroptosis panel")):
        if s.startswith(k):
            return v
    return s[:30]


def fig_dose():
    d, pc = rd("dose_prediction_results.csv"), rd("positive_control_cellline.csv")
    if d is None or pc is None:
        return
    fig, axs = plt.subplots(1, 2, figsize=(FULL_W, 2.8))
    d = d.sort_values("spearman_oof").reset_index(drop=True); y = np.arange(len(d))
    axs[0].barh(y - 0.2, d.spearman_oof, 0.4, color=RED, label="Panel (out-of-fold)")
    axs[0].barh(y + 0.2, d.random_median_rho, 0.4, color=GREY, label="Random sets (median)")
    axs[0].set_yticks(y); axs[0].set_yticklabels([f"{DRUG.get(r.drug, r.drug)}\np_emp = {r.empirical_p_vs_random_sets:.3f}" for r in d.itertuples()])
    axs[0].axvline(0, c="k", lw=0.6); axs[0].set_xlabel("Spearman ρ, predicted vs measured"); axs[0].set_title("(a) Drug response")
    axs[0].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    q = pc.dropna(subset=["auc_oof"]).reset_index(drop=True); yy = np.arange(len(q))
    axs[1].barh(yy, q.auc_oof, 0.6, color=[RED if s.startswith("panel") else "#4c78a8" for s in q.signature])
    axs[1].scatter(q.random_median_auc, yy, c="k", marker="|", s=150, label="Random-set median", zorder=3)
    axs[1].set_yticks(yy); axs[1].set_yticklabels([sig_label(s) for s in q.signature])
    axs[1].axvline(0.5, c="k", lw=0.6, ls=":"); axs[1].set_xlim(0.3, 1.0)
    axs[1].set_xlabel("Out-of-fold AUC (GPX4 dependence)"); axs[1].set_title("(b) Positive controls")
    axs[1].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    save(fig, "fig18_dose_and_positive_controls")


if __name__ == "__main__":
    print("Drawing paper figures from results/csv into new_images/ ...")
    for f in (fig_km, fig_perf, fig_roc, fig_random, fig_subtype_km, fig_dose):
        try:
            f()
        except Exception as e:
            print(f"  {f.__name__} failed: {type(e).__name__}: {e}")
    print("Done.")
