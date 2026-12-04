#!/usr/bin/env python3
"""Figures, Extended Data figures, source data and the numbers quoted in the text of the
Matters Arising on Liquid EcoTyper (Zhang, Brown, Usmani et al., Nature 2026).

Inputs (data/):
  41586_2026_10452_MOESM3_ESM.xlsx   the paper's supplementary tables (S17–S20, S26)
  LSE_{A,C,D}_results.tsv            the authors' Liquid EcoTyper runs on our inputs
  design_{A,C,D}.tsv, v1_22donors/   mixture designs and the earlier web run
  skcm_samples.tsv                   TCGA melanoma training labels and purity
  tissue_se.tsv, panel_dilution.tsv, wgbs_dilution.tsv
                                     independent CpG-level analysis (TCGA GI cancers)

Outputs: six figure pairs, including Supplementary Fig. 1 (Cohort 2 and Cohort 4),
         figures/*.pdf and *.png, source_data/*.csv, source_data/Source_Data.xlsx,
         source_data/numbers.json
Run from the repository root: python code/05_figures/generate_figures_and_source_data.py
"""
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from matplotlib.lines import Line2D
from openpyxl.utils.inference import cast_numeric
from scipy import stats
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
D, F, SD = (ROOT / x for x in ("data", "figures", "source_data"))
for directory in (F, SD):
    directory.mkdir(exist_ok=True)

SEs = ["SE1", "SE2", "SE3", "SE4", "SE5", "SE7", "SE8", "SE9"]
COHORT4_SCORES = ["SE7", "SE8", "SE4"]
BLUE, ORANGE = "#2a78d6", "#eb6834"
COL = {"SE7": BLUE, "SE8": ORANGE}
GREY, INK, MUTED = "#8a8984", "#0b0b0b", "#52514e"
MM = 1 / 25.4
mpl.rcParams.update({
    "font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2, "ytick.major.size": 2, "axes.spines.top": False,
    "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.labelcolor": INK, "legend.frameon": False,
})
N = {}                                            # numbers quoted in the text


def col(s):
    return COL.get(s, GREY)


def letter(ax, ch):
    ax.text(-0.22, 1.06, ch, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")


def save(fig, name, *, bbox_inches="tight"):
    fig.savefig(F / f"{name}.pdf", bbox_inches=bbox_inches, pad_inches=0.03)
    fig.savefig(F / f"{name}.png", dpi=300, bbox_inches=bbox_inches, pad_inches=0.03)
    plt.close(fig)


def sp(a, b):
    m = pd.notna(a) & pd.notna(b)
    r = stats.spearmanr(np.asarray(a)[m], np.asarray(b)[m])
    return float(r.statistic), float(r.pvalue), int(m.sum())


def resid(y, x):
    m = y.notna() & x.notna()
    out = pd.Series(np.nan, index=y.index)
    ry, rx = rankdata(y[m]), rankdata(x[m])
    out[m] = ry - np.polyval(np.polyfit(rx, ry, 1), rx)
    return out


def auc(score, y):
    m = score.notna() & y.notna()
    s, yy = score[m].values, y[m].values
    return float(stats.mannwhitneyu(s[yy == 1], s[yy == 0]).statistic
                 / (yy.sum() * (len(yy) - yy.sum()))), int(m.sum())


# ---------------------------------------------------------------- paper tables
with pd.ExcelFile(D / "41586_2026_10452_MOESM3_ESM.xlsx") as book:
    s26 = book.parse("Table S26", header=4, usecols=["Sample ID", "Cohort", "ctDNA (%)", *SEs])
    s26 = s26.dropna(subset=["Sample ID"]).rename(columns={"Sample ID": "id"})
    response_id = "Patient (pre-ICI plasma sample)"
    s19 = book.parse("Table S19", header=4, usecols=[response_id, "Response"])
    s19 = s19.dropna(subset=[response_id]).rename(columns={response_id: "id"})
    cohort2_ids = book.parse("Table S17", header=6, usecols="B", nrows=23)["Patient ID"]
    cohort2_profiles = book.parse("Table S18", header=51, usecols="B:Z", nrows=22).set_index("Sample")
    wash = book.parse("Table S20", header=4).dropna(subset=["Patient ID"]).set_index("Patient ID")

P = s26.merge(s19, on="id", how="left", validate="one_to_one")
for c in SEs:
    P[c] = pd.to_numeric(P[c], errors="coerce")
P["ct"] = pd.to_numeric(P["ctDNA (%)"], errors="coerce")
P["dcb"] = (P["Response"] == "DCB").astype(float).where(P["Response"].isin(["DCB", "NDB"]))
ref_sd = P[SEs].std()
N["paper_n_plasma"] = len(P)
N["paper_n_ctDNA"] = int(P["ct"].notna().sum())
N["paper_ctDNA_median"] = float(P["ct"].median())
N["paper_ctDNA_q25_q75"] = [float(P["ct"].quantile(.25)), float(P["ct"].quantile(.75))]
N["paper_ctDNA_below5"] = float((P["ct"].dropna() < 5).mean())
N["paper_ctDNA_below1"] = float((P["ct"].dropna() < 1).mean())
N["paper_rho_ctDNA"] = {s: sp(P[s], P["ct"])[:2] for s in SEs}

# one axis of variation
L = P[SEs].dropna()
Lz = (L - L.mean()) / L.std()
u, sv, vt = np.linalg.svd(Lz.values, full_matrices=False)
pc1 = pd.Series(u[:, 0] * sv[0], index=L.index)
if np.corrcoef(pc1, L["SE7"])[0, 1] < 0:
    pc1, vt[0] = -pc1, -vt[0]
P["PC1"] = pc1
N["pc1_var"] = float(sv[0] ** 2 / (sv ** 2).sum())
N["pc1_rho_ctDNA"] = sp(P["PC1"], P["ct"])[:2]
aucs = {"SE7": P["SE7"], "SE8": P["SE8"], "SE4 (reversed)": -P["SE4"], "PC1": P["PC1"],
        "ctDNA (reversed)": -P["ct"], "SE7 after PC1": resid(P["SE7"], P["PC1"]),
        "SE8 after PC1": resid(P["SE8"], P["PC1"])}
N["auc_dcb"] = {k: auc(v, P["dcb"]) for k, v in aucs.items()}
P[["id", "Cohort", "ct", "Response"] + SEs + ["PC1"]].to_csv(
    os.path.join(SD, "paper_plasma_S26_S19.csv"), index=False)

# Rebuild the three source tables owned by companion analyses. The run comparison
# and SE7 residual analysis both use the published plasma CSV written above.
for script in (
    "02_simulation_and_web_validation/04_analyse_depth_outputs_D.py",
    "02_simulation_and_web_validation/05_compare_22donor_vs_23donor_runs.py",
    "03_published_cohort_reanalysis/02_analyse_se7_pc1_residual.py",
):
    subprocess.run([sys.executable, ROOT / "code" / script], cwd=ROOT,
                   stdout=subprocess.DEVNULL, check=True)

# ---------------------------------------------------------------- web runs
def web(tag):
    x = pd.read_csv(os.path.join(D, f"LSE_{tag}_results.tsv"), sep="\t", index_col=0)
    y = x[SEs + ["NonSE"]].div(1 - x["Background"], axis=0)
    y["Background"] = x["Background"]
    return y


# ---- tumour purity in the training labels -----------------------------------
# SEs are defined on TME cells, with malignant cells excluded, so SE abundance should not
# be a function of how much of a bulk tumour is tumour. The labels Liquid EcoTyper was
# trained on come from bulk RNA of the TCGA melanoma cohort, where it is.
sk = pd.read_csv(os.path.join(D, "skcm_samples.tsv"), sep="\t")
rows = []
for s in [f"SE{i}" for i in range(1, 10)]:
    r, p, n = sp(sk[s], sk["purity"])
    rows.append({"SE": s, "rho_purity": r, "p": p, "n": n, "var_explained": r ** 2})
pur = pd.DataFrame(rows)
pur.to_csv(os.path.join(SD, "training_labels_vs_purity.csv"), index=False)
N["train_SE_vs_purity"] = pur.set_index("SE")[["rho_purity", "p", "var_explained"]].to_dict(
    orient="index")
N["train_n"] = int(pur["n"].iloc[0])

A, C = web("A"), web("C")
dA = pd.read_csv(os.path.join(D, "design_A.tsv"), sep="\t").set_index("sample")
dC = pd.read_csv(os.path.join(D, "design_C.tsv"), sep="\t").set_index("sample")
truth_cols = [c for c in dC.columns if c in SEs or c == "SE6"]
A = A.join(dA.drop(columns=[c for c in dA.columns if c in SEs or c == "SE6"]))
C = C.join(dC.drop(columns=truth_cols).join(dC[SEs].add_prefix("truth_")))

a1 = A[A["set"] == "A1"]
base1 = a1[a1["lymph_share"] == 0.05][SEs].mean()
a1d = (a1[SEs] - base1) / ref_sd
a1d["lymph_share"] = a1["lymph_share"]
g1 = a1d.groupby("lymph_share")[SEs].agg(["mean", "std"])
N["A1_rho_lymph"] = {s: sp(a1[s], a1["lymph_share"])[:2] for s in SEs}
N["A1_shift_patientSD_0.05_to_0.50"] = {s: float(g1.loc[0.50, (s, "mean")]) for s in SEs}
a1d.to_csv(os.path.join(SD, "A1_zero_tumour_synthetic.csv"))

a2 = A[A["set"] == "A2"]
b2 = a2[a2["spike"] == "none"].set_index("donor")[SEs]
rows = []
for comp in ("lymph", "gran"):
    s20 = a2[(a2["spike"] == comp) & (a2["spike_frac"] == 0.20)]
    for _, r in s20.iterrows():
        for s in SEs:
            rows.append({"spike": comp, "donor": r["donor"], "SE": s,
                         "delta_patientSD": (r[s] - b2.loc[r["donor"], s]) / ref_sd[s]})
a2d = pd.DataFrame(rows)
a2d.to_csv(os.path.join(SD, "A2_healthy_cfDNA_spike20.csv"), index=False)
N["A2_mean_delta_patientSD"] = a2d.groupby(["spike", "SE"])["delta_patientSD"].mean().unstack().to_dict(orient="index")
N["A2_same_sign_lymph"] = {s: int((np.sign(g) == np.sign(g.mean())).sum()) for s, g in
                           a2d[a2d["spike"] == "lymph"].groupby("SE")["delta_patientSD"]}
N["A2_n_donors"] = int(b2.shape[0])
N["A2_healthy_sd_over_patient_sd"] = (b2.std() / ref_sd).to_dict()

pure = C[C["tumour_frac"] == 1.0].set_index("tumour")[SEs]
zero = C[C["tumour_frac"] == 0.0].set_index("tumour")[SEs]


def partial_sp(a, b, z):
    """Spearman of a and b with the nuisance variable z partialled out, on ranks."""
    ra, rb, rz = (rankdata(np.asarray(v)) for v in (a, b, z))
    fa = ra - np.polyval(np.polyfit(rz, ra, 1), rz)
    fb = rb - np.polyval(np.polyfit(rz, rb, 1), rz)
    return float(stats.spearmanr(fa, fb).statistic)


rows = []
for f in sorted(C["tumour_frac"].unique()):
    sub = C[(C["tumour_frac"] == f) & (C["background"] == "base")].set_index("tumour")
    idx = sub.index
    for s in SEs:
        rows.append({"fraction": f, "SE": s,
                     "rho_vs_pure": sp(sub[s], pure.loc[idx, s])[0],
                     "rho_vs_pure_partial": (np.nan if f in (0.0, 1.0) else
                                             partial_sp(sub[s].values, pure.loc[idx, s].values,
                                                        zero.loc[idx, s].values)),
                     "rho_vs_table13": sp(sub[s], sub[f"truth_{s}"])[0],
                     "mean_level": sub[s].mean()})
track = pd.DataFrame(rows)
partial_track = track.pivot(index="SE", columns="fraction", values="rho_vs_pure_partial")
N["C_rho_vs_pure_partial"] = partial_track.astype(object).where(
    partial_track.notna(), None).to_dict(orient="index")
N["C_zero_control"] = {s: float(track[(track["SE"] == s) &
                                      (track["fraction"] == 0)]["rho_vs_pure"].iloc[0])
                       for s in SEs}
track.to_csv(os.path.join(SD, "C_tracking.csv"), index=False)
N["C_rho_vs_pure"] = track.pivot(index="SE", columns="fraction", values="rho_vs_pure").to_dict(orient="index")
N["C_rho_vs_table13"] = track.pivot(index="SE", columns="fraction", values="rho_vs_table13").to_dict(orient="index")

# Everything here is in units of the between-patient SD of the published cohort. The
# earlier version divided by the SD across the 40 tumours, which is itself partly
# background variation and changed between runs; the patient-SD scale is stable and is
# the same scale as Fig. 1.
rows = []
for f in (0.05, 0.02):
    sub = C[C["tumour_frac"] == f]
    for s in SEs:
        pv = sub.pivot(index="tumour", columns="background", values=s)
        rows.append({"fraction": f, "SE": s,
                     "tumour_spread_patientSD": pv["base"].std() / ref_sd[s],
                     "lymph20_patientSD": (pv["lymph20"] - pv["base"]).mean() / ref_sd[s],
                     "gran20_patientSD": (pv["gran20"] - pv["base"]).mean() / ref_sd[s],
                     "sd_across_tumours": pv["base"].std(),
                     "lymph20_over_tumourSD": (pv["lymph20"] - pv["base"]).mean() / pv["base"].std(),
                     "gran20_over_tumourSD": (pv["gran20"] - pv["base"]).mean() / pv["base"].std()})
bg = pd.DataFrame(rows)
bg.to_csv(os.path.join(SD, "C_background_vs_tumour.csv"), index=False)
N["C_bg_patientSD"] = {f"{r['fraction']}_{r['SE']}":
                       {k: r[k] for k in ("lymph20_patientSD", "gran20_patientSD",
                                          "tumour_spread_patientSD")}
                       for _, r in bg.iterrows()}

# where the model places pure healthy plasma and pure tumour, the two ends of the axis
ends = pd.DataFrame({
    "healthy_cfDNA": C[C["tumour_frac"] == 0][SEs].mean(),
    "pure_tumour": C[C["tumour_frac"] == 1][SEs].mean(),
    "patients_ctDNA_below_1pct": P[P["ct"] < 1][SEs].mean(),
    "patients_ctDNA_above_8pct": P[P["ct"] > 8][SEs].mean()})
ends.to_csv(os.path.join(SD, "axis_endpoints.csv"))
N["axis_endpoints"] = ends.to_dict(orient="index")
N["n_patients_low_ctDNA"] = int((P["ct"] < 1).sum())
N["n_patients_high_ctDNA"] = int((P["ct"] > 8).sum())

cb = C[C["background"] == "base"]
dirn = pd.DataFrame({"SE": SEs,
                     "sim_rho_vs_tumour_fraction": [sp(cb[s], cb["tumour_frac"])[0] for s in SEs],
                     "paper_rho_vs_ctDNA": [N["paper_rho_ctDNA"][s][0] for s in SEs]})
dirn.to_csv(os.path.join(SD, "C_direction_vs_paper.csv"), index=False)
N["direction_same_sign"] = int((np.sign(dirn.iloc[:, 1]) == np.sign(dirn.iloc[:, 2])).sum())
N["direction_rho_across_SEs"] = sp(dirn.iloc[:, 1], dirn.iloc[:, 2])[:2]
N["C_background_class_rho"] = sp(cb["Background"], 1 - cb["tumour_frac"])[0]

# ================================================================ Figure 1
fig, axs = plt.subplots(1, 3, figsize=(183 * MM, 58 * MM),
                        gridspec_kw={"width_ratios": [1, 1, 1.35], "wspace": 0.55})
ax = axs[0]
q = P.dropna(subset=["ct", "SE7"])
hi_bg = N["axis_endpoints"]["SE7"]["healthy_cfDNA"]
lo_bg = N["axis_endpoints"]["SE7"]["pure_tumour"]
ax.axhspan(lo_bg, hi_bg, color="#f0efec", lw=0, zorder=0)
for v, lab in ((hi_bg, "healthy cfDNA"), (lo_bg, "pure tumour")):
    ax.axhline(v, color=MUTED, lw=0.6, ls="--", zorder=1)
    ax.text(38, v, lab, fontsize=5.2, color=MUTED, va="center", ha="left")
ax.text(38, (hi_bg + lo_bg) / 2, "model\noutput for", fontsize=5.2, color=MUTED,
        va="center", ha="left", linespacing=1.3)
for resp in ("DCB", "NDB"):
    s = q[q["Response"] == resp]
    ax.scatter(s["ct"], s["SE7"], s=12, linewidths=0.6,
               facecolors=COL["SE7"] if resp == "DCB" else "white", edgecolors=COL["SE7"],
               label="Durable benefit" if resp == "DCB" else "No durable benefit", zorder=3)
ax.set_xscale("symlog", linthresh=0.1, linscale=0.4)
ax.set_xticks([0, 0.1, 1, 10])
ax.set_xticklabels(["0", "0.1", "1", "10"])
ax.set_xlim(-0.03, 120)
ax.set_xlabel("ctDNA (mean SNV allele fraction, %)")
ax.set_ylabel("Plasma SE7 level")
r, p = N["paper_rho_ctDNA"]["SE7"]
ax.text(0.03, 0.50, f"Spearman ρ = {r:.2f}\nn = {N['paper_n_ctDNA']}", transform=ax.transAxes,
        ha="left", va="center", fontsize=6, color=INK)
ax.legend(loc="lower left", handletextpad=0.2, borderaxespad=0.1)
ax.set_title("Published plasma levels", loc="left", color=INK)
letter(ax, "a")

ax = axs[1]
x = g1.index.values * 100
for s in SEs:
    m = g1[(s, "mean")].values
    if s in COL:
        e = g1[(s, "std")].values
        ax.fill_between(x, m - e, m + e, color=COL[s], alpha=0.15, lw=0)
        ax.plot(x, m, color=COL[s], lw=1.5, marker="o", ms=3, zorder=3)
        ax.text(x[-1] + 1.5, m[-1], s, color=INK, fontsize=6, va="center")
    else:
        ax.plot(x, m, color=GREY, lw=0.8, zorder=2)
        if s == "SE5":
            ax.text(x[-1] + 1.5, m[-1], "SE5", color=MUTED, fontsize=6, va="center")
ax.axhline(0, color=MUTED, lw=0.5, ls=":")
ax.set_xlim(0, 58)
ax.set_xlabel("Lymphocyte share of leukocyte cfDNA (%)")
ax.set_ylabel("Change in SE level (patient SDs)")
ax.set_title("No tumour DNA: synthetic plasma", loc="left", color=INK)
letter(ax, "b")

ax = axs[2]
rng = np.random.default_rng(1)
for i, s in enumerate(SEs):
    for comp, off, fc in (("lymph", -0.18, True), ("gran", 0.18, False)):
        v = a2d[(a2d["spike"] == comp) & (a2d["SE"] == s)]["delta_patientSD"].values
        xx = i + off + rng.uniform(-0.07, 0.07, len(v))
        c = col(s)
        ax.scatter(xx, v, s=5, facecolors=c if fc else "white", edgecolors=c, linewidths=0.5,
                   alpha=0.9, zorder=3)
        ax.plot([i + off - 0.13, i + off + 0.13], [v.mean()] * 2, color=INK, lw=1.0, zorder=4)
ax.axhline(0, color=MUTED, lw=0.5, ls=":")
ax.set_xticks(range(len(SEs)))
ax.set_xticklabels(SEs)
for t in ax.get_xticklabels():
    if t.get_text() in COL:
        t.set_color(INK)
        t.set_fontweight("bold")
ax.set_ylabel("Change with 20% spike (patient SDs)")
ax.scatter([], [], s=8, facecolors=GREY, edgecolors=GREY, label="+20% lymphocyte DNA")
ax.scatter([], [], s=8, facecolors="white", edgecolors=GREY, label="+20% granulocyte DNA")
ax.legend(loc="upper left", handletextpad=0.1, borderaxespad=0.1)
ax.set_title(f"No tumour DNA: {N['A2_n_donors']} healthy donors", loc="left", color=INK)
letter(ax, "c")
save(fig, "Fig1")

# ================================================================ Figure 2
fig, axs = plt.subplots(1, 3, figsize=(183 * MM, 58 * MM),
                        gridspec_kw={"width_ratios": [1.2, 1.2, 1], "wspace": 0.65})
ax = axs[0]
q25, q75 = N["paper_ctDNA_q25_q75"]
ax.axvspan(max(q25, 0.01), q75, color="#e9e8e4", lw=0, zorder=0)
ax.axvline(N["paper_ctDNA_median"], color=MUTED, lw=0.6, ls="--", zorder=1)
ax.text(N["paper_ctDNA_median"] * 1.08, -0.38, "cohort\nmedian", fontsize=5.5, color=MUTED, va="bottom")
fr = sorted(f for f in track["fraction"].unique() if 0 < f < 1)
v1 = pd.read_csv(SD / "run_comparison_C.csv")
for s in SEs:
    t = track[(track["SE"] == s) & (track["fraction"].isin(fr))].sort_values("fraction")
    xs = t["fraction"].values * 100
    c = col(s)
    if s in COL:
        w = v1[(v1["SE"] == s) & (v1["run"].str.startswith("v1")) & (v1["fraction"] > 0)]
        w = w.sort_values("fraction")
        ax.plot(w["fraction"] * 100, w["naive"], color=c, lw=1.0, alpha=0.4, zorder=2)
        ax.plot(xs, t["rho_vs_pure"], color=c, lw=1.5, marker="o", ms=3, zorder=3)
        ax.text(xs[-1] * 1.12, t["rho_vs_pure"].values[-1] - (0.07 if s == "SE8" else 0.0),
                s, fontsize=6, color=INK, va="center")
    else:
        ax.plot(xs, t["rho_vs_pure"], color=GREY, lw=0.8, zorder=2)
zc = [N["C_zero_control"][s] for s in SEs]
ax.scatter([0.9] * len(zc), zc, s=7, facecolors="white", edgecolors=MUTED, linewidths=0.6,
           zorder=4, clip_on=False)
ax.text(0.86, min(zc) - 0.06, "no tumour\n(control)", fontsize=5.2, color=MUTED, ha="center",
        va="top")
ax.axhline(0, color=MUTED, lw=0.5, ls=":")
ax.set_xscale("log")
ax.set_xticks([1, 2, 5, 10, 20, 40])
ax.set_xticklabels(["1", "2", "5", "10", "20", "40"])
ax.set_xlim(0.8, 70)
ax.set_ylim(-0.45, 1.02)
ax.set_xlabel("Tumour DNA in plasma (%)")
ax.set_ylabel("Agreement with pure tumour (Spearman ρ)")
ax.plot([], [], color=COL["SE7"], lw=1.5, label="SE7, SE8: 23-donor run")
ax.plot([], [], color=COL["SE7"], lw=1.0, alpha=0.4, label="SE7, SE8: 22-donor run")
ax.plot([], [], color=GREY, lw=0.8, label="other SEs")
ax.legend(loc="upper left", fontsize=5.2, borderaxespad=0.1, handlelength=1.4)
ax.set_title("40 melanomas diluted in healthy cfDNA", loc="left", color=INK)
letter(ax, "a")

ax = axs[1]
b = bg[bg["fraction"] == 0.02].set_index("SE")
for i, s in enumerate(SEs):
    c = col(s)
    ax.plot([i - 0.16, i - 0.16], [0, abs(b.loc[s, "lymph20_patientSD"])], color=c, lw=2.4,
            solid_capstyle="round", zorder=3)
    ax.plot([i + 0.16, i + 0.16], [0, abs(b.loc[s, "gran20_patientSD"])], color=c, lw=2.4,
            alpha=0.35, solid_capstyle="round", zorder=3)
    ax.plot([i - 0.3, i + 0.3], [b.loc[s, "tumour_spread_patientSD"]] * 2, color=INK, lw=0.9,
            zorder=4)
ax.axhline(0, color=MUTED, lw=0.5)
ax.set_xticks(range(len(SEs)))
ax.set_xticklabels(SEs)
for t in ax.get_xticklabels():
    if t.get_text() in COL:
        t.set_fontweight("bold")
ax.set_ylabel("Effect size (patient SDs)")
ax.plot([], [], color=GREY, lw=2.4, label="|shift| from +20% lymphocyte DNA")
ax.plot([], [], color=GREY, lw=2.4, alpha=0.35, label="|shift| from +20% granulocyte DNA")
ax.plot([], [], color=INK, lw=0.9, label="SD across the 40 tumours")
ax.legend(loc="upper left", handlelength=1.2, borderaxespad=0.1, fontsize=5.2)
ax.set_ylim(0, 2.65)
ax.set_title("At 2% tumour DNA", loc="left", color=INK)
letter(ax, "b")

ax = axs[2]
OFF = {"SE5": (-0.04, 0.05, "right"), "SE3": (0.04, -0.05, "left"),
       "SE4": (0.0, -0.08, "center"), "SE1": (0.04, 0.0, "left")}
for _, r_ in dirn.iterrows():
    c = col(r_["SE"])
    ax.scatter(r_["sim_rho_vs_tumour_fraction"], r_["paper_rho_vs_ctDNA"], s=16,
               color=c, edgecolors="white", linewidths=0.6, zorder=3)
    dx, dy, ha = OFF.get(r_["SE"], (0.04, 0.0, "left"))
    ax.text(r_["sim_rho_vs_tumour_fraction"] + dx, r_["paper_rho_vs_ctDNA"] + dy, r_["SE"],
            fontsize=5.5, color=INK if r_["SE"] in COL else MUTED, va="center", ha=ha)
ax.axhline(0, color=MUTED, lw=0.5, ls=":")
ax.axvline(0, color=MUTED, lw=0.5, ls=":")
ax.set_xlim(-0.8, 0.8)
ax.set_ylim(-0.9, 0.9)
ax.set_xlabel("ρ with tumour fraction\n(authors' model, simulated)")
ax.set_ylabel("ρ with ctDNA (published plasma)")
ax.text(0.03, 0.97, f"same sign {N['direction_same_sign']}/8", transform=ax.transAxes,
        fontsize=6, va="top", color=INK)
ax.set_title("Direction of the shift", loc="left", color=INK)
letter(ax, "c")
save(fig, "Fig2")

# ================================================================ Extended Data Fig. 1
fig, axs = plt.subplots(1, 4, figsize=(183 * MM, 52 * MM),
                        gridspec_kw={"width_ratios": [1, 0.7, 1.25, 0.85], "wspace": 0.72})
ax = axs[0]
cm = L.corr(method="spearman").values
im = ax.imshow(cm, cmap=mpl.colors.LinearSegmentedColormap.from_list(
    "div", ["#2a78d6", "#f3f2ef", "#e34948"]), vmin=-1, vmax=1)
ax.set_xticks(range(len(SEs)))
ax.set_yticks(range(len(SEs)))
ax.set_xticklabels(SEs, rotation=90)
ax.set_yticklabels(SEs)
ax.spines[:].set_visible(False)
cbar = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)
cbar.ax.tick_params(labelsize=5.5)
cbar.outline.set_linewidth(0.4)
cbar.set_label("Spearman ρ", fontsize=6)
ax.set_title(f"Published plasma SEs (n = {len(L)})", loc="left", color=INK)
letter(ax, "a")

ax = axs[1]
ax.barh(range(len(SEs)), vt[0], color=[col(s) for s in SEs], height=0.6)
ax.set_yticks(range(len(SEs)))
ax.set_yticklabels(SEs)
ax.invert_yaxis()
ax.axvline(0, color=MUTED, lw=0.5)
ax.set_xticks([-0.4, 0, 0.4])
ax.set_xlabel("PC1 loading")
ax.set_title(f"PC1: {N['pc1_var']:.0%} of variance", loc="left", color=INK)
letter(ax, "b")

ax = axs[2]
keys = list(aucs)
vals = [N["auc_dcb"][k][0] for k in keys]
ns = [N["auc_dcb"][k][1] for k in keys]
cols_ = [COL["SE7"] if k.startswith("SE7") else COL["SE8"] if k.startswith("SE8") else GREY for k in keys]
ax.barh(range(len(keys)), [v - 0.5 for v in vals], left=0.5, color=cols_, height=0.6)
for i, (v, n) in enumerate(zip(vals, ns)):
    ax.text(max(v, 0.5) + 0.01, i, f"{v:.2f} (n={n})", va="center", fontsize=5.5, color=INK)
ax.set_yticks(range(len(keys)))
ax.set_yticklabels(keys)
ax.invert_yaxis()
ax.axvline(0.5, color=MUTED, lw=0.5)
ax.set_xlim(0.4, 1.0)
ax.set_xlabel("AUC for durable clinical benefit")
ax.set_title("What carries the prediction", loc="left", color=INK)
letter(ax, "c")

ax = axs[3]
pr = pur.set_index("SE").loc[[f"SE{i}" for i in range(1, 10)]]
cols_ = [col(s) for s in pr.index]
ax.barh(range(len(pr)), pr["rho_purity"], color=cols_, height=0.62)
ax.set_yticks(range(len(pr)))
ax.set_yticklabels(pr.index)
for t in ax.get_yticklabels():
    if t.get_text() in COL:
        t.set_fontweight("bold")
ax.invert_yaxis()
ax.axvline(0, color=MUTED, lw=0.5)
ax.set_xlim(-0.62, 0.52)
ax.set_xlabel("ρ with tumour purity")
ax.set_title(f"Training labels (n = {N['train_n']})", loc="left", color=INK)
letter(ax, "d")
save(fig, "ExtendedDataFig1")

# ================================================================ Extended Data Fig. 2
ts = pd.read_csv(os.path.join(D, "tissue_se.tsv"), sep="\t")
pdil = pd.read_csv(os.path.join(D, "panel_dilution.tsv"), sep="\t")
wdil = pd.read_csv(os.path.join(D, "wgbs_dilution.tsv"), sep="\t")
N["GI_tissue_median"] = {"cpg_model": float(ts["raw"].median()), "composition_only": float(ts["comp_only"].median()),
                         "composition_residual_pc": float(ts["comp_resid_pc"].median()),
                         "n_comp_only_ge_cpg": int((ts["comp_only"] >= ts["raw"] - 1e-9).sum())}
fig, axs = plt.subplots(1, 3, figsize=(183 * MM, 58 * MM), gridspec_kw={"wspace": 0.5})
ax = axs[0]
order = ts.sort_values("comp_only")["target"].tolist()
for i, s in enumerate(order):
    r_ = ts[ts["target"] == s].iloc[0]
    ax.plot([r_["raw"], r_["comp_only"]], [i, i], color="#d4d3cf", lw=1.2, zorder=1)
    ax.scatter(r_["raw"], i, s=14, color=INK, zorder=3)
    ax.scatter(r_["comp_only"], i, s=14, facecolors="white", edgecolors=INK, linewidths=0.8, zorder=3)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order)
ax.set_xlabel("Leave-one-cancer-out Spearman ρ")
ax.scatter([], [], s=14, color=INK, label="SE-selected CpGs")
ax.scatter([], [], s=14, facecolors="white", edgecolors=INK, label="66 cell-composition scores only")
ax.legend(loc="upper left", borderaxespad=0.1, handletextpad=0.1)
ax.set_ylim(-0.6, len(order) + 1.2)
ax.set_title("Tumour tissue (TCGA GI, n = 1,096)", loc="left", color=INK)
letter(ax, "a")

ax = axs[1]
for fam, ls, lab in (("se", "-", "SE abundance"), ("se_cres", "--", "SE abundance minus composition")):
    for depth, alpha in ((0, 0.35), (30, 1.0)):
        x = wdil[(wdil["family"] == fam) & (wdil["depth"] == depth)]
        m = x.groupby("fraction")["rho"].median()
        ax.plot(m.index * 100, m.values, ls=ls, color=INK, alpha=alpha, lw=1.2, marker="o", ms=2.5,
                label=f"{lab}, {'no noise' if depth == 0 else '30×'}")
ax.set_xscale("log")
ax.set_xticks([2, 5, 10, 20, 100])
ax.set_xticklabels(["2", "5", "10", "20", "100"])
ax.axhline(0, color=MUTED, lw=0.5, ls=":")
ax.set_xlabel("Tumour DNA in plasma (%)")
ax.set_ylabel("Median ρ across 9 SEs")
ax.set_ylim(-0.02, 0.72)
ax.legend(loc="upper left", fontsize=5.2, borderaxespad=0.1)
ax.set_title("Per-CpG (WGBS-like) dilution", loc="left", color=INK)
letter(ax, "b")
N["GI_wgbs_5pct"] = {f"{fam}_{d}": float(wdil[(wdil["family"] == fam) & (wdil["depth"] == d) &
                                             (wdil["fraction"] == 0.05)]["rho"].median())
                     for fam in ("se", "se_cres") for d in (0, 30, 10)}

ax = axs[2]
x = pdil[(pdil["train"] == "matched") | (pdil["fraction"] == 1.0)]
for fam, ls, c, lab in (("se", "-", INK, "SE abundance"), ("se_cres", "--", INK, "SE minus composition"),
                        ("artefact", "-", GREY, "artefact programmes (null)")):
    m = x[x["family"] == fam].groupby("fraction")["rho"].median()
    ax.plot(m.index * 100, m.values, ls=ls, color=c, lw=1.2, marker="o", ms=2.5, label=lab)
ax.set_xscale("log")
ax.set_xticks([2, 5, 10, 20, 50, 100])
ax.set_xticklabels(["2", "5", "10", "20", "50", "100"])
ax.axhline(0, color=MUTED, lw=0.5, ls=":")
ax.set_xlabel("Tumour DNA in plasma (%)")
ax.set_ylabel("Median ρ")
ax.set_ylim(-0.03, 0.62)
ax.legend(loc="upper left", fontsize=5.2, borderaxespad=0.1)
ax.set_title("Capture panel, 46 real healthy plasmas", loc="left", color=INK)
letter(ax, "c")
N["GI_panel_5pct"] = {fam: float(x[(x["family"] == fam) & (x["fraction"] == 0.05)]["rho"].median())
                      for fam in ("se", "se_cres", "artefact")}
save(fig, "ExtendedDataFig2")
ts.to_csv(os.path.join(SD, "ED2a_tissue.csv"), index=False)
wdil.to_csv(os.path.join(SD, "ED2b_wgbs_dilution.csv"), index=False)
x.to_csv(os.path.join(SD, "ED2c_panel_dilution.csv"), index=False)

# ================================================================ Extended Data Fig. 3
fig, axs = plt.subplots(1, 3, figsize=(183 * MM, 58 * MM), gridspec_kw={"wspace": 0.7})
ax = axs[0]
for s in SEs:
    t = track[track["SE"] == s].sort_values("fraction")
    xs = np.where(t["fraction"] == 0, 0.3, t["fraction"] * 100)
    ax.plot(xs, t["mean_level"], color=col(s), lw=1.5 if s in COL else 0.8, marker="o" if s in COL else None,
            ms=3, zorder=3 if s in COL else 2)
    if s in COL:
        ax.text(130, t["mean_level"].values[-1], s, fontsize=6, va="center")
ax.set_xscale("log")
ax.set_xticks([0.3, 1, 10, 100])
ax.set_xticklabels(["0", "1", "10", "100"])
ax.set_xlim(0.25, 220)
ax.set_xlabel("Tumour DNA in plasma (%)")
ax.set_ylabel("Mean SE level across 40 tumours")
ax.set_title("Output drifts with tumour fraction", loc="left", color=INK)
letter(ax, "a")

ax = axs[1]
for s in SEs:
    t = track[(track["SE"] == s) & (track["fraction"].isin(fr))].sort_values("fraction")
    ax.plot(t["fraction"] * 100, t["rho_vs_table13"], color=col(s), lw=1.5 if s in COL else 0.8,
            marker="o" if s in COL else None, ms=3)
ax.axvspan(max(q25, 0.01), q75, color="#e9e8e4", lw=0, zorder=0)
ax.axhline(0, color=MUTED, lw=0.5, ls=":")
ax.set_xscale("log")
ax.set_xticks([1, 2, 5, 10, 20, 40])
ax.set_xticklabels(["1", "2", "5", "10", "20", "40"])
ax.set_xlabel("Tumour DNA in plasma (%)")
ax.set_ylabel("ρ with tumour SE abundance (RNA)")
ax.set_title("vs RNA-derived SE (Table 13)", loc="left", color=INK)
letter(ax, "b")

ax = axs[2]
dep = pd.read_csv(SD / "D_depth_tracking.csv")
xs = [0, 1, 2]
order = [0, 30, 10]
for s in ("SE7", "SE8"):
    d2 = dep[(dep["SE"] == s) & (dep["fraction"] == 0.02)].set_index("depth").loc[order]
    ax.errorbar(xs, d2["naive_one_donor_mean"], yerr=d2["naive_one_donor_sd"],
                color=COL[s], lw=1.5, marker="o", ms=3.5, capsize=2, elinewidth=0.8,
                zorder=3)
    ax.plot(xs, d2["partial"], color=COL[s], lw=1.5, ls="--", marker="s", ms=3.5, zorder=3)
    ax.text(2.08, d2["naive_one_donor_mean"].iloc[-1], s, fontsize=6, va="center")
ax.set_xticks(xs)
ax.set_xticklabels(["no noise", "30x", "10x"])
ax.set_xlim(-0.25, 2.5)
ax.set_ylim(0, 1.02)
ax.axhline(0, color=MUTED, lw=0.5, ls=":")
ax.set_xlabel("Simulated sequencing depth")
ax.set_ylabel("Agreement with pure tumour (Spearman ρ)")
ax.plot([], [], color=GREY, lw=1.5, marker="o", ms=3.5, label="one plasma sample")
ax.plot([], [], color=GREY, lw=1.5, ls="--", marker="s", ms=3.5, label="donor baseline known")
ax.legend(loc="lower left", fontsize=5.2, borderaxespad=0.1, handlelength=1.6)
ax.set_title("At 2% tumour DNA, three donors each", loc="left", color=INK)
N["D_depth"] = {f"{r['SE']}_{r['fraction']}_{r['depth']}":
                {k: r[k] for k in ("naive_one_donor_mean", "naive_one_donor_sd",
                                   "naive_3donor_mean", "partial")}
                for _, r in dep.iterrows()}
letter(ax, "c")
save(fig, "ExtendedDataFig3")

# ================================================================ Supplementary Fig. 1 (Cohort 2 and Cohort 4)
# Table S18 repeats the SE headers for tumour Visium, tumour EM-seq and plasma
# EM-seq. pandas appends ".2" to the third block (matched plasma).
raw = cohort2_profiles.apply(pd.to_numeric, errors="coerce")
visium = raw[SEs]
matched = raw[[f"{se}.2" for se in SEs]].set_axis(SEs, axis="columns")
paired = visium.notna().all(axis=1) & matched.notna().all(axis=1)
visium, matched = visium.loc[paired], matched.loc[paired]
within = visium.corrwith(matched, axis=1, method="spearman").rename("rho")
cross = visium.corrwith(matched, method="spearman")

plasma = P.set_index("id")[SEs]
template = C.loc[dC.index[dC["tumour_frac"].eq(0)], SEs].mean()
reference = plasma.apply(lambda row: stats.spearmanr(row, template).statistic,
                        axis=1).rename("rho")
assert len(within) == 15 and len(reference) == 88 and reference.notna().all()
within.to_csv(SD / "SF1a_cohort2_within_patient_corr.csv", index_label="patient")
reference.to_csv(SD / "SF1a_published88_vs_healthy_template.csv", index_label="sample")


def summarize_rho(rho):
    q25, q75 = rho.quantile([.25, .75])
    return dict(n=len(rho), median=rho.median(), mean=rho.mean(), q25=q25, q75=q75,
                iqr=q75 - q25, min=rho.min(), max=rho.max())


N["cohort2_within_patient"] = summarize_rho(within)
N["cohort2_cross_patient"] = cross.to_dict()
N["published88_vs_healthy"] = dict(summarize_rho(reference),
                                   fraction_gt_07=(reference > .7).mean(),
                                   fraction_gt_08=(reference > .8).mean())

# The first inventory in Table S17 lists all Cohort 2 patients. Link S20
# sampling times and responses to S26 scores by patient, retaining S20 order.
scores = COHORT4_SCORES
patients = wash[["Time point", "Response"]].join(plasma[scores], validate="one_to_one")
patients["in_cohort2"] = patients.index.isin(cohort2_ids)
pre = patients["Time point"].str.startswith("Pre-ICI")
assert patients[scores].notna().all().all() and patients["in_cohort2"].sum() == 8
assert set(patients.index[~pre]) == {"WU1609", "WU2130", "WU2356", "WU2204"}
assert patients.loc[~pre, "Time point"].eq("Intra-ICI (not immunotherapy naive)").all()
patients.to_csv(SD / "SF1b_cohort4_patients.csv", index_label="patient")

rows = []
for group, frame in (("All", patients), ("Pre-ICI", patients.loc[pre])):
    for se in scores:
        score = -frame[se] if se == "SE4" else frame[se]
        dcb, ndb = score[frame["Response"] == "DCB"], score[frame["Response"] == "NDB"]
        assert (len(dcb), len(ndb)) == ((6, 4) if group == "All" else (3, 3))
        u, p = stats.mannwhitneyu(dcb, ndb, alternative="two-sided", method="exact")
        rows.append(dict(group=group, SE=se, n=len(frame), DCB=len(dcb), NDB=len(ndb),
                         auc=u / (len(dcb) * len(ndb)), p=p))
cohort4_aucs = pd.DataFrame(rows)
cohort4_aucs.to_csv(SD / "SF1c_cohort4_auc_summary.csv", index=False)
N["cohort4"] = dict(n=len(patients), overlap=int(patients["in_cohort2"].sum()),
                    intra_ici=list(patients.index[~pre]), pre_ici=int(pre.sum()), auc=rows)


def plot_profile_correlations(ax, within, reference):
    rng = np.random.default_rng(1729)
    for x, (rho, color) in enumerate(((within, BLUE), (reference, ORANGE))):
        ax.boxplot(rho, positions=[x], widths=.54, showfliers=False,
                   medianprops={"color": INK}, zorder=3)
        ax.scatter(x + rng.uniform(-.22, .22, len(rho)), rho, s=8,
                   color=color, alpha=.6, linewidths=0)
        ax.text(x, 1.13, f"Median {rho.median():.2f}", ha="center", fontsize=6)
    ax.axhline(0, ls="--", color=GREY, lw=.65)
    ax.set(ylim=(-1, 1.32), yticks=[-1, -.5, 0, .5, 1], ylabel="8-SE Spearman correlation")
    ax.set_xticks([0, 1], [f"Cohort 2 plasma\nvs tumour Visium\n(n = {len(within)})",
                           f"Published plasma\nvs healthy cfDNA\n(n = {len(reference)})"])


def plot_cohort4_patients(ax, patients, pre, counts):
    for i, se in enumerate(COHORT4_SCORES):
        for j, response in enumerate(("DCB", "NDB")):
            group = patients[patients["Response"] == response]
            for shift, (patient, row) in zip(np.linspace(-.29, .29, len(group)), group.iterrows()):
                color = BLUE if row["in_cohort2"] else ORANGE
                ax.scatter(3 * i + j + shift, row[se], marker="o" if pre[patient] else "D",
                           s=12, facecolor=color if pre[patient] else "white", edgecolor=color, lw=.8)
        ax.text(3 * i + .5, -.16, se, transform=ax.get_xaxis_transform(), ha="center")
    ax.set_xticks([0, 1, 3, 4, 6, 7], ["DCB", "NDB"] * 3, fontsize=5.5)
    ax.set(xlim=(-.65, 7.65), ylim=(.088, .155), ylabel="Plasma SE level")
    ax.text(0, -.32, f"● Pre-ICI ({counts['pre_ici']})    $\\diamond$ Intra-ICI ({len(counts['intra_ici'])})",
            transform=ax.transAxes, fontsize=6.5)
    handles = [Line2D([], [], color=c, lw=2) for c in (BLUE, ORANGE)]
    ax.legend(handles, [f"In Cohort 2 ({counts['overlap']})", f"Other ({counts['n'] - counts['overlap']})"],
              loc="upper left", bbox_to_anchor=(-.02, -.35), ncol=2,
              columnspacing=.8, handlelength=1, borderaxespad=0)


def plot_cohort4_discrimination(ax, cohort4_aucs):
    for i, (group, color) in enumerate((("All", BLUE), ("Pre-ICI", ORANGE))):
        values = cohort4_aucs[cohort4_aucs["group"] == group].set_index("SE").loc[COHORT4_SCORES]
        centers = np.arange(3) + (i - .5) * .44
        ax.bar(centers, values.auc, width=.40, color=color, label=f"{group} (n = {values.n.iloc[0]})")
        for x, row in zip(centers, values.itertuples()):
            ax.text(x, row.auc + .025, f"{row.auc:.2f}", ha="center", fontsize=6)
            ax.text(x, -.20 - .09 * i, f"P={row.p:.2f}", ha="center", fontsize=5.5,
                    transform=ax.get_xaxis_transform())
    ax.axhline(.5, ls="--", lw=.7, color=MUTED)
    ax.set(ylim=(0, 1), ylabel="DCB vs NDB AUC", yticks=[0, .25, .5, .75, 1])
    ax.set_xticks(range(3), ["SE7", "SE8", "SE4 (rev.)"])
    min_p = cohort4_aucs.loc[cohort4_aucs["group"] == "Pre-ICI", "p"].min()
    ax.text(.5, -.50, f"Two-sided Mann–Whitney U P\nPre-ICI: all P ≥ {min_p:.2f}",
            ha="center", transform=ax.transAxes, fontsize=6.5)
    ax.legend(loc="upper center", ncol=2, columnspacing=.6, handlelength=1)


# Supplementary Fig. 1 uses a fixed canvas and staggered P-value rows beneath the AUC bars.
with mpl.rc_context({"text.color": INK, "axes.labelcolor": "black",
                     "xtick.major.width": .8, "ytick.major.width": .8, "savefig.dpi": 300}):
    fig, axes = plt.subplots(1, 3, figsize=(183 * MM, 68 * MM),
                             gridspec_kw={"width_ratios": [1, 1.17, 1.24]})
    fig.subplots_adjust(left=.076, right=.988, top=.85, bottom=.32, wspace=.51)
    plot_profile_correlations(axes[0], within, reference)
    plot_cohort4_patients(axes[1], patients, pre, N["cohort4"])
    plot_cohort4_discrimination(axes[2], cohort4_aucs)
    for ax, ch, title in zip(axes, "abc", ("Plasma profile concordance", "Cohort 4 by response",
                                           "Cohort 4 discrimination")):
        ax.set_title(title, loc="left", fontsize=7, pad=7)
        ax.text(-.22, 1.07, ch, transform=ax.transAxes, weight="bold", fontsize=8)
    save(fig, "SupplementaryFig1", bbox_inches=None)

# ================================================================ Source Data
def csv_cell(value):
    number = cast_numeric(value)
    return number if number is not None else (value or None)


def write_source_workbook(directory):
    """Write one unformatted worksheet per CSV in figure-panel order."""
    sheets = {
        "paper_plasma_S26_S19.csv": "Fig1a_S26_S19",
        "axis_endpoints.csv": "Fig1a_endpoints",
        "A1_zero_tumour_synthetic.csv": "Fig1b_A1_synthetic",
        "A2_healthy_cfDNA_spike20.csv": "Fig1c_A2_spike20",
        "C_tracking.csv": "Fig2a_C_tracking",
        "C_background_vs_tumour.csv": "Fig2b_C_bg_vs_tumour",
        "C_direction_vs_paper.csv": "Fig2c_C_direction",
        "se7_residual.csv": "ED1c_se7_residual",
        "training_labels_vs_purity.csv": "ED1d_purity",
        "ED2a_tissue.csv": "ED2a_gi_tissue",
        "ED2b_wgbs_dilution.csv": "ED2b_gi_wgbs_dilution",
        "ED2c_panel_dilution.csv": "ED2c_gi_panel_dilution",
        "run_comparison_C.csv": "ED3_run_comparison",
        "D_depth_tracking.csv": "ED3c_D_depth",
        "SF1a_cohort2_within_patient_corr.csv": "SF1a_cohort2_within",
        "SF1a_published88_vs_healthy_template.csv": "SF1a_plasma88_healthy",
        "SF1b_cohort4_patients.csv": "SF1b_cohort4_patients",
        "SF1c_cohort4_auc_summary.csv": "SF1c_cohort4_auc",
    }
    for path in sorted(directory.glob("*.csv")):
        if path.name not in sheets:
            title = re.sub(r"[\\/*?:\[\]]", "_", path.stem)
            sheets[path.name] = f"{len(sheets) + 1}_{title}"[:31]

    book = openpyxl.Workbook()
    book.remove(book.active)
    for filename, title in sheets.items():
        ws = book.create_sheet(title)
        with (directory / filename).open(encoding="utf-8-sig", newline="") as source:
            for row in csv.reader(source):
                ws.append([csv_cell(value) for value in row])
    book.save(directory / "Source_Data.xlsx")
    print(f"Source_Data.xlsx ({len(book.sheetnames)} sheets)")
    print("\n".join(book.sheetnames))
    book.close()


write_source_workbook(SD)
with (SD / "numbers.json").open("w", encoding="utf-8") as fh:
    json.dump(N, fh, indent=2, allow_nan=False)
    fh.write("\n")
print(json.dumps({k: N[k] for k in ("paper_ctDNA_median", "paper_ctDNA_below5", "pc1_var",
                                    "pc1_rho_ctDNA", "direction_same_sign", "direction_rho_across_SEs",
                                    "C_background_class_rho", "GI_tissue_median", "GI_wgbs_5pct",
                                    "GI_panel_5pct")}, indent=1, default=float))
print("AUC:", {k: round(v[0], 3) for k, v in N["auc_dcb"].items()})
print("figures written to", F)
