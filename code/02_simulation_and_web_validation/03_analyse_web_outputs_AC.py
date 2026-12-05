#!/usr/bin/env python
# Original: 05_analyse_web.py. Role: analyse web outputs AC.
"""Read the authors' own Liquid EcoTyper outputs on our public-data inputs (A and C).

The website returns, per sample, SE1-SE9 (no SE6), NonSE and Background summing to 1.
As in the paper ("outputs were renormalized to unit sum excluding inferred plasma cfDNA
background levels"), SE levels are divided by (1 - Background).

Reference scale: the paper's own 88 melanoma plasma samples (Supplementary Table 26).
Every effect below is also expressed in units of the between-patient SD of that SE there,
so "how big" means "how big compared with what separated responders from non-responders".

A1  synthetic plasma, no tumour: SE level against lymphocyte share r.
A2  real healthy cfDNA, no tumour: change in SE level per spike of lymphocyte or
    granulocyte DNA, within donor; and the spread between the 23 healthy donors.
C   40 SKCM tumours diluted into healthy cfDNA: does the plasma output track the tumour
    (its Table 13 SE abundance, or the model's own reading of the pure tumour), the
    tumour fraction, or the background?

Writes results/05_web_runs/analysis/*.tsv under the project root and prints a summary.
"""
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.expanduser(os.environ.get("LIQUID_SES_ROOT", "~/Liquid_SEs"))
W = os.path.join(ROOT, "results", "05_web_runs")
OUT = os.path.join(W, "analysis")
os.makedirs(OUT, exist_ok=True)
SEs = ["SE1", "SE2", "SE3", "SE4", "SE5", "SE7", "SE8", "SE9"]
pd.set_option("display.width", 200)


def load(tag):
    x = pd.read_csv(os.path.join(W, f"LSE_{tag}_results.tsv"), sep="\t", index_col=0)
    y = x[SEs + ["NonSE"]].div(1 - x["Background"], axis=0)
    y["Background"] = x["Background"]
    return y


A, C = load("A"), load("C")
dA = pd.read_csv(os.path.join(ROOT, "results", "04_inputs", "design_A.tsv"), sep="\t").set_index("sample")
dC = pd.read_csv(os.path.join(ROOT, "results", "04_inputs", "design_C.tsv"), sep="\t").set_index("sample")
assert A.index.isin(dA.index).all() and C.index.isin(dC.index).all()

# reference: the paper's 88 melanoma plasma samples
S26_PATH = os.path.expanduser(os.environ.get(
    "LIQUID_SES_S26_TSV", os.path.join(ROOT, "results", "gi", "se", "liquid_se_ctdna_S26.tsv")
))
s26 = pd.read_csv(S26_PATH, sep="\t")
ref = s26[SEs].apply(pd.to_numeric, errors="coerce")
ref_sd = ref.std()
print("paper plasma (n=88): mean / SD of liquid SE levels")
print(pd.DataFrame({"mean": ref.mean(), "sd": ref_sd}).T.round(4).to_string())

# ---- A1 -------------------------------------------------------------------------
a1 = A[A.index.str.startswith("A1_")].join(dA["lymph_share"])
rows = []
for s in SEs:
    r = stats.spearmanr(a1[s], a1["lymph_share"])
    lo = a1.loc[a1["lymph_share"] == 0.05, s].mean()
    hi = a1.loc[a1["lymph_share"] == 0.50, s].mean()
    rows.append({"SE": s, "rho_vs_lymph_share": r.statistic, "p": r.pvalue,
                 "mean_r0.05": lo, "mean_r0.50": hi, "shift_in_patient_SD": (hi - lo) / ref_sd[s]})
t_a1 = pd.DataFrame(rows)
t_a1.to_csv(os.path.join(OUT, "A1_lymph_share.tsv"), sep="\t", index=False)
print("\n=== A1: synthetic plasma, no tumour; SE level vs lymphocyte share (0.05 -> 0.50) ===")
print(t_a1.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
print("\nA1 means by lymphocyte share:")
print(a1.groupby("lymph_share")[["SE7", "SE8", "SE4", "SE9", "Background"]].mean().round(4).to_string())

# ---- A2 -------------------------------------------------------------------------
a2 = A[A.index.str.startswith("A2_")].join(dA[["donor", "spike", "spike_frac"]])
base = a2[a2["spike"] == "none"].set_index("donor")[SEs]
rows = []
for comp in ("lymph", "gran"):
    sub = a2[a2["spike"] == comp]
    for s in SEs:
        delta = sub[s].values - base.loc[sub["donor"], s].values
        slope = np.polyfit(sub["spike_frac"], delta, 1)[0]
        d20 = delta[sub["spike_frac"].values == 0.20]
        rows.append({"spike": comp, "SE": s, "slope_per_unit": slope,
                     "mean_delta_at_20pct": d20.mean(),
                     "delta20_in_patient_SD": d20.mean() / ref_sd[s],
                     "donors_same_sign": int((np.sign(d20) == np.sign(d20.mean())).sum()),
                     "n_donors": len(d20)})
t_a2 = pd.DataFrame(rows)
t_a2.to_csv(os.path.join(OUT, "A2_spikes.tsv"), sep="\t", index=False)
print("\n=== A2: real healthy cfDNA, no tumour; effect of a 20% lymphocyte or granulocyte spike ===")
print(t_a2.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
spread = pd.DataFrame({"healthy_sd": base.std(), "patient_sd": ref_sd,
                       "healthy_mean": base.mean(), "patient_mean": ref.mean()})
spread["healthy_sd_over_patient_sd"] = spread["healthy_sd"] / spread["patient_sd"]
spread.to_csv(os.path.join(OUT, "A2_healthy_spread.tsv"), sep="\t")
print(f"\nspread between {len(base)} healthy donors (no tumour) vs between the paper's 88 patients:")
print(spread.round(4).to_string())

# ---- C --------------------------------------------------------------------------
c = C.join(dC[["tumour", "tumour_frac", "background"]])
c = c.join(dC[[f"SE{i}" for i in (1, 2, 3, 4, 5, 7, 8, 9)]].add_prefix("truth_"))
pure = c[(c["tumour_frac"] == 1.0)].set_index("tumour")[SEs]
rows = []
for f in sorted(c["tumour_frac"].unique(), reverse=True):
    sub = c[(c["tumour_frac"] == f) & (c["background"] == "base")].set_index("tumour")
    for s in SEs:
        r_t13 = stats.spearmanr(sub[s], sub[f"truth_{s}"]).statistic
        r_pure = stats.spearmanr(sub[s], pure.loc[sub.index, s]).statistic
        rows.append({"fraction": f, "SE": s, "rho_vs_table13": r_t13,
                     "rho_vs_model_pure_tumour": r_pure, "mean": sub[s].mean(),
                     "sd_across_tumours": sub[s].std()})
t_c = pd.DataFrame(rows)
t_c.to_csv(os.path.join(OUT, "C_dilution.tsv"), sep="\t", index=False)
print("\n=== C: does the plasma output track the tumour? Spearman across 40 tumours ===")
print("vs the model's own reading of the pure tumour (f = 1):")
print(t_c.pivot(index="SE", columns="fraction", values="rho_vs_model_pure_tumour").round(2).to_string())
print("\nvs Supplementary Table 13 SE abundance (RNA-derived):")
print(t_c.pivot(index="SE", columns="fraction", values="rho_vs_table13").round(2).to_string())
print("\nmean SE level by tumour fraction (base background):")
print(t_c.pivot(index="SE", columns="fraction", values="mean").round(4).to_string())

# what moves the output at realistic fractions: the tumour or the background?
rows = []
for f in (0.05, 0.02):
    sub = c[c["tumour_frac"] == f]
    for s in SEs:
        piv = sub.pivot(index="tumour", columns="background", values=s)
        tumour_sd = piv["base"].std()
        rows.append({"fraction": f, "SE": s, "sd_across_40_tumours": tumour_sd,
                     "shift_lymph20": (piv["lymph20"] - piv["base"]).mean(),
                     "shift_gran20": (piv["gran20"] - piv["base"]).mean(),
                     "lymph20_shift_over_tumour_sd": (piv["lymph20"] - piv["base"]).mean() / tumour_sd,
                     "gran20_shift_over_tumour_sd": (piv["gran20"] - piv["base"]).mean() / tumour_sd})
t_bg = pd.DataFrame(rows)
t_bg.to_csv(os.path.join(OUT, "C_background_cross.tsv"), sep="\t", index=False)
print("\n=== C: background swap vs tumour identity at 5% and 2% tumour DNA ===")
print(t_bg.to_string(index=False, float_format=lambda v: f"{v:.3g}"))

# tumour fraction as a driver: across all base-background samples
sub = c[c["background"] == "base"]
rows = []
for s in SEs:
    rows.append({"SE": s, "rho_vs_tumour_fraction": stats.spearmanr(sub[s], sub["tumour_frac"]).statistic})
print("\nSpearman of each SE with tumour fraction (all base-background mixtures, n=320):")
print(pd.DataFrame(rows).set_index("SE").round(3).T.to_string())
print(f"\nmodel Background vs true background share (1 - f): rho "
      f"{stats.spearmanr(sub['Background'], 1 - sub['tumour_frac']).statistic:.3f}")
