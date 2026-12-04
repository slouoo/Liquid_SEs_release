#!/usr/bin/env python3
# Original: compare_runs.py. Role: compare 22donor vs 23donor runs.
"""Compare the two web runs (22-donor v1, 23-donor v2) and test whether the dilution
statistic is confounded by which healthy donor each tumour was paired with.

In design C each tumour is mixed into one randomly chosen healthy cfDNA donor, and the
same donor is used at every tumour fraction. At f = 0 the sample is that donor alone, so
the f = 0 output is a per-tumour nuisance value: the correlation between the f = 0 output
and the pure-tumour output should be zero in expectation, and whatever it is measures how
much the donor assignment alone can imitate tumour tracking.

Reported per SE and fraction:
  naive    Spearman(mixture, pure tumour) across the 40 tumours
  partial  the same, with the f = 0 output of each tumour's own donor partialled out

Run from the project root: python3 code/02_simulation_and_web_validation/05_compare_22donor_vs_23donor_runs.py
"""
import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SEs = ["SE1", "SE2", "SE3", "SE4", "SE5", "SE7", "SE8", "SE9"]
pd.set_option("display.width", 220)


def load(path_dir, tag):
    x = pd.read_csv(os.path.join(path_dir, f"LSE_{tag}_results.tsv"), sep="\t", index_col=0)
    y = x[SEs].div(1 - x["Background"], axis=0)
    d = pd.read_csv(os.path.join(path_dir, f"design_{tag}.tsv"), sep="\t").set_index("sample")
    return y.join(d.drop(columns=[c for c in d.columns if c in SEs or c == "SE6"]))


def partial(a, b, z):
    """Spearman correlation of a and b with z partialled out (on ranks)."""
    ra, rb, rz = (rankdata(v) for v in (a, b, z))
    fa = ra - np.polyval(np.polyfit(rz, ra, 1), rz)
    fb = rb - np.polyval(np.polyfit(rz, rb, 1), rz)
    return float(stats.spearmanr(fa, fb).statistic)


runs = {"v1 (22 donors)": os.path.join(ROOT, "data", "v1_22donors"),
        "v2 (23 donors)": os.path.join(ROOT, "data")}
FR = [0.4, 0.2, 0.1, 0.05, 0.02, 0.01]
rows = []
for name, d in runs.items():
    C = load(d, "C")
    pure = C[C["tumour_frac"] == 1.0].set_index("tumour")[SEs]
    zero = C[C["tumour_frac"] == 0.0].set_index("tumour")[SEs]
    for f in FR:
        sub = C[(C["tumour_frac"] == f) & (C["background"] == "base")].set_index("tumour")
        idx = sub.index
        for s in SEs:
            rows.append({"run": name, "fraction": f, "SE": s,
                         "naive": stats.spearmanr(sub[s], pure.loc[idx, s]).statistic,
                         "partial": partial(sub[s].values, pure.loc[idx, s].values,
                                            zero.loc[idx, s].values)})
    for s in SEs:
        rows.append({"run": name, "fraction": 0.0, "SE": s,
                     "naive": stats.spearmanr(zero.loc[pure.index, s], pure[s]).statistic,
                     "partial": np.nan})
T = pd.DataFrame(rows)
T.to_csv(os.path.join(ROOT, "source_data", "run_comparison_C.csv"), index=False)

for stat in ("naive", "partial"):
    print(f"\n=== tracking of the pure tumour, {stat} (Spearman across 40 tumours) ===")
    p = T.pivot_table(index=["SE", "run"], columns="fraction", values=stat)
    print(p.round(2).to_string())

print("\n=== the f = 0 control: correlation of the donor-only output with the pure tumour ===")
z = T[T["fraction"] == 0].pivot(index="SE", columns="run", values="naive")
print(z.round(2).to_string())
print(f"\nacross SEs and runs, |rho| at f = 0: median {z.abs().stack().median():.2f}, "
      f"max {z.abs().stack().max():.2f}")

print("\n=== run-to-run difference at the cohort's fractions ===")
for stat in ("naive", "partial"):
    d = T[T["fraction"].isin([0.01, 0.02, 0.05])].pivot_table(
        index=["SE", "fraction"], columns="run", values=stat)
    d["diff"] = d.iloc[:, 1] - d.iloc[:, 0]
    print(f"\n{stat}: mean |difference| between runs {d['diff'].abs().mean():.3f}, "
          f"max {d['diff'].abs().max():.3f}")
    print(d.loc[["SE7", "SE8"]].round(2).to_string())

# A-side reproducibility
print("\n=== A side: same quantities in both runs (patient SD units) ===")
out = []
for name, d in runs.items():
    A = load(d, "A")
    ref = pd.read_csv(os.path.join(ROOT, "source_data", "paper_plasma_S26_S19.csv"))[SEs].std()
    a1 = A[A["set"] == "A1"]
    lo = a1[a1["lymph_share"] == 0.05][SEs].mean()
    hi = a1[a1["lymph_share"] == 0.50][SEs].mean()
    a2 = A[A["set"] == "A2"]
    b2 = a2[a2["spike"] == "none"].set_index("donor")[SEs]
    s20 = a2[(a2["spike"] == "lymph") & (a2["spike_frac"] == 0.20)]
    for s in SEs:
        out.append({"run": name, "SE": s,
                    "A1_rho": stats.spearmanr(a1[s], a1["lymph_share"]).statistic,
                    "A1_shift_SD": (hi[s] - lo[s]) / ref[s],
                    "A2_lymph20_SD": (s20[s].values - b2.loc[s20["donor"], s].values).mean() / ref[s]})
B = pd.DataFrame(out).pivot(index="SE", columns="run")
print(B.round(2).to_string())
print("\nwrote source_data/run_comparison_C.csv")
