#!/usr/bin/env python3
"""Analyse the depth and multi-donor dilution run (set D).

For every ecotype, depth and fraction, correlate the 40 mixture readings with
the noise-free pure-tumour readings from set C. naive_one_donor_mean averages
the correlations from 40 seeded draws of one donor per tumour. naive_3donor_mean
correlates the three-donor average with the pure tumour. The partial correlation
also adjusts for the matched three-donor tumour-free baseline at that depth.

Run from the project root once data/LSE_D_results.tsv is in place:
    python3 code/02_simulation_and_web_validation/04_analyse_depth_outputs_D.py
"""
import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D, SD = os.path.join(ROOT, "data"), os.path.join(ROOT, "source_data")
SEs = ["SE1", "SE2", "SE3", "SE4", "SE5", "SE7", "SE8", "SE9"]
pd.set_option("display.width", 220)

x = pd.read_csv(os.path.join(D, "LSE_D_results.tsv"), sep="\t", index_col=0)
Y = x[SEs].div(1 - x["Background"], axis=0)
g = pd.read_csv(os.path.join(D, "design_D.tsv"), sep="\t").set_index("sample")
if not Y.index.sort_values().equals(g.index.sort_values()):
    raise ValueError("Design and result sample IDs do not match")
# The seeded draws use the donor-assignment order recorded in the design.
Y = g.join(Y, validate="one_to_one")

# the noise-free reading of each undiluted tumour comes from set C (f = 1)
c = pd.read_csv(os.path.join(D, "LSE_C_results.tsv"), sep="\t", index_col=0)
cY = c[SEs].div(1 - c["Background"], axis=0)
cg = pd.read_csv(os.path.join(D, "design_C.tsv"), sep="\t").set_index("sample")
pure = cY.join(cg[["tumour", "tumour_frac"]]).query("tumour_frac == 1").set_index("tumour")[SEs]

base = Y[Y["set"] == "baseline"]
mix = Y[Y["set"] == "mix"]


def partial_sp(a, b, z):
    ra, rb, rz = (rankdata(np.asarray(v)) for v in (a, b, z))
    fa = ra - np.polyval(np.polyfit(rz, ra, 1), rz)
    fb = rb - np.polyval(np.polyfit(rz, rb, 1), rz)
    return float(stats.spearmanr(fa, fb).statistic)


rows = []
for depth in sorted(mix["depth"].unique()):
    bd = base[base["depth"] == depth].set_index("donor", verify_integrity=True).sort_index()[SEs]
    for f in sorted(mix["tumour_frac"].unique(), reverse=True):
        sub = mix[(mix["depth"] == depth) & (mix["tumour_frac"] == f)]
        by_tumour = sub.groupby("tumour", sort=True)
        avg = by_tumour[SEs].mean()
        # the matching tumour-free baseline, averaged over the same three donors
        bl = pd.DataFrame({t: bd.loc[d["donor"].tolist()].mean()
                           for t, d in by_tumour}).T[SEs]
        idx = avg.index
        bl = bl.loc[idx]
        # "one donor per tumour", the design of set C: draw one of the three donors for
        # each tumour, correlate across all 40, and repeat so the draw itself is averaged
        rng = np.random.default_rng(7)
        picks = []
        for _ in range(40):
            draw = pd.concat([donors.sample(n=1, random_state=int(rng.integers(1_000_000)))
                              for _, donors in by_tumour])
            draw = draw.sort_values(["tumour", "donor"]).set_index("tumour", verify_integrity=True)
            picks.append(draw)
        for s in SEs:
            one = [stats.spearmanr(draw[s], pure.loc[draw.index, s]).statistic for draw in picks]
            rows.append({
                "depth": depth, "fraction": f, "SE": s,
                "naive_3donor_mean": stats.spearmanr(avg[s], pure.loc[idx, s]).statistic,
                "naive_one_donor_mean": float(np.mean(one)),
                "naive_one_donor_sd": float(np.std(one)),
                "partial": partial_sp(avg[s].values, pure.loc[idx, s].values, bl[s].values),
            })
R = pd.DataFrame(rows)
R.to_csv(os.path.join(SD, "D_depth_tracking.csv"), index=False)

for stat, label in (("naive_one_donor_mean", "one donor per tumour (the design of set C)"),
                    ("naive_3donor_mean", "averaged over 3 donors"),
                    ("partial", "donor baseline partialled out")):
    print(f"\n=== {label}: Spearman with the undiluted tumour, across 40 tumours ===")
    print(R.pivot_table(index="SE", columns=["fraction", "depth"], values=stat).round(2).to_string())

print("\n=== SE7 and SE8, the two predictive ecotypes ===")
t = R[R["SE"].isin(["SE7", "SE8"])].set_index(["SE", "fraction", "depth"]).sort_index()
print(t[["naive_one_donor_mean", "naive_one_donor_sd", "naive_3donor_mean",
         "partial"]].round(2).to_string())

# the control: correlation among baselines alone should be zero
print("\n=== control: baselines only, correlated with an arbitrary tumour ordering ===")
for depth in sorted(base["depth"].unique()):
    bd = base[base["depth"] == depth].set_index("donor", verify_integrity=True).sort_index()[SEs]
    r = [abs(stats.spearmanr(bd[s], np.arange(len(bd))).statistic) for s in SEs]
    print(f"  depth {depth or 'none':>4}: median |rho| {np.median(r):.2f}, max {max(r):.2f} "
          f"(n = {len(bd)} donors)")

print("\n=== Median paired loss in Spearman rho (earlier minus later, 0 = no noise) ===")
for stat in ("naive_one_donor_mean", "naive_3donor_mean"):
    tracking = R.pivot(index=["SE", "fraction"], columns="depth", values=stat)
    for label, subset in (("all fractions", tracking), ("2% only", tracking.xs(0.02, level="fraction"))):
        print(f"{stat}, {label} ({len(subset)} SE × fraction pairs)")
        for before, after, transition in ((0, 30, "0→30×"), (0, 10, "0→10×"), (30, 10, "30×→10×")):
            loss = (subset[before] - subset[after]).median()
            print(f"  {transition}: {float(loss)!r}")
print("\nwrote", os.path.join(SD, "D_depth_tracking.csv"))
