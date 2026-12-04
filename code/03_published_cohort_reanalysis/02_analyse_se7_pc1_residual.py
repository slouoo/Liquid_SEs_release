#!/usr/bin/env python3
# Original: se7_residual.py. Role: analyse se7 pc1 residual.
"""Why does SE7 keep predictive power after the common axis is removed, when SE8 does not?

Three possibilities: the residual is still tumour content that PC1 failed to capture;
SE7 carries something beyond tumour content; or the difference is noise at n = 78.

Also repeats the residualization against a component built from the other seven ecotypes
only, since PC1 otherwise contains the ecotype being residualized.

Writes source_data/se7_residual.csv. Run from the project root.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import rankdata

SEs = ["SE1", "SE2", "SE3", "SE4", "SE5", "SE7", "SE8", "SE9"]
P = pd.read_csv(ROOT / "source_data/paper_plasma_S26_S19.csv")
P["dcb"] = (P["Response"] == "DCB").astype(float).where(P["Response"].isin(["DCB", "NDB"]))
rng = np.random.default_rng(11)


def resid(y, *xs):
    m = y.notna()
    for x in xs:
        m &= x.notna()
    out = pd.Series(np.nan, index=y.index)
    A = np.column_stack([np.ones(m.sum())] + [rankdata(x[m]) for x in xs])
    ry = rankdata(y[m])
    b, *_ = np.linalg.lstsq(A, ry, rcond=None)
    out[m] = ry - A @ b
    return out


def auc(score, y):
    m = score.notna() & y.notna()
    s, yy = score[m].values, y[m].values
    if yy.sum() in (0, len(yy)):
        return np.nan, 0
    return (stats.mannwhitneyu(s[yy == 1], s[yy == 0]).statistic
            / (yy.sum() * (len(yy) - yy.sum()))), int(m.sum())


def auc_ci(score, y, n=4000):
    m = score.notna() & y.notna()
    s, yy = score[m].values, y[m].values
    out = []
    for _ in range(n):
        i = rng.integers(0, len(s), len(s))
        if 0 < yy[i].sum() < len(i):
            out.append(stats.mannwhitneyu(s[i][yy[i] == 1], s[i][yy[i] == 0]).statistic
                       / (yy[i].sum() * (len(i) - yy[i].sum())))
    return np.percentile(out, [2.5, 97.5])


print("=== AUC for durable benefit, with 95% bootstrap CI ===")
tests = {
    "SE7": P["SE7"], "SE8": P["SE8"],
    "SE7 | PC1": resid(P["SE7"], P["PC1"]), "SE8 | PC1": resid(P["SE8"], P["PC1"]),
    "PC1": P["PC1"], "-ctDNA": -P["ct"],
}
for k, v in tests.items():
    a, n = auc(v, P["dcb"])
    lo, hi = auc_ci(v, P["dcb"])
    print("  %-12s AUC %.2f  [%.2f, %.2f]  n = %d" % (k, a, lo, hi, n))

print("\n=== is the SE7 residual still tumour content? ===")
for k, v in (("SE7", P["SE7"]), ("SE7 | PC1", tests["SE7 | PC1"]),
             ("SE8", P["SE8"]), ("SE8 | PC1", tests["SE8 | PC1"])):
    m = v.notna() & P["ct"].notna()
    r = stats.spearmanr(v[m], P["ct"][m])
    print("  %-12s vs ctDNA  rho %+.3f  p %.2g  (n = %d)" % (k, r.statistic, r.pvalue, m.sum()))

print("\n=== removing ctDNA itself, in the 60 patients who have it ===")
sub = P[P["ct"].notna()]
for k, v in (("SE7", sub["SE7"]), ("SE7 | ctDNA", resid(sub["SE7"], sub["ct"])),
             ("SE7 | ctDNA + PC1", resid(sub["SE7"], sub["ct"], sub["PC1"])),
             ("SE8", sub["SE8"]), ("SE8 | ctDNA", resid(sub["SE8"], sub["ct"]))):
    a, n = auc(v, sub["dcb"])
    lo, hi = auc_ci(v, sub["dcb"])
    print("  %-18s AUC %.2f  [%.2f, %.2f]  n = %d" % (k, a, lo, hi, n))

print("\n=== how much of each SE is the common axis? ===")
for s in SEs:
    r = stats.spearmanr(P[s], P["PC1"]).statistic
    print("  %-4s rho with PC1 %+.2f, so %2.0f%% of its rank variance" % (s, r, 100 * r ** 2))

print("\n=== the same against a component built from the other seven ecotypes ===")
rows = []


def pc1_of(cols):
    L = P[cols].dropna()
    Z = (L - L.mean()) / L.std()
    u, s, vt = np.linalg.svd(Z.values, full_matrices=False)
    x = pd.Series(u[:, 0] * s[0], index=L.index)
    ref = (-P.loc[L.index, "ct"]).fillna(0)
    return x * np.sign(np.corrcoef(x, ref)[0, 1])


for t in ("SE7", "SE8"):
    p_oth = pc1_of([s for s in SEs if s != t])
    r = resid(P[t], p_oth)
    a, n = auc(r, P["dcb"])
    m = r.notna() & P["ct"].notna()
    rr = stats.spearmanr(r[m], P["ct"][m])
    mp = p_oth.notna() & P["ct"].notna()
    print("  %s | PC1(other seven): AUC %.2f (n = %d); residual vs ctDNA rho %+.2f "
          "(P = %.1g); that component vs ctDNA rho %+.2f"
          % (t, a, n, rr.statistic, rr.pvalue,
             stats.spearmanr(p_oth[mp], P["ct"][mp]).statistic))
    rows.append({"SE": t, "auc_resid_pc1_others": a, "resid_vs_ctDNA_rho": rr.statistic,
                 "resid_vs_ctDNA_p": rr.pvalue})
pd.DataFrame(rows).to_csv(ROOT / "source_data/se7_residual.csv", index=False)

print("\n=== difference between the two residual AUCs, bootstrapped ===")
m = P["dcb"].notna()
d = []
r7, r8, y = tests["SE7 | PC1"][m].values, tests["SE8 | PC1"][m].values, P["dcb"][m].values
for _ in range(4000):
    i = rng.integers(0, len(y), len(y))
    if 0 < y[i].sum() < len(i):
        n1, n0 = y[i].sum(), len(i) - y[i].sum()
        a7 = stats.mannwhitneyu(r7[i][y[i] == 1], r7[i][y[i] == 0]).statistic / (n1 * n0)
        a8 = stats.mannwhitneyu(r8[i][y[i] == 1], r8[i][y[i] == 0]).statistic / (n1 * n0)
        d.append(a7 - a8)
print("  AUC(SE7|PC1) - AUC(SE8|PC1) = %.2f, 95%% CI [%.2f, %.2f]"
      % (np.mean(d), *np.percentile(d, [2.5, 97.5])))
