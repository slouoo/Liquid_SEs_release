#!/usr/bin/env python
"""Is the Liquid EcoTyper plasma signal a tumour-content readout?

Uses only the paper's supplementary tables:
  S19  ICI cohort clinical data (response DCB/NDB, OS, PFS)
  S21  EM-seq QC, including mean methylation over covered autosomal CpGs per sample.
       Melanoma DNA is globally hypomethylated, so in plasma this one number falls as
       tumour content rises: a model-free tumour-content proxy available for every sample.
  S26  liquid SE levels and targeted-panel ctDNA (mean SNV AF, %)

Questions:
  1  how tightly do liquid SE levels track ctDNA and plasma mean methylation?
  2  does a model-free tumour-content proxy predict ICI response / OS as well as the SEs?
  3  how much of the published plasma SE variation and ICI prediction does PC1 carry?

Writes results/gi/se/liquid_confound_*.tsv
"""
import os

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from scipy.stats import rankdata

X = os.environ.get("LIQUID_SE_TABLES", "data/41586_2026_10452_MOESM3_ESM.xlsx")
SE = os.environ.get("GI_SE_DIR", "results/gi/se")
os.makedirs(SE, exist_ok=True)
wb = openpyxl.load_workbook(X, read_only=True)


def table(name, first):
    rows = [r[1:] for r in wb[name].iter_rows(values_only=True)]
    i = next(k for k, r in enumerate(rows) if r and r[0] is not None and str(r[0]).strip() == first)
    df = pd.DataFrame(rows[i + 1:], columns=rows[i]).dropna(how="all")
    return df.loc[:, [c for c in df.columns if c is not None]]


def num(s):
    return pd.to_numeric(s, errors="coerce")


s19 = table("Table S19", "Patient (pre-ICI plasma sample)").rename(
    columns={"Patient (pre-ICI plasma sample)": "id"})
s21 = table("Table S21", "Cohort")
s26 = table("Table S26", "Sample ID").rename(columns={"Sample ID": "id"})
wb.close()
s21 = s21[s21["Sample type"] == "Plasma"].copy()
s21["meth"] = num(s21["Average methylationc"])
s21["conc"] = num(s21["cfDNA concentration (ng/mL)"])
pl = s21.groupby("Patient")[["meth", "conc"]].mean()

d = s26.merge(s19[["id", "Response", "OS (months)", "Death"]], on="id", how="left")
d = d.merge(pl, left_on="id", right_index=True, how="left")
d["ct"] = num(d["ctDNA (%)"])
SEs = [c for c in d.columns if str(c).startswith("SE")]
for c in SEs + ["OS (months)", "Death"]:
    d[c] = num(d[c])
d["dcb"] = (d["Response"] == "DCB").astype(float).where(d["Response"].isin(["DCB", "NDB"]))
d.to_csv(os.path.join(SE, "liquid_confound_table.tsv"), sep="\t", index=False)
print(f"{len(d)} plasma samples; mean methylation for {d['meth'].notna().sum()}, ctDNA for "
      f"{d['ct'].notna().sum()}, response for {d['dcb'].notna().sum()}")
hc = s21[s21["Condition"] == "Healthy control"]["meth"]
print(f"plasma mean methylation: healthy {hc.median():.3f} (range {hc.min():.3f}-{hc.max():.3f}), "
      f"melanoma {d['meth'].median():.3f} (range {d['meth'].min():.3f}-{d['meth'].max():.3f})")


def sp(a, b):
    m = a.notna() & b.notna()
    r = stats.spearmanr(a[m], b[m])
    return r.statistic, r.pvalue, int(m.sum())


print("\n=== 1. tumour content: ctDNA vs plasma mean methylation ===")
r, p, n = sp(d["ct"], d["meth"])
print(f"  ctDNA vs mean methylation: rho {r:+.3f} (p={p:.2g}, n={n})")
rows = []
for c in SEs:
    a = sp(d[c], d["ct"]); b = sp(d[c], d["meth"])
    rows.append({"SE": c, "rho_ctDNA": a[0], "n_ct": a[2], "rho_meth": b[0], "p_meth": b[1],
                 "n_meth": b[2]})
t1 = pd.DataFrame(rows)
print(t1.to_string(index=False, float_format=lambda v: f"{v:+.3f}" if abs(v) < 1 else f"{v:.2g}"))


def auc(score, y):
    m = score.notna() & y.notna()
    s, yy = score[m].values, y[m].values
    if yy.sum() == 0 or yy.sum() == len(yy):
        return np.nan, int(m.sum())
    u = stats.mannwhitneyu(s[yy == 1], s[yy == 0]).statistic
    return u / (yy.sum() * (len(yy) - yy.sum())), int(m.sum())


def cindex(score, time, event):
    """Harrell's C: higher score = longer survival."""
    m = score.notna() & time.notna() & event.notna()
    s, t, e = score[m].values, time[m].values, event[m].values
    num_, den = 0.0, 0.0
    for i in range(len(t)):
        if not e[i]:
            continue
        later = t > t[i]
        den += later.sum()
        num_ += (s[later] > s[i]).sum() + 0.5 * (s[later] == s[i]).sum()
    return num_ / den if den else np.nan, int(m.sum())


def resid(y, x):
    m = y.notna() & x.notna()
    out = pd.Series(np.nan, index=y.index)
    ry, rx = rankdata(y[m]), rankdata(x[m])
    out[m] = ry - np.polyval(np.polyfit(rx, ry, 1), rx)
    return out


print("\n=== 2. ICI response (AUC for DCB) and OS (Harrell C), higher score = better ===")
cands = {"SE7": d["SE7"], "SE8": d["SE8"], "-SE4": -d["SE4"],
         "-ctDNA": -d["ct"], "mean methylation": d["meth"], "-cfDNA conc": -d["conc"],
         "SE7 | mean methylation": resid(d["SE7"], d["meth"]),
         "mean methylation | SE7": resid(d["meth"], d["SE7"]),
         "SE8 | mean methylation": resid(d["SE8"], d["meth"]),
         "-SE4 | mean methylation": resid(-d["SE4"], d["meth"])}
rows = []
for k, v in cands.items():
    a, na = auc(v, d["dcb"])
    c, nc = cindex(v, d["OS (months)"], d["Death"])
    rows.append({"score": k, "AUC_DCB": a, "n_resp": na, "C_OS": c, "n_os": nc})
t2 = pd.DataFrame(rows)
print(t2.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
sub = d[d["ct"].notna()]
print("\n  same, restricted to the 60 with ctDNA:")
for k in ("SE7", "-ctDNA", "mean methylation"):
    v = cands[k].loc[sub.index]
    a, na = auc(v, sub["dcb"]); c, nc = cindex(v, sub["OS (months)"], sub["Death"])
    print(f"    {k:18s} AUC {a:.3f} (n={na})  C {c:.3f} (n={nc})")

print("\n=== 3. how many dimensions does the plasma SE readout have? ===")
L = d[SEs].dropna()
Lz = (L - L.mean()) / L.std()
u, sv, vt = np.linalg.svd(Lz.values, full_matrices=False)
ve = sv ** 2 / (sv ** 2).sum()
pc1 = pd.Series(u[:, 0] * sv[0], index=L.index)
if np.corrcoef(pc1, L["SE7"])[0, 1] < 0:
    pc1, vt[0] = -pc1, -vt[0]
print(f"  liquid SEs (n={len(L)}): variance explained by PC1-3 "
      f"{', '.join(f'{v:.0%}' for v in ve[:3])}")
print("  PC1 loadings: " + "  ".join(f"{s} {w:+.2f}" for s, w in zip(SEs, vt[0])))
dd = d.loc[L.index]
for k, v in (("ctDNA", dd["ct"]), ("mean methylation", dd["meth"])):
    r, p, n = sp(pc1, v)
    print(f"  PC1 vs {k}: rho {r:+.3f} (p={p:.2g}, n={n})")
a, na = auc(pc1, dd["dcb"]); c, nc = cindex(pc1, dd["OS (months)"], dd["Death"])
print(f"  PC1 alone: AUC for DCB {a:.3f} (n={na}), C for OS {c:.3f}")
for s in ("SE7", "SE8"):
    a, _ = auc(resid(dd[s], pc1), dd["dcb"])
    print(f"  {s} after removing PC1: AUC {a:.3f}")

t1.to_csv(os.path.join(SE, "liquid_confound_1_content.tsv"), sep="\t", index=False)
t2.to_csv(os.path.join(SE, "liquid_confound_2_outcome.tsv"), sep="\t", index=False)
