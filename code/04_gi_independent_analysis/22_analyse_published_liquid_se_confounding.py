#!/usr/bin/env python
# Original: 230j_liquid_confound.py. Role: analyse published liquid se confounding.
"""Is the Liquid EcoTyper plasma signal a tumour-content readout?

Uses only the paper's supplementary tables:
  S19  ICI cohort clinical data (response DCB/NDB, OS, PFS)
  S21  EM-seq QC, including mean methylation over covered autosomal CpGs per sample.
       Melanoma DNA is globally hypomethylated, so in plasma this one number falls as
       tumour content rises: a model-free tumour-content proxy available for every sample.
  S26  liquid SE levels and targeted-panel ctDNA (mean SNV AF, %)
  S18  rank-normalised SE levels in paired tumour and plasma (cohort 2)

Questions:
  1  how tightly do liquid SE levels track ctDNA and plasma mean methylation?
  2  does a model-free tumour-content proxy predict ICI response / OS as well as the SEs?
  3  does tumour-plasma SE concordance survive conditioning on plasma tumour content?

Writes ~/GWAS/out/MCP/se/liquid_confound_*.tsv
"""
import os

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from scipy.stats import rankdata

X = os.path.expanduser("~/GWAS/data/SpatialEcoTyper/41586_2026_10452_MOESM3_ESM.xlsx")
SE = os.path.expanduser("~/GWAS/out/MCP/se")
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

print("\n=== 3. cohort 2: tumour-plasma concordance, raw and given plasma mean methylation ===")
rows18 = [r[1:] for r in wb["Table S18"].iter_rows(values_only=True)]
# Blocks 1-2 are rank-normalised pairs (Visium vs plasma, tumour EM-seq vs plasma);
# block 3 holds raw values for three compartments and is not a pairwise table.
all_heads = [k for k, r in enumerate(rows18) if r and r[0] == "Sample"]
heads = all_heads[:2]
c2 = s21[s21["Cohort"].astype(str).str.startswith("Cohort 2")
         & (s21["Condition"] == "Melanoma")]["meth"]
c3 = s21[s21["Cohort"].astype(str).str.contains("Cohort 3")]["meth"]
print(f"  plasma mean methylation: healthy {hc.median():.3f}, cohort 2 melanoma "
      f"{c2.median():.3f} (n={len(c2)}), cohort 3 {c3.median():.3f} (n={len(c3)}); "
      f"cohort 2 below the healthy minimum: {(c2 < hc.min()).sum()} of {len(c2)}")
out3 = []
blocks = {}
for j, h in enumerate(heads):
    label = str(rows18[h - 1][0] or rows18[h - 2][0])[:40]
    end = all_heads[j + 1] - 2 if j + 1 < len(all_heads) else len(rows18)
    block = [r for r in rows18[h + 1:end] if r and r[0] and str(r[0]).strip() not in ("", "Sample")]
    hdr = rows18[h]
    nse = (len([x for x in hdr if x]) - 1) // 2
    names = [x for x in hdr[1:1 + nse]]
    df = pd.DataFrame([[r[0]] + [num(x) for x in r[1:1 + 2 * nse]] for r in block])
    df.columns = ["id"] + [f"T_{s}" for s in names] + [f"P_{s}" for s in names]
    df = df.dropna(subset=[f"T_{names[0]}"])
    df["meth"] = df["id"].map(pl["meth"])
    blocks[j + 1] = (df, names)
    print(f"\n  block {j + 1}: {label}  (n={len(df)}, mean methylation for "
          f"{df['meth'].notna().sum()})")
    for s in names:
        T, P = df[f"T_{s}"], df[f"P_{s}"]
        r_raw = stats.spearmanr(T, P).statistic
        r_pm = stats.spearmanr(P, df["meth"], nan_policy="omit").statistic
        r_tm = stats.spearmanr(T, df["meth"], nan_policy="omit").statistic
        m = df["meth"].notna()
        rp = stats.spearmanr(resid(T[m], df["meth"][m]), resid(P[m], df["meth"][m])).statistic
        out3.append({"block": j + 1, "SE": s, "n": len(df), "rho_tumour_plasma": r_raw,
                     "rho_plasma_meth": r_pm, "rho_tumour_meth": r_tm,
                     "partial_given_meth": rp})
        print(f"    {s}: tumour-plasma {r_raw:+.2f}  plasma~meth {r_pm:+.2f}  "
              f"tumour~meth {r_tm:+.2f}  partial {rp:+.2f}")
t3 = pd.DataFrame(out3)
print("\n  medians by block:")
print(t3.groupby("block")[["rho_tumour_plasma", "partial_given_meth"]].median().round(3).to_string())
print("\n=== 4. how many dimensions does the plasma SE readout have? ===")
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

print("\n  paired cohort 2: concordance carried by one axis?")
for j, (df, names) in blocks.items():
    T = df[[f"T_{s}" for s in names]].astype(float)
    P = df[[f"P_{s}" for s in names]].astype(float)
    def axis(M):
        Mz = (M - M.mean()) / M.std()
        uu, ss, vv = np.linalg.svd(Mz.values, full_matrices=False)
        x = pd.Series(uu[:, 0] * ss[0], index=M.index)
        return x * np.sign(np.corrcoef(x, M.iloc[:, names.index("SE7")])[0, 1]), \
            ss[0] ** 2 / (ss ** 2).sum()
    tp, tv = axis(T)
    pp, pv = axis(P)
    r_axis = stats.spearmanr(tp, pp).statistic
    after = []
    for s in names:
        after.append(stats.spearmanr(resid(T[f"T_{s}"], tp), resid(P[f"P_{s}"], pp)).statistic)
    print(f"  block {j} (n={len(df)}): PC1 explains tumour {tv:.0%}, plasma {pv:.0%}; "
          f"tumour PC1 vs plasma PC1 rho {r_axis:+.2f}; per-SE concordance after removing "
          f"each compartment's PC1: median {np.median(after):+.2f} "
          f"({' '.join(f'{s}:{v:+.2f}' for s, v in zip(names, after))})")

t1.to_csv(os.path.join(SE, "liquid_confound_1_content.tsv"), sep="\t", index=False)
t2.to_csv(os.path.join(SE, "liquid_confound_2_outcome.tsv"), sep="\t", index=False)
t3.to_csv(os.path.join(SE, "liquid_confound_3_pairs.tsv"), sep="\t", index=False)
