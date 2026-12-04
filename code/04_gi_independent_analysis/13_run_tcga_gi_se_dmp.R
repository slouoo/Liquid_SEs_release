#!/usr/bin/env Rscript
# Original: 230b_se_dmp.R. Role: run tcga gi se dmp.
# Per-CpG differential methylation between high and low SE-abundance tumours, by cohort.
#
# Same protocol as 200a_tcga_dmp.R (Liquid EcoTyper: >75th vs <25th percentile within a
# cohort, Welch t instead of Wilcoxon for speed), with the target switched from module
# usage to SE abundance (12_extract_tcga_gi_se_levels.py). LIHC is absent from the SE table.
#
# Usage: 13_run_tcga_gi_se_dmp.R [levels.tsv] [out_dir]
# Writes <out_dir>/<cohort>.tsv.gz  (CpG x SE: delta and z)
suppressPackageStartupMessages({library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
KB  <- path.expand("~/KnowledgeBase")
TC  <- path.expand("~/GWAS/out/MCP/tcga")
SE  <- path.expand("~/GWAS/out/MCP/se")
LEV <- if (length(args) >= 1) args[1] else file.path(SE, "se_levels.tsv")
OUT <- if (length(args) >= 2) args[2] else file.path(SE, "dmp")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
COHORTS <- c("COADREAD", "ESCA", "STAD", "PAAD")
MIN_PER_GROUP <- 15

lev <- as.data.frame(fread(LEV), stringsAsFactors = FALSE)
rownames(lev) <- lev[[1]]; lev[[1]] <- NULL
es <- as.data.frame(fread(file.path(TC, "expr_samples.tsv")))
rownames(es) <- es$sample_id
load(file.path(KB, "Firehose_Methylation/TCGA_450K_sampleT.RData"))

for (g in COHORTS) {
  st <- TCGA_450K_sampleT[[g]]
  st$meth_id <- rownames(st)
  st$key <- paste(st$PID, st$TypeID, sep = "|")
  e <- es[es$cohort == g, ]
  e$key <- paste(e$PID, e$TypeID, sep = "|")
  e <- e[e$sample_id %in% rownames(lev) & e$TypeID == "TP", ]
  st <- st[st$TypeID == "TP" & !duplicated(st$key), ]
  common <- intersect(e$key, st$key)
  e <- e[match(common, e$key), ]; st <- st[match(common, st$key), ]
  cat(sprintf("\n%-9s %d tumours with SE abundance and 450K\n", g, length(common)))
  if (length(common) < 4 * MIN_PER_GROUP) { cat("  too few, skipped\n"); next }

  env <- new.env(); load(file.path(KB, "Firehose_Methylation/raw_RData",
                                   paste0(g, ".RData")), envir = env)
  M <- get(ls(env)[1], envir = env)
  M <- M[, st$meth_id, drop = FALSE]
  keep <- rowMeans(is.na(M)) < 0.2
  M <- M[keep, , drop = FALSE]
  cat(sprintf("  %d CpGs measured in >=80%% of them\n", nrow(M)))
  rm(env); gc(FALSE)

  L <- lev[e$sample_id, , drop = FALSE]
  res <- data.table(CpG = rownames(M))
  for (cm in colnames(L)) {
    v <- L[[cm]]
    q <- quantile(v, c(0.25, 0.75), na.rm = TRUE)
    hi <- which(v >= q[2]); lo <- which(v <= q[1])
    if (length(hi) < MIN_PER_GROUP || length(lo) < MIN_PER_GROUP) next
    A <- M[, hi, drop = FALSE]; B <- M[, lo, drop = FALSE]
    nA <- rowSums(!is.na(A)); nB <- rowSums(!is.na(B))
    mA <- rowMeans(A, na.rm = TRUE); mB <- rowMeans(B, na.rm = TRUE)
    vA <- rowSums((A - mA)^2, na.rm = TRUE) / pmax(nA - 1, 1)
    vB <- rowSums((B - mB)^2, na.rm = TRUE) / pmax(nB - 1, 1)
    se <- sqrt(vA / pmax(nA, 1) + vB / pmax(nB, 1))
    tstat <- (mA - mB) / se
    df <- (vA / nA + vB / nB)^2 /
          ((vA / nA)^2 / pmax(nA - 1, 1) + (vB / nB)^2 / pmax(nB - 1, 1))
    p <- 2 * pt(-abs(tstat), df = pmax(df, 1))
    z <- sign(tstat) * qnorm(pmax(p / 2, 1e-300), lower.tail = FALSE)
    res[[paste0(cm, "__d")]] <- round(mA - mB, 5)
    res[[paste0(cm, "__z")]] <- round(z, 4)
  }
  fwrite(res, file.path(OUT, paste0(g, ".tsv.gz")), sep = "\t", compress = "gzip")
  cat(sprintf("  wrote %s, %d targets\n", paste0(g, ".tsv.gz"), (ncol(res) - 1) / 2))
  rm(M, res); gc(FALSE)
}
cat("\ndone\n")
