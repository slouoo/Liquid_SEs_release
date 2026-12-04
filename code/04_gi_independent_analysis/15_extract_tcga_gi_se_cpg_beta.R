#!/usr/bin/env Rscript
# Original: 230d_se_extract_beta.R. Role: extract tcga gi se cpg beta.
# Pull the CpGs the SE folds selected out of each cohort's beta matrix, tumours only
# (SE version of 200d_extract_beta.R; four cohorts).
# Usage: 15_extract_tcga_gi_se_cpg_beta.R [cpgs.txt] [out.tsv.gz]
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
KB <- path.expand("~/KnowledgeBase")
TC <- path.expand("~/GWAS/out/MCP/tcga")
SE <- path.expand("~/GWAS/out/MCP/se")
WANT <- if (length(args) >= 1) args[1] else file.path(SE, "loco", "cpgs.txt")
OUTF <- if (length(args) >= 2) args[2] else file.path(SE, "beta_selected.tsv.gz")
COHORTS <- c("COADREAD", "ESCA", "STAD", "PAAD")
want <- readLines(WANT)
cat(length(want), "CpGs wanted\n")
load(file.path(KB, "Firehose_Methylation/TCGA_450K_sampleT.RData"))
es <- as.data.frame(fread(file.path(TC, "expr_samples.tsv")))
out <- list()
for (g in COHORTS) {
  st <- TCGA_450K_sampleT[[g]]
  st$meth_id <- rownames(st); st$key <- paste(st$PID, st$TypeID, sep = "|")
  st <- st[st$TypeID == "TP" & !duplicated(st$key), ]
  e <- es[es$cohort == g & es$TypeID == "TP", ]
  e$key <- paste(e$PID, e$TypeID, sep = "|")
  common <- intersect(e$key, st$key)
  st <- st[match(common, st$key), ]; e <- e[match(common, e$key), ]
  env <- new.env(); load(file.path(KB, "Firehose_Methylation/raw_RData",
                                   paste0(g, ".RData")), envir = env)
  M <- get(ls(env)[1], envir = env)[, st$meth_id, drop = FALSE]
  M <- M[intersect(want, rownames(M)), , drop = FALSE]
  colnames(M) <- e$sample_id
  out[[g]] <- M
  cat(sprintf("%-9s %d CpGs x %d tumours\n", g, nrow(M), ncol(M)))
  rm(env, M); gc(FALSE)
}
common_cpg <- Reduce(intersect, lapply(out, rownames))
B <- do.call(cbind, lapply(out, function(m) m[common_cpg, , drop = FALSE]))
cat("combined:", nrow(B), "CpGs x", ncol(B), "tumours\n")
fwrite(data.table(CpG = rownames(B), as.data.frame(B)), OUTF, sep = "\t", compress = "gzip")
cat("done\n")
