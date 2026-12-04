#!/usr/bin/env Rscript
# Original: 203b_tcga_region_beta.R. Role: extract tcga gi panel region beta.
# Average each cohort's 450K betas into the gitBS panel regions.
#
# Regions carrying a single probe are dropped: one probe is not a region's methylation and
# the plasma side measures every CpG in the region, so a single-probe region would compare
# two different quantities.
suppressPackageStartupMessages(library(data.table))
KB <- path.expand("~/KnowledgeBase")
TC <- path.expand("~/GWAS/out/MCP/tcga")
COHORTS <- c("COADREAD", "ESCA", "STAD", "LIHC", "PAAD")
MIN_PROBES <- 2

map <- fread(file.path(TC, "probe_to_region.tsv"))
cnt <- map[, .N, by = region]
keep_reg <- sort(cnt[N >= MIN_PROBES, region])
map <- map[region %in% keep_reg]
cat(sprintf("%d regions with >=%d probes, %d probes\n", length(keep_reg), MIN_PROBES,
            nrow(map)))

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
  p <- intersect(map$probe, rownames(M))
  mm <- map[match(p, probe)]
  X <- M[p, , drop = FALSE]
  X[is.na(X)] <- NA_real_
  s <- rowsum(X, group = mm$region, na.rm = TRUE)
  n <- rowsum(matrix(as.numeric(!is.na(X)), nrow = nrow(X)), group = mm$region)
  R <- s / n
  R[!is.finite(R)] <- NA_real_
  colnames(R) <- e$sample_id
  out[[g]] <- R
  cat(sprintf("%-9s %d regions x %d tumours\n", g, nrow(R), ncol(R)))
  rm(env, M, X, s, n, R); gc(FALSE)
}
common_reg <- Reduce(intersect, lapply(out, rownames))
B <- do.call(cbind, lapply(out, function(m) m[common_reg, , drop = FALSE]))
cat("combined:", nrow(B), "regions x", ncol(B), "tumours\n")
fwrite(data.table(region = rownames(B), as.data.frame(round(B, 5))),
       file.path(TC, "tcga_region_beta.tsv.gz"), sep = "\t", compress = "gzip")
cat("done\n")
