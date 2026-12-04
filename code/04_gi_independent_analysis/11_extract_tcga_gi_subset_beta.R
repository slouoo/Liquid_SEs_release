#!/usr/bin/env Rscript
# Original: 220b_tcga_subset_beta.R. Role: extract tcga gi subset beta.
# Extract the leukocyte-subset marker probes from the TCGA GI cohorts.
suppressPackageStartupMessages(library(data.table))
KB <- path.expand("~/KnowledgeBase")
TC <- path.expand("~/GWAS/out/MCP/tcga")
CM <- path.expand("~/GWAS/out/MCP/comp")
COHORTS <- c("COADREAD", "ESCA", "STAD", "LIHC", "PAAD")

want <- unique(fread(file.path(CM, "subset_markers.tsv"))$probe)
cat(length(want), "subset marker probes wanted\n")
load(file.path(KB, "Firehose_Methylation/TCGA_450K_sampleT.RData"))
es <- as.data.frame(fread(file.path(TC, "expr_samples.tsv")))
have <- fread(file.path(TC, "module_levels.tsv"))[[1]]

out <- list()
for (g in COHORTS) {
  st <- TCGA_450K_sampleT[[g]]; st$meth_id <- rownames(st)
  st$key <- paste(st$PID, st$TypeID, sep = "|")
  st <- st[st$TypeID == "TP" & !duplicated(st$key), ]
  e <- es[es$cohort == g & es$TypeID == "TP" & es$sample_id %in% have, ]
  e$key <- paste(e$PID, e$TypeID, sep = "|")
  common <- intersect(e$key, st$key)
  e <- e[match(common, e$key), ]; st <- st[match(common, st$key), ]
  env <- new.env(); load(file.path(KB, "Firehose_Methylation/raw_RData",
                                   paste0(g, ".RData")), envir = env)
  M <- get(ls(env)[1], envir = env)
  M <- M[intersect(want, rownames(M)), st$meth_id, drop = FALSE]
  colnames(M) <- e$sample_id
  out[[g]] <- M
  cat(sprintf("%-9s %d probes x %d tumours\n", g, nrow(M), ncol(M)))
  rm(env, M); gc(FALSE)
}
common_p <- Reduce(intersect, lapply(out, rownames))
B <- do.call(cbind, lapply(out, function(m) m[common_p, , drop = FALSE]))
cat("combined:", nrow(B), "probes x", ncol(B), "tumours\n")
fwrite(data.table(probe = rownames(B), as.data.frame(round(B, 4))),
       file.path(CM, "tcga_subset_beta.tsv.gz"), sep = "\t", compress = "gzip")
cat("done\n")
