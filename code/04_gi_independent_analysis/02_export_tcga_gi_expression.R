#!/usr/bin/env Rscript
# Original: 199a_tcga_export_expr.R. Role: export tcga gi expression.
# Export the GI Firehose expression cohorts so the Python side can work on them.
#
# The exchange format is a gzipped TSV rather than parquet: the R arrow build on this
# machine cannot write it (its C++ library is broken), the same reason 146a_ does its
# aggregation in Python.
#
# COADREAD is exported and COAD/READ are not, so a patient cannot enter twice.
suppressPackageStartupMessages(library(data.table))
KB  <- path.expand("~/KnowledgeBase")
OUT <- path.expand("~/GWAS/out/MCP/tcga")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
COHORTS <- c("COADREAD", "ESCA", "STAD", "LIHC", "PAAD")

load(file.path(KB, "Firehose_Expression/Firehose_Expression.RData"))
load(file.path(KB, "Firehose_Expression/Firehose_SampleSheet.RData"))

meta <- list()
for (g in COHORTS) {
  x <- Firehose_Expression[[g]]
  s <- Firehose_SampleSheet[[g]]
  stopifnot(!is.null(x), !is.null(s))
  keep <- intersect(colnames(x), rownames(s))
  x <- x[, keep, drop = FALSE]
  s <- s[keep, , drop = FALSE]
  f <- file.path(OUT, sprintf("expr_%s.tsv.gz", g))
  fwrite(data.table(gene = rownames(x), as.data.frame(x)), f, sep = "\t",
         compress = "gzip")
  s$sample_id <- rownames(s)
  s$cohort <- g
  meta[[g]] <- s
  cat(sprintf("%-9s %5d genes x %4d samples  (%s)\n", g, nrow(x), ncol(x),
              paste(sprintf("%s=%d", names(table(s$TypeID)), table(s$TypeID)),
                    collapse = " ")))
  rm(x); gc(FALSE)
}
m <- do.call(rbind, meta)
fwrite(m, file.path(OUT, "expr_samples.tsv"), sep = "\t")
cat("\nwrote", OUT, "\n")
