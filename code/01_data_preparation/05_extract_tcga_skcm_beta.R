#!/usr/bin/env Rscript
# Original: 03a_tcga_skcm.R. Role: extract tcga skcm beta.
# TCGA melanoma (SKCM) 450K betas at the 38,431 Liquid EcoTyper CpGs, for the tumours the
# paper itself deconvolved (Supplementary Table 13 gives their SE1-SE9 abundances).
#
# These are the tumour side of the dilution inputs (analysis C). The paper trained
# Liquid EcoTyper on the same cohort (TCGA SKCM, 461 tumours, 346 train / 115 test), so
# using it here keeps the tumour compartment inside the model's training distribution.
#
# Writes to results/03_tcga_skcm/ under the project root.
#   skcm_model_beta.tsv.gz   probe x tumour (15-char barcode), NA kept
#   skcm_samples.tsv         barcode, purity (InfiniumPurify), SE1-SE9 (S13), NA fraction
suppressPackageStartupMessages(library(data.table))
ROOT <- path.expand(Sys.getenv("LIQUID_SES_ROOT", "~/Liquid_SEs"))
KB   <- path.expand(Sys.getenv("LIQUID_SES_FIREHOSE_METHYLATION_DIR",
                               file.path(ROOT, "data", "Firehose", "Firehose_Methylation")))
OUT  <- file.path(ROOT, "results", "03_tcga_skcm")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

feat <- fread(file.path(ROOT, "results", "02_model_features", "model_cpgs.tsv"))
load(file.path(KB, "TCGA_450K_sampleT.RData"))
st <- TCGA_450K_sampleT[["SKCM"]]
st$meth_id <- rownames(st)
st$key <- paste(st$PID, st$Sample, sep = "-")          # e.g. TCGA-D3-A3BZ-06
st <- st[st$TypeID %in% c("TP", "TM") & !duplicated(st$key), ]

env <- new.env(); load(file.path(KB, "raw_RData", "SKCM.RData"), envir = env)
M <- get(ls(env)[1], envir = env)
M <- M[intersect(feat$probe, rownames(M)), st$meth_id, drop = FALSE]
colnames(M) <- st$key
cat(sprintf("%d of %d model CpGs on the array; %d tumours (TP %d, TM %d)\n",
            nrow(M), nrow(feat), ncol(M), sum(st$TypeID == "TP"), sum(st$TypeID == "TM")))

xl <- path.expand(Sys.getenv("LIQUID_SES_S13_TSV",
                             file.path(ROOT, "results", "gi", "se", "tcga_se_abundance_S13.tsv")))
s13 <- fread(xl)[Cancer == "SKCM"]
keep <- intersect(colnames(M), s13$Sample)
cat(sprintf("%d SKCM tumours in Supplementary Table 13; %d with 450K\n", nrow(s13), length(keep)))
M <- M[, keep, drop = FALSE]

pur <- fread(file.path(KB, "InfiniumPurify", "SKCM.txt"))
pur$key <- substr(pur$SampleName, 1, 15)
smp <- data.table(barcode = keep)
smp$purity <- pur$Purity_InfiniumPurify[match(smp$barcode, pur$key)]
smp <- cbind(smp, s13[match(keep, s13$Sample), paste0("SE", 1:9), with = FALSE])
smp$na_frac <- colMeans(is.na(M))
fwrite(smp, file.path(OUT, "skcm_samples.tsv"), sep = "\t")
fwrite(data.table(probe = rownames(M), as.data.frame(round(M, 5))),
       file.path(OUT, "skcm_model_beta.tsv.gz"), sep = "\t", compress = "gzip")
cat(sprintf("purity available for %d; median NA fraction per tumour %.4f; CpGs with any NA %d\n",
            sum(!is.na(smp$purity)), median(smp$na_frac), sum(rowSums(is.na(M)) > 0)))
cat("wrote", OUT, "\n")
