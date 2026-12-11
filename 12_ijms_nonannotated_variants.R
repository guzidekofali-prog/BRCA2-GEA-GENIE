# =============================================================================
# 12 - IJMS revision, Reviewer 1 comment 5
#   BRCA2 truncating variants in the study cohort that were NOT counted as
#   alterations because they lacked an oncogenic / likely oncogenic annotation.
#   Input: veri/brca2_all_variants_genie.tsv (GENIE cBioPortal, BRCA2 only,
#          downloaded 11 Dec 2026 without the driver annotation filter)
#   Also: sensitivity analysis counting these variants as BRCA2 alterations.
# All numbers are computed in this R session.
# =============================================================================
while (sink.number() > 0) sink()
PROJ <- path.expand("~/GENIE_BRCA2"); setwd(PROJ)
RV <- file.path(PROJ, "revizyon"); OD <- file.path(RV, "R1_ijms"); dir.create(OD, showWarnings = FALSE)
source("03_revision_A_genie_sensitivity.R", encoding = "UTF-8")   # pt, bv, var_class(), summ()
while (sink.number() > 0) sink()
sink(file.path(OD, "R12_log.txt"), split = TRUE)
cat("Run date:", format(Sys.time()), "\n")
pfm <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

nv <- fread(file.path(PROJ, "veri", "brca2_all_variants_genie.tsv"), colClasses = "character")
setnames(nv, make.names(names(nv)))
cat("Rows in the full BRCA2 file:", nrow(nv), "\n")
nv <- nv[Sample.ID %in% pt$Sample.ID]
cat("Cohort samples found in the file:", nrow(nv), "of", nrow(pt), "\n")

spl <- function(x) { v <- trimws(unlist(strsplit(x, ","))); v[!v %in% c("no alteration", "not profiled", "")] }
allv <- nv[, .(variant = spl(BRCA2..MUT)), by = Sample.ID]
allv[, tag_full := grepl("(driver)", variant, fixed = TRUE)]           # this export keeps the driver tag
allv[, variant := sub("\\s*\\(driver\\)", "", variant)]
drv  <- pt[, .(variant = sub("\\s*\\(driver\\)", "", spl(BRCA2..MUT)[grepl("(driver)", spl(BRCA2..MUT), fixed = TRUE)])), by = Sample.ID]
drv[, driver := TRUE]
cat("Driver calls in main file:", nrow(drv), " | all BRCA2 mutation calls in cohort:", nrow(allv), "\n")

# Consistency check: every driver call should also be in the full file
chk <- merge(drv, allv[, .(Sample.ID, variant, in_full = TRUE)], by = c("Sample.ID", "variant"), all.x = TRUE)
cat("Driver calls missing from the full file:", sum(is.na(chk$in_full)), "\n")

cat("Driver-tagged calls in the full file:", sum(allv$tag_full), "\n")
av <- merge(allv, drv, by = c("Sample.ID", "variant"), all.x = TRUE)
av[is.na(driver), driver := FALSE]
cat("Tag agreement between the two exports:", sum(av$driver == av$tag_full), "of", nrow(av), "\n")
av[, cls := var_class(variant)]
av[cls == "Other/ambiguous" & grepl("\\*$", variant) & !grepl("fs", variant), cls := "Nonsense"]   # e.g. in-frame insertion creating a stop
av <- merge(av, pt[, .(Sample.ID, Patient.ID, hyper, BRCA2_alt, BRCA2_hr)], by = "Sample.ID")
r12a <- av[, .N, by = .(annotation = fifelse(driver, "Oncogenic or likely oncogenic", "No oncogenic annotation"), cls)][order(annotation, -N)]
cat("\nAll BRCA2 mutation calls in the cohort by annotation and type:\n"); print(r12a)

TR <- c("Frameshift", "Nonsense", "Splice")
na_tr <- av[driver == FALSE & cls %in% TR]
cat("\nTruncating calls without an oncogenic annotation:", nrow(na_tr), " in", uniqueN(na_tr$Patient.ID), "patients\n")
cat("  of these patients, already BRCA2-altered by another (annotated) variant:", uniqueN(na_tr[BRCA2_alt == TRUE]$Patient.ID), "\n")
cat("  patients not otherwise BRCA2-altered:", uniqueN(na_tr[BRCA2_alt == FALSE]$Patient.ID),
    " (hypermutated:", uniqueN(na_tr[BRCA2_alt == FALSE & hyper == TRUE]$Patient.ID), ")\n")
na_tr[, pos := suppressWarnings(as.numeric(sub("^[A-Z*X](\\d+).*", "\\1", variant)))]
r12b <- na_tr[, .(calls = .N, hypermutated = sum(hyper), non_hypermutated = sum(!hyper),
                  in_otherwise_unaltered = sum(!BRCA2_alt)), by = .(variant, cls, pos)][order(pos)]
cat("\nTruncating variants without an oncogenic annotation (aggregated, no sample IDs):\n"); print(r12b, nrows = 200)
cat("Located after codon 3300 (C-terminal):", na_tr[pos > 3300, .N], " | splice:", na_tr[cls == "Splice", .N], "\n")
cat("Missense calls without an oncogenic annotation:", av[driver == FALSE & cls == "Missense", .N],
    " in", uniqueN(av[driver == FALSE & cls == "Missense"]$Patient.ID), "patients\n")

# ---- Sensitivity: count non-annotated truncating variants as BRCA2 alterations -------------
extra <- unique(na_tr$Patient.ID)
pt[, BRCA2_alt_tr := BRCA2_alt | Patient.ID %in% extra]
pt[, BRCA2_hr_tr := (BRCA2_hr | Patient.ID %in% extra) & !hyper]
r12c <- rbind(summ(pt, "hyper", "Main definition (oncogenic or likely oncogenic)"),
              summ(pt, "hyper", "Non-annotated truncating variants added", outcome = "BRCA2_alt_tr"))
cat("\nSensitivity analysis:\n"); print(r12c)
cat(sprintf("Putative LoF in non-hypermutated tumors: main %d (%.2f%%), with non-annotated truncating %d (%.2f%%)\n",
            sum(pt$BRCA2_hr), 100 * mean(pt$BRCA2_hr), sum(pt$BRCA2_hr_tr), 100 * mean(pt$BRCA2_hr_tr)))

fwrite(r12a, file.path(OD, "R12_all_calls_by_annotation.csv"))
fwrite(r12b, file.path(OD, "R12_nonannotated_truncating.csv"))
fwrite(r12c, file.path(OD, "R12_sensitivity_nonannotated.csv"))
writeLines(format(Sys.time()), file.path(OD, "R12_done.txt"))
cat("\nDone.\n"); sink()
