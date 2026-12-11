# =============================================================================
# 11 - IJMS first-round revision analyses (reviewer comments)
#   R1  Cohort flow with samples and patients at every step; patients excluded
#       because the panel did not cover both BRCA1 and BRCA2 (selection bias check)
#   R2  Panel-specific mutation count cutoffs (95th percentile) and hypermutation by panel
#   R3  Number of tumors meeting each hypermutation criterion and their overlap
#   R4  Sensitivity analyses: panels covering all MMR genes and POLE; panels with >= 100 patients
#   R5  Complete-case regression: included vs excluded patients; model with missing
#       age and sex kept as an "unknown" category in all patients
#   R6  Patient-level analysis of BRCA2 frameshifts at mononucleotide repeats
#   R7  BRCA2 truncating variants without an oncogenic annotation (not counted as altered);
#       variant-level table of the BRCA2 alterations
#   R8  TCGA check of the hypermutation proxy and of the BRCA2 association
#       (tables written by scripts 05 and 07, reformatted here)
#   R9  Figure 1 redrawn with samples and patients in every box
# All numbers are computed in this R session.
# =============================================================================
while (sink.number() > 0) sink()
PROJ <- path.expand("~/GENIE_BRCA2"); setwd(PROJ)
RV <- file.path(PROJ, "revizyon"); OD <- file.path(RV, "R1_ijms"); dir.create(OD, showWarnings = FALSE)

# GENIE objects (03 runs 01): pt, dt, clin, bv, fit_or(), summ()
source("03_revision_A_genie_sensitivity.R", encoding = "UTF-8")
while (sink.number() > 0) sink()
sink(file.path(OD, "R1_log.txt"), split = TRUE)
cat("Run date:", format(Sys.time()), "\n")
pfm <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
npc <- function(x, n, d = 1) sprintf("%d (%.*f)", x, d, 100 * x / n)
fmt_ci <- function(r) sprintf("%.2f (%.2f-%.2f)", r[1], r[2], r[3])
tst <- function(tb) tryCatch(chisq.test(tb)$p.value,
                             warning = function(w) fisher.test(tb, simulate.p.value = TRUE, B = 1e5)$p.value)

# ---- R1 Cohort flow -------------------------------------------------------------
cat("\n=== R1 COHORT FLOW (samples and patients) ===\n")
ad_s <- clin[Oncotree.Code %in% names(ADENO_CODES)]
pt0  <- dt[, .SD[1], by = Patient.ID]               # dt was ordered by the selection rules in script 01
flow <- data.table(
  step = c("Esophagogastric cancer samples in GENIE v20.0", "Adenocarcinoma histology",
           "Tumor tissue samples (cfDNA removed)", "One sample per patient",
           "BRCA1 and BRCA2 covered by the sequencing panel"),
  samples  = c(nrow(clin), nrow(ad_s), nrow(dt), nrow(pt0), nrow(pt)),
  patients = c(uniqueN(clin$Patient.ID), uniqueN(ad_s$Patient.ID), uniqueN(dt$Patient.ID), nrow(pt0), nrow(pt)))
flow[, `:=`(excluded_samples = shift(samples) - samples, excluded_patients = shift(patients) - patients)]
print(flow)
cat("\nExcluded histologies (samples), top 10:\n")
ex_h <- clin[!Oncotree.Code %in% names(ADENO_CODES), .N, by = Oncotree.Code][order(-N)]
print(head(ex_h, 10))
cat("cfDNA samples in adenocarcinoma set:", nrow(ad_s[Sample.class != "Tumor"]), "\n")
cat("Patients with more than one tumor tissue sample:", dt[, .N, by = Patient.ID][N > 1, .N], "\n")

# Patients excluded by the BRCA1/BRCA2 panel rule vs included patients
pt0[, cohort := fifelse(BRCA2_mut_prof == TRUE & BRCA1_mut_prof == TRUE, "Included", "Excluded (panel)")]
pt0[, site0 := factor(ADENO_CODES[Oncotree.Code], levels = levels(pt$site))]
pt0[, stype0 := fifelse(Sample.Type %in% c("Primary", "Metastasis"), Sample.Type, "Other/Unknown")]
cat("\nPanels of excluded patients:\n"); print(pt0[cohort != "Included", .N, by = Sequence.Assay.ID][order(-N)])
cat("Centers of excluded patients:\n"); print(pt0[cohort != "Included", .N, by = Center][order(-N)])
sel <- rbindlist(lapply(c("site0", "stype0", "Center"), function(v) {
  tb <- table(pt0[[v]], pt0$cohort)
  data.table(variable = v, level = rownames(tb),
             included = mapply(npc, tb[, "Included"], sum(tb[, "Included"])),
             excluded = mapply(npc, tb[, "Excluded (panel)"], sum(tb[, "Excluded (panel)"])),
             p = c(pfm(tst(tb)), rep("", nrow(tb) - 1)))
}))
print(sel)

# ---- R2 Panel cutoffs -------------------------------------------------------------
cat("\n=== R2 PANEL-SPECIFIC CUTOFFS ===\n")
mmr_cols <- paste0(MMR_GENES, "..MUT")
pt[, mmr_all_prof := Reduce(`&`, lapply(mmr_cols, function(cc) !is_np(get(cc))))]
pt[, pole_prof := !is_np(POLE..MUT)]
pan <- pt[, .(center = paste(unique(Center), collapse = "/"), patients = .N,
              cutoff_p95 = as.numeric(quantile(mut_count, 0.95)),
              above_cutoff = sum(H1_top5), mmr_alt = sum(MMR_alt), pole_hot = sum(POLE_hot),
              hypermutated = sum(hyper), hyper_pct = round(100 * mean(hyper), 1),
              brca2_altered = sum(BRCA2_alt),
              mmr_genes_covered = all(mmr_all_prof), pole_covered = all(pole_prof)),
          by = .(panel = Sequence.Assay.ID)][order(-patients)]
print(pan, nrows = 100)
cat("Panels:", nrow(pan), " with >= 100 patients:", pan[patients >= 100, .N],
    " covering", pan[patients >= 100, sum(patients)], "patients\n")
cat("Panels with < 20 patients:", pan[patients < 20, .N], " patients:", pan[patients < 20, sum(patients)], "\n")

# ---- R3 Criteria overlap ------------------------------------------------------------
cat("\n=== R3 HYPERMUTATION CRITERIA AND OVERLAP ===\n")
pt[, crit := paste0(fifelse(H1_top5, "Count", ""), fifelse(MMR_alt, "+MMR", ""), fifelse(POLE_hot, "+POLE", ""))]
pt[, crit := sub("^\\+", "", crit)]
ov <- pt[hyper == TRUE, .(all = .N, brca2_altered = sum(BRCA2_alt)), by = crit][order(-all)]
print(ov)
cr <- data.table(criterion = c("Mutation count above panel 95th percentile", "MMR gene driver alteration",
                               "POLE exonuclease hotspot", "Any criterion (hypermutated)"),
                 all = c(sum(pt$H1_top5), sum(pt$MMR_alt), sum(pt$POLE_hot), sum(pt$hyper)),
                 brca2_altered = c(sum(pt$H1_top5 & pt$BRCA2_alt), sum(pt$MMR_alt & pt$BRCA2_alt),
                                   sum(pt$POLE_hot & pt$BRCA2_alt), sum(pt$hyper & pt$BRCA2_alt)))
print(cr)
cat("Median mutation count by criterion group:\n")
print(pt[, .(n = .N, median_count = median(mut_count), q1 = quantile(mut_count, 0.25), q3 = quantile(mut_count, 0.75)),
         by = .(group = fifelse(!hyper, "Non-hypermutated", crit))][order(-n)])

# ---- R4 Coverage sensitivity analyses -------------------------------------------------
cat("\n=== R4 SENSITIVITY: PANEL COVERAGE ===\n")
r4 <- rbind(
  summ(pt, "hyper", "All patients (main analysis)"),
  summ(pt[mmr_all_prof == TRUE & pole_prof == TRUE], "hyper", "Panels covering MLH1, MSH2, MSH6, PMS2 and POLE"),
  summ(pt[Sequence.Assay.ID %in% pan[patients >= 100, panel]], "hyper", "Panels with at least 100 patients"),
  summ(pt[Sequence.Assay.ID %in% pan[patients >= 100, panel]], "H1_top5", "Panels with at least 100 patients, mutation count only"))
print(r4)
cat("Patients with all MMR genes and POLE profiled:", sum(pt$mmr_all_prof & pt$pole_prof), "\n")

# ---- R5 Complete-case regression ------------------------------------------------------
cat("\n=== R5 COMPLETE-CASE ANALYSIS ===\n")
pt[, in_model := !is.na(age_grp) & !is.na(sex)]
cat("In model:", sum(pt$in_model), " excluded:", sum(!pt$in_model), "\n")
cat("Missing age only:", sum(is.na(pt$age_grp) & !is.na(pt$sex)), " missing sex only:", sum(!is.na(pt$age_grp) & is.na(pt$sex)),
    " both:", sum(is.na(pt$age_grp) & is.na(pt$sex)), "\n")
pt[, model_grp := factor(fifelse(in_model, "Included", "Excluded"), c("Included", "Excluded"))]
cc <- rbindlist(lapply(list(c("BRCA2_alt", "BRCA2 altered"), c("hyper", "Hypermutated"), c("BRCA2_hr", "Putative LoF, non-hypermutated"),
                            c("site", "Tumor site"), c("sample_type", "Sample type"), c("center_g", "Center")), function(v) {
  tb <- table(pt[[v[1]]], pt$model_grp)
  data.table(variable = v[2], level = rownames(tb),
             included = mapply(npc, tb[, "Included"], sum(tb[, "Included"])),
             excluded = mapply(npc, tb[, "Excluded"], sum(tb[, "Excluded"])),
             p = c(pfm(tst(tb)), rep("", nrow(tb) - 1)))
}))
print(cc, nrows = 100)
cat("Centers of excluded patients:\n"); print(pt[in_model == FALSE, .N, by = Center][order(-N)])
pt[, age_u := factor(fifelse(is.na(age_grp), "Unknown", as.character(age_grp)), c(levels(pt$age_grp), "Unknown"))]
pt[, sex_u := factor(fifelse(is.na(sex), "Unknown", sex), c("Male", "Female", "Unknown"))]
m_all1 <- logistf(BRCA2_alt ~ age_u + sex_u + site + hyper + center_g, data = pt)
m_all2 <- logistf(BRCA2_hr ~ age_u + sex_u + site + sample_type + center_g, data = pt)
ft <- function(m, lab) data.table(model = lab, term = names(coef(m)), OR = exp(coef(m)), lo = exp(m$ci.lower),
                                  hi = exp(m$ci.upper), p = m$prob, n = m$n)[!grepl("Intercept|center_g", term)]
r5m <- rbind(ft(m_all1, "M1 any BRCA2, all 5922 patients (unknown category)"),
             ft(m_all2, "M2 putative LoF non-hypermutated, all 5922 patients (unknown category)"))
r5m[, OR_ci := sprintf("%.2f (%.2f-%.2f)", OR, lo, hi)]; r5m[, p := pfm(p)]
print(r5m[, .(model, term, OR_ci, p, n)])

# ---- R6 Frameshifts at repeats, patient level ------------------------------------------
cat("\n=== R6 FRAMESHIFTS AT MONONUCLEOTIDE REPEATS, VARIANT AND PATIENT LEVEL ===\n")
cds <- tryCatch({
  r <- httr::GET("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_000059.4&rettype=fasta_cds_na&retmode=text", httr::timeout(60))
  x <- strsplit(httr::content(r, "text", encoding = "UTF-8"), "\n")[[1]]; paste(x[-1], collapse = "") }, error = function(e) NA)
cat("BRCA2 CDS length (nt):", nchar(cds), " codons:", nchar(cds) / 3, "\n")
cs <- strsplit(cds, "")[[1]]
REP <- 5
max_run <- function(pos, flank = 6) {      # codon pos -> nucleotides 3*pos-2 .. 3*pos, plus 6 nt on each side
  s <- max(1, 3 * pos - 2 - flank); e <- min(length(cs), 3 * pos + flank)
  r <- rle(cs[s:e]); i <- which.max(r$lengths); c(len = r$lengths[i], base = r$values[i])
}
bg <- sapply(1:3418, function(p) as.numeric(max_run(p)["len"]))
bg_rate <- mean(bg >= REP)
cat("Background: codons with a run of >=", REP, "nt within the 15-nt window:", sum(bg >= REP), "of 3418 =",
    round(100 * bg_rate, 1), "%\n")
gfs <- bv[cls == "Frameshift" & !is.na(pos) & pos <= 3418]
gfs[, run := as.numeric(sapply(pos, function(p) max_run(p)["len"]))]
gfs[, at_rep := run >= REP]
a <- gfs[hyper == TRUE, sum(at_rep)]; n1 <- gfs[hyper == TRUE, .N]; b <- gfs[hyper == FALSE, sum(at_rep)]; n0 <- gfs[hyper == FALSE, .N]
cat(sprintf("Variant level: hypermutated %d/%d (%.1f%%), non-hypermutated %d/%d (%.1f%%), Fisher p = %s\n",
            a, n1, 100 * a / n1, b, n0, 100 * b / n0, pfm(fisher.test(matrix(c(a, n1 - a, b, n0 - b), 2))$p.value)))
cat("Frameshift variants per patient:\n"); print(table(gfs[, .N, by = Patient.ID]$N))
pl <- gfs[, .(n_fs = .N, any_rep = any(at_rep), all_rep = all(at_rep)), by = .(Patient.ID, hyper)]
set.seed(2026)
one <- gfs[, .SD[sample(.N, 1)], by = Patient.ID]
r6 <- rbindlist(lapply(list(list(pl, "any_rep", "Patient level: at least one frameshift at or near a repeat"),
                            list(pl, "all_rep", "Patient level: all frameshifts at or near a repeat"),
                            list(one, "at_rep", "One randomly selected frameshift per patient")), function(z) {
  d <- z[[1]]; v <- z[[2]]
  a <- sum(d[[v]] & d$hyper); n1 <- sum(d$hyper); b <- sum(d[[v]] & !d$hyper); n0 <- sum(!d$hyper)
  data.table(analysis = z[[3]], hypermutated = sprintf("%d/%d (%.1f%%)", a, n1, 100 * a / n1),
             non_hypermutated = sprintf("%d/%d (%.1f%%)", b, n0, 100 * b / n0),
             p_fisher = pfm(fisher.test(matrix(c(a, n1 - a, b, n0 - b), 2))$p.value),
             p_hyper_vs_background = pfm(binom.test(a, n1, bg_rate)$p.value),
             p_nonhyper_vs_background = pfm(binom.test(b, n0, bg_rate)$p.value))
}))
print(r6)
# Patient-clustered check: logistic regression with cluster-robust (sandwich) standard errors by patient
if (requireNamespace("sandwich", quietly = TRUE) && requireNamespace("lmtest", quietly = TRUE)) {
  gm <- glm(at_rep ~ hyper, family = binomial, data = gfs)
  ct <- lmtest::coeftest(gm, vcov = sandwich::vcovCL(gm, cluster = ~ Patient.ID))
  cat(sprintf("Cluster-robust logistic model: OR %.2f (%.2f-%.2f), p = %s\n", exp(ct[2, 1]),
              exp(ct[2, 1] - 1.96 * ct[2, 2]), exp(ct[2, 1] + 1.96 * ct[2, 2]), pfm(ct[2, 4])))
} else cat("Packages sandwich/lmtest not installed; cluster-robust model skipped.\n")

# ---- R7 Variants without an oncogenic annotation; variant-level table ---------------------------
cat("\n=== R7 BRCA2 VARIANTS WITHOUT AN ONCOGENIC ANNOTATION ===\n")
all_var <- function(x) { v <- trimws(unlist(strsplit(x, ","))); v[!v %in% c("no alteration", "not profiled", "")] }
av <- pt[, .(variant = all_var(BRCA2..MUT)), by = .(Patient.ID, hyper, BRCA2_alt)]
av[, driver := grepl("(driver)", variant, fixed = TRUE)]
av[, variant := sub("\\s*\\(driver\\)", "", variant)]
av[, cls := var_class(variant)]
print(av[, .N, by = .(driver, cls)][order(-driver, -N)])
nd_tr <- av[driver == FALSE & cls %in% c("Frameshift", "Nonsense", "Splice")]
cat("Non-annotated truncating variants:", nrow(nd_tr), " in", uniqueN(nd_tr$Patient.ID), "patients;",
    "patients not otherwise BRCA2-altered:", uniqueN(nd_tr[BRCA2_alt == FALSE]$Patient.ID), "\n")
print(nd_tr[, .(variant, cls, hyper, BRCA2_alt)])
cat("Non-annotated missense variants:", av[driver == FALSE & cls == "Missense", .N], "\n")
# Variant-level table of oncogenic BRCA2 mutations (aggregated, no sample identifiers)
gfs_key <- unique(gfs[, .(variant, run)])
vt <- bv[, .(tumors = .N, hypermutated = sum(hyper), non_hypermutated = sum(!hyper)), by = .(variant, cls, pos)]
vt <- merge(vt, gfs_key, by = "variant", all.x = TRUE)
vt[, repeat_context := fifelse(is.na(run), "", fifelse(run >= REP, sprintf("At or near a run of %d nt", run), sprintf("Longest run %d nt", run)))]
setorder(vt, pos, variant); vt[, run := NULL]
cat("Distinct oncogenic BRCA2 mutations:", nrow(vt), " in", sum(vt$tumors), "variant calls\n")
hd <- pt[BRCA2_homdel == TRUE, .(hyper)]
cat("Deep deletions:", nrow(hd), "\n")

# ---- R8 TCGA check (from scripts 05 and 07) -------------------------------------------------
cat("\n=== R8 TCGA CHECK (tables written by scripts 05 and 07) ===\n")
tc_acc <- fread(file.path(RV, "B2_4_vekil_dogruluk.csv")); print(tc_acc)
tc_diff <- fread(file.path(RV, "D8_proxy_by_brca2.csv")); print(tc_diff)
tc_h <- fread(file.path(RV, "D10_harmonized.csv")); print(tc_h[cohort == "TCGA"])
tc_msi <- fread(file.path(RV, "B2_2_brca2_msi.csv")); print(tc_msi)
tc_flow <- fread(file.path(RV, "D6a_tcga_flow.csv")); print(tc_flow)

# ---- R9 Figure 1 with samples and patients in every box -------------------------------------
fm <- function(v) format(v, big.mark = ",")
mb <- data.table(y = c(9, 7, 5, 3, 1), fill = c(rep("white", 4), "grey93"), face = c(rep("plain", 4), "bold"), lab = c(
  sprintf("Esophagogastric cancer in AACR Project GENIE v20.0\n%s samples from %s patients", fm(flow$samples[1]), fm(flow$patients[1])),
  sprintf("Adenocarcinoma histology\n%s samples from %s patients", fm(flow$samples[2]), fm(flow$patients[2])),
  sprintf("Tumor tissue samples\n%s samples from %s patients", fm(flow$samples[3]), fm(flow$patients[3])),
  sprintf("One sample per patient\n%s samples from %s patients", fm(flow$samples[4]), fm(flow$patients[4])),
  sprintf("Final study cohort\n%s samples from %s patients", fm(flow$samples[5]), fm(flow$patients[5]))))
eb <- data.table(y = c(8, 6, 4, 2), lab = c(
  sprintf("Excluded: non-adenocarcinoma histology\n%s samples from %s patients", fm(flow$excluded_samples[2]), fm(flow$excluded_patients[2])),
  sprintf("Excluded: cell-free DNA samples\n%s samples from %s patients", fm(flow$excluded_samples[3]), fm(flow$excluded_patients[3])),
  sprintf("Excluded: additional samples from %s patients\nwith more than one sample\n%s samples (no patient excluded)", fm(dt[, .N, by = Patient.ID][N > 1, .N]), fm(flow$excluded_samples[4])),
  sprintf("Excluded: panel did not cover\nboth BRCA1 and BRCA2\n%s samples from %s patients", fm(flow$excluded_samples[5]), fm(flow$excluded_patients[5]))))
ar <- arrow(length = unit(0.18, "cm"), type = "closed")
g1 <- ggplot() +
  geom_segment(data = mb[-.N], aes(x = 2.7, xend = 2.7, y = y - 0.48, yend = y - 1.52), arrow = ar, linewidth = 0.5) +
  geom_segment(data = eb, aes(x = 2.7, xend = 5.75, y = y, yend = y), arrow = ar, linewidth = 0.5) +
  geom_rect(data = mb, aes(xmin = 0.1, xmax = 5.3, ymin = y - 0.48, ymax = y + 0.48, fill = fill), colour = "black", linewidth = 0.6) +
  geom_rect(data = eb, aes(xmin = 5.8, xmax = 10.1, ymin = y - 0.6, ymax = y + 0.6), fill = "white", colour = "black", linewidth = 0.6) +
  geom_text(data = mb, aes(2.7, y, label = lab, fontface = face), size = 4, lineheight = 1.05) +
  geom_text(data = eb, aes(7.95, y, label = lab), size = 3.6, lineheight = 1.05) +
  scale_fill_identity() + coord_cartesian(xlim = c(0, 10.2), ylim = c(0.35, 9.65), expand = FALSE) + theme_void()
ggsave(file.path(OD, "Figure1_flow_R1.png"), g1, width = 10, height = 9, dpi = 600, bg = "white")
ggsave(file.path(OD, "Figure1_flow_R1.tiff"), g1, width = 10, height = 9, dpi = 600, compression = "lzw", bg = "white")

# ---- Write outputs --------------------------------------------------------------------------
fwrite(flow, file.path(OD, "R1_flow.csv")); fwrite(sel, file.path(OD, "R1_panel_exclusion_check.csv"))
fwrite(pan, file.path(OD, "R2_panel_cutoffs.csv")); fwrite(cr, file.path(OD, "R3_criteria.csv")); fwrite(ov, file.path(OD, "R3_overlap.csv"))
fwrite(r4, file.path(OD, "R4_coverage_sensitivity.csv")); fwrite(cc, file.path(OD, "R5_complete_case.csv"))
fwrite(r5m, file.path(OD, "R5_models_unknown_category.csv")); fwrite(r6, file.path(OD, "R6_frameshift_patient_level.csv"))
fwrite(nd_tr[, .(variant, cls, hyper, BRCA2_alt)], file.path(OD, "R7_nonannotated_truncating.csv"))
fwrite(vt, file.path(OD, "R7_variant_table.csv"))
writeLines(c(format(Sys.time()), capture.output(sessionInfo())), file.path(OD, "R1_done.txt"))
cat("\nRevision round 1 analyses done\n")
sink()
