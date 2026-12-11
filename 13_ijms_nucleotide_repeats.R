# =============================================================================
# 13 - IJMS revision, Reviewer 1 comments 4-5 and Reviewer 2 comment 6
#   Exact nucleotide-level repeat context of BRCA2 frameshifts (HGVSc on NM_000059.4 /
#   ENST00000380152, same coding sequence) and a variant-level table with cDNA change and
#   tumor allele frequency.
#   Input: veri/brca2_mutations_genie_table.tsv (GENIE cBioPortal Mutations tab, BRCA2, TSV)
# All numbers are computed in this R session.
# =============================================================================
while (sink.number() > 0) sink()
PROJ <- path.expand("~/GENIE_BRCA2"); setwd(PROJ)
RV <- file.path(PROJ, "revizyon"); OD <- file.path(RV, "R1_ijms"); dir.create(OD, showWarnings = FALSE)
source("03_revision_A_genie_sensitivity.R", encoding = "UTF-8")   # pt, bv
while (sink.number() > 0) sink()
sink(file.path(OD, "R13_log.txt"), split = TRUE)
cat("Run date:", format(Sys.time()), "\n")
pfm <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

mt <- fread(file.path(PROJ, "veri", "brca2_mutations_genie_table.tsv"), colClasses = "character")
setnames(mt, make.unique(names(mt)))   # the export has two "Center" columns
cat("Columns:\n"); print(names(mt))
col <- function(pat) { i <- grep(pat, names(mt), ignore.case = TRUE)[1]; if (is.na(i)) NA_character_ else names(mt)[i] }
c_s <- col("^Sample ID$"); c_p <- col("^Protein Change$"); c_c <- col("^HGVSc$"); c_vaf <- col("^Allele Freq \\(T\\)$")
c_ref <- col("^Ref$"); c_var <- col("^Var$"); c_start <- col("^Start Pos$")
cat("Using:", c_s, c_p, c_c, c_vaf, "\n")
mt <- mt[get(c_s) %in% pt$Sample.ID]
mt[, `:=`(Sample.ID = get(c_s), variant = get(c_p), hgvsc = sub("^.*:", "", get(c_c)),
          vaf = suppressWarnings(as.numeric(get(c_vaf))))]
mt <- merge(mt, pt[, .(Sample.ID, Patient.ID, hyper)], by = "Sample.ID")
# keep the oncogenic calls used in the article (bv), matched by patient and protein change
key <- unique(bv[, .(Patient.ID, variant, cls)])
mo <- merge(key, mt[, .(Patient.ID, variant, hgvsc, vaf, hyper)], by = c("Patient.ID", "variant"), all.x = TRUE)
mo <- mo[, .SD[1], by = .(Patient.ID, variant)]
cat("Oncogenic calls:", nrow(key), " matched to the mutation table:", sum(!is.na(mo$hgvsc)), "\n")

# ---- Coding sequence --------------------------------------------------------------------
cds <- tryCatch({
  r <- httr::GET("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_000059.4&rettype=fasta_cds_na&retmode=text", httr::timeout(60))
  x <- strsplit(httr::content(r, "text", encoding = "UTF-8"), "\n")[[1]]; paste(x[-1], collapse = "") }, error = function(e) NA)
cs <- strsplit(cds, "")[[1]]; L <- length(cs); cat("CDS length:", L, "\n")
rl <- rle(cs); run_len <- rep(rl$lengths, rl$lengths)        # length of the run each nucleotide belongs to
REP <- 5
# Repeat length at an exact change: the longest run that contains the changed nucleotides or
# touches them (one nucleotide on either side), so 3'-shifted deletions and duplications are covered.
exact_run <- function(h) {
  m <- regmatches(h, regexec("^c\\.(\\d+)(?:_(\\d+))?", h))[[1]]
  if (length(m) == 0 || m[1] == "") return(NA_real_)
  s <- as.numeric(m[2]); e <- if (m[3] == "") s else as.numeric(m[3])
  if (is.na(s) || s < 1 || e > L) return(NA_real_)
  max(run_len[max(1, s - 1):min(L, e + 1)])
}
# Check that the transcript in the table (ENST00000380152) matches the NM_000059.4 coding sequence:
# for deletions, the deleted bases (HGVSc) must equal the reference allele (BRCA2 is on the + strand)
dl <- mt[grepl("^c\\.\\d+(_\\d+)?del$", hgvsc) & get(c_ref) != "-"]
dl[, s := as.numeric(sub("^c\\.(\\d+).*", "\\1", hgvsc))]
dl[, e := as.numeric(ifelse(grepl("_", hgvsc), sub("^c\\.\\d+_(\\d+)del$", "\\1", hgvsc), s))]
dl <- dl[!is.na(s) & e <= L]
dl[, cds_bases := mapply(function(a, b) paste(cs[a:b], collapse = ""), s, e)]
cat("Deletions checked against NM_000059.4:", nrow(dl), " matching reference allele:", sum(dl$cds_bases == dl[[c_ref]]), "\n")
is_rot <- function(a, b) nchar(a) == nchar(b) && grepl(a, paste0(b, b), fixed = TRUE)
dl[, rot := mapply(is_rot, cds_bases, get(c_ref))]
cat("Non-matching deletions that are rotations of the reference allele (3' vs 5' alignment in a repeat):",
    dl[cds_bases != get(c_ref), sum(rot)], "of", dl[cds_bases != get(c_ref), .N], "\n")
print(dl[cds_bases != get(c_ref), .(hgvsc, ref = get(c_ref), cds_bases, rot)])
fs <- mo[cls == "Frameshift" & !is.na(hgvsc)]
fs[, run_exact := sapply(hgvsc, exact_run)]
fs[, at_rep := run_exact >= REP]
bg_nt <- mean(sapply(seq_len(L), function(i) max(run_len[max(1, i - 1):min(L, i + 1)])) >= REP)
cat(sprintf("Nucleotide background: positions within or next to a run of >= %d nt: %.1f%%\n", REP, 100 * bg_nt))
a <- fs[hyper == TRUE, sum(at_rep, na.rm = TRUE)]; n1 <- fs[hyper == TRUE & !is.na(at_rep), .N]
b <- fs[hyper == FALSE, sum(at_rep, na.rm = TRUE)]; n0 <- fs[hyper == FALSE & !is.na(at_rep), .N]
pl <- fs[!is.na(at_rep), .(any_rep = any(at_rep)), by = .(Patient.ID, hyper)]
pa <- pl[hyper == TRUE, sum(any_rep)]; pn1 <- pl[hyper == TRUE, .N]; pb <- pl[hyper == FALSE, sum(any_rep)]; pn0 <- pl[hyper == FALSE, .N]
r13 <- data.table(
  analysis = c("Frameshift variants, exact nucleotide position", "Patients, at least one frameshift at a repeat"),
  hypermutated = c(sprintf("%d/%d (%.1f%%)", a, n1, 100 * a / n1), sprintf("%d/%d (%.1f%%)", pa, pn1, 100 * pa / pn1)),
  non_hypermutated = c(sprintf("%d/%d (%.1f%%)", b, n0, 100 * b / n0), sprintf("%d/%d (%.1f%%)", pb, pn0, 100 * pb / pn0)),
  p_fisher = c(pfm(fisher.test(matrix(c(a, n1 - a, b, n0 - b), 2))$p.value), pfm(fisher.test(matrix(c(pa, pn1 - pa, pb, pn0 - pb), 2))$p.value)),
  background = sprintf("%.1f%%", 100 * bg_nt),
  p_hyper_vs_bg = c(pfm(binom.test(a, n1, bg_nt)$p.value), ""), p_nonhyper_vs_bg = c(pfm(binom.test(b, n0, bg_nt)$p.value), ""))
print(r13)
# Agreement with the protein-level mapping used in the submitted version
codon_run <- function(p, flank = 6) { s <- max(1, 3 * p - 2 - flank); e <- min(L, 3 * p + flank); max(rle(cs[s:e])$lengths) }
fs[, pos := suppressWarnings(as.numeric(sub("^[A-Z*X](\\d+).*", "\\1", variant)))]
fs[, at_rep_protein := sapply(pos, codon_run) >= REP]
cat("Agreement exact vs protein-level classification:", fs[!is.na(at_rep), sum(at_rep == at_rep_protein)], "of", fs[!is.na(at_rep), .N], "\n")
print(fs[!is.na(at_rep) & at_rep != at_rep_protein, .(variant, hgvsc, run_exact, at_rep_protein, hyper)])

# ---- Variant-level table (aggregated, no sample identifiers) -----------------------------------
vt <- mo[, .(cDNA = paste(sort(unique(na.omit(hgvsc))), collapse = "; "), tumors = .N,
             hypermutated = sum(hyper, na.rm = TRUE), non_hypermutated = sum(!hyper, na.rm = TRUE),
             median_vaf = round(median(vaf, na.rm = TRUE), 2)), by = .(variant, cls)]
rr <- unique(fs[, .(variant, repeat_nt = run_exact)])[, .SD[1], by = variant]
vt <- merge(vt, rr, by = "variant", all.x = TRUE)
vt[, pos := suppressWarnings(as.numeric(sub("^[A-Z*X](\\d+).*", "\\1", variant)))]
setorder(vt, pos); vt[, pos := NULL]
cat("\nVAF of oncogenic BRCA2 calls by group, median (IQR):\n")
print(mo[!is.na(vaf), .(n = .N, median = median(vaf), q1 = quantile(vaf, .25), q3 = quantile(vaf, .75)), by = hyper])
fwrite(r13, file.path(OD, "R13_exact_repeats.csv")); fwrite(vt, file.path(OD, "R13_variant_table.csv"))
writeLines(format(Sys.time()), file.path(OD, "R13_done.txt"))
cat("\nDone.\n"); sink()
