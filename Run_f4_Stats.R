library(admixtools)
library(dplyr)

setwd('/Users/syamantaksengupta/DocumentsSyamantaksMacBookPro14/DNAResearch/Admixtool_Stats_Projects/Genotype_Data/')

# ==============================================================================
# CONFIGURATION
# ==============================================================================
# ------------------------------------------------------------------------------
# REFERENCE RELEASE SELECTOR
# ------------------------------------------------------------------------------
# Drives both the merged file that is read AND the population labels, because
# AADR renames groups between releases and extract_f2() drops anything it cannot
# find WITHOUT erroring. A silently shrunken panel looks like a result.
#
#   "v62"       -> merge built against aadr_v62.0_<HO|1240K>_public
#   "v66_2M"    -> merge built against v66.2M_compatibility.aadr.PUB.pack
#   "v66_1240K" -> merge built against aadr_v66.0_1240K_public
REFERENCE_RELEASE <- "v66_2M"

# 1 for HO, 2 for 1240K.  Applies to the "v62" release only.
DATASET_CHOICE <- "2"

# Base name used by the merge script, before its release tag.
PERSONAL_BASE <- "Abhijit_classic"

# Set to a literal prefix to bypass release-tagged naming entirely
# (e.g. for merges made before output tagging was introduced).
PERSONAL_PREFIX_OVERRIDE <- NULL   # e.g. "Abhijit_classic_merged"

# The comparison being made is:   f4(Mbuti, X ; CONTROL , TARGET)
#   TARGET  = the individual you are testing
#   CONTROL = the baseline population it is being compared against
# Swap these to re-point the whole script; nothing else needs editing.
target_pop  <- "Abhijit"
control_pop <- "Bengali.DG"

# Stop before extraction if any requested population is absent from the .ind,
# instead of letting extract_f2() drop it quietly.
VALIDATE_POPS <- TRUE

# Minimal panel mode: drop PANEL B and keep only EEF + WHG + the target and
# control. Far fewer populations means a far larger SNP intersection, which is
# what you want when the question is specifically "is there European ancestry"
# and the full panel is costing you half your SNPs.
MINIMAL_PANEL <- FALSE

# ==============================================================================
# RESOLVE RELEASE -> PREFIX, LABELS, OUTPUT NAMES
# ==============================================================================
dataset_name <- if (DATASET_CHOICE == "1") "HO" else "1240K"

ref_cfg <- switch(
  REFERENCE_RELEASE,
  "v62"       = list(label = paste0("v62_", dataset_name)),
  "v66_2M"    = list(label = "v66_2M"),
  "v66_1240K" = list(label = "v66_1240K"),
  stop(paste0("Unknown REFERENCE_RELEASE: '", REFERENCE_RELEASE,
              "'. Use \"v62\", \"v66_2M\" or \"v66_1240K\"."))
)

active_prefix <- if (!is.null(PERSONAL_PREFIX_OVERRIDE)) {
  PERSONAL_PREFIX_OVERRIDE
} else {
  paste0(PERSONAL_BASE, "_", ref_cfg$label, "_merged")
}

report_file <- paste0("./", target_pop, "_vs_", control_pop,
                      "_", ref_cfg$label, "_f4_report.txt")

message("==============================================================")
message(" Reference release : ", REFERENCE_RELEASE, "  (", ref_cfg$label, ")")
message(" Active prefix     : ", active_prefix)
message(" Test              : f4(Mbuti.DG, X ; ", control_pop, ", ", target_pop, ")")
message("==============================================================")

# ==============================================================================
# TEST PANELS  (per release)
# ==============================================================================
# PANEL A - ancestry components.
# These are the ones that answer "which component is the excess made of".
# WHG is the discriminator: Iranian-related and AASI carry none, and Steppe_MLBA
# only a trace via its EEF fraction. A genuinely European source shows excess in
# BOTH EEF and WHG; cline position shows excess in CHG/Steppe with flat WHG.
#
# Known v62 -> v66 renames affecting these panels:
#   Turkey_Marmara_Barcin_N.AG -> Turkey_N.AG   (coarser: 29 individuals,
#                                                NOT a like-for-like swap)
#   Russia_MA1_UP.SG           -> Russia_Malta_UP.SG

if (REFERENCE_RELEASE == "v62") {
  
  EEF_POP <- "Turkey_Marmara_Barcin_N.AG"
  ANE_POP <- "Russia_MA1_UP.SG"
  
} else {   # v66_2M and v66_1240K share the v66 naming scheme
  
  EEF_POP <- "Turkey_N.AG"
  ANE_POP <- "Russia_Malta_UP.SG"
}

component_pops <- c(
  EEF_POP,                           # EEF  (Anatolian Neolithic)
  "Luxembourg_Mesolithic.DG",        # WHG
  "Georgia_Kotias_Mesolithic.SG",    # CHG
  "Iran_GanjDareh_N.AG",             # Iranian Neolithic
  "Russia_LBA_Srubnaya_Alakul.SG",   # Steppe MLBA
  ANE_POP,                           # ANE
  "ONG.SG"                           # AASI proxy
)

# PANEL B - candidate historical / modern source populations.
# These labels happen to be stable across v62 and v66; verify if you add more.
candidate_pops <- c(
  "Spain_Islamic.AG", "Portugal_MonteDaNora_LateRoman.SG",
  "England_EarlyMedieval_Saxon.AG", "Sweden_Viking.SG",
  "Italy_Sicily_IA.AG", "France_SouthEast_IA2.AG",
  "CanaryIslands_Guanche.SG", "Morocco_Iberomaurusian.AG",
  "BedouinA.DG", "BedouinB.DG",
  "Basque.DG", "Spanish.DG",
  "Burmese.DG", "Mixe.DG", "Yoruba.DG"
)

if (MINIMAL_PANEL) {
  component_pops <- c(EEF_POP, "Luxembourg_Mesolithic.DG")
  candidate_pops <- character(0)
  message("MINIMAL_PANEL on: EEF + WHG only, for maximum SNP overlap.")
}

test_pops <- unique(c(component_pops, candidate_pops))
f4_pops   <- unique(c("Mbuti.DG", control_pop, target_pop, test_pops))

# ==============================================================================
# POPULATION LABEL VALIDATION
# ==============================================================================
if (VALIDATE_POPS) {
  ind_path <- paste0("./", active_prefix, ".ind")
  if (file.exists(ind_path)) {
    ind_tbl   <- read.table(ind_path, stringsAsFactors = FALSE,
                            colClasses = "character", fill = TRUE)
    available <- unique(trimws(ind_tbl[[ncol(ind_tbl)]]))
    missing   <- setdiff(f4_pops, available)
    
    if (length(missing) > 0) {
      message("\n!! Populations NOT found in ", basename(ind_path), ":")
      for (m in missing) message("     ", m)
      message("   Release in use: ", REFERENCE_RELEASE,
              " - check the label block above.\n")
      stop("Aborting: ", length(missing), " population(s) missing. ",
           "Set VALIDATE_POPS <- FALSE to run anyway.")
    } else {
      message("Population check: all ", length(f4_pops), " labels found.")
    }
  } else {
    stop(paste0("Merged .ind not found at ", ind_path,
                "\nExpected a merge built against release '", REFERENCE_RELEASE,
                "'. Either run the merge script with that release, or set",
                " PERSONAL_PREFIX_OVERRIDE."))
  }
}

# ==============================================================================
# F2 EXTRACTION
# ==============================================================================
# Temporarily hide the small single-sample PLINK .fam so extract_f2() can only
# find the merged EIGENSTRAT trio (.geno/.snp/.ind) - without this, it picks the
# PLINK fileset instead, which contains only the target and no reference pops.
fam_file_path    <- paste0("./", active_prefix, ".fam")
hidden_fam_path  <- paste0("./", active_prefix, ".fam.bak")
if (file.exists(fam_file_path)) {
  file.rename(fam_file_path, hidden_fam_path)
}

# Release-tagged so a v62 and a v66 extraction do not collide
f2_output_dir <- paste0("./f2_stats_f4test_", ref_cfg$label)
extract_f2(
  pref = active_prefix,
  outdir = f2_output_dir,
  pops = f4_pops,
  maxmem = 4000,
  auto_only = FALSE,
  afprod = TRUE,
  overwrite = TRUE
)

# Restore the .fam file so your main qpAdm script still works normally afterward.
if (file.exists(hidden_fam_path)) {
  file.rename(hidden_fam_path, fam_file_path)
}

f2_data <- f2_from_precomp(f2_output_dir)

# ==============================================================================
# SNP AND BLOCK ACCOUNTING
# ==============================================================================
get_snp_block_info <- function(f2_blocks, outdir) {
  n_blocks <- NA_integer_; n_snps <- NA_real_; src <- "unavailable"
  
  d <- tryCatch(dim(f2_blocks), error = function(e) NULL)
  if (!is.null(d) && length(d) >= 3) n_blocks <- as.integer(d[3])
  
  bl_path <- file.path(outdir, "block_lengths.rds")
  if (is.na(n_snps) && file.exists(bl_path)) {
    bl <- tryCatch(readRDS(bl_path), error = function(e) NULL)
    if (!is.null(bl) && is.numeric(bl)) {
      n_snps <- sum(bl, na.rm = TRUE)
      if (is.na(n_blocks)) n_blocks <- length(bl)
      src <- "block_lengths.rds"
    }
  }
  if (is.na(n_snps)) {
    for (a in c("block_lengths", "counts", "nsnps")) {
      v <- tryCatch(attr(f2_blocks, a), error = function(e) NULL)
      if (!is.null(v) && is.numeric(v)) {
        n_snps <- sum(v, na.rm = TRUE); src <- paste0("attr(", a, ")"); break
      }
    }
  }
  if (is.na(n_snps) && exists("count_snps")) {
    v <- tryCatch(count_snps(f2_blocks), error = function(e) NULL)
    if (!is.null(v) && is.numeric(v)) {
      n_snps <- if (is.matrix(v)) max(v, na.rm = TRUE) else sum(v, na.rm = TRUE)
      src <- "count_snps()"
    }
  }
  list(blocks = n_blocks, snps = n_snps, source = src)
}

snp_info    <- get_snp_block_info(f2_data, f2_output_dir)
block_label <- if (is.na(snp_info$blocks)) "Blocks: NA" else paste0("Blocks: ", snp_info$blocks)
snp_label   <- if (is.na(snp_info$snps)) {
  "SNPs: not reported by this admixtools build"
} else {
  paste0("SNPs: ", format(round(snp_info$snps), big.mark = ","))
}
message("Data scale -> ", block_label, "  ", snp_label, "  [via ", snp_info$source, "]")

# ==============================================================================
# F4 TEST
# ==============================================================================
# f4(Mbuti, X ; CONTROL, TARGET)
#
# Sign convention: POSITIVE means the TARGET shares more drift with X than the
# CONTROL does - i.e. the target is enriched for X-related ancestry.
# NEGATIVE means the control is the enriched one.
# |Z| >= 3 is the usual bar; treat 2-3 as suggestive only.

f4_results <- f4(
  data = f2_data,
  pop1 = "Mbuti.DG",
  pop2 = test_pops,
  pop3 = control_pop,
  pop4 = target_pop
)

f4_tidy <- as_tibble(f4_results) %>%
  mutate(
    panel = if_else(pop2 %in% component_pops, "COMPONENT", "CANDIDATE"),
    verdict = case_when(
      abs(z) >= 3 & est > 0 ~ paste0("excess in ", target_pop),
      abs(z) >= 3 & est < 0 ~ paste0("excess in ", control_pop),
      abs(z) >= 2           ~ "suggestive only",
      TRUE                  ~ "no difference"
    )
  ) %>%
  arrange(panel, desc(abs(z)))

print(f4_tidy, n = Inf)

# ==============================================================================
# PER-COMPONENT BREAKDOWN - one statistic at a time
# ==============================================================================
# Same numbers as PANEL A above, printed individually so each component can be
# read on its own. Uses the configured target_pop / control_pop, so this stays
# in step when you re-point the script at a different individual.

component_labels <- setNames(
  c("EEF  (Anatolian Neolithic)",
    "WHG  <- discriminator",
    "CHG",
    "Iranian Neolithic",
    "Steppe MLBA",
    "ANE",
    "AASI"),
  c(EEF_POP,
    "Luxembourg_Mesolithic.DG",
    "Georgia_Kotias_Mesolithic.SG",
    "Iran_GanjDareh_N.AG",
    "Russia_LBA_Srubnaya_Alakul.SG",
    ANE_POP,
    "ONG.SG")
)

run_component_loop <- function() {
  for (x in component_pops) {
    lab <- if (x %in% names(component_labels)) component_labels[[x]] else ""
    cat("\n### ", x, "   ", lab, "\n", sep = "")
    cat("    f4(Mbuti.DG, ", x, " ; ", control_pop, ", ", target_pop, ")\n", sep = "")
    res <- tryCatch(
      f4(f2_data, "Mbuti.DG", x, control_pop, target_pop),
      error = function(e) { cat("    [skipped: ", conditionMessage(e), "]\n", sep = ""); NULL }
    )
    if (!is.null(res)) print(res)
  }
}

cat("\n==================================================================\n")
cat(" PER-COMPONENT F4 BREAKDOWN\n")
cat("==================================================================\n")
run_component_loop()

# ==============================================================================
# REPORT EXPORT
# ==============================================================================
sink(report_file)

cat("====================================================================\n")
cat(" F4 ASYMMETRY REPORT\n")
cat(" Test:    f4(Mbuti.DG, X ;", control_pop, ",", target_pop, ")\n")
cat(" Target:  ", target_pop, "\n")
cat(" Control: ", control_pop, "\n")
cat(" Dataset: ", active_prefix, "\n")
cat(" Release: ", REFERENCE_RELEASE, "(", ref_cfg$label, ")\n")
cat(" Panel:   ", if (MINIMAL_PANEL) "MINIMAL (EEF + WHG)" else "FULL", "\n")
cat(" Time:    ", as.character(Sys.time()), "\n")
cat("====================================================================\n\n")

cat("--- DATA SCALE ---\n")
cat(" ", block_label, "\n")
cat(" ", snp_label, "\n")
cat("  SNP count source:", snp_info$source, "\n")
cat("  Populations extracted:", length(f4_pops), "\n\n")

cat("--- READING THIS ---\n")
cat("  est > 0 : ", target_pop, " is closer to X than ", control_pop, " is\n", sep = "")
cat("  est < 0 : ", control_pop, " is closer to X\n", sep = "")
cat("  |Z| >= 3 significant, 2-3 suggestive, < 2 no difference\n\n")
cat("  WHG (Luxembourg_Mesolithic) is the key discriminator.\n")
cat("  European ancestry  -> excess in BOTH EEF and WHG.\n")
cat("  Cline position     -> excess in CHG/Steppe, WHG flat.\n\n")

cat("--- PANEL A: ANCESTRY COMPONENTS ---\n")
print(f4_tidy %>% filter(panel == "COMPONENT") %>% select(-panel), n = Inf)
cat("\n")

cat("--- PANEL A, PER-COMPONENT BREAKDOWN ---\n")
run_component_loop()
cat("\n")

if (!MINIMAL_PANEL) {
  cat("--- PANEL B: CANDIDATE SOURCE POPULATIONS ---\n")
  print(f4_tidy %>% filter(panel == "CANDIDATE") %>% select(-panel), n = Inf)
  cat("\n")
}

cat("--- SIGNIFICANT RESULTS ONLY (|Z| >= 3) ---\n")
sig <- f4_tidy %>% filter(abs(z) >= 3)
if (nrow(sig) == 0) cat("  none\n") else print(sig, n = Inf)

sink()

message("Report written to: ", report_file)