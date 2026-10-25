# ==============================================================================
# THIS IS YOUR ORIGINAL SCRIPT, UNCHANGED, WITH EXACTLY ONE FIX APPLIED.
#
# What's identical to your original:
#   - No MAXMISS override (extract_f2 uses the package default)
#   - No DIAGNOSE_POPS block
#   - No merging of outgroup_pops into right_fix
#   - current_right <- setdiff(all_model_pops, c(target_pop, current_sources))
#     (your original large-right-set logic, byte-for-byte)
#
# The ONE change, in the ROTATION branch, inside the `if (w_pass && z_pass &&
# se_pass)` block: final_p_val/final_chisq are now read from fit_check$pop
# (the model actually just tested) instead of promising_runs$p[i]/chisq[i]
# (qpadm_rotate()'s own fit, which only ever sees right_fix - 5 populations -
# not the full current_right your feasibility check uses). That mismatch meant
# the number printed in the chart title could describe a different model than
# the weights printed below it. Nothing else changed: same models pass, same
# count of feasible charts, same everything except that one number per chart.
# ==============================================================================

library(admixtools)
library(ggplot2)
library(tidyverse)
library(patchwork) 

read_table2 <- readr::read_table

# Set your active working directory containing both datasets
setwd('/Users/syamantaksengupta/DocumentsSyamantaksMacBookPro14/DNAResearch/Admixtool_Stats_Projects/Genotype_Data/')

# ==============================================================================
# GLOBAL CONFIGURATION & DATA SOURCE SELECTOR
# ==============================================================================
# DATA_MODE Switch: 
#   - "PERSONAL": Uses your merged file, swaps "???", and temporarily handles Plink artifacts.
#   - "AADR": Direct extraction from the complete background reference dataset.
DATA_MODE      <- "PERSONAL"

# Define prefixes for both possible data streams
PERSONAL_PREFIX <- "Abhijit_classic_merged"
AADR_PREFIX     <- "aadr_v62.0_1240K_public" # Change this to match your exact AADR file triad prefix

# Target Population Sample Selection
#   - If PERSONAL: e.g., "Syamantak"
#   - If AADR: e.g., "S_Bengali-1.DG" or a pooled group name like "Bengali.DG"
target_pop     <- "Abhijit"

# ENGINE RUN MODE: "STANDARD" for a fixed model or "ROTATION" for automated multi-model discovery
EXECUTION_MODE <- "STANDARD"

# FEASIBILITY USER FILTER CONSTRAINTS (Applies to ROTATION mode)
MIN_SOURCES       <- 3
MUST_HAVE_SOURCES <- c("Russia_LBA_Srubnaya_Alakul.SG") # Set to c() if no requirements
# MUST_HAVE_SOURCES <- c()

z_pass_thd = 2
se_pass_thd = 0.07

# ==============================================================================
# STEP 1: CONDITIONAL GENOTYPE FILE PRE-PROCESSING BLOCK
# ==============================================================================
if (DATA_MODE == "PERSONAL") {
  message("🧬 Mode Selected: PERSONAL SAMPLE PROCESSING")
  active_prefix <- PERSONAL_PREFIX
  
  # Direct string replacement of "???" in the individual file
  ind_file_path <- paste0("./", active_prefix, ".ind")
  if (file.exists(ind_file_path)) {
    ind_lines <- readLines(ind_file_path)
    fixed_lines <- gsub("???", target_pop, ind_lines, fixed = TRUE)
    writeLines(fixed_lines, con = ind_file_path)
    message("-> Success: Placeholder '???' swapped for target '", target_pop, "' inside .ind file.")
  } else {
    stop(paste("CRITICAL: Individual file missing at:", ind_file_path))
  }
  
  # Temporarily isolate PLINK .fam file to enforce EIGENSTRAT block reading
  fam_file_path <- paste0("./", active_prefix, ".fam")
  hidden_fam_path <- paste0("./", active_prefix, ".fam.bak")
  if (file.exists(fam_file_path)) {
    file.rename(fam_file_path, hidden_fam_path)
    message("-> Success: Temporarily isolated .fam artifact file.")
  }
  
} else if (DATA_MODE == "AADR") {
  message("🏛️ Mode Selected: AADR DATABASE DIRECT EXTRACTION")
  active_prefix <- AADR_PREFIX
  # Double-check that files exist before compiling parameters
  if (!file.exists(paste0("./", active_prefix, ".geno"))) {
    stop(paste0("CRITICAL: Could not find AADR genotype files with prefix: ", active_prefix))
  }
} else {
  stop("Invalid selection for DATA_MODE. Please specify either 'PERSONAL' or 'AADR'.")
}

# ==============================================================================
# STEP 2: COHORT CONFIGURATION PANELS
# ==============================================================================
# V62
# source_pops   <- c("Iran_ShahrISokhta_BA2.AG", "Russia_LBA_Srubnaya_Alakul.SG", "ONG.SG", "Iran_TepeHissar_C.AG") #Distal
# source_pops   <- c("Turkmenistan_C_Parkhai.AG", "Russia_LBA_Srubnaya_Alakul.SG", "ONG.SG", "Han.DG") #Distal
source_pops   <- c("Iran_ShahrISokhta_BA2.AG", "Russia_LBA_Srubnaya_Alakul.SG", "ONG.SG", "Han.DG", "Morocco_Iberomaurusian.AG") #Distal
outgroup_pops <- c("Mbuti.DG", "Russia_Kostenki14_UP.SG", "Russia_MA1_UP.SG",
                   "Papuan.DG", "Karitiana.DG", "Ami.DG", "Dai.DG",
                   "Luxembourg_Mesolithic.DG", "Georgia_Kotias_Mesolithic.SG", "Iran_GanjDareh_N.AG",
                   "Turkey_Marmara_Barcin_N.AG")
# source_pops <- c(
#   "Turkey_Marmara_Barcin_N.AG", 
#   "Russia_Samara_EBA_Yamnaya.AG", 
#   "Yoruba.DG",                  # Replaces ONG.SG to capture West African ancestry
#   # "Karitiana.DG",               # Replaces Han.DG to capture Amerindian ancestry
#   "Morocco_Iberomaurusian.AG"
# ) #Distal #Syamantak
# source_pops   <- c("Yadava.DG", "Basque.DG", "Burmese.DG") #Proximal
# source_pops   <- c("Pakistan_Barikot_IA.AG", "ONG.SG", "England_Medieval_Jewish.SG") #Proximal
# source_pops   <- c("Pakistan_Barikot_Medieval_2.AG", "ONG.SG", "Spain_SE_Iberia_CA.AG") #Proximal
# source_pops   <- c("Brahmin.DG", "Kazakhstan_Saka_IA.AG", "Nepal_Mustang_MiddleKingdoms.AG") #Modern
# outgroup_pops <- c("Mbuti.DG", "Russia_Kostenki14_UP.SG", "Karitiana.DG", "Papuan.DG",
#                    "Russia_UstIshim_IUP.DG", "Ami.DG", "Dai.DG", "Iran_GanjDareh_N.AG", "Turkey_Central_Boncuklu_PPN.WGC.SG")

# outgroup_pops <- c("Mbuti.DG", "Russia_MA1_UP.SG", "Russia_Kostenki14_UP.SG", "Karitiana.DG", "Papuan.DG",
#                    "Russia_UstIshim_IUP.DG", "Ami.DG", "Dai.DG", "Italy_Epigravettian.SG",
#                    "Iran_GanjDareh_N.AG", "Georgia_Kotias_Mesolithic.SG")
# source_pops   <- c("Bengali.DG", "Portugal_Conimbriga_Roman.SG") #Proximal

# outgroup_pops <- c("Mbuti.DG", "Russia_MA1_UP.SG", "Russia_Kostenki14_UP.SG", "Karitiana.DG", "Papuan.DG",
#                    "Russia_UstIshim_IUP.DG", "Ami.DG", "Dai.DG", "Italy_Epigravettian.SG",
#                    "Iran_GanjDareh_N.AG", "Georgia_Kotias_Mesolithic.SG", "Turkey_Central_Boncuklu_PPN.AG", "Turkey_Marmara_Barcin_N.DG")


# # Distal model
# source_pops <- c(
#   "Luxembourg_Mesolithic.AG",        # WHG stream
#   "Turkey_Marmara_Barcin_N.AG",                     # Anatolian Neolithic / EEF stream
#   "Russia_Samara_EBA_Yamnaya.AG",    # Steppe pastoralist stream
#   "Yoruba.DG",                       # deep West African stream
#   "Mixe.DG"                          # deep Native American stream
# )
# 
# outgroup_pops <- c(
#   "Mbuti.DG",
#   "Papuan.DG",
#   "ONG.SG",
#   "Han.DG",
#   "Russia_Kostenki14_UP.SG",
#   "Russia_UstIshim_IUP.DG",
#   "Israel_Natufian.AG",
#   "Morocco_Iberomaurusian.AG"
# )

# outgroup_pops <- c(
#   "Mbuti.DG", 
#   "Ami.DG", 
#   "ONG.SG", 
#   "Russia_UstIshim_IUP.DG", 
#   "Papuan.DG", 
#   "Karitiana.DG",
#   "Ethiopia_4500BP.SG", 
#   "Spain_Magdalenian_contam.AG",              # Deep Western European hunter-gatherer contrast
#   "Czechia_Gravettian.AG.BY.AA",           # Upper Paleolithic European contrast
#   "Georgia_Kotias_Mesolithic.SG",           # Caucasus hunter-gatherer contrast to separate Steppe/Iran
#   "Israel_Natufian.AG"               # Near Eastern baseline contrast
# )

right_fix       <- c("Mbuti.DG", "Russia_Kostenki14_UP.SG", "Karitiana.DG", "Papuan.DG", "Russia_UstIshim_IUP.DG")
left_right_pool <- c("Iran_ShahrISokhta_BA2.AG", "Russia_LBA_Srubnaya_Alakul.SG", "ONG.SG", "Han.DG", "Iran_GanjDareh_N.AG", "Georgia_Kotias_Mesolithic.SG", "Morocco_Iberomaurusian.AG")
# left_right_pool <- c("Iran_ShahrISokhta_BA2.AG", "Russia_LBA_Srubnaya_Alakul.SG", "ONG.SG", "Iran_GanjDareh_N.AG",
#                      "Georgia_Kotias_Mesolithic.SG", "Spain_Islamic.AG", "Israel_Natufian.AG", "Jordan_PPNB.AG", "Morocco_Iberomaurusian.AG")
# left_right_pool <- c("Spain_IA.AG", "CanaryIslands_Guanche.SG", "Germany_Medieval_Jewish.AG", "England_Medieval_Jewish.SG", "Iran_GanjDareh_N.AG", "Georgia_Kotias_Mesolithic.SG", "Spain_Islamic.AG")


all_model_pops <- unique(c(target_pop, source_pops, outgroup_pops, right_fix, left_right_pool))

# ==============================================================================
# STEP 3: NATIVE EIGENSTRAT F2 BLOCK EXTRACTION
# ==============================================================================
f2_output_dir <- paste0("./f2_stats_", active_prefix)
message("\nExtracting f2-statistics blocks from selected data tracks...")

extract_f2(
  pref = active_prefix,
  outdir = f2_output_dir,
  pops = all_model_pops,
  maxmem = 4000,          
  auto_only = FALSE,      
  afprod = TRUE,
  overwrite = TRUE        
)

# ==============================================================================
# STEP 4: DATA-TRACK ENVIRONMENT CLEANUP
# ==============================================================================
if (DATA_MODE == "PERSONAL" && file.exists(hidden_fam_path)) {
  file.rename(hidden_fam_path, fam_file_path)
  message("Cleanup: Re-linked original dataset .fam file mapping.")
}

# ==============================================================================
# STEP 5: LOAD PRECOMPUTED SUMMARY BLOCKS
# ==============================================================================
message("Loading precomputed data metrics summary frames into memory...")
f2_data <- f2_from_precomp(f2_output_dir)

# ==============================================================================
# ANALYSIS PIPELINE ENGINE
# ==============================================================================
if (EXECUTION_MODE == "STANDARD") {
  message("Running Standard Single Model Configuration Analysis & Donut Rendering...")
  
  results <- qpadm(data = f2_data, left = source_pops, right = outgroup_pops, target = target_pop)
  
  final_p_val  <- results$pop %>% filter(str_detect(pat, "^0+$")) %>% pull(p)
  final_chisq  <- results$pop %>% filter(str_detect(pat, "^0+$")) %>% pull(chisq)
  
  p_pass      <- (final_p_val >= 0.05)
  z_pass      <- all(abs(results$weights$z) >= z_pass_thd)
  weight_pass <- all(results$weights$weight >= 0)
  se_pass     <- all(results$weights$se <= se_pass_thd) 
  
  model_is_feasible <- p_pass && z_pass && weight_pass && se_pass
  
  fail_reasons <- c()
  if (!p_pass)      fail_reasons <- c(fail_reasons, paste0("P-Value (", sprintf("%.5f", final_p_val), ") < 0.05"))
  if (!z_pass)      fail_reasons <- c(fail_reasons, "One or more source Z-scores < 2")
  if (!weight_pass) fail_reasons <- c(fail_reasons, "One or more ancestry percentages are negative (< 0%)")
  if (!se_pass)     fail_reasons <- c(fail_reasons, "One or more Standard Errors > 7%")
  
  if (model_is_feasible) {
    status_text <- "🟢 STATUS: FEASIBLE (PASS)"
    subtitle_color <- "#1E8449"
  } else {
    raw_reason  <- paste0("Reason: ", paste(fail_reasons, collapse = " & "))
    status_text <- paste0("🔴 STATUS: INFEASIBLE (FAIL)\n", str_wrap(raw_reason, width = 70))
    subtitle_color <- "#C0392B"
  }
  
  outgroup_string <- paste(outgroup_pops, collapse = ", ")
  wrapped_footer  <- paste0("Reference Populations (Right Outgroups):\n", str_wrap(outgroup_string, width = 90))
  
  donut_data <- results$weights %>%
    mutate(
      percentage = weight * 100,
      se_percent = se * 100,
      is_z_failed = abs(z) < z_pass_thd,
      is_negative = percentage < 0,
      is_se_failed = se > se_pass_thd, 
      text_color  = if_else(is_z_failed | is_negative | is_se_failed, "#C0392B", "#1E8449"), 
      base_text   = paste0(left, ": ", sprintf("%.2f%%", percentage), " ± ", sprintf("%.2f%%", se_percent)),
      legend_label_raw = case_when(
        is_negative  ~ paste0(base_text, " (Z = ", sprintf("%.2f", z), ") [NEGATIVE: Infeasible]"),
        is_z_failed  ~ paste0(base_text, " (Z = ", sprintf("%.2f", z), ") [LOW Z: Infeasible]"),
        is_se_failed ~ paste0(base_text, " (Z = ", sprintf("%.2f", z), ") [HIGH SE: Infeasible]"),
        TRUE         ~ paste0(base_text, " (Z = ", sprintf("%.2f", z), ")")
      )
    ) %>%
    arrange(desc(percentage)) %>%
    mutate(legend_label = factor(legend_label_raw, levels = legend_label_raw))
  
  label_colors <- deframe(donut_data %>% select(legend_label_raw, text_color))
  
  plt <- ggplot(donut_data, aes(x = 3, y = pmax(percentage, 0), fill = legend_label)) + 
    geom_col(color = "black", size = 0.6, width = 1) +
    coord_polar(theta = "y", start = 0) +
    xlim(0.5, 3.5) +
    theme_void(base_size = 12) +
    scale_fill_brewer(palette = "Set2") +
    labs(
      title = paste0("Target Population: ", target_pop),
      subtitle = paste0("Admixture Proportions (Chi-Squared: ", round(final_chisq, 2), ", P-Value: ", sprintf("%.8f", final_p_val), ")\n", status_text),
      fill = "Admixture Proportions",
      caption = wrapped_footer
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14, margin = margin(b = 2)),
      plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 10, color = subtitle_color, margin = margin(b = 15), lineheight = 1.3),
      plot.caption = element_text(hjust = 0.5, size = 8.5, color = "#444444", face = "italic", lineheight = 1.1, margin = margin(t = 15)),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 11, hjust = 0),
      legend.text = element_text(family = "mono", size = 9.5),
      plot.margin = margin(20, 20, 20, 20)
    ) +
    guides(fill = guide_legend(override.aes = list(color = "black"), label.theme = element_text(family = "mono", size = 9.5, color = label_colors)))
  
  output_filename <- paste0("./", target_pop, "_qpadm_standard_donut.png")
  ggsave(output_filename, plot = plt, width = 11.5, height = 5.5, dpi = 300, bg = "white")
  message("Success! Standard diagnostic donut chart saved as: ", output_filename)
  
} else if (EXECUTION_MODE == "ROTATION") {
  message("Running Multi-Model Exploration Rotation Engine...")
  
  rotation_results <- qpadm_rotate(f2_data, leftright = left_right_pool, rightfix = right_fix, target = target_pop)
  all_rotation_models <- as_tibble(rotation_results)
  
  message("Screening and validating all ", nrow(all_rotation_models), " models to find feasible configurations...")
  
  promising_runs <- all_rotation_models %>% 
    filter(p >= 0.05) %>%
    arrange(desc(p))
  
  donut_plots_list <- list()
  
  if (nrow(promising_runs) > 0) {
    for (i in 1:nrow(promising_runs)) {
      current_sources <- promising_runs$left[[i]]
      
      # Filter A: Minimum number of source populations required
      if (length(current_sources) < MIN_SOURCES) next
      
      # Filter B: Presence of mandatory populations
      if (length(MUST_HAVE_SOURCES) > 0) {
        if (!all(MUST_HAVE_SOURCES %in% current_sources)) next
      }
      
      current_right <- setdiff(all_model_pops, c(target_pop, current_sources))
      
      fit_check <- qpadm(
        data   = f2_data,
        left   = current_sources,
        right  = current_right,
        target = target_pop
      )
      
      w_pass  <- all(fit_check$weights$weight >= 0)
      z_pass  <- all(abs(fit_check$weights$z) >= z_pass_thd)
      se_pass <- all(fit_check$weights$se <= se_pass_thd) 
      
      if (w_pass && z_pass && se_pass) {
        # FIX: read p/chisq from fit_check itself - the model actually tested with
        # the full current_right set - rather than from promising_runs[i], which is
        # qpadm_rotate()'s own fit using only right_fix. Those two differ whenever
        # current_right pulls in more populations than right_fix alone (as it does
        # here, via outgroup_pops), so the old version could show a p-value/chisq
        # that didn't match the weights sitting right next to it in the same chart.
        rank0_row   <- fit_check$pop %>% filter(str_detect(pat, "^0+$"))
        final_p_val <- rank0_row %>% pull(p)
        final_chisq <- rank0_row %>% pull(chisq)
        
        outgroup_string <- paste(current_right, collapse = ", ")
        wrapped_footer  <- paste0("Right Outgroups:\n", str_wrap(outgroup_string, width = 65))
        
        donut_data <- fit_check$weights %>%
          mutate(
            percentage = weight * 100,
            se_percent = se * 100,
            text_color  = "#030303",
            base_text   = paste0(left, ": ", sprintf("%.2f%%", percentage), " ± ", sprintf("%.2f%%", se_percent)),
            legend_label_raw = paste0(base_text, " (Z = ", sprintf("%.2f", z), ")")
          ) %>%
          arrange(desc(percentage)) %>%
          mutate(legend_label = factor(legend_label_raw, levels = legend_label_raw))
        
        label_colors <- deframe(donut_data %>% select(legend_label_raw, text_color))
        
        plt <- ggplot(donut_data, aes(x = 3, y = percentage, fill = legend_label)) + 
          geom_col(color = "black", size = 0.4, width = 1) +
          coord_polar(theta = "y", start = 0) +
          xlim(0.5, 3.5) +
          theme_void(base_size = 9) + 
          scale_fill_brewer(palette = "Set2") +
          labs(
            title = paste0("Feasible Model Rank #", length(donut_plots_list) + 1),
            subtitle = paste0("Chi\u00b2: ", round(final_chisq, 1), " | P-Value: ", sprintf("%.5f", final_p_val)),
            fill = "Proportions",
            caption = wrapped_footer
          ) +
          theme(
            plot.title = element_text(face = "bold", hjust = 0.5, size = 11, margin = margin(b = 1)),
            plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 8.5, color = "#1E8449", margin = margin(b = 6)),
            plot.caption = element_text(hjust = 0.5, size = 6.5, color = "#555555", face = "italic", lineheight = 1.0, margin = margin(t = 6)),
            legend.position = "right",
            legend.title = element_text(face = "bold", size = 8, hjust = 0),
            legend.text = element_text(family = "mono", size = 7),
            plot.margin = margin(10, 10, 10, 10)
          ) +
          guides(fill = guide_legend(override.aes = list(size = 3, color = "black"), label.theme = element_text(family = "mono", size = 7, color = label_colors)))
        
        donut_plots_list[[length(donut_plots_list) + 1]] <- plt
      }
    }
  }
  
  # ==============================================================================
  # COMPILATION & VISUALIZATION RENDERING
  # ==============================================================================
  total_feasible <- length(donut_plots_list)
  
  if (total_feasible > 0) {
    message("Stitching ", total_feasible, " feasible donut charts into a unified matrix layout...")
    
    num_cols <- if (total_feasible == 1) 1 else 2
    
    criteria_sub <- paste0("Source Dataset: ", DATA_MODE, " (", active_prefix, ") | Min Sources = ", MIN_SOURCES)
    if (length(MUST_HAVE_SOURCES) > 0) {
      criteria_sub <- paste0(criteria_sub, " | Must Include = [", paste(MUST_HAVE_SOURCES, collapse=", "), "]")
    }
    
    combined_canvas <- wrap_plots(donut_plots_list, ncol = num_cols) +
      plot_annotation(
        title = paste0("Consolidated Feasible qpAdm Rotation Models for: ", target_pop),
        subtitle = paste0("Displaying valid configurations (P-Value \u2265 0.05, Absolute Z \u2265 ", z_pass_thd, ", No Negative Coefficients, Max SE \u2264 ",  se_pass_thd, "%, \n", criteria_sub),
        theme = theme(
          plot.title = element_text(face = "bold", size = 14, hjust = 0.5, color = "#111111", margin = margin(b = 2)),
          plot.subtitle = element_text(size = 10, face = "italic", hjust = 0.5, color = "#555555", margin = margin(b = 10), lineheight = 1.2)
        )
      )
    
    output_filename <- paste0("./", target_pop, "_qpadm_rotation_all_donuts.png")
    
    calculated_rows   <- ceiling(total_feasible / num_cols)
    calculated_width  <- if (num_cols == 1) 11 else 20
    calculated_height <- max(5.5, calculated_rows * 4.5)
    
    ggsave(output_filename, plot = combined_canvas, width = calculated_width, height = calculated_height, dpi = 300, bg = "white")
    message("Success! The consolidated multi-donut canvas sheet has been saved to: ", output_filename)
    
  } else {
    cat("\n⚠️ No fully feasible models passed your multi-layered constraints.\n")
    cat("Total raw combinations evaluated by rotation loop:", nrow(all_rotation_models), "\n")
  }
}
