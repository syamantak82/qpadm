# ==============================================================================
#  qpAdm Workbench - a Shiny front end for the AADR / ADMIXTOOLS2 pipeline
# ==============================================================================
#  Run with:   shiny::runApp("app.R")
#  Requires:   shiny, admixtools, dplyr, ggplot2, stringr, tibble
#  External:   plink, convertf, mergeit  (only for the MERGE workflow)
# ==============================================================================

library(shiny)
library(admixtools)
library(dplyr)
library(ggplot2)
library(stringr)
library(tibble)

# 23andMe raw files run to tens of MB; Shiny's default upload cap is 5 MB.
options(shiny.maxRequestSize = 250 * 1024^2)

# ------------------------------------------------------------------------------
# EDIT THIS ONCE: where your .geno/.snp/.ind files live
# ------------------------------------------------------------------------------
DATA_DIR <- "/Users/syamantaksengupta/DocumentsSyamantaksMacBookPro14/DNAResearch/Admixtool_Stats_Projects/Genotype_Data"

RELEASES <- list(
  "v62_1240K" = list(prefix = "aadr_v62.0_1240K_public", nice = "AADR v62 - 1240K"),
  "v62_HO"    = list(prefix = "aadr_v62.0_HO_public",    nice = "AADR v62 - Human Origins"),
  "v66_2M"    = list(prefix = "v66.2M_compatibility.aadr.PUB.pack",
                     nice = "AADR v66 - 2M compatibility"),
  "v66_1240K" = list(prefix = "aadr_v66.0_1240K_public", nice = "AADR v66 - 1240K")
)

PRESET_DIR <- file.path(DATA_DIR, "qpadm_presets")
UPLOAD_DIR <- file.path(DATA_DIR, "uploads")
dir.create(PRESET_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(UPLOAD_DIR, showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# REGIONAL TEMPLATES
# ==============================================================================
# Starting points, not answers. Each loads a defensible distal model for a
# region; edit the selections afterwards. Labels are written v62-style and
# translated for a v66 release by V66_RENAMES below. Anything the loaded
# dataset does not contain is dropped on Load and listed in the note, so a
# template never fails silently.
#
# Two rules the templates respect, and that are worth keeping if you edit them:
#
#   1. A population cannot be a source and an outgroup at once. Moving one into
#      the right set means taking it out of the left.
#   2. The right set must be able to SEE the distinctions the left set draws.
#      Separating WHG from Anatolian farmer ancestry needs both corners
#      represented among the outgroups, or qpAdm has no power to tell them
#      apart and will distribute the difference arbitrarily.
# ==============================================================================

V66_RENAMES <- c(
  "Russia_MA1_UP.SG"               = "Russia_Malta_UP.SG",
  "Russia_Kostenki14_UP.SG"        = "Russia_Kostenki_UP.SG",
  "Turkey_Marmara_Barcin_N.AG"     = "Turkey_N.AG",
  "Turkey_Central_Boncuklu_PPN.AG" = "Turkey_PPN.AG",
  "Nepal_Chokhopani_2800BP.SG"     = "Nepal_2800BP.SG",
  "India_RoopkundA.AG"             = "India_Roopkund-A.AG",
  "Bengali_Bangladesh.DG"          = "BEB.DG"
)

# Deep anchors shared by most right sets
.DEEP <- c("Mbuti.DG", "Russia_MA1_UP.SG", "Papuan.DG", "Karitiana.DG")

TEMPLATES <- list(
  
  "south_asian" = list(
    nice = "South Asian",
    note = paste("Iranian-related + Steppe + AASI + East Asian. Chokhopani is a",
                 "better East Asian proxy than Han for eastern South Asia, where",
                 "that ancestry is Tibeto-Burman rather than Han-like; Han as the",
                 "source leaves a residual that any West Eurasian population will",
                 "absorb."),
    left  = c("Iran_ShahrISokhta_BA2.AG", "Russia_LBA_Srubnaya_Alakul.SG",
              "ONG.SG", "Nepal_Chokhopani_2800BP.SG"),
    right = c(.DEEP, "Ami.DG", "Dai.DG", "Luxembourg_Mesolithic.DG",
              "Georgia_Kotias_Mesolithic.SG", "Iran_GanjDareh_N.AG",
              "Turkey_Marmara_Barcin_N.AG"),
    f4_tests = c("Turkey_Marmara_Barcin_N.AG", "Luxembourg_Mesolithic.DG",
                 "Georgia_Kotias_Mesolithic.SG", "Iran_GanjDareh_N.AG",
                 "Russia_LBA_Srubnaya_Alakul.SG", "ONG.SG")
  ),
  
  "north_european" = list(
    nice = "North European",
    note = paste("The standard three-way: WHG + Anatolian farmer + Steppe.",
                 "Yamnaya rather than Sintashta keeps the Steppe source free of",
                 "European farmer ancestry, which otherwise makes it collinear",
                 "with Barcin."),
    left  = c("Luxembourg_Mesolithic.DG", "Turkey_Marmara_Barcin_N.AG",
              "Russia_Yamnaya_Samara"),
    right = c(.DEEP, "Han.DG", "ONG.SG", "Ami.DG",
              "Georgia_Kotias_Mesolithic.SG", "Iran_GanjDareh_N.AG",
              "Israel_PPNB", "Ethiopia_4500BP.SG"),
    f4_tests = c("Luxembourg_Mesolithic.DG", "Turkey_Marmara_Barcin_N.AG",
                 "Russia_Yamnaya_Samara", "Georgia_Kotias_Mesolithic.SG")
  ),
  
  "west_european" = list(
    nice = "West European",
    note = paste("Same three sources as North European. Western populations",
                 "usually carry more WHG and less Steppe, so the difference",
                 "shows up in the weights rather than in the model."),
    left  = c("Luxembourg_Mesolithic.DG", "Turkey_Marmara_Barcin_N.AG",
              "Russia_Yamnaya_Samara"),
    right = c(.DEEP, "Han.DG", "ONG.SG", "Ami.DG",
              "Georgia_Kotias_Mesolithic.SG", "Iran_GanjDareh_N.AG",
              "Israel_PPNB", "Ethiopia_4500BP.SG"),
    f4_tests = c("Luxembourg_Mesolithic.DG", "Turkey_Marmara_Barcin_N.AG",
                 "Russia_Yamnaya_Samara", "Morocco_Iberomaurusian.AG")
  ),
  
  "south_european" = list(
    nice = "South European",
    note = paste("Adds a Levantine source, which southern Europe often needs and",
                 "northern Europe does not. To test North African ancestry, swap",
                 "Israel_PPNB for Morocco_Iberomaurusian rather than adding it -",
                 "the two are close enough to be collinear."),
    left  = c("Luxembourg_Mesolithic.DG", "Turkey_Marmara_Barcin_N.AG",
              "Russia_Yamnaya_Samara", "Israel_PPNB"),
    right = c(.DEEP, "Han.DG", "ONG.SG", "Ami.DG", "Dai.DG",
              "Georgia_Kotias_Mesolithic.SG", "Iran_GanjDareh_N.AG",
              "Ethiopia_4500BP.SG"),
    f4_tests = c("Morocco_Iberomaurusian.AG", "Israel_PPNB",
                 "Turkey_Marmara_Barcin_N.AG", "Luxembourg_Mesolithic.DG",
                 "Yoruba.DG")
  ),
  
  "east_asian" = list(
    nice = "East Asian",
    note = paste("Northern (Amur / Yellow River) against southern (Hoabinhian)",
                 "East Asian ancestry. Ancient East Asian label coverage is",
                 "thinner than Europe's - check the note for what survived."),
    left  = c("Russia_DevilsCave_N.SG", "China_YellowRiver_LN.AG",
              "Laos_Hoabinhian.SG"),
    right = c(.DEEP, "Luxembourg_Mesolithic.DG", "Iran_GanjDareh_N.AG",
              "Turkey_Marmara_Barcin_N.AG", "ONG.SG", "Ethiopia_4500BP.SG"),
    f4_tests = c("Ami.DG", "Dai.DG", "Han.DG", "ONG.SG", "Papuan.DG")
  ),
  
  "south_american" = list(
    nice = "South American (post-contact)",
    note = paste("Indigenous American + Iberian + West African. Proximal by",
                 "design, so read the weights as a description of recent",
                 "admixture, not as evidence about the sources themselves."),
    left  = c("Karitiana.DG", "Spanish.DG", "Yoruba.DG"),
    right = c("Mbuti.DG", "Russia_MA1_UP.SG", "Papuan.DG", "Han.DG", "ONG.SG", "Ami.DG",
              "Luxembourg_Mesolithic.DG", "Georgia_Kotias_Mesolithic.SG",
              "Iran_GanjDareh_N.AG", "Turkey_Marmara_Barcin_N.AG"),
    f4_tests = c("Spanish.DG", "Yoruba.DG", "Mixe.DG",
                 "Morocco_Iberomaurusian.AG")
  ),
  
  "components_f4" = list(
    nice = "Ancestry components (f4 panel)",
    note = paste("Not a qpAdm model - a right set plus the component panel for f4",
                 "asymmetry testing, so it leaves the sources empty. WHG is the",
                 "discriminator: Iranian-related and AASI carry none and Steppe",
                 "only a trace, so genuine European ancestry shows as excess in",
                 "BOTH Anatolian farmer and WHG, not one alone."),
    left  = character(0),
    right = c(.DEEP, "Han.DG", "Ami.DG", "Dai.DG", "ONG.SG"),
    f4_tests = c("Turkey_Marmara_Barcin_N.AG", "Luxembourg_Mesolithic.DG",
                 "Georgia_Kotias_Mesolithic.SG", "Iran_GanjDareh_N.AG",
                 "Russia_LBA_Srubnaya_Alakul.SG", "Russia_MA1_UP.SG", "ONG.SG")
  )
)

# Map a template's v62-style labels onto whatever the selected release calls them
translate_labels <- function(x, release_key) {
  if (!length(x)) return(x)
  if (!grepl("^v66", release_key)) return(x)
  hit <- x %in% names(V66_RENAMES)
  x[hit] <- unname(V66_RENAMES[x[hit]])
  x
}

# ==============================================================================
# HELPERS
# ==============================================================================

# These three take a full path prefix (directory + file stem), not a bare name,
# because a sample's files live in its own folder while the AADR reference
# stays in DATA_DIR.
read_pop_labels <- function(path) {
  ind <- paste0(path, ".ind")
  if (!file.exists(ind)) return(NULL)
  tbl <- try(read.table(ind, stringsAsFactors = FALSE,
                        colClasses = "character", fill = TRUE), silent = TRUE)
  if (inherits(tbl, "try-error") || ncol(tbl) < 1) return(NULL)
  sort(unique(trimws(tbl[[ncol(tbl)]])))
}

dataset_exists <- function(path) {
  all(file.exists(paste0(path, c(".geno", ".snp", ".ind"))))
}

# The f2 cache sits beside the dataset it was extracted from, so deleting a
# sample's folder takes its cache with it.
f2_dir_for <- function(path) {
  file.path(dirname(path), paste0("f2_", basename(path)))
}

# A sample name becomes a directory name, so it has to survive being one.
safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", trimws(as.character(x)))
  x <- sub("^[._]+", "", x)
  if (!nzchar(x)) "sample" else x
}

# ------------------------------------------------------------------------------
# External tool resolution.
#
# runApp() sets the working directory to the APP folder, not DATA_DIR, so a
# relative "./plink" does not resolve the way it does in the standalone scripts.
# RStudio on macOS also starts with a trimmed PATH that usually omits
# /opt/homebrew/bin, so a bare "mergeit" may be invisible too. This resolves a
# tool name against, in order: an absolute path, DATA_DIR, the PATH, and the
# usual install locations.
# ------------------------------------------------------------------------------
TOOL_SEARCH_DIRS <- c("/opt/homebrew/bin", "/usr/local/bin", "/usr/bin", "/bin",
                      "/opt/local/bin", "~/bin")

resolve_tool <- function(p) {
  if (is.null(p) || !nzchar(trimws(p))) return(NA_character_)
  p <- path.expand(trimws(p))
  
  if (grepl("^/", p)) {
    return(if (file.exists(p)) p else NA_character_)
  }
  
  bare <- sub("^\\./", "", p)
  
  cand <- file.path(DATA_DIR, bare)
  if (file.exists(cand)) return(normalizePath(cand, mustWork = FALSE))
  
  w <- suppressWarnings(Sys.which(basename(bare)))
  if (nzchar(w)) return(unname(w))
  
  for (d in path.expand(TOOL_SEARCH_DIRS)) {
    cc <- file.path(d, basename(bare))
    if (file.exists(cc)) return(cc)
  }
  NA_character_
}

# system2 wrapper that never throws: returns list(ok, out, status)
run_cmd <- function(bin, args, label, say) {
  exe <- resolve_tool(bin)
  if (is.na(exe)) {
    say("\nABORT: could not find '", bin, "' for step '", label, "'.")
    say("  Searched: absolute path, ", DATA_DIR, ", $PATH, ",
        paste(TOOL_SEARCH_DIRS, collapse = ", "))
    say("  Put the full path in the Tool paths box, e.g. ",
        file.path(DATA_DIR, "plink"))
    return(list(ok = FALSE, out = character(0), status = NA))
  }
  
  out <- tryCatch(
    suppressWarnings(system2(exe, args = args, stdout = TRUE, stderr = TRUE)),
    error = function(e) {
      say("\nERROR running ", label, " (", exe, "): ", conditionMessage(e))
      NULL
    })
  
  if (is.null(out)) return(list(ok = FALSE, out = character(0), status = NA))
  st <- attr(out, "status")
  if (is.null(st)) st <- 0L
  list(ok = identical(as.integer(st), 0L), out = as.character(out), status = st)
}

# ADMIXTOOLS2 writes one directory per population inside the f2 outdir, so the
# directory listing tells us which populations are already precomputed.
f2_available_pops <- function(outdir) {
  if (!dir.exists(outdir)) return(character(0))
  basename(list.dirs(outdir, recursive = FALSE, full.names = TRUE))
}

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

# ==============================================================================
# THEME
# ==============================================================================
# One palette table drives the page CSS, the donut and the PNG export, so the
# downloaded plot matches what is on screen. Pass/fail greens and reds are
# lightened for the dark theme: #1E8449 on near-black fails contrast badly,
# and these two colours carry the feasibility verdict, so they have to stay
# legible.
# ==============================================================================
THEMES <- list(
  LIGHT = list(
    bg = "#FFFFFF", panel = "#F7F7F7", fg = "#333333", muted = "#777777",
    border = "#DDDDDD", input_bg = "#FFFFFF", input_fg = "#333333",
    chip = "#EFEFEF", accent_bg = "#E8E8E8",
    btn_bg = "#FFFFFF", btn_hover = "#E6E6E6",
    primary = "#337AB7", primary_hover = "#286090", link = "#337AB7",
    pass = "#1E8449", fail = "#C0392B",
    pass_bg = "#E8F6EF", fail_bg = "#FDEDEC",
    caption = "#444444", outline = "black",
    pal = "Set2"
  ),
  DARK = list(
    bg = "#1B1D21", panel = "#24272C", fg = "#E4E6EA", muted = "#9AA0A8",
    border = "#3A3F46", input_bg = "#2B2F35", input_fg = "#E4E6EA",
    chip = "#39404A", accent_bg = "#323842",
    btn_bg = "#2B2F35", btn_hover = "#353A42",
    primary = "#4ADE80", primary_hover = "#3FC870", link = "#7DD3FC",
    pass = "#4ADE80", fail = "#F87171",
    pass_bg = "#1B3326", fail_bg = "#3A1F1F",
    caption = "#A8AEB6", outline = "#15171A",
    pal = "Dark2"
  )
)

theme_of <- function(key) THEMES[[if (is.null(key) || !key %in% names(THEMES))
  "LIGHT" else key]]

# Shiny's Bootstrap 3 styles everything in light colours, so the dark theme has
# to override the widget internals as well as the page: buttons, file-input
# groups, progress bars, panels, tables and verbatim output all ship with
# near-white backgrounds that otherwise survive as pale strips.
#
# Rules are written with {token} placeholders substituted from the palette
# below, rather than through sprintf's positional arguments - with this many
# colours, a single inserted rule would silently shift every colour after it.
# ------------------------------------------------------------------------------
fill_tokens <- function(css, th) {
  for (nm in names(th)) {
    css <- gsub(paste0("{", nm, "}"), th[[nm]], css, fixed = TRUE)
  }
  css
}

CSS_BASE <- "
  body { font-size: 14px; background:{bg}; color:{fg}; }
  .well { padding: 12px; background:{panel}; border-color:{border}; }
  pre { font-size: 12px; background:{panel}; color:{fg};
        border-color:{border}; }
  .section-head { font-weight: 700; margin-top: 14px; margin-bottom: 4px;
                  border-bottom: 1px solid {border}; padding-bottom: 3px;
                  color:{fg}; }
  .muted { color:{muted}; font-size:12px; }
"

CSS_DARK <- "
  /* Tell the browser the page is dark, so anything IT draws rather than
     Bootstrap - scrollbar tracks, form control internals, autofill - comes
     out dark too. Without this, a scrollable <pre> or table gets a white
     scrollbar gutter that no class selector can reach. */
  :root { color-scheme: dark; }

  /* Explicit scrollbars for WebKit, which ignores color-scheme inside
     overflow containers in some versions */
  ::-webkit-scrollbar { width: 11px; height: 11px;
    background:{panel}; }
  ::-webkit-scrollbar-track { background:{panel}; }
  ::-webkit-scrollbar-corner { background:{panel}; }
  ::-webkit-scrollbar-thumb { background:{border}; border-radius: 6px;
    border: 2px solid {panel}; }
  ::-webkit-scrollbar-thumb:hover { background:{muted}; }
  * { scrollbar-color: {border} {panel}; }

  /* Any Shiny output container that has not painted yet */
  .shiny-html-output, .shiny-text-output, .shiny-plot-output,
  .shiny-bound-output, .shiny-image-output {
    background:transparent !important; color:{fg}; }

  /* The plot is a PNG with its own background; keep the img and the space
     around it on the page colour rather than the browser's default white */
  .shiny-plot-output img, #donut, #donut img {
    background:{bg} !important; }

  /* page furniture */
  h1,h2,h3,h4,h5,h6,label,.control-label,legend { color:{fg}; }
  .container-fluid, .row, .tab-content, .tab-pane { background:transparent; }
  hr { border-color:{border}; }
  a { color:{link}; }

  /* text and number inputs */
  .form-control, input[type=text], input[type=number], textarea {
    background:{input_bg} !important; color:{input_fg} !important;
    border-color:{border} !important; }
  .form-control::placeholder { color:{muted} !important; }

  /* selectize pickers, including the chips in a multi-select */
  .selectize-input, .selectize-control.single .selectize-input,
  .selectize-control.multi .selectize-input {
    background:{input_bg} !important; color:{input_fg} !important;
    border-color:{border} !important; box-shadow:none !important; }
  .selectize-dropdown, .selectize-dropdown-content {
    background:{input_bg} !important; color:{input_fg} !important;
    border-color:{border} !important; }
  .selectize-control.multi .selectize-input > div {
    background:{chip} !important; color:{fg} !important;
    border-color:{border} !important; }
  /* the x on each chip: its own element, and invisible if left unstyled */
  .selectize-control.multi .selectize-input > div .remove {
    color:{muted} !important; border-left-color:{border} !important; }
  .selectize-control.multi .selectize-input > div .remove:hover {
    color:{fail} !important; background:transparent !important; }
  .selectize-control.multi .selectize-input > div.active {
    background:{accent_bg} !important; color:{fg} !important; }
  .selectize-dropdown .active {
    background:{accent_bg} !important; color:{fg} !important; }
  .selectize-dropdown .optgroup-header {
    background:{panel} !important; color:{muted} !important; }

  /* buttons: .btn-default is near-white in Bootstrap 3 */
  .btn, .btn-default, .btn-default:focus {
    background:{btn_bg} !important; background-image:none !important;
    color:{fg} !important; border-color:{border} !important; }
  .btn-default:hover, .btn-default:active, .btn-default.active {
    background:{btn_hover} !important; color:{fg} !important;
    border-color:{border} !important; }
  .btn-primary, .btn-primary:focus {
    background:{primary} !important; background-image:none !important;
    color:#0F1114 !important; border-color:{primary} !important; }
  .btn-primary:hover { background:{primary_hover} !important;
    border-color:{primary_hover} !important; }

  /* radio and checkbox groups */
  .radio label, .checkbox label, .radio-inline, .checkbox-inline {
    color:{fg}; }

  /* fileInput: the Browse control and its progress bar */
  .input-group-btn > .btn, .btn-file {
    background:{btn_bg} !important; color:{fg} !important;
    border-color:{border} !important; }
  .input-group-addon {
    background:{panel} !important; color:{fg} !important;
    border-color:{border} !important; }
  .progress { background:{panel} !important; box-shadow:none !important; }
  .progress-bar { background-color:{primary} !important; color:#0F1114; }

  /* tabs */
  .nav-tabs { border-color:{border}; }
  .nav-tabs > li > a { color:{muted}; background:transparent;
    border-color:transparent; }
  .nav-tabs > li > a:hover { background:{panel}; border-color:{border};
    color:{fg}; }
  .nav-tabs > li.active > a,
  .nav-tabs > li.active > a:hover,
  .nav-tabs > li.active > a:focus {
    background:{panel} !important; color:{fg} !important;
    border-color:{border} {border} transparent {border} !important; }

  /* tables: BOTH stripe phases need a colour, or the even rows stay white */
  table, .table, .shiny-table { color:{fg} !important;
    background:transparent !important; }
  .table > thead > tr > th {
    color:{fg} !important; background:{panel} !important;
    border-color:{border} !important; }
  .table > tbody > tr > td, .table > tbody > tr > th {
    border-color:{border} !important; color:{fg} !important; }
  .table > tbody > tr, .table-striped > tbody > tr:nth-of-type(even) {
    background:{bg} !important; }
  .table-striped > tbody > tr:nth-of-type(odd) { background:{panel} !important; }
  .table-hover > tbody > tr:hover { background:{accent_bg} !important; }

  /* panels, wells and notifications */
  .panel, .panel-default, .panel-body, .panel-heading {
    background:{panel} !important; color:{fg} !important;
    border-color:{border} !important; }
  .shiny-notification {
    background:{panel} !important; color:{fg} !important;
    border:1px solid {border} !important; }
  .shiny-notification-close { color:{muted} !important; }

  /* Shiny's output-stale overlay greys text to near-white on dark */
  .recalculating { opacity: 0.45; }
"

theme_css <- function(key) {
  th  <- theme_of(key)
  css <- fill_tokens(CSS_BASE, th)
  if (identical(key, "DARK")) css <- paste0(css, fill_tokens(CSS_DARK, th))
  css
}

# ==============================================================================
# CHART
# ==============================================================================
# One data preparation, four renderings. The legend text is the real output -
# it carries the weight, the standard error, the Z and the reason a source
# failed - so it is identical in every chart type and coloured the same way.
#
# The bar forms differ from the circular ones in two ways that matter:
#
#   * They show a negative weight as a bar below zero. Donut and pie cannot -
#     a negative slice has no meaning, so those clamp at zero, which hides
#     exactly the thing that makes a model infeasible.
#   * They carry +/- 1 SE error bars. If a source's error bar crosses zero,
#     the weight is not distinguishable from nothing, whatever the slice
#     looks like.
#
# For reading a model critically, the bars are the better chart. The donut is
# better for presenting one you already trust.
# ==============================================================================
CHART_TYPES <- c("Donut" = "DONUT", "Pie" = "PIE",
                 "Bar - horizontal" = "BAR_H", "Bar - vertical" = "BAR_V")

prep_weights <- function(weights, z_thd, se_thd, th) {
  weights %>%
    mutate(
      percentage   = weight * 100,
      se_percent   = se * 100,
      is_z_failed  = abs(z) < z_thd,
      is_negative  = percentage < 0,
      is_se_failed = se > se_thd,
      text_color   = if_else(is_z_failed | is_negative | is_se_failed,
                             th$fail, th$pass),
      base_text    = paste0(left, ": ", sprintf("%.2f%%", percentage),
                            " ± ", sprintf("%.2f%%", se_percent)),
      legend_label_raw = case_when(
        is_negative  ~ paste0(base_text, " (Z = ", sprintf("%.2f", z), ") [NEGATIVE]"),
        is_z_failed  ~ paste0(base_text, " (Z = ", sprintf("%.2f", z), ") [LOW Z]"),
        is_se_failed ~ paste0(base_text, " (Z = ", sprintf("%.2f", z), ") [HIGH SE]"),
        TRUE         ~ paste0(base_text, " (Z = ", sprintf("%.2f", z), ")")
      )
    ) %>%
    arrange(desc(percentage)) %>%
    mutate(legend_label = factor(legend_label_raw, levels = legend_label_raw),
           src          = factor(left, levels = rev(left)))
}

# Shared title / legend / background styling
chart_theme <- function(th, subtitle_color, label_colors, axes = FALSE) {
  base <- if (axes) theme_minimal(base_size = 12) else theme_void(base_size = 12)
  
  out <- base +
    theme(
      plot.background   = element_rect(fill = th$bg, color = NA),
      panel.background  = element_rect(fill = th$bg, color = NA),
      legend.background = element_rect(fill = th$bg, color = NA),
      legend.key        = element_rect(fill = th$bg, color = NA),
      plot.title    = element_text(face = "bold", hjust = 0.5, size = 14,
                                   color = th$fg),
      plot.subtitle = element_text(face = "bold", hjust = 0.5, size = 10,
                                   color = subtitle_color, lineheight = 1.3,
                                   margin = margin(b = 12)),
      plot.caption  = element_text(hjust = 0.5, size = 8.5, color = th$caption,
                                   face = "italic", lineheight = 1.1,
                                   margin = margin(t = 12)),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 11, hjust = 0,
                                  color = th$fg),
      legend.text  = element_text(family = "mono", size = 9.5, color = th$fg),
      plot.margin  = margin(18, 18, 18, 18)
    )
  
  if (axes) {
    out <- out + theme(
      axis.text    = element_text(color = th$fg, size = 10),
      axis.title   = element_text(color = th$muted, size = 10),
      panel.grid.major = element_line(color = th$border, linewidth = 0.3),
      panel.grid.minor = element_blank()
    )
  }
  out
}

make_chart <- function(weights, title, subtitle, subtitle_color,
                       footer, z_thd, se_thd, theme_key = "LIGHT",
                       chart = "DONUT") {
  th <- theme_of(theme_key)
  dd <- prep_weights(weights, z_thd, se_thd, th)
  label_colors <- setNames(dd$text_color, dd$legend_label_raw)
  
  labs_common <- labs(title = title, subtitle = subtitle,
                      fill = "Admixture Proportions", caption = footer)
  legend_guide <- guides(fill = guide_legend(
    override.aes = list(color = th$outline),
    label.theme  = element_text(family = "mono", size = 9.5,
                                color = label_colors)))
  
  # ---- circular forms -------------------------------------------------------
  if (chart %in% c("DONUT", "PIE")) {
    # A donut is a pie with the middle of the disc left out. In polar
    # coordinates the lower x limit is the centre, so the pie simply takes the
    # default limits (0.5 to 1.5 for a width-1 bar at x = 1), which puts the
    # bar's inner edge at radius zero. The donut pushes the bar out to x = 3
    # and keeps the limits starting at 0.5, leaving the hole.
    dd$xpos <- if (chart == "DONUT") 3 else 1
    
    p <- ggplot(dd, aes(x = xpos, y = pmax(percentage, 0),
                        fill = legend_label)) +
      geom_col(color = th$outline, linewidth = 0.6, width = 1) +
      coord_polar(theta = "y", start = 0) +
      scale_fill_brewer(palette = th$pal) +
      labs_common +
      chart_theme(th, subtitle_color, label_colors, axes = FALSE) +
      legend_guide
    
    if (chart == "DONUT") p <- p + xlim(0.5, 3.5)
    
    if (any(dd$is_negative)) {
      p <- p + labs(tag = "negative weight present - not drawn") +
        theme(plot.tag = element_text(size = 8, color = th$fail,
                                      face = "italic"),
              plot.tag.position = c(0.5, 0.02))
    }
    return(p)
  }
  
  # ---- bar forms ------------------------------------------------------------
  p <- ggplot(dd, aes(x = src, y = percentage, fill = legend_label)) +
    geom_hline(yintercept = 0, color = th$muted, linewidth = 0.4) +
    geom_col(color = th$outline, linewidth = 0.4, width = 0.72) +
    geom_errorbar(aes(ymin = percentage - se_percent,
                      ymax = percentage + se_percent),
                  width = 0.18, linewidth = 0.5, color = th$fg) +
    scale_fill_brewer(palette = th$pal) +
    labs_common + labs(x = NULL, y = "Weight (%)  ± 1 SE") +
    legend_guide
  
  if (chart == "BAR_H") {
    p <- p +
      geom_text(aes(label = sprintf("%.1f%%", percentage),
                    hjust = if_else(percentage >= 0, -0.15, 1.15)),
                size = 3.2, color = th$fg) +
      coord_flip(clip = "off") +
      chart_theme(th, subtitle_color, label_colors, axes = TRUE) +
      theme(panel.grid.major.y = element_blank())
  } else {
    p <- p +
      geom_text(aes(label = sprintf("%.1f%%", percentage),
                    vjust = if_else(percentage >= 0, -0.9, 1.9)),
                size = 3.2, color = th$fg) +
      scale_x_discrete(limits = rev(levels(dd$src))) +
      chart_theme(th, subtitle_color, label_colors, axes = TRUE) +
      theme(panel.grid.major.x = element_blank(),
            axis.text.x = element_text(angle = 20, hjust = 1))
  }
  
  # Headroom so the value labels and error bars are not clipped
  rng <- range(c(dd$percentage - dd$se_percent,
                 dd$percentage + dd$se_percent, 0))
  pad <- max(diff(rng) * 0.12, 1)
  p + scale_y_continuous(limits = c(rng[1] - pad, rng[2] + pad))
}

# ------------------------------------------------------------------------------
# Selectize option sets.
#
# The remove_button plugin puts an x on every chip. Without it, selectize's only
# way to drop a selection is to click the chip and press Backspace, which stops
# working the moment focus leaves the control - so a template-filled list looks
# permanent.
#
# These are passed on every updateSelectizeInput() call as well as at creation:
# updating with server = TRUE re-initialises the control, and options not
# restated there are lost.
# ------------------------------------------------------------------------------
SEL_MULTI  <- list(plugins = list("remove_button"),
                   placeholder = "type to search...")
SEL_SINGLE <- list(placeholder = "type to search...")

MULTI_IDS  <- c("left", "right", "rot_pool", "rot_fix", "rot_must", "f4_tests")
SINGLE_IDS <- c("target", "f4_control", "f4_base")

update_pop <- function(session, id, choices, selected) {
  updateSelectizeInput(
    session, id, choices = choices, selected = selected, server = TRUE,
    options = if (id %in% MULTI_IDS) SEL_MULTI else SEL_SINGLE)
}

# ==============================================================================
# UI
# ==============================================================================
ui <- fluidPage(
  # Swapped out whenever the appearance control changes
  uiOutput("theme_style"),
  
  titlePanel("qpAdm Workbench"),
  
  sidebarLayout(
    sidebarPanel(
      width = 4,
      
      radioButtons("theme", "Appearance",
                   choices = c("Light" = "LIGHT", "Dark" = "DARK"),
                   selected = "LIGHT", inline = TRUE),
      
      selectInput("chart_type", "Chart", choices = CHART_TYPES,
                  selected = "DONUT"),
      div(class = "muted",
          "Bar charts draw negative weights and \u00b1 1 SE error bars; donut",
          "and pie cannot show either."),
      
      div(class = "section-head", "1. Workflow"),
      radioButtons("workflow", NULL,
                   choices = c("Merge only"                 = "MERGE",
                               "qpAdm only"                 = "QPADM",
                               "f4 only (reuse f2 if present)" = "F4",
                               "Merge + qpAdm + f4"         = "ALL"),
                   selected = "QPADM"),
      
      div(class = "section-head", "2. Dataset"),
      radioButtons("release", "Reference release",
                   choices = setNames(names(RELEASES),
                                      vapply(RELEASES, `[[`, "", "nice")),
                   selected = "v62_1240K"),
      
      radioButtons("data_mode", "Data mode",
                   choices = c("Personal merge" = "PERSONAL",
                               "AADR direct"    = "AADR"),
                   selected = "PERSONAL", inline = TRUE),
      
      conditionalPanel(
        "input.data_mode == 'PERSONAL'",
        textInput("sample_name", "Sample name", value = "Abhijit"),
        div(class = "muted",
            "Names the EIGENSTRAT population label, the merged file prefix and",
            "the folder everything for this sample is written to."),
        checkboxInput("auto_tag", "Append release tag + '_merged'", TRUE),
        div(class = "muted", textOutput("resolved_prefix", inline = TRUE))
      ),
      uiOutput("dataset_status"),
      
      # ------------------------------------------------------------------ MERGE
      conditionalPanel(
        "input.workflow == 'MERGE' || input.workflow == 'ALL'",
        div(class = "section-head", "3. Genotype input"),
        
        radioButtons("src_mode", "Sample source",
                     choices = c("Upload a file"       = "UPLOAD",
                                 "File already in DATA_DIR" = "EXISTING"),
                     selected = "UPLOAD", inline = TRUE),
        
        conditionalPanel(
          "input.src_mode == 'UPLOAD'",
          fileInput("geno_upload", "23andMe / AncestryDNA raw text",
                    accept = c(".txt", ".csv", ".tsv", ".zip"),
                    placeholder = "up to 250 MB")
        ),
        conditionalPanel(
          "input.src_mode == 'EXISTING'",
          selectInput("geno_existing", "Choose file", choices = NULL)
        ),
        
        radioButtons("sex_code", "Sex", inline = TRUE,
                     choices = c("Male" = "1", "Female" = "2", "Unknown" = "0"),
                     selected = "1"),
        
        div(class = "section-head", "Merge QC"),
        checkboxInput("drop_ambiguous",
                      "Drop strand-ambiguous A/T and C/G sites", TRUE),
        checkboxInput("drop_indels", "Drop 23andMe I/D variants", TRUE),
        checkboxInput("scrub_merged",
                      "Strip ambiguous sites from the merged set", TRUE),
        div(class = "muted",
            "Ambiguous sites cannot be strand-resolved from allele codes alone.",
            "Leaving them in lets a merge flip genotypes silently, which biases",
            "f-statistics in a consistent direction."),
        
        div(class = "section-head", "Tool paths"),
        textInput("plink_path",    "plink",    value = "plink"),
        textInput("convertf_path", "convertf", value = "convertf"),
        textInput("mergeit_path",  "mergeit",  value = "mergeit"),
        uiOutput("tool_status")
      ),
      
      # ----------------------------------------------------------------- ANALYSIS
      conditionalPanel(
        "input.workflow != 'MERGE'",
        div(class = "section-head", "4. Analysis"),
        
        conditionalPanel(
          "input.workflow == 'QPADM' || input.workflow == 'ALL'",
          radioButtons("engine", "qpAdm engine",
                       choices = c("Single model" = "STANDARD",
                                   "Rotation"     = "ROTATION"),
                       selected = "STANDARD", inline = TRUE)
        ),
        
        selectizeInput("target", "Target", choices = NULL, multiple = FALSE,
                       options = list(placeholder = "type to search...")),
        
        # ---- Regional templates ---------------------------------------------
        selectInput("template", "Regional template",
                    choices = c("(none)" = "",
                                setNames(names(TEMPLATES),
                                         vapply(TEMPLATES, `[[`, "", "nice"))),
                    selected = ""),
        fluidRow(
          column(6, actionButton("apply_template", "Load", width = "100%")),
          column(6, actionButton("clear_pops", "Clear", width = "100%"))
        ),
        uiOutput("template_note"),
        br(),
        
        conditionalPanel(
          "(input.workflow == 'QPADM' || input.workflow == 'ALL') && input.engine == 'STANDARD'",
          selectizeInput("left", "Sources (left)", choices = NULL, multiple = TRUE,
                         options = SEL_MULTI),
          selectizeInput("right", "Outgroups (right)", choices = NULL, multiple = TRUE,
                         options = SEL_MULTI)
        ),
        
        conditionalPanel(
          "(input.workflow == 'QPADM' || input.workflow == 'ALL') && input.engine == 'ROTATION'",
          selectizeInput("rot_pool", "Rotating pool", choices = NULL, multiple = TRUE,
                         options = SEL_MULTI),
          selectizeInput("rot_fix", "Fixed right", choices = NULL, multiple = TRUE,
                         options = SEL_MULTI),
          selectizeInput("rot_must", "Must include as source", choices = NULL,
                         multiple = TRUE,
                         options = modifyList(SEL_MULTI,
                                              list(placeholder = "optional"))),
          numericInput("min_sources", "Minimum sources", 3, min = 1, max = 8, step = 1)
        ),
        
        conditionalPanel(
          "input.workflow == 'F4' || input.workflow == 'ALL'",
          div(class = "section-head", "f4 settings"),
          selectizeInput("f4_control", "Control (pop3)", choices = NULL, multiple = FALSE,
                         options = list(placeholder = "e.g. Bengali.DG")),
          selectizeInput("f4_base", "Outgroup (pop1)", choices = NULL, multiple = FALSE,
                         options = list(placeholder = "usually Mbuti.DG")),
          selectizeInput("f4_tests", "Test populations (pop2)", choices = NULL,
                         multiple = TRUE, options = SEL_MULTI),
          uiOutput("f2_cache_status")
        ),
        
        div(class = "section-head", "5. Feasibility thresholds"),
        fluidRow(
          column(6, numericInput("z_thd",  "Min |Z|",  2,    min = 0, step = 0.5)),
          column(6, numericInput("se_thd", "Max SE",   0.07, min = 0, step = 0.01))
        )
      ),
      
      div(class = "section-head", "6. Run"),
      actionButton("run", "Run", class = "btn-primary", width = "100%"),
      br(), br(),
      
      div(class = "section-head", "Presets"),
      fluidRow(
        column(7, textInput("preset_name", NULL, placeholder = "preset name")),
        column(5, actionButton("save_preset", "Save", width = "100%"))
      ),
      fluidRow(
        column(7, selectInput("preset_load", NULL, choices = NULL)),
        column(5, actionButton("load_preset", "Load", width = "100%"))
      )
    ),
    
    mainPanel(
      width = 8,
      tabsetPanel(
        id = "tabs",
        tabPanel("Result", br(),
                 uiOutput("verdict_box"),
                 plotOutput("donut", height = "460px"),
                 br(), h4("Weights"), tableOutput("weights_tbl")),
        tabPanel("Model fit", br(), h4("Popdrop / fit summary"),
                 verbatimTextOutput("popdrop_txt")),
        tabPanel("f4", br(), h4("f4 statistics"),
                 verbatimTextOutput("f4_txt")),
        tabPanel("Rotation", br(), h4("Feasible rotation models"),
                 tableOutput("rotation_tbl")),
        tabPanel("Merge", br(), h4("Merge log"),
                 verbatimTextOutput("merge_txt")),
        tabPanel("Report", br(),
                 downloadButton("dl_report", "Download report (.txt)"),
                 downloadButton("dl_plot", "Download plot (.png)"),
                 br(), br(), verbatimTextOutput("report_txt")),
        tabPanel("Log", br(), verbatimTextOutput("log_txt"))
      )
    )
  )
)

# ==============================================================================
# SERVER
# ==============================================================================
server <- function(input, output, session) {
  
  rv <- reactiveValues(
    pops = character(0),
    f2 = NULL, f2_key = NULL, f2_dir = NULL, snp_info = NULL,
    result = NULL, rotation = NULL, f4 = NULL,
    plot = NULL, chart_args = NULL,
    report = "", log = character(0), merge_log = ""
  )
  
  logmsg <- function(...) {
    rv$log <- c(rv$log, paste0(format(Sys.time(), "%H:%M:%S"), "  ", ...))
  }
  
  # ---- theme ----------------------------------------------------------------
  cur_theme <- reactive(theme_of(input$theme))
  
  output$theme_style <- renderUI({
    tags$style(HTML(theme_css(if (is.null(input$theme)) "LIGHT" else input$theme)))
  })
  
  # The donut carries its own background, so it is drawn in the colours of the
  # theme that was active at run time. Toggling afterwards would leave a
  # light-background plot sitting on a dark page, so rebuild it from the stored
  # arguments instead of re-running qpAdm.
  rebuild_chart <- function() {
    a <- rv$chart_args
    if (is.null(a)) return(invisible(NULL))
    th <- cur_theme()
    rv$plot <- make_chart(a$weights, a$title, a$subtitle,
                          if (isTRUE(a$feasible)) th$pass else th$fail,
                          a$footer, a$z_thd, a$se_thd,
                          theme_key = input$theme,
                          chart = if (is.null(input$chart_type)) "DONUT"
                          else input$chart_type)
    invisible(NULL)
  }
  
  observeEvent(list(input$theme, input$chart_type), rebuild_chart(),
               ignoreInit = TRUE)
  
  # ---- prefixes -------------------------------------------------------------
  sample_name <- reactive(safe_name(input$sample_name))
  sample_dir  <- reactive(file.path(DATA_DIR, sample_name()))
  
  ensure_sample_dir <- function() {
    d <- sample_dir()
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
    d
  }
  
  # The file stem, without a directory
  active_prefix <- reactive({
    rel <- RELEASES[[input$release]]
    if (input$data_mode == "AADR") return(rel$prefix)
    if (isTRUE(input$auto_tag)) {
      paste0(sample_name(), "_", input$release, "_merged")
    } else sample_name()
  })
  
  # Full path prefix. A sample's files belong in its own folder, but merges
  # made before this layout existed sit loose in DATA_DIR, so those are still
  # found and used where they are rather than being silently ignored.
  active_path <- reactive({
    pref <- active_prefix()
    if (input$data_mode == "AADR") return(file.path(DATA_DIR, pref))
    inside <- file.path(sample_dir(), pref)
    if (dataset_exists(inside)) return(inside)
    legacy <- file.path(DATA_DIR, pref)
    if (dataset_exists(legacy)) return(legacy)
    inside                      # where a new merge will write
  })
  
  output$resolved_prefix <- renderText({
    pth <- active_path()
    paste0("reads/writes: ", basename(pth), ".geno/.snp/.ind  in  ",
           dirname(pth))
  })
  
  output$dataset_status <- renderUI({
    pth <- active_path()
    th  <- cur_theme()
    if (dataset_exists(pth)) {
      legacy <- input$data_mode != "AADR" &&
        !identical(normalizePath(dirname(pth), mustWork = FALSE),
                   normalizePath(sample_dir(),  mustWork = FALSE))
      tagList(
        div(style = paste0("color:", th$pass, ";font-weight:600;"),
            paste0("\u2713 dataset found - ", length(rv$pops),
                   " population labels")),
        if (legacy)
          div(class = "muted",
              "Found outside the sample folder, in DATA_DIR. Re-merging writes ",
              "into ", sample_dir(), " instead.")
      )
    } else {
      div(style = paste0("color:", th$fail, ";font-weight:600;"),
          paste0("\u2717 not found: ", basename(pth), " in ", dirname(pth)))
    }
  })
  
  output$tool_status <- renderUI({
    rows <- lapply(
      list(c("plink", input$plink_path),
           c("convertf", input$convertf_path),
           c("mergeit", input$mergeit_path),
           c("awk", "awk")),
      function(t) {
        got <- resolve_tool(t[2])
        if (is.na(got)) {
          div(style = "color:#C0392B;font-size:12px;",
              paste0("✗ ", t[1], " - not found"))
        } else {
          div(style = "color:#1E8449;font-size:12px;",
              paste0("✓ ", t[1], " → ", got))
        }
      })
    tagList(div(style = "margin-top:6px;"), rows)
  })
  
  output$f2_cache_status <- renderUI({
    outdir <- f2_dir_for(active_path())
    avail  <- f2_available_pops(outdir)
    if (length(avail) == 0) {
      div(class = "muted", "No cached f2 blocks for this dataset - they will be extracted.")
    } else {
      div(style = "color:#1E8449;font-size:12px;",
          paste0("✓ cached f2 blocks for ", length(avail),
                 " populations; a subset of these needs no extraction."))
    }
  })
  
  refresh_pops <- function() {
    pth  <- active_path()
    labs <- read_pop_labels(pth)
    rv$pops <- if (is.null(labs)) character(0) else labs
    for (id in c("target", "left", "right", "rot_pool", "rot_fix", "rot_must",
                 "f4_control", "f4_base", "f4_tests")) {
      update_pop(session, id, rv$pops, isolate(input[[id]]))
    }
    logmsg("loaded ", length(rv$pops), " population labels from ",
           basename(pth), ".ind")
  }
  
  observeEvent(list(input$release, input$data_mode,
                    input$sample_name, input$auto_tag),
               refresh_pops(), ignoreInit = FALSE)
  
  # ---- regional templates ---------------------------------------------------
  tpl_msg <- reactiveVal(NULL)
  
  output$template_note <- renderUI({
    m <- tpl_msg()
    if (is.null(m)) {
      key <- input$template
      if (is.null(key) || key == "") {
        return(div(class = "muted",
                   "Optional. Loads a starting source/outgroup set you then edit."))
      }
      return(div(class = "muted", TEMPLATES[[key]]$note))
    }
    tagList(
      div(class = "muted", style = "margin-top:6px;", m$note),
      if (length(m$dropped))
        div(style = "color:#C0392B;font-size:12px;margin-top:4px;",
            paste0("Not in this dataset, so not selected (", length(m$dropped),
                   "): ", paste(m$dropped, collapse = ", "))),
      div(style = "color:#1E8449;font-size:12px;margin-top:4px;",
          paste0("Loaded ", m$n_left, " sources, ", m$n_right, " outgroups",
                 if (m$n_f4 > 0) paste0(", ", m$n_f4, " f4 test populations") else "",
                 ". Edit as needed."))
    )
  })
  
  observeEvent(input$template, tpl_msg(NULL))
  
  observeEvent(input$apply_template, {
    key <- input$template
    if (is.null(key) || key == "") {
      showNotification("Pick a template first.", type = "warning"); return()
    }
    if (length(rv$pops) == 0) {
      showNotification(paste0("No population labels loaded - the dataset ",
                              active_path(), " was not found."), type = "error")
      return()
    }
    
    tpl <- TEMPLATES[[key]]
    
    # Translate v62-style labels for the selected release, then keep only what
    # the loaded .ind actually contains. extract_f2() drops unknown populations
    # without raising an error, so an unchecked template would silently shrink
    # the model and the result would still look like a result.
    want <- lapply(list(left = tpl$left, right = tpl$right,
                        f4_tests = if (is.null(tpl$f4_tests)) character(0)
                        else tpl$f4_tests),
                   translate_labels, release_key = input$release)
    got  <- lapply(want, intersect, rv$pops)
    
    dropped <- sort(unique(setdiff(unlist(want, use.names = FALSE),
                                   unlist(got,  use.names = FALSE))))
    
    update_pop(session, "left",  rv$pops, got$left)
    update_pop(session, "right", rv$pops, got$right)
    
    # Rotation: the sources become the rotating pool, the outgroups the fixed
    # right. The pool is where rotation searches, so seeding it with the
    # template's sources is the useful default.
    update_pop(session, "rot_pool", rv$pops, got$left)
    update_pop(session, "rot_fix",  rv$pops, got$right)
    
    if (length(got$f4_tests)) {
      update_pop(session, "f4_tests", rv$pops, got$f4_tests)
    }
    if ("Mbuti.DG" %in% rv$pops &&
        (is.null(input$f4_base) || input$f4_base == "")) {
      update_pop(session, "f4_base", rv$pops, "Mbuti.DG")
    }
    
    tpl_msg(list(note = tpl$note, dropped = dropped,
                 n_left = length(got$left), n_right = length(got$right),
                 n_f4 = length(got$f4_tests)))
    
    logmsg("template '", tpl$nice, "' - ", length(got$left), " sources, ",
           length(got$right), " outgroups, ", length(dropped), " not in dataset")
    if (length(dropped)) {
      logmsg("  absent: ", paste(dropped, collapse = ", "))
      showNotification(paste0("Template loaded; ", length(dropped),
                              " populations are not in this dataset."),
                       type = "warning", duration = 10)
    } else {
      showNotification(paste0("Loaded template: ", tpl$nice), type = "message")
    }
  })
  
  observeEvent(input$clear_pops, {
    for (id in c("left", "right", "rot_pool", "rot_fix", "rot_must", "f4_tests")) {
      update_pop(session, id, rv$pops, character(0))
    }
    tpl_msg(NULL)
    logmsg("cleared population selections")
  })
  
  # Raw files already on disk: DATA_DIR itself, the shared uploads folder, and
  # this sample's own folder. Paths are kept relative to DATA_DIR so the
  # dropdown stays readable.
  observe({
    pat <- "\\.(txt|csv|tsv)$"
    fs  <- c(list.files(DATA_DIR, pattern = pat),
             file.path("uploads", list.files(UPLOAD_DIR, pattern = pat)))
    sdir <- sample_dir()
    if (dir.exists(sdir)) {
      fs <- c(fs, file.path(basename(sdir),
                            list.files(sdir, pattern = pat)))
    }
    updateSelectInput(session, "geno_existing", choices = unique(fs))
  })
  
  # ==========================================================================
  # MERGE
  # ==========================================================================
  run_merge <- function() {
    rel  <- RELEASES[[input$release]]
    refp <- file.path(DATA_DIR, rel$prefix)
    out  <- character(0)
    say  <- function(...) { out <<- c(out, paste0(...)); rv$merge_log <- paste(out, collapse = "\n") }
    
    if (!dataset_exists(refp)) {
      say("ABORT: reference triad not found for ", rel$prefix); return(FALSE)
    }
    
    # --- locate the raw sample file
    raw <- NULL
    if (input$src_mode == "UPLOAD") {
      up <- input$geno_upload
      if (is.null(up)) { say("ABORT: no file uploaded."); return(FALSE) }
      raw <- file.path(ensure_sample_dir(), up$name)
      file.copy(up$datapath, raw, overwrite = TRUE)
      say("Uploaded: ", up$name, "  (", round(up$size / 1024^2, 1), " MB)")
    } else {
      if (is.null(input$geno_existing) || input$geno_existing == "") {
        say("ABORT: no existing file chosen."); return(FALSE)
      }
      raw <- file.path(DATA_DIR, input$geno_existing)
      say("Using existing file: ", input$geno_existing)
    }
    if (!file.exists(raw)) { say("ABORT: file not found: ", raw); return(FALSE) }
    
    # Everything this merge produces - intermediates, the merged triad, the
    # .par files and later the f2 cache - goes in the sample's own folder, so
    # the sample can be archived or deleted as a unit.
    sdir   <- ensure_sample_dir()
    say("Output folder: ", sdir)
    
    base   <- active_prefix()
    base   <- sub("_merged$", "", base)          # merge step owns the suffix
    s1     <- file.path(sdir, paste0(base, "_1"))
    clean  <- file.path(sdir, paste0(base, "_clean"))
    conv   <- file.path(sdir, paste0(base, "_converted"))
    rawm   <- file.path(sdir, paste0(base, "_merged_raw"))
    final  <- file.path(sdir, paste0(base, "_merged"))
    ambf   <- file.path(sdir, paste0(base, "_ambiguous.snps"))
    exclf  <- file.path(sdir, paste0(base, "_exclude.snps"))
    
    withProgress(message = "Merging", value = 0, {
      
      # 1. plink conversion
      incProgress(0.1, detail = "plink --23file")
      r <- run_cmd(input$plink_path,
                   c("--23file", shQuote(raw), "--list-23-indels",
                     "--allow-no-sex", "--make-bed", "--out", shQuote(s1)),
                   "plink", say)
      say("\n[plink] ", paste(tail(r$out, 10), collapse = "\n[plink] "))
      if (!file.exists(paste0(s1, ".bim"))) {
        say("ABORT: plink produced no .bim (exit status ", r$status, ").")
        return(FALSE)
      }
      
      # .fam: one line, no trailing blank.
      #
      # convertf does NOT take the population label from here. It builds the
      # EIGENSTRAT individual ID as "FID:IID" and the group column from the
      # PHENOTYPE - 1 becomes "Control", 2 becomes "Case" - so whatever goes in
      # these fields, the group lands as Control. Step 4b rewrites the .ind
      # afterwards; that is the only place the label can actually be set.
      #
      # Phenotype must still be 1 rather than -9: convertf reads column 6 as
      # case/control and treats -9 as missing, which triggers
      #   "all individuals set ignore. Likely input problem (col 6)"
      # FID is set to the label as well, which only keeps the generated ID
      # readable ("Abhijit:Abhijit" rather than "FID:Abhijit").
      writeLines(paste(sample_name(), sample_name(), "0", "0",
                       input$sex_code, "1"),
                 con = paste0(s1, ".fam"))
      say("\n.fam set to label '", sample_name(), "' (sex ",
          input$sex_code, ")")
      
      # 2. exclusion list
      incProgress(0.15, detail = "building exclusion list")
      excl <- character(0)
      
      if (isTRUE(input$drop_ambiguous)) {
        awkp <- paste0('($5=="A"&&$6=="T")||($5=="T"&&$6=="A")||',
                       '($5=="C"&&$6=="G")||($5=="G"&&$6=="C"){print $1}')
        awk_exe <- resolve_tool("awk")
        if (is.na(awk_exe)) {
          say("ABORT: awk not found."); return(FALSE)
        }
        tryCatch(
          system2(awk_exe, args = c(shQuote(awkp), shQuote(paste0(refp, ".snp"))),
                  stdout = ambf),
          error = function(e) say("awk ERROR: ", conditionMessage(e)))
        if (file.exists(ambf) && file.info(ambf)$size > 0) {
          a <- readLines(ambf, warn = FALSE)
          excl <- c(excl, a)
          say("strand-ambiguous sites in reference: ", length(a))
        } else {
          say("WARNING: no ambiguous sites found - is the .snp 6 columns?")
        }
      }
      
      if (isTRUE(input$drop_indels)) {
        bim <- read.table(paste0(s1, ".bim"), stringsAsFactors = FALSE,
                          colClasses = "character")
        ii  <- bim[[5]] %in% c("I", "D", "-") | bim[[6]] %in% c("I", "D", "-")
        excl <- c(excl, bim[[2]][ii])
        say("indel variants in sample: ", sum(ii))
      }
      
      excl <- unique(excl)
      writeLines(excl, con = exclf)
      say("total on exclusion list: ", length(excl))
      
      # 3. apply exclusion
      incProgress(0.15, detail = "plink --exclude")
      if (length(excl) > 0) {
        r <- run_cmd(input$plink_path,
                     c("--bfile", shQuote(s1), "--exclude", shQuote(exclf),
                       "--allow-no-sex", "--make-bed", "--out", shQuote(clean)),
                     "plink exclude", say)
        if (!file.exists(paste0(clean, ".bim"))) {
          say("ABORT: plink --exclude produced no .bim.")
          say(paste(tail(r$out, 10), collapse = "\n"))
          return(FALSE)
        }
      } else {
        for (e in c("bed", "bim", "fam"))
          file.copy(paste0(s1, ".", e), paste0(clean, ".", e), overwrite = TRUE)
      }
      nb <- nrow(read.table(paste0(s1, ".bim"), colClasses = "character"))
      na <- nrow(read.table(paste0(clean, ".bim"), colClasses = "character"))
      say(sprintf("sample variants: %d -> %d  (%d removed, %.1f%%)",
                  nb, na, nb - na, 100 * (nb - na) / nb))
      
      # 4. convertf
      incProgress(0.15, detail = "convertf")
      par1 <- file.path(sdir, "app_convertf.par")
      writeLines(c(
        paste0("genotypename: ", clean, ".bed"),
        paste0("snpname: ",      clean, ".bim"),
        paste0("indivname: ",    clean, ".fam"),
        paste0("genotypeoutname: ", conv, ".geno"),
        paste0("snpoutname: ",      conv, ".snp"),
        paste0("indivoutname: ",    conv, ".ind"),
        # ASCII, not packedancestrymap. packed .geno files carry a checksum of
        # the .ind in their header, and mergeit rejects the pair the moment the
        # .ind is edited:
        #   "OOPS indiv file has changed since genotype file was created"
        # Step 4b has to edit it, so this one file stays in text format. It is
        # a single individual - under a megabyte - and mergeit reads either
        # format, so nothing downstream cares.
        "outputformat: EIGENSTRAT",
        "pordercheck: YES"), par1)
      r <- run_cmd(input$convertf_path, c("-p", shQuote(par1)), "convertf", say)
      say("\n[convertf] ", paste(tail(r$out, 8), collapse = "\n[convertf] "))
      if (!file.exists(paste0(conv, ".geno"))) {
        say("ABORT: convertf produced no .geno."); return(FALSE)
      }
      
      # 4b. set the population label
      #
      # Safe to edit in place only because step 4 wrote EIGENSTRAT text; the
      # same edit against a packed .geno makes mergeit abort.
      #
      # EIGENSTRAT .ind is three whitespace-separated columns:
      #   <individual ID>  <sex: M/F/U>  <group label>
      # convertf has just written "Abhijit:Abhijit M Control". The third column
      # is the population label every downstream tool groups by, and qpAdm
      # would be modelling a population called "Control". Rewrite both the ID
      # and the group to the sample name, keeping the sex convertf inferred.
      incProgress(0.05, detail = "labelling .ind")
      ind_ok <- tryCatch({
        iv <- read.table(paste0(conv, ".ind"), stringsAsFactors = FALSE,
                         colClasses = "character")
        if (ncol(iv) < 3) stop(".ind has ", ncol(iv), " columns, expected 3")
        say("\nconvertf wrote: ", paste(iv[1, ], collapse = " "))
        sex <- iv[[2]]
        sex[!sex %in% c("M", "F", "U")] <- "U"
        writeLines(sprintf("%s %s %s", sample_name(), sex, sample_name()),
                   con = paste0(conv, ".ind"))
        say("relabelled to: ", sample_name(), " ", paste(sex, collapse = " "),
            " ", sample_name())
        TRUE
      }, error = function(e) {
        say("ABORT: could not relabel .ind - ", conditionMessage(e)); FALSE
      })
      if (!ind_ok) return(FALSE)
      
      # 5. mergeit
      incProgress(0.3, detail = "mergeit (slow)")
      par2 <- file.path(sdir, "app_mergeit.par")
      writeLines(c(
        paste0("geno1: ", refp, ".geno"),
        paste0("snp1: ",  refp, ".snp"),
        paste0("ind1: ",  refp, ".ind"),
        paste0("geno2: ", conv, ".geno"),
        paste0("snp2: ",  conv, ".snp"),
        paste0("ind2: ",  conv, ".ind"),
        paste0("genooutfilename: ", rawm, ".geno"),
        paste0("snpoutfilename: ",  rawm, ".snp"),
        paste0("indoutfilename: ",  rawm, ".ind"),
        # Explicit, because one input is now ASCII: without this the merged
        # dataset could come out as text, which for the full AADR would be
        # tens of gigabytes and unreadable by extract_f2().
        "outputformat: PACKEDANCESTRYMAP",
        "testmismatch: YES",
        paste0("numthreads: ", parallel::detectCores())), par2)
      r <- run_cmd(input$mergeit_path, c("-p", shQuote(par2)), "mergeit", say)
      say("\n[mergeit] ", paste(tail(r$out, 15), collapse = "\n[mergeit] "))
      if (!file.exists(paste0(rawm, ".geno"))) {
        say("ABORT: mergeit produced no output - see log above."); return(FALSE)
      }
      
      # 6. scrub ambiguous sites from the merged set
      incProgress(0.1, detail = "final clean-up")
      if (isTRUE(input$scrub_merged) && isTRUE(input$drop_ambiguous) &&
          file.exists(ambf)) {
        par3 <- file.path(sdir, "app_scrub.par")
        writeLines(c(
          paste0("genotypename: ", rawm, ".geno"),
          paste0("snpname: ",      rawm, ".snp"),
          paste0("indivname: ",    rawm, ".ind"),
          paste0("genotypeoutname: ", final, ".geno"),
          paste0("snpoutname: ",      final, ".snp"),
          paste0("indivoutname: ",    final, ".ind"),
          paste0("badsnpname: ", ambf),
          "outputformat: PACKEDANCESTRYMAP",
          "pordercheck: YES"), par3)
        r <- run_cmd(input$convertf_path, c("-p", shQuote(par3)),
                     "convertf scrub", say)
        if (!file.exists(paste0(final, ".geno"))) {
          say("WARNING: scrub step produced no output; falling back to raw merge.")
          say(paste(tail(r$out, 8), collapse = "\n"))
          for (e in c("geno", "snp", "ind"))
            file.copy(paste0(rawm, ".", e), paste0(final, ".", e), overwrite = TRUE)
        } else {
          say("\nstripped ambiguous sites from merged dataset")
        }
      } else {
        for (e in c("geno", "snp", "ind"))
          file.copy(paste0(rawm, ".", e), paste0(final, ".", e), overwrite = TRUE)
      }
    })
    
    if (!dataset_exists(final)) {
      say("ABORT: final merged triad missing."); return(FALSE)
    }
    
    nsnp <- length(readLines(paste0(final, ".snp"), warn = FALSE))
    nind <- length(readLines(paste0(final, ".ind"), warn = FALSE))
    say("\nDONE. ", format(nsnp, big.mark = ","), " SNPs, ",
        format(nind, big.mark = ","), " individuals")
    say("prefix for analysis: ", basename(final))
    say("folder: ", dirname(final))
    
    # Invalidate any cached f2 built on an older merge
    rv$f2 <- NULL; rv$f2_key <- NULL
    refresh_pops()
    update_pop(session, "target", rv$pops, sample_name())
    logmsg("merge complete - ", nsnp, " SNPs")
    TRUE
  }
  
  # ==========================================================================
  # F2
  # ==========================================================================
  # pref is a full path prefix (directory + file stem)
  ensure_f2 <- function(pops, pref) {
    pops <- unique(pops)
    key  <- paste0(pref, "::", paste(sort(pops), collapse = "|"))
    if (!is.null(rv$f2) && identical(rv$f2_key, key)) {
      logmsg("reusing in-memory f2 (", length(pops), " pops)"); return(TRUE)
    }
    
    missing <- setdiff(pops, rv$pops)
    if (length(missing) > 0) {
      showNotification(paste0("Not in dataset: ", paste(missing, collapse = ", ")),
                       type = "error", duration = 10)
      logmsg("ABORT - populations absent: ", paste(missing, collapse = ", "))
      return(FALSE)
    }
    
    outdir <- f2_dir_for(pref)
    cached <- f2_available_pops(outdir)
    
    # Reuse precomputed blocks when every requested population is already there.
    # afprod must match what extract_f2() wrote below: with afprod = TRUE the
    # blocks on disk are allele-frequency products, and reading them back
    # without the flag either errors or silently returns the wrong statistic.
    if (length(cached) > 0 && all(pops %in% cached)) {
      ok <- tryCatch({
        rv$f2 <- f2_from_precomp(outdir, pops = pops, afprod = TRUE); TRUE
      }, error = function(e) { logmsg("cache load failed: ", conditionMessage(e)); FALSE })
      if (ok) {
        rv$f2_key   <- key
        rv$f2_dir   <- outdir
        rv$snp_info <- get_snp_block_info(rv$f2, outdir)
        logmsg("loaded cached f2 from disk - blocks: ", rv$snp_info$blocks,
               "  SNPs: ", rv$snp_info$snps)
        showNotification("Reused precomputed f2 blocks.", type = "message")
        return(TRUE)
      }
    }
    
    hidden <- NULL
    withProgress(message = "Extracting f2 blocks", value = 0.1, {
      famp <- paste0(pref, ".fam")
      if (file.exists(famp)) { hidden <- paste0(famp, ".bak"); file.rename(famp, hidden) }
      on.exit({ if (!is.null(hidden) && file.exists(hidden)) file.rename(hidden, famp) },
              add = TRUE)
      
      incProgress(0.2, detail = paste(length(pops), "populations"))
      ok <- tryCatch({
        extract_f2(pref = pref, outdir = outdir,
                   pops = pops, maxmem = 4000, auto_only = FALSE,
                   afprod = TRUE, overwrite = TRUE)
        TRUE
      }, error = function(e) {
        showNotification(paste("extract_f2 failed:", conditionMessage(e)),
                         type = "error", duration = NULL)
        logmsg("extract_f2 ERROR: ", conditionMessage(e)); FALSE
      })
      if (!ok) return(FALSE)
      
      incProgress(0.6, detail = "loading blocks")
      
      # pops = pops, not the whole directory. extract_f2(overwrite = TRUE)
      # replaces only the populations it was asked for, so a cache dir reused
      # across models can hold leftovers from an earlier, different population
      # set. Reading the whole directory then pulls those in and fails on the
      # inconsistency - or, worse, succeeds with a mismatched set.
      f2l <- tryCatch(
        f2_from_precomp(outdir, pops = pops, afprod = TRUE),
        error = function(e) {
          showNotification(paste("f2_from_precomp failed:", conditionMessage(e)),
                           type = "error", duration = NULL)
          logmsg("f2_from_precomp ERROR: ", conditionMessage(e))
          logmsg("  outdir: ", outdir)
          logmsg("  requested ", length(pops), " pops; directory holds ",
                 length(f2_available_pops(outdir)))
          logmsg("  If this persists, delete the cache directory above and ",
                 "re-run - a half-written extraction cannot be recovered.")
          NULL
        })
      if (is.null(f2l)) return(FALSE)
      
      rv$f2     <- f2l
      rv$f2_key <- key
      rv$f2_dir <- outdir
      rv$snp_info <- get_snp_block_info(rv$f2, outdir)
      logmsg("f2 ready - blocks: ", rv$snp_info$blocks,
             "  SNPs: ", rv$snp_info$snps, "  [", rv$snp_info$source, "]")
    })
    TRUE
  }
  
  scale_line <- reactive({
    si <- rv$snp_info
    if (is.null(si)) return("")
    paste0("Release: ", input$release, " | Blocks: ", si$blocks,
           " | SNPs: ", if (is.na(si$snps)) "NA" else format(round(si$snps), big.mark = ","))
  })
  
  # ==========================================================================
  # ANALYSIS STEPS
  # ==========================================================================
  do_qpadm <- function(pref) {
    if (input$engine == "STANDARD") {
      if (length(input$left) < 1 || length(input$right) < 2) {
        showNotification("Need >= 1 source and >= 2 outgroups.", type = "error")
        return(FALSE)
      }
      pops <- unique(c(input$target, input$left, input$right))
      if (!ensure_f2(pops, pref)) return(FALSE)
      
      res <- tryCatch(qpadm(data = rv$f2, left = input$left,
                            right = input$right, target = input$target),
                      error = function(e) {
                        showNotification(paste("qpAdm failed:", conditionMessage(e)),
                                         type = "error", duration = NULL)
                        logmsg("qpadm ERROR: ", conditionMessage(e)); NULL })
      if (is.null(res)) return(FALSE)
      rv$result <- res
      
      r0 <- res$pop %>% filter(str_detect(pat, "^0+$"))
      pval <- r0$p[1]; chisq <- r0$chisq[1]
      p_ok <- pval >= 0.05
      z_ok <- all(abs(res$weights$z) >= input$z_thd)
      w_ok <- all(res$weights$weight >= 0)
      s_ok <- all(res$weights$se <= input$se_thd)
      feas <- p_ok && z_ok && w_ok && s_ok
      
      reasons <- c()
      if (!p_ok) reasons <- c(reasons, sprintf("P (%.5f) < 0.05", pval))
      if (!z_ok) reasons <- c(reasons, paste0("a source |Z| < ", input$z_thd))
      if (!w_ok) reasons <- c(reasons, "a negative weight")
      if (!s_ok) reasons <- c(reasons, paste0("an SE > ", input$se_thd))
      
      subtitle <- paste0("Chi-Squared: ", round(chisq, 2),
                         ", P-Value: ", sprintf("%.8f", pval), "\n",
                         if (feas) "STATUS: FEASIBLE (PASS)"
                         else paste0("STATUS: INFEASIBLE (FAIL)\n",
                                     str_wrap(paste0("Reason: ",
                                                     paste(reasons, collapse = " & ")), 70)))
      footer <- paste0(scale_line(), "\n\nRight Outgroups:\n",
                       str_wrap(paste(input$right, collapse = ", "), 90))
      
      # Kept so the plot can be rebuilt when the theme is toggled, without
      # re-running qpAdm
      rv$chart_args <- list(
        weights  = res$weights,
        title    = paste0("Target: ", input$target, "   [", input$release, "]"),
        subtitle = subtitle, feasible = feas, footer = footer,
        z_thd = input$z_thd, se_thd = input$se_thd)
      rebuild_chart()
      
      rv$report <- paste0(
        "====================================================================\n",
        " QPADM STANDARD ANALYSIS\n Target:  ", input$target,
        "\n Release: ", input$release, "\n Sample:  ", sample_name(),
        "\n Dataset: ", pref,
        "\n Time:    ", as.character(Sys.time()),
        "\n====================================================================\n\n",
        "--- DATA SCALE ---\n  ", scale_line(),
        "\n  SNP source: ", rv$snp_info$source,
        "\n  Populations extracted: ", length(pops), "\n\n",
        "--- SOURCES (LEFT) ---\n", paste(input$left, collapse = "\n"), "\n\n",
        "--- OUTGROUPS (RIGHT) ---\n", paste(input$right, collapse = "\n"), "\n\n",
        "--- WEIGHTS ---\n",
        paste(capture.output(print(res$weights)), collapse = "\n"), "\n\n",
        "--- FIT SUMMARY ---\n",
        paste(capture.output(print(res$pop)), collapse = "\n"), "\n")
      logmsg("qpAdm done - p = ", signif(pval, 4),
             if (feas) "  FEASIBLE" else "  INFEASIBLE")
      return(TRUE)
    }
    
    # ROTATION
    if (length(input$rot_pool) < 2 || length(input$rot_fix) < 2) {
      showNotification("Need >= 2 in the pool and >= 2 fixed right.", type = "error")
      return(FALSE)
    }
    pops <- unique(c(input$target, input$rot_pool, input$rot_fix))
    if (!ensure_f2(pops, pref)) return(FALSE)
    
    rot <- tryCatch(qpadm_rotate(rv$f2, leftright = input$rot_pool,
                                 rightfix = input$rot_fix, target = input$target),
                    error = function(e) {
                      showNotification(paste("Rotation failed:", conditionMessage(e)),
                                       type = "error", duration = NULL)
                      logmsg("rotate ERROR: ", conditionMessage(e)); NULL })
    if (is.null(rot)) return(FALSE)
    
    all_models <- as_tibble(rot); keep <- list()
    withProgress(message = "Screening rotation models", value = 0, {
      cand <- all_models %>% filter(p >= 0.05) %>% arrange(desc(p))
      n <- nrow(cand)
      if (n > 0) for (i in seq_len(n)) {
        incProgress(1 / n, detail = paste(i, "/", n))
        srcs <- cand$left[[i]]
        if (length(srcs) < input$min_sources) next
        if (length(input$rot_must) > 0 && !all(input$rot_must %in% srcs)) next
        rgt <- setdiff(pops, c(input$target, srcs))
        fit <- tryCatch(qpadm(data = rv$f2, left = srcs, right = rgt,
                              target = input$target), error = function(e) NULL)
        if (is.null(fit)) next
        if (!all(fit$weights$weight >= 0)) next
        if (!all(abs(fit$weights$z) >= input$z_thd)) next
        if (!all(fit$weights$se <= input$se_thd)) next
        r0 <- fit$pop %>% filter(str_detect(pat, "^0+$"))
        keep[[length(keep) + 1]] <- tibble(
          rank = length(keep) + 1, p = r0$p[1], chisq = r0$chisq[1],
          sources = paste(srcs, collapse = " + "),
          weights = paste(sprintf("%.1f%%", fit$weights$weight * 100), collapse = " / "))
      }
    })
    rv$rotation <- if (length(keep)) bind_rows(keep) else tibble()
    rv$report <- paste0("qpAdm ROTATION\n Target: ", input$target,
                        "\n Release: ", input$release, "\n ", scale_line(),
                        "\n Models evaluated: ", nrow(all_models),
                        "\n Feasible: ", nrow(rv$rotation), "\n\n",
                        paste(capture.output(print(rv$rotation, n = Inf)), collapse = "\n"))
    logmsg("rotation done - ", nrow(rv$rotation), " feasible of ", nrow(all_models))
    TRUE
  }
  
  do_f4 <- function(pref) {
    base <- if (is.null(input$f4_base) || input$f4_base == "") "Mbuti.DG" else input$f4_base
    if (is.null(input$f4_control) || input$f4_control == "" ||
        length(input$f4_tests) < 1) {
      showNotification("f4 needs a control and >= 1 test population.", type = "error")
      return(FALSE)
    }
    pops <- unique(c(base, input$f4_control, input$target, input$f4_tests))
    if (!ensure_f2(pops, pref)) return(FALSE)
    
    res <- tryCatch(f4(data = rv$f2, pop1 = base, pop2 = input$f4_tests,
                       pop3 = input$f4_control, pop4 = input$target),
                    error = function(e) {
                      showNotification(paste("f4 failed:", conditionMessage(e)),
                                       type = "error", duration = NULL)
                      logmsg("f4 ERROR: ", conditionMessage(e)); NULL })
    if (is.null(res)) return(FALSE)
    
    rv$f4 <- as_tibble(res) %>%
      mutate(verdict = case_when(
        abs(z) >= 3 & est > 0 ~ paste0("excess in ", input$target),
        abs(z) >= 3 & est < 0 ~ paste0("excess in ", input$f4_control),
        abs(z) >= 2           ~ "suggestive only",
        TRUE                  ~ "no difference")) %>%
      arrange(desc(abs(z)))
    
    f4_txt <- paste0("F4 ASYMMETRY\n Test: f4(", base, ", X ; ",
                     input$f4_control, ", ", input$target, ")\n Release: ",
                     input$release, "\n ", scale_line(), "\n\n",
                     " est > 0 : ", input$target, " is closer to X\n",
                     " est < 0 : ", input$f4_control, " is closer to X\n",
                     " |Z| >= 3 significant, 2-3 suggestive\n\n",
                     paste(capture.output(print(rv$f4, n = Inf)), collapse = "\n"))
    rv$report <- if (nchar(rv$report)) paste0(rv$report, "\n\n", f4_txt) else f4_txt
    logmsg("f4 done - ", sum(abs(rv$f4$z) >= 3), " of ", nrow(rv$f4), " at |Z| >= 3")
    TRUE
  }
  
  # ==========================================================================
  # RUN DISPATCH
  # ==========================================================================
  observeEvent(input$run, {
    rv$result <- NULL; rv$rotation <- NULL; rv$f4 <- NULL
    rv$plot <- NULL; rv$chart_args <- NULL; rv$report <- ""
    
    wf <- input$workflow
    
    if (wf %in% c("MERGE", "ALL")) {
      updateTabsetPanel(session, "tabs", selected = "Merge")
      ok <- run_merge()
      if (!ok) { showNotification("Merge failed - see Merge tab.", type = "error"); return() }
      showNotification("Merge complete.", type = "message")
      if (wf == "MERGE") return()
    }
    
    pref <- active_path()
    if (!dataset_exists(pref)) {
      showNotification(paste0("Dataset not found: ", pref), type = "error"); return()
    }
    if (is.null(input$target) || input$target == "") {
      showNotification("Choose a target population.", type = "error"); return()
    }
    
    if (wf %in% c("QPADM", "ALL")) {
      if (do_qpadm(pref)) {
        updateTabsetPanel(session, "tabs",
                          selected = if (input$engine == "ROTATION") "Rotation" else "Result")
      }
    }
    
    if (wf %in% c("F4", "ALL")) {
      if (do_f4(pref) && wf == "F4") updateTabsetPanel(session, "tabs", selected = "f4")
    }
  })
  
  # ==========================================================================
  # OUTPUTS
  # ==========================================================================
  # bg = "transparent" is the one that matters. renderPlot() opens its PNG
  # device with a white background, and theme_void() blanks plot.background, so
  # anything the donut does not paint - the margins, and the strip left when the
  # device is wider than the plot - comes back white regardless of page CSS.
  # The explicit plot.background in make_chart() covers the plot itself; this
  # covers the device under it.
  output$donut <- renderPlot({ req(rv$plot); rv$plot }, bg = "transparent")
  
  output$verdict_box <- renderUI({
    req(rv$result)
    r0 <- rv$result$pop %>% filter(str_detect(pat, "^0+$"))
    p  <- r0$p[1]
    ok <- p >= 0.05 && all(abs(rv$result$weights$z) >= input$z_thd) &&
      all(rv$result$weights$weight >= 0) &&
      all(rv$result$weights$se <= input$se_thd)
    th <- cur_theme()
    div(style = paste0("padding:10px;border-radius:5px;margin-bottom:10px;",
                       "background:", if (ok) th$pass_bg else th$fail_bg, ";",
                       "color:", if (ok) th$pass else th$fail, ";font-weight:700;"),
        if (ok) "FEASIBLE (PASS)" else "INFEASIBLE (FAIL)",
        span(style = "font-weight:400;margin-left:12px;", sprintf("p = %.6f", p)))
  })
  
  output$weights_tbl <- renderTable({
    req(rv$result)
    rv$result$weights %>%
      mutate(weight = sprintf("%.2f%%", weight * 100),
             se = sprintf("%.2f%%", se * 100), z = sprintf("%.2f", z))
  }, striped = TRUE, spacing = "xs")
  
  output$popdrop_txt <- renderPrint({ req(rv$result); print(rv$result$pop, n = Inf) })
  
  output$f4_txt <- renderPrint({
    if (is.null(rv$f4)) cat("Run the f4 workflow to populate this tab.\n")
    else print(rv$f4, n = Inf)
  })
  
  output$rotation_tbl <- renderTable({
    req(rv$rotation)
    if (nrow(rv$rotation) == 0) tibble(message = "No feasible models.") else rv$rotation
  }, striped = TRUE, spacing = "xs")
  
  output$merge_txt <- renderText({
    if (nchar(rv$merge_log)) rv$merge_log else "No merge run yet."
  })
  
  output$report_txt <- renderText({
    if (nchar(rv$report)) rv$report else "Nothing to report yet."
  })
  
  output$log_txt <- renderText({
    if (length(rv$log)) paste(rv$log, collapse = "\n") else "(empty)"
  })
  
  output$dl_report <- downloadHandler(
    filename = function() paste0(input$target, "_", input$release, "_",
                                 tolower(input$workflow), "_report.txt"),
    content  = function(f) writeLines(rv$report, f))
  
  output$dl_plot <- downloadHandler(
    filename = function() paste0(input$target, "_", input$release, "_",
                                 tolower(input$chart_type), ".png"),
    content  = function(f) {
      req(rv$plot)
      # Match the on-screen theme, so a dark-theme download is not a dark plot
      # on a white sheet
      ggsave(f, plot = rv$plot, width = 11.5, height = 5.8, dpi = 300,
             bg = cur_theme()$bg)
    })
  
  # ==========================================================================
  # PRESETS
  # ==========================================================================
  refresh_presets <- function() {
    fs <- list.files(PRESET_DIR, pattern = "\\.rds$")
    updateSelectInput(session, "preset_load", choices = sub("\\.rds$", "", fs))
  }
  observe({ refresh_presets() })
  
  observeEvent(input$save_preset, {
    nm <- trimws(input$preset_name)
    if (nm == "") { showNotification("Name the preset first.", type = "warning"); return() }
    saveRDS(list(workflow = input$workflow, release = input$release,
                 theme = input$theme, chart_type = input$chart_type,
                 data_mode = input$data_mode, sample_name = input$sample_name,
                 engine = input$engine, target = input$target,
                 left = input$left, right = input$right,
                 rot_pool = input$rot_pool, rot_fix = input$rot_fix,
                 rot_must = input$rot_must, min_sources = input$min_sources,
                 f4_control = input$f4_control, f4_base = input$f4_base,
                 f4_tests = input$f4_tests,
                 z_thd = input$z_thd, se_thd = input$se_thd),
            file.path(PRESET_DIR, paste0(nm, ".rds")))
    refresh_presets()
    showNotification(paste0("Saved preset '", nm, "'"), type = "message")
    logmsg("saved preset: ", nm)
  })
  
  observeEvent(input$load_preset, {
    nm <- input$preset_load
    if (is.null(nm) || nm == "") return()
    p <- readRDS(file.path(PRESET_DIR, paste0(nm, ".rds")))
    if (!is.null(p$theme)) updateRadioButtons(session, "theme", selected = p$theme)
    if (!is.null(p$chart_type))
      updateSelectInput(session, "chart_type", selected = p$chart_type)
    updateRadioButtons(session, "workflow",  selected = p$workflow)
    updateRadioButtons(session, "release",   selected = p$release)
    updateRadioButtons(session, "data_mode", selected = p$data_mode)
    updateRadioButtons(session, "engine",    selected = p$engine)
    # personal_base is the pre-folder name for the same field
    nm <- if (!is.null(p$sample_name)) p$sample_name else p$personal_base
    if (!is.null(nm)) updateTextInput(session, "sample_name", value = nm)
    updateNumericInput(session, "min_sources", value = p$min_sources)
    updateNumericInput(session, "z_thd",  value = p$z_thd)
    updateNumericInput(session, "se_thd", value = p$se_thd)
    for (id in c("target", "left", "right", "rot_pool", "rot_fix", "rot_must",
                 "f4_control", "f4_base", "f4_tests")) {
      update_pop(session, id, rv$pops, p[[id]])
    }
    showNotification(paste0("Loaded preset '", nm, "'"), type = "message")
    logmsg("loaded preset: ", nm)
  })
}

shinyApp(ui, server)