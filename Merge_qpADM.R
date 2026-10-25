# ==============================================================================
# STEP 0: USER SETUP CONFIGURATION
# ==============================================================================
# Set your working environment directory on your Mac

setwd('/Users/syamantaksengupta/DocumentsSyamantaksMacBookPro14/DNAResearch/Admixtool_Stats_Projects/Genotype_Data/')

# Hardcode your exact 23andMe/Ancestry raw data text file name here
input_file <- "AVIJIT_SEN_Enhanced_Claude_23andme_format.txt"

# 1 for HO, 2 for 1240K
dataset_choice <- "2"

# File Details for the input 23andMe/Ancestry TXT file
sex_code       <- "1"         # "1"=male, "2"=female, "0"=unknown
individual_id  <- "Abhijit"  # Display label for the .ind/.fam files

# Output configuration
output_base    <- "Abhijit_classic"

# ==============================================================================
# STEP 1: INITIALIZE ENVIRONMENT AND PARAMETERS
# ==============================================================================
# dataset_name <- if (dataset_choice == "1") "HO" else "1240K"
# 
# 
# geno1_path <- paste0("aadr_v62.0_", dataset_name, "_public.geno")
# snp1_path  <- paste0("aadr_v62.0_", dataset_name, "_public.snp")
# ind1_path  <- paste0("aadr_v62.0_", dataset_name, "_public.ind")

geno1_path <- paste0("v66.2M_compatibility.aadr.PUB.pack", ".geno")
snp1_path  <- paste0("v66.2M_compatibility.aadr.PUB.pack", ".snp")
ind1_path  <- paste0("v66.2M_compatibility.aadr.PUB.pack", ".ind")

# Ensure the hardcoded file exists before proceeding
if (!file.exists(input_file)) {
  stop(paste("The hardcoded input file was not found in the directory:", input_file))
}

# ==============================================================================
# STEP 2: CONVERT THE SAMPLE
# ==============================================================================
sample_output_base <- paste0(output_base, "_1")
message(paste("Processing hardcoded file:", input_file, "..."))

# Run initial Plink conversion
system2("./plink", args = c(
  "--23file", input_file, 
  "--list-23-indels", 
  "--allow-no-sex",
  "--make-bed", 
  "--out", sample_output_base
))

# Construct updated PLINK .fam line parameters
fam_file_path <- paste0("./", sample_output_base, ".fam")
new_fam_line  <- paste("FID", individual_id, "0", "0", sex_code, "-9\n")

if (file.exists(fam_file_path)) {
  writeLines(new_fam_line, con = fam_file_path)
  message(paste(".fam file updated:", fam_file_path))
} else {
  stop(paste(".fam file not found:", fam_file_path))
}

# ==============================================================================
# STEP 3: PREPARE PLINK PREFIX
# ==============================================================================
message("Preparing PLINK files...")
merged_prefix <- paste0(output_base, "_merged")

# Since it is a single hardcoded sample, copy/rename files directly to the merged prefix
for (ext in c("bed", "bim", "fam")) {
  file.copy(paste0(sample_output_base, ".", ext), paste0(merged_prefix, ".", ext), overwrite = TRUE)
}
message(paste("PLINK files staged under prefix:", merged_prefix))

# ==============================================================================
# STEP 4: CONVERSION TO EIGENSTRAT FORMAT
# ==============================================================================
bedfilepath     <- paste0(getwd(), "/", merged_prefix, ".bed")
bimfilepath     <- paste0(getwd(), "/", merged_prefix, ".bim")
famfilepath     <- paste0(getwd(), "/", merged_prefix, ".fam")
genotypeoutname <- paste0(output_base, "_converted.geno")
snpoutname      <- paste0(output_base, "_converted.snp")
indivoutname    <- paste0(output_base, "_converted.ind")

convertf_param_content <- paste0("
genotypename: ", bedfilepath, "
snpname: ", bimfilepath, "
indivname: ", famfilepath, "
genotypeoutname: ", genotypeoutname, "
snpoutname: ", snpoutname, "
indivoutname: ", indivoutname, "
prodercheck: YES
")

writeLines(convertf_param_content, con = "convertf_param.par")
message("convertf parameter file created successfully.")

system2("/opt/homebrew/bin/convertf", args = c("-p", "convertf_param.par"))

# ==============================================================================
# STEP 5: MERGE WITH THE MAIN REFERENCE DATASET
# ==============================================================================
num_threads <- parallel::detectCores()

mergeit_param_content <- paste0("
geno1: ", geno1_path, "
snp1: ", snp1_path, "
ind1: ", ind1_path, "
geno2: ", genotypeoutname, "
snp2: ", snpoutname, "
ind2: ", indivoutname, "
genooutfilename: ", output_base, "_merged.geno", "
snpoutfilename: ", output_base, "_merged.snp", "
indoutfilename: ", output_base, "_merged.ind", "
testmismatch: NO
numthreads: ", num_threads, "
")

writeLines(mergeit_param_content, con = "mergeit_param.par")
message("Running mergeit...")

# Execute mergeit with error catching
merge_status <- tryCatch({
  system2("mergeit", args = c("-p", "mergeit_param.par"))
  TRUE
}, error = function(e) {
  message(paste0("An unexpected error occurred during mergeit: ", e$message))
  FALSE
})

# Final Verification
expected_extensions <- c("geno", "snp", "ind")
expected_files <- paste0(output_base, "_merged.", expected_extensions)

if (merge_status && all(file.exists(expected_files))) {
  message("Final check: All expected merged files exist. Merging completed successfully.")
} else {
  message("Final check: An error occurred during merging. Some expected merged files are missing.")
  message("Please review your log console output or check for genetic coordinate anomalies.")
}