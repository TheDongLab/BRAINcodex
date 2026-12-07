This directory contains scripts for xQTL analyses. Here is a summary of the steps taken:

### Phase 1: Genotype Processing ###
Before you can run an eQTL, you need your genotype data cleaned and formatted.

prepare_joint_vcf_inputs.sh: Gather and organize the individual raw VCF files.
split_vcf_by_chr.sh: Used to break the genome into manageable chunks (often required for imputation servers or parallel processing).
recombine_imputed_vcfs.sh: After receiving data back from an imputation server (like TOPMed), this merges the individual chromosome files back into a joint set.
convert_vcf_to_plink.sh: This performs the final WGS QC, filters for MAF/HWE, and generates the PCA and the .raw dosage matrix needed for the eQTL software.
vcf_qc_audit.sh: This lightweight script quantifies the number of SNPs eliminated during WGS QC. It is descriptive and will not affect downstream QTL analysis, but is useful to track discarded variants.

### Phase 2: Phenotype & Covariate Prep ###
Parallel to the genotype work, you need to prepare and perform QC on your expression (TPM) and/or splicing (PSI) data.

build_expression_matrix_for_QTL.sh: Normalizes the TPMs (e.g., TMM normalization, log transformation, and Inverse Normal Transformation) to make them suitable for linear regression and aggregates expression data from various samples/batches into a single master file.
prepare_joint_TPM_inputs.sh: aggregate individual RNA-seq expression files into a single, filtered, and *tissue-specific* expression matrix formatted for eQTL analysis. Most RNAseq QC is performed in this script.
extract_targetALS_tissues_covariates.sh: Pulls the specific metadata you need (Age, Sex, RIN, Site, etc.) for the specific tissue cohort you are currently analyzing.

### Phase 3: Analysis-Specific Setup ###
Formatting the inputs specifically for the eQTL/sQTL/circQTL engine (like Matrix eQTL).

prep_xQTL.sh: These scripts align the sample IDs between your genotype matrix, your expression/splicing/circ matrix, and your covariates to ensure they are in the exact same order and matched properly. These scripts also contain a subset of additional QC parameters, specifically regarding RNA extraction quality (RIN & PMI)

### Phase 4: Execution ###
run_xQTL.sh: The final step that performs the actual association testing between your filtered variants and the expression/splicing traits.
