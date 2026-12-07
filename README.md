# QTL scripts

These scripts test whether genetic variants are associated with molecular traits
in ALS-relevant tissue, and feed those results into the GWAS/ and MR/ follow-up
analyses (MR, SMR/HEIDI, SuSiE colocalization).

Four molecular traits are supported. They are parallel analyses, not sequential steps:

| Branch    | Molecular trait                                   | Scripts                          |
|-----------|---------------------------------------------------|----------------------------------|
| eQTL      | Gene expression (TPM, rank inverse-normal)        | prep_eQTL.sh / run_eQTL.sh       |
| sQTL      | LeafCutter junction PSI                           | prep_sQTL.sh / run_sQTL.sh       |
| cQTL      | circRNA circularization fraction                  | prep_cQTL.sh / run_cQTL.sh       |
| circ-eQTL | circRNA abundance (back-splice-junction RPM)      | prep_eQTL.sh / run_eQTL.sh `circ`|

cQTL and circ-eQTL are different: cQTL tests a circularization *fraction*;
circ-eQTL tests circRNA *abundance*. circ-eQTL is a mode of the eQTL scripts and is
documented in circ_eQTL_README.md.

Overall order:

    Genotypes                         RNA-seq measurements
    Individual VCFs                   Gene TPM / LeafCutter PSI / circRNA
        -> merge (+ optional imputation)    -> build cohort-wide matrices
        -> PLINK QC, dosage, PCs
                     \                 /
                  prep_eQTL.sh / prep_sQTL.sh / prep_cQTL.sh
                                 |
                  run_eQTL.sh / run_sQTL.sh / run_cQTL.sh
                      (standard, and genotype x ALS interaction)
                                 |
              GWAS/make_*_allele_table.sh   (run separately, see Phase 6)
                                 |
              MR/run_*_MR.sh -> MR/run_*_SuSiE_coloc.sh -> run_coloc_plot.sh
              MR/run_*_SMR_HEIDI.sh -> run_smr_heidi_plot.sh
              run_read_RPM_normalized_plots_for_QTL.sh


### Phase 1: Genotype processing ###
Produces the sample-by-variant dosage matrix (.raw), genotype PCs, and PLINK
binary files. The PLINK files are also used later for LD in SMR and colocalization.

prepare_joint_vcf_inputs.sh / prepare_joint_vcf_inputs_by_chr.sh:
    Gather and merge the individual VCFs. These are alternatives; use whichever
    matches how the source VCFs are organized.
split_vcf_by_chr.sh: Split variants by chromosome (e.g. for an imputation server).
recombine_imputed_vcfs.sh: Merge the imputed chromosome files back into one joint
    set. The imputation itself happens outside these scripts.
convert_vcf_to_plink.sh: Import into PLINK, sample/variant QC, genotype PCs, and the
    .raw dosage matrix. NOTE: contains hard-coded paths and cohort-specific logic;
    check the active settings before running it for either cohort.

QC/audit scripts (descriptive only; they do not change downstream results):
    targetALS_vcf_qc_audit.sh, answerALS_vcf_qc_audit.sh - count variants removed by QC
    answerALS_sexcheck.sh, answerALS_sexcheck_heatmap.sh  - AnswerALS sex checks


### Phase 2: Phenotype matrices ###
Rows are molecular features, columns are samples.

build_expression_matrix_for_QTL.sh -> expression_matrix.txt
    Collects per-sample gene TPM and applies a rank-based inverse normal
    transformation per gene across samples. (No TMM or log step.) QTL effects are
    therefore on the transformed scale, not directly in TPM.
prepare_joint_TPM_inputs.sh -> joint_TPM_matrix.tsv
    Tissue-specific TPM matrix, gene filtering, and QC plots via _normQC.R. This is a
    separate QC/prep path; build_expression_matrix_for_QTL.sh builds its matrix from
    the individual TPM tables, not from this output.
build_splicing_matrix_for_QTL.sh
    Junction-by-sample PSI matrix (junction = chr, strand, start, end). Missing PSI
    stays missing (not 0). Keeps junctions with SD > 0.005 and >= 5 observed samples.
build_circ_matrix_for_QTL.sh
    circ_matrix.txt               circularization fractions (cQTL); SD > 0.005 filter
    circ_counts_matrix.txt        back-splice-junction read counts
    circ_rpm_matrix.txt           BSJ reads per million primary mapped reads (circ-eQTL)
    circ_rpm_sample_metadata.tsv  RPM denominators and sources, for auditing
    The RPM denominator is bam.stat primary mapped reads, including QC-fail reads.
extract_targetALS_tissues_covariates.sh / extract_answerALS_tissues_covariates.sh:
    Pull tissue-cohort metadata (age, sex, RIN, site, etc.).


### Phase 3: Tissue-specific setup (prep_*QTL.sh) ###
Usage: EXPERIMENT=target_ALS|answer_ALS sbatch prep_<eQTL|sQTL|cQTL>.sh TISSUE

Main job: make sure the same donors appear in the same order across the genotype,
phenotype, and covariate matrices. Also builds feature/SNP location files for cis
testing, selects tissue samples, and applies filters.

TargetALS sample selection: RIN >= 3, post-mortem interval <= 40 h, and the
highest-RIN sample per donor.
Variant filter (eQTL): tissue-cohort MAF >= 0.05, >= 2 observed genotype groups,
>= 5 samples in each observed group.
Covariates:
    TargetALS: sex, age at death, genetic PC1-5, ALS status
    AnswerALS: sex, genetic PC1-5, ALS status
AnswerALS reads its wide dosage matrix in chunks.
These details differ by cohort and branch; check the specific prep_ script.


### Phase 4: Association testing (run_*QTL.sh) ###
Usage examples:
    EXPERIMENT=target_ALS sbatch run_eQTL.sh "Cerebellum" [circ] [standard|interaction] [sub_dir]
    EXPERIMENT=target_ALS sbatch run_sQTL.sh "Cerebellum" [standard|interaction]
    EXPERIMENT=target_ALS sbatch run_cQTL.sh "Cerebellum" [interaction] [sub_dir]

Each runner checks sample IDs/order across matrices, then calls R scripts, e.g.:
    _eQTL.R -> _eQTL_postprocess.R -> convert_eqtl_names.R
            -> _eQTL_manhattan.R -> _eQTL_regional_zoom.R -> _eQTL_boxplot.R
(_sQTL* and _cQTL* are the equivalents.)

Standard model (Matrix eQTL, modelLINEAR): 1 Mb cis window, cis output written for
p <= 0.02, trans output disabled. The 0.02 cutoff only controls which rows are
written; it is not the FDR significance threshold.

Interaction model (*_LINEAR_CROSS.R): tests genotype x ALS diagnosis, i.e. whether
the genetic effect differs between ALS and controls. The eQTL interaction script
also has a separate STMN2_z option that is not the default.

!! FDR WARNING !!
_eQTL_postprocess.R has a legacy fallback: if no pairs pass FDR, it writes up to 250
pairs with nominal p < 0.01 into the FDR-named output file. A filename containing
"FDR0.05" therefore does not guarantee every row passed FDR. Check the FDR column
and the log ("Falling back to top hits by raw p-value") before calling hits
significant. Circ mode and the STMN2 path do not use this fallback. This matters
downstream because GWAS/make_*_allele_table.sh reads the FDR0.05-named file.


### Phase 5: Automated wrapper (QTL.pipeline.sh) ###
Usage: bash QTL.pipeline.sh [username] [--dry-run]

Submits Slurm jobs for eQTL, sQTL, and cQTL across the default TargetALS tissues
(Motor_Cortex, Frontal_Cortex, Cervical_Spinal_Cord, Lumbar_Spinal_Cord,
Cerebellum). Override with QTL_TISSUES="..." (e.g. AnswerALS uses
iPSC_Motor_Neuron). Writes .done/.jobid status markers under
data/target_ALS/QTL/.workflow_status*.

Per QTL type and tissue:
    prep_<QTL>.sh
        |- run_<QTL>.sh <tissue>               (standard)
        '- run_<QTL>.sh <tissue> interaction   (interaction)
    after ALL standard runs finish:
        |- MR/run_<QTL>_MR.sh -> MR/run_<QTL>_SuSiE_coloc.sh -> run_coloc_plot.sh
        |- MR/run_<QTL>_SMR_HEIDI.sh -> run_smr_heidi_plot.sh
        '- run_read_RPM_normalized_plots_for_QTL.sh

The wrapper does NOT:
    - build the VCF/PLINK, expression, PSI, or circRNA inputs (Phases 1-2);
    - run GWAS/make_*_allele_table.sh (see Phase 6);
    - run circ-eQTL (not in QTL_TYPES);
    - make the interaction run wait for the standard run. Both depend only on prep,
      but interaction plotting reads standard results in places, so check the logs
      if interaction plots fail.


### Phase 6: Hand-off to GWAS/ and MR/ ###
1. GWAS/make_<eQTL|sQTL|cQTL|circ_eQTL>_allele_table.sh
   Harmonizes QTL and ALS GWAS alleles (flipping or rejecting rows as needed) and
   writes MR-ready tables; flags strong instruments (F >= 10 for eQTL). No LD pruning
   or gene-level aggregation. RUN THIS MANUALLY after the standard QTL results exist
   and before MR/run_*_MR.sh; the wrapper does not schedule it.
2. MR/run_*_MR.sh: per-SNP Wald ratios (GWAS beta / QTL beta) with GWAS p-value and
   FDR summaries. This is SNP-level prioritization, not a multi-instrument IVW MR.
3. MR/run_*_SMR_HEIDI.sh: SMR + HEIDI with a tissue-matched LD reference. HEIDI
   p >= 0.05 means heterogeneity was not detected; it does not prove causality.
4. MR/run_*_SuSiE_coloc.sh: SuSiE fine-mapping + coloc.susie; PP.H4 >= 0.80 is used
   as the reference threshold for a shared causal variant.


### Other scripts in this folder ###
Not part of every run; used to follow up selected results or specific hypotheses.
    Plots:      run_sQTL_leafviz.sh + plot_sQTL_leafviz_*.R, run_coloc_plot.sh,
                run_smr_heidi_plot.sh / smr_heidi_plot.py, _*_manhattan.R,
                _*_regional_zoom.R, _*_boxplot.R
    Read-level: run_read_RPM_normalized_plots_for_QTL.sh (+ _c9orf72 version),
                run_sQTL_splicing_difference.sh, run_cQTL_circ_difference.sh
    Annotation: run_motifbreakR_SnpEff.sh, run_RBP_junction_map.sh, rank_rbp_sqtl.py,
                pangolin.sh, match_pangolin_junctions.sh, merge_targetals_pangolin.sh
    Targeted:   TDP-43 cryptic splicing, STMN2 (prep_STMN2_CE_eQTL.sh), UNC13A
                (run_unc13a_stmn2.sh), *_strand_test.sh
    Special:    chrX_eQTL.sh, VCF audits, sex checks


### Checklist before launching ###
1. Genotype, molecular matrix, metadata, and PCs exist for the cohort.
2. The tissue prep_ job finished and its sample counts / filter logs look sensible.
3. The standard QTL results actually meet the FDR threshold (see FDR WARNING).
4. GWAS/make_*_allele_table.sh has produced the MR-ready files before MR runs.
5. Interpret each downstream output for what it is: per-SNP ratios, SMR/HEIDI, and
   SuSiE colocalization are different kinds of evidence.
