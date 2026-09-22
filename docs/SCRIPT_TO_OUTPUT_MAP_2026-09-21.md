# Script-to-output map

Date: 2026-09-21

This map reflects the final Critical Care release package after the September 2026 repository/archive audit. It includes only scripts and outputs required to reproduce or document the manuscript package.

| Output | Final script source | Notes |
|---|---|---|
| Main Table 1 | 151_build_Table1_and_TableS1_discovery_blood_cohort.R | Discovery cohort table. |
| Figure 1 | 147_build_Figure1_robust_blood_transcriptomic_response.R | Robust blood DE response. |
| Figure 2 | 145_build_endotype_five_gene_main_figure.R; 145b_polish_endotype_five_gene_main_figure.R | Final Figure 2 uses Critical Care V8 polish. |
| Figure 3 | 148_build_Figure3_clinical_context_and_signature_convergence.R | Clinical context and signature convergence. |
| Figure 4 | 149_build_Figure4_GSE154918_external_validation.R | GSE154918 external evaluation; primary sepsis+shock vs uncomplicated endpoint remains negative. |
| Figure 5 | 150_build_Figure5_GSE185263_severity_validation.R | GSE185263 SOFA severity evaluation. |
| Supplementary Figure S1 | 153_build_FigureS1_discovery_blood_QC.R | Discovery QC; ERCC excluded from biological PCA. |
| Supplementary Figure S2 | 169b_recalculate_blood_ORA_tested_gene_universe.R; 169c_update_TableS3_FigureS2_tested_gene_universe.R | Final tested-gene-universe ORA background = 12,393 biological targets. Supersedes 154 output for release. |
| Supplementary Figure S3 | 146_build_SRS_CTS_robustness_supplementary_figure.R | SRS k sensitivity and CTS robustness; final wording uses sequencing chips. |
| Supplementary Figure S4 | 158_build_FigureS4_panel_development_internal_validation.R | Candidate panel development/internal validation. |
| Supplementary Figure S5 | 160_build_FigureS5_complete_clinical_landscape.R | Complete 60-test exploratory clinical association landscape. |
| Supplementary Figure S6 | 162_build_FigureS6_signature_convergence..R | Final signature convergence; double-dot filename preserved from source. |
| Supplementary Figure S7 | 164b_build_FigureS7_GSE154918_publication_patch.R | Final publication patch; supersedes earlier 164 output. |
| Supplementary Figure S8 | 166_build_FigureS8_GSE185263_external_sensitivity.R | External sensitivity/context analyses; mortality q displayed as 0.0034. |
| Supplementary Table S1 | 151_build_Table1_and_TableS1_discovery_blood_cohort.R | Deidentified blood metadata. |
| Supplementary Table S2 | 152b_finalize_submission_TableS2_remove_ERCC.R | Final 12,393 biological targets, ERCC removed. |
| Supplementary Table S3 | 169b_recalculate_blood_ORA_tested_gene_universe.R; 169c_update_TableS3_FigureS2_tested_gene_universe.R | Final tested-gene-universe Table S3. |
| Supplementary Table S4 | 155_build_TableS4_SRS_CTS_assignments_robustness.R | SRS/CTS assignments and robustness. |
| Supplementary Table S5 | 156_build_TableS5_candidate_panel_screening.R | Candidate gene pool and exhaustive panel screening. |
| Supplementary Table S6 | 157_build_TableS6_internal_cross_validation.R | Repeated internal cross-validation. |
| Supplementary Table S7 | 159_build_TableS7_complete_clinical_associations.R | Complete exploratory clinical associations. |
| Supplementary Table S8 | 161_build_TableS8_published_signature_benchmarking.R | Published signature benchmarking. |
| Supplementary Table S9 | 163_build_TableS9_GSE154918_external_evaluation.R | GSE154918 external evaluation. |
| Supplementary Table S10 | 165_build_TableS10_GSE185263_external_evaluation..R | GSE185263 external evaluation; double-dot filename preserved from source. |
| Supplementary package freeze | 167_audit_and_freeze_complete_supplementary_package.R | Final supplementary freeze records. |
| Main package freeze | 168_audit_and_freeze_complete_main_manuscript_package.R | Final main package freeze records. |
