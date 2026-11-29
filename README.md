# IJMS Manuscript Revision and Reproducibility Package v0.3.0

This release accompanies “A Five-Gene Host-Response Score Links Blood Transcriptomic Endotypes to Organ Dysfunction Severity in Sepsis” (IJMS manuscript ijms-4683867).

## Download the exact package

Download the attached asset **IJMS_v0.3.0_PUBLIC_RELEASE_CANDIDATE_R2_2026-11-29.zip** from the [GitHub v0.3.0 release](https://github.com/beloslav1976-svg/sepsis_blood_endotypes_biomarkers/releases/tag/v0.3.0) or the [Zenodo v0.3.0 archive](https://doi.org/10.5281/zenodo.24651017). This ZIP is the authoritative versioned package and includes its SHA-256 manifest. GitHub-generated “Source code” archives are snapshots of the repository tree and are not substitutes for this attached R2 package.

Archive SHA-256: `1D5DB40FFE987EB4A2967FB77CFC7E2E801CAE42339FD3A671FB44C4986CCE8F`.

## Package contents

The R2 package contains manuscript-aligned main and supplementary figures, eligible supplementary workbooks, analysis scripts, selected aggregated and external-cohort results, reference standardization parameters, historical candidate-panel selection records, provenance maps, and the execution workflow. Full Supplementary Table S2 and restricted discovery-cohort clinical records are not included.

## Reproducibility scope

Run `python verification/check_frozen_external_scores.py` from an extracted package to verify the frozen primary external results: GSE154918 AUC = 0.655982906 and GSE185263 Spearman correlation with SOFA = 0.311496310. This is numerical verification of saved external scores, not an independent rerun of the full R workflow from raw transcriptomic data. See `docs/EXECUTION_WORKFLOW.md` for input requirements and limitations.

The five-gene score is `mean[z(CD177), z(HK3), z(IRAK3)] - mean[z(CARD11), z(IKZF2)]`. Standardization is cohort-specific; the score does not establish a transferable clinical threshold.

## Data availability

The discovery-cohort processed expression data are deposited in GEO under accession [GSE345856](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE345856), with raw sequencing data under BioProject PRJNA1522244. External cohorts are [GSE154918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154918) and [GSE185263](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185263). Public GEO access does not extend to additional discovery-cohort clinical records, which are withheld.

## Citation and archive

Authors: Vyacheslav Beloussov (ORCID 0000-0003-1922-156X), Vitaliy Strochkov (ORCID 0000-0003-3399-2942), and Nurlan Sandybayev (ORCID 0000-0003-1814-2798). Cite this version using DOI [10.5281/zenodo.24651017](https://doi.org/10.5281/zenodo.24651017). The all-versions concept DOI is [10.5281/zenodo.22228575](https://doi.org/10.5281/zenodo.22228575).

The repository's MIT license applies as stated in the repository. GEO and other third-party materials remain subject to their applicable source terms.
