# Sepsis Blood Endotypes and Biomarkers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22228575.svg)](https://doi.org/10.5281/zenodo.22228575)

Publication-facing package for the Critical Care manuscript on blood transcriptomic endotypes and a biology-guided five-gene host-response score in sepsis.

Repository: <https://github.com/beloslav1976-svg/sepsis_blood_endotypes_biomarkers>

## Authors and citation

- Vyacheslav Beloussov ([ORCID 0000-0003-1922-156X](https://orcid.org/0000-0003-1922-156X))
- Vitaliy Strochkov ([ORCID 0000-0003-3399-2942](https://orcid.org/0000-0003-3399-2942))
- Nurlan Sandybayev ([ORCID 0000-0003-1814-2798](https://orcid.org/0000-0003-1814-2798))

Repository correspondence: Vyacheslav Beloussov ([beloslav1976@gmail.com](mailto:beloslav1976@gmail.com)). Citation metadata are provided in `CITATION.cff`.

This tree documents the `v0.2.0` Critical Care release package. The exact archived release is available under version-specific DOI [10.5281/zenodo.22896435](https://doi.org/10.5281/zenodo.22896435). The Zenodo concept DOI for all versions remains [10.5281/zenodo.22228575](https://doi.org/10.5281/zenodo.22228575).

This release incorporates the 2026-09-17 to 2026-09-20 Critical Care audit updates.

## Contents

- analysis_scripts/foundational_scripts_01_10/ - raw import, count matrix, metadata, and primary blood DESeq2 setup scripts that underpin the analysis.
- analysis_scripts/upstream_support_scripts_107_144/ - upstream blood-only endotype, biomarker, clinical-context, and external-validation scripts used before final figure/table assembly.
- analysis_scripts/publication_scripts_135_169c/ - publication-facing scripts used to build, patch, audit, and freeze the final Critical Care package.
- publication_package/main_figures_tables/ - main Table 1 and Figures 1-5 in publication formats.
- publication_package/supplementary_files/ - final Supplementary Tables S1-S10 and Supplementary Figures S1-S8, including the tested-gene-universe Table S3/Figure S2 from Script 169c.
- freeze_records/supplementary_package_167/ - final supplementary package audit, provenance, freeze lock, and MD5 manifest.
- freeze_records/main_package_168/ - final main manuscript package audit, numerical guardrails, provenance, freeze lock, and MD5 manifest.
- docs/ - release audit notes, script-to-output map, methods text, and GitHub/Zenodo metadata templates.

## Frozen analytical scope

This repository is limited to the blood-transcriptomic analyses, figures, tables, and provenance supporting the named Critical Care manuscript. Unrelated project branches and non-final script variants are not part of the curated release.

The primary study-derived five-gene panel is `CD177`, `HK3`, `IRAK3`, `CARD11`, and `IKZF2`. The score should be described as a biology-guided molecular host-response readout, not as a clinically calibrated diagnostic or prognostic assay.

## Script-to-output map

Main figures: Figure 1 <- 147; Figure 2 <- 145/145b; Figure 3 <- 148; Figure 4 <- 149; Figure 5 <- 150.

Supplementary figures: Figure S1 <- 153; Figure S2 <- 169b/169c; Figure S3 <- 146; Figure S4 <- 158; Figure S5 <- 160; Figure S6 <- 162; Figure S7 <- 164b; Figure S8 <- 166.

Supplementary tables: Table S1 <- 151; Table S2 <- 152b; Table S3 <- 169b/169c; Table S4 <- 155; Table S5 <- 156; Table S6 <- 157; Table S7 <- 159; Table S8 <- 161; Table S9 <- 163; Table S10 <- 165.

Freeze scripts: supplementary package <- 167; main package <- 168.

A detailed map is provided in `docs/SCRIPT_TO_OUTPUT_MAP_2026-09-21.md`.

## Data availability status

Study-generated processed expression data have been deposited in GEO under accession GSE345856, and raw sequencing data under BioProject PRJNA1522244. The manuscript currently states that the GEO record is under private hold until 24 December 2026 and available to peer reviewers through GEO private-access mechanisms. Public unauthenticated browser verification may be blocked by NCBI anti-bot checks; use the NCBI Submission Portal for final private-hold/reviewer-link verification.

The GitHub repository is public. Release `v0.2.0` is archived on Zenodo as version DOI 10.5281/zenodo.22896435 while retaining concept DOI 10.5281/zenodo.22228575.

## Release checklist

- Backup and superseded files are excluded from the curated release package.
- Script 169b/169c tested-gene-universe Table S3/Figure S2 supersedes the historical 152/154 Table S3/Figure S2 pair.
- Script 164b supersedes the earlier 164 Figure S7 output for publication-facing Supplementary Figure S7.
- Frozen statistics were not recalculated for typography-only figure changes.
- GitHub release/tag `v0.2.0` was created only after review of the local sync diff.
- The exact GitHub release was archived automatically by Zenodo as version DOI 10.5281/zenodo.22896435.
