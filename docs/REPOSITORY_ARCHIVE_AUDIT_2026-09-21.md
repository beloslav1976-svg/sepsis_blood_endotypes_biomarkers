# Repository/archive audit 2026-09-21

Authoritative inputs: Beloussov_et_al_Critical_Care_Research.docx, SCRIPT_REGISTRY_Critical_Care_Sepsis_2026-09-20.txt, HANDOFF_Critical_Care_Sepsis_2026-09-20.txt, and the private local project scripts directory.

## Findings

- Current public GitHub release is v0.1.0, published 2026-09-01, with Zenodo version DOI 10.5281/zenodo.22228576 and concept DOI 10.5281/zenodo.22228575.
- Current GitHub tree stages scripts 135-168 and retains historical 152/154 Table S3/Figure S2 outputs.
- Local final package contains late Critical Care patches from 2026-09-17 to 2026-09-20.
- Active/final script comparison before sync: 23 scripts differed from GitHub; 164b, 169b, and 169c were missing on GitHub.
- Local script inventory classification: ACTIVE_FINAL 27; UPSTREAM_ACTIVE 57; BACKUP 117; SUPERSEDED 36; SEPARATE_PROJECT_BRANCH 130; NOT_USED_IN_CRITICAL_CARE 24.

## Local sync actions

- Replaced publication scripts folder with curated analysis_scripts/publication_scripts_135_169c/.
- Added foundational scripts 01-10 and upstream support scripts 107-144 in separate folders.
- Replaced publication outputs with current final main and supplementary files.
- Replaced historical S2/Table S3 outputs with 169c tested-gene-universe outputs.
- Replaced earlier S7 output with 164b publication-patch output.
- Replaced freeze records with local final 167/168 freeze directories.
- Regenerated MANIFEST.csv after local sync.

## Publication completion

- GitHub commit `e524b01` was pushed to `main`; annotated tag and GitHub release `v0.2.0` were created on 2026-09-22.
- Zenodo automatically archived the exact GitHub release as `beloslav1976-svg/sepsis_blood_endotypes_biomarkers-v0.2.0.zip` (27,338,787 bytes; MD5 `687b0cc5269d49b934559d8f3fa8892c`).
- Zenodo version DOI is 10.5281/zenodo.22896435; concept DOI remains 10.5281/zenodo.22228575.
- Zenodo metadata were verified: title matches the Critical Care package title, version is `v0.2.0`, publication date is 2026-09-22, access is open, and the related identifier points to the GitHub `v0.2.0` tag.
- The manuscript Availability statement and Zenodo reference should cite version DOI 10.5281/zenodo.22896435.

## Remaining verification

- GEO/SRA unauthenticated browser verification was blocked by NCBI reCAPTCHA. The manuscript records GSE345856, BioProject PRJNA1522244, private hold until 24 December 2026, and GEO reviewer access; confirm these private settings in the NCBI Submission Portal before journal submission.
