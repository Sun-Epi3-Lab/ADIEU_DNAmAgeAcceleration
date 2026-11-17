# ADIEU_DNAmAgeAcceleration
Analysis code for "QuantiFERON Positivity is Associated with Increased Epigenetic Age Across Multiple DNA Methylation Clocks in a Cross-Sectional Study."

The study includes 75 adult household contacts of people with pulmonary TB in Tbilisi, Georgia, with DNA methylation measured on the Illumina MethylationEPIC v2 array.

## Files

`01_main_analyses.R` contains the analyses reported in the main text.

`02_supplementary_analyses.R` contains the sensitivity and additional analyses reported in the Supplementary Material.

## Data

All data are available in the Gene Expression Omnibus under accession GSE351885. The raw IDAT files, the processed beta matrix (`ADIEU_EPICv2_processed_beta_matrix.txt.gz`), and a file of deidentified covariates and DNA methylation estimates (`ADIEU_covariates_epigenetic_age_estimates.csv`) are listed under the supplementary files of the series.

The covariate file contains one row per participant, with demographic and clinical covariates, QuantiFERON results, epigenetic age acceleration for each clock, DunedinPACE, the DNA methylation surrogates of the ten GrimAge2 components, and estimated cell type proportions.

Epigenetic age for the Horvath, Hannum, PhenoAge, and GrimAge (version 1) clocks was estimated with the Clock Foundation's DNA Methylation Age Calculator after converting the EPIC v2 data to the 450K probe set with sesame mLiftOver. The same calculator provided the GrimAge2 component surrogates and the cell type proportions. The PC clocks were calculated with methylCIPHER and DunedinPACE with the DunedinPACE R package, both from the measured EPIC v2 data.

Age acceleration is the residual from regressing epigenetic age on chronological age.

## Running the code

Download the covariate file and the processed beta matrix from GEO. Place them in one folder with the two scripts, and set that folder as the R working directory.

Run `01_main_analyses.R` and then `02_supplementary_analyses.R`. Results are printed to the R console.

The scripts were written for R 4.2.2 and use base R only. The clock CpG coverage analysis also needs the methylCIPHER package from HigginsChenLab, which can be installed with `remotes::install_github("HigginsChenLab/methylCIPHER")`.

## Analysis notes

All models are linear regressions of each clock on the exposure, adjusted for sex. Age is added only for DunedinPACE and the GrimAge2 components, since the age acceleration values are already residuals on age.

TB1 and TB2 responses are nil-adjusted, with negative values set to zero, and log10-transformed with a 0.1 offset. Mitogen responses are nil-adjusted and untransformed.

In the main analyses, the false discovery rate is controlled with the Benjamini-Hochberg procedure across the four clocks, separately for QFT status, TB1, and TB2. The supplementary analyses report nominal p-values.
