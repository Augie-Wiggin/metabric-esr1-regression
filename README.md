# metabric-esr1-regression
# ESR1 Expression in METABRIC Breast Cancer Data

A reproducible R analysis of how ESR1 mRNA expression is associated with estrogen-receptor status and selected clinical and tumor characteristics in the METABRIC breast cancer cohort.

This project demonstrates an end-to-end workflow for integrating clinical and gene-expression data, exploring the analysis cohort, fitting regression models, checking assumptions, and comparing prediction error.

## Research question

Among METABRIC primary breast tumor samples with complete data, how is ESR1 mRNA expression associated with estrogen-receptor status measured by immunohistochemistry (ER_IHC), after accounting for age at diagnosis and grade and considering PR status, HER2 status, cellularity, tumor size, and positive lymph-node count?

ESR1 mRNA expression and ER_IHC are related but different measurements: one measures transcript abundance and the other records an IHC-based protein classification. This analysis describes associations and predictive performance; it does not establish cause and effect.

## Main findings

- The expression data included 1,980 tumor samples. After matching clinical records and limiting the regression analysis to complete cases for the response and eight candidate predictors, 1,743 samples remained.
- In the backward AIC model, ER-positive tumors had an estimated ESR1 expression 3.12 log2-intensity units higher than ER-negative tumors, holding the other retained predictors constant.
- The AIC-selected model retained ER_IHC, PR status, HER2 status, age at diagnosis, grade, and cellularity. Backward AIC selection removed tumor size and positive lymph-node count.
- Ten-fold cross-validation gave very similar mean squared errors (MSE): 1.3859 for the reference regression, 1.3838 for the AIC-selected model, and 1.3848 for LASSO. The small differences do not show a meaningful predictive advantage for one approach in this analysis.
- Diagnostic checks indicated departures from residual normality and constant variance. These limitations are considered when interpreting the regression results.

## Analysis workflow

Run the five R scripts in numerical order from the repository root:

1. 01_import_and_validate.R reads the clinical and expression files, checks identifiers and missingness, extracts ESR1 expression, joins the data, and saves the joined and complete-case datasets.
2. 02_exploratory_data_analysis.R summarizes the data and creates figures showing ESR1 expression distributions and relationships with selected predictors.
3. 03_model_fitting_and_selection.R fits the full reference regression, applies backward AIC selection, and fits LASSO.
4. 04_cross_validation.R compares the three approaches using the same ten outer folds. AIC selection and LASSO tuning are carried out within each training fold before predicting the held-out fold.
5. 05_diagnostics_and_results.R creates diagnostic plots and reviews residual assumptions, influential observations, confidence intervals, and multicollinearity for the AIC-selected model.

## Reproducing the analysis

### Requirements

- R 4.5.2 was used for this project.
- The scripts use glmnet, car, and lmtest. MASS, used for backward AIC selection, is part of the standard recommended R installation.
Install the packages once in R:
~~~r
install.packages(c("glmnet", "car", "lmtest"))
~~~
### Obtain the data

The raw METABRIC files are not included in this repository. Obtain the study files through the [cBioPortal METABRIC study page](https://www.cbioportal.org/study/summary?id=brca_metabric), following the source site's access and data-use terms. Place these three tab-delimited files, with the exact filenames shown, in data/raw/:
~~~text
data/raw/data_clinical_patient.txt
data/raw/data_clinical_sample.txt
data/raw/data_mrna_illumina_microarray.txt
~~~
The expression input used here is the Illumina HT-12 v3 microarray profile. Processed RDS files are generated locally and are not tracked in Git.

### Run the scripts

In RStudio, open metabric-esr1-regression.Rproj so the project root is the working directory. Create the local data folders if they are not present:
~~~r
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
~~~
Alternatively, run these commands from a terminal opened at the repository root:
~~~sh
mkdir -p data/raw data/processed
Rscript scripts/01_import_and_validate.R
Rscript scripts/02_exploratory_data_analysis.R
Rscript scripts/03_model_fitting_and_selection.R
Rscript scripts/04_cross_validation.R
Rscript scripts/05_diagnostics_and_results.R
~~~
Run Script 1 only after placing the three source files in data/raw/. Each later script uses data or model objects saved by earlier scripts. The scripts write prepared data and result files to data/processed/ and figures to figures/.

## Repository guide

The repository tracks the analysis scripts and figures. The raw source data and processed RDS files are local-only and are not committed.
~~~text
.
├── figures/                         # EDA, LASSO, and diagnostic figures
├── scripts/                         # Five analysis scripts, run in order
├── metabric-esr1-regression.Rproj   # RStudio project file
└── README.md
~~~
After setup, create data/raw/ for the downloaded source files and data/processed/ for the prepared datasets and saved results. The combined categorical boxplots, numeric scatterplots, ESR1 distribution, LASSO tuning curve, and AIC-model diagnostics are available in figures/, along with individual predictor plots.

## Interpretation and limitations

METABRIC is observational, so the regression estimates are associations rather than causal effects. The complete-case analysis excludes samples with missing values, and the similarity of included and excluded ESR1 distributions does not establish that missingness is unrelated to the predictors. Diagnostic tests and plots also indicated nonnormal residuals and nonconstant variance, so conventional coefficient tests and confidence intervals should be read with caution. The results apply to this cohort and do not establish clinical validity or performance in another population.

## Data and study references

- cBioPortal for Cancer Genomics. [Breast cancer (METABRIC) study](https://www.cbioportal.org/study/summary?id=brca_metabric).
- Cerami, E., et al. (2012). The cBio cancer genomics portal: An open platform for exploring multidimensional cancer genomics data. *Cancer Discovery, 2*(5), 401-404. https://doi.org/10.1158/2159-8290.CD-12-0095
- Curtis, C., et al. (2012). The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups. *Nature, 486*(7403), 346-352. https://doi.org/10.1038/nature10983
- Gao, J., et al. (2013). Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. *Science Signaling, 6*(269), pl1. https://doi.org/10.1126/scisignal.2004088
