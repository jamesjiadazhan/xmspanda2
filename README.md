# xmspanda2

Biomarker discovery, network analysis and exploratory data analysis for metabolomics and other omics data, in R.

xmspanda2 is a modernized version of [xmsPANDA](https://github.com/kuppal2/xmsPANDA) by Karan Uppal. It has the same functions and arguments, works with current versions of R, and needs far fewer packages: 29 including indirect ones, instead of 224.

## Features

- **Preprocessing:** averaging of replicates, filters for missing values, imputation, 14 normalization methods
- **Feature selection:** limma, linear, logistic and Poisson regression, ANOVA, mixed models for repeated measures, t and Wilcoxon tests, PLS, sparse and orthogonal PLS, random forest, SVM-RFE, MARS, nearest shrunken centroids
- **Evaluation:** cross-validated accuracy, permutation tests, ROC curves
- **Networks:** correlation, partial correlation and differential networks
- **Pathways:** functional class scoring with KEGG, Reactome, LIPID MAPS and RefMet classes
- **Plots:** PCA, heatmaps, box, bar and line plots, Manhattan and volcano plots, survival curves
- **Two Shiny apps** for use without programming

## Installation

R 4.2 or newer is needed; it was tested with R 4.3.

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("jamesjiadazhan/xmspanda2")
```

### Optional packages

Some methods need one more package. If it is missing, xmspanda2 tells you what to install before the analysis starts.

| Method | Package |
|---|---|
| Random forest | Boruta, randomForest, party |
| Nearest shrunken centroids, MARS | pamr, earth |
| limma with repeated measures | statmod |
| Imputation: `"knn"`, `"bpca"`, `"randomforest"` | impute, pcaMethods, randomForest |
| Normalization: `"vsn_norm"`, `"sva_norm"` | vsn, sva |
| Partial correlation networks (`networktype = "GGM"`) | corpcor, GeneNet |
| Differential networks, module preservation | WGCNA, corrplot |
| Checks of Cox models, LASSO | survminer, glmnet |
| KEGG downloads and maps | KEGGREST, pathview |
| Shiny apps | shiny, shinyjs, shinyBS, shinyWidgets, shinycssloaders, colourpicker, DT, plotly, R.utils |

## Quick start

```r
library(xmspanda2)

# example data: feature table (m/z, retention time, one column per sample) and class labels
data(exh1n1)

res <- diffexp.lite(
  Xmat = exh1n1$Xmat, Ymat = exh1n1$Ymat, outloc = "results",
  featselmethod = "limma", normalization.method = "log2transform",
  fdrmethod = "BH", fdrthresh = 0.1
)

head(res$diffexp_metabs) # selected features
```

Tables and figures are written to the folder `results`.

- `diffexp()` has all options and can combine several methods, for example `featselmethod = c("limma", "pls")`.
- `runApp.xmsPANDALite()` and `runApp.xmsPANDA()` start the apps.
- Single steps are available too: `data_preprocess()`, `get_pca()`, `get_hca()`, `get_boxplots()`, `get_roc()`, `get_fcs()`, `metabnet()` and others.
- More examples: the scripts in [`inst`](inst) and `examples_and_manual.zip`. They were written for the original package; replace `library(xmsPANDA)` with `library(xmspanda2)`.

By default, some steps use several processor cores. Use `options(xmspanda2.cores = 1)` to run everything in one R session.

### Input files

The feature table has the columns `mz` and `time` (or `Name`), followed by one column per sample. The class labels have the sample names in the first column, in the same order as in the feature table.

| Design | Columns of the class labels |
|---|---|
| Groups or numeric outcome | Sample, Class (then covariates) |
| Two factors | Sample, Factor1, Factor2 |
| Repeated measures | Sample, Subject, Factor1 (then Factor2) |

## Differences from xmsPANDA 1.3.2

- Works with R 4.2 and newer and current versions of its packages.
- mixOmics, plsgenomics, pROC, ROCR, qvalue, ggpubr, plyr and many other packages are no longer needed. PCA, PLS, sparse PLS, PLS-DA, multilevel models, VIP, cross-validation and network plots are done with R code in this package, checked against the original packages.
- Packages for special methods are optional.
- Some figures look slightly different, for example the PCA and PLS score plots. The signs of PLS components can be flipped.
- Correlations are calculated with `stats::cor()` instead of WGCNA. This changes networks and correlation plots only for data with very large values and little variation, where WGCNA lost precision.
- The code is organized by topic, see below.

Scripts for xmsPANDA work after replacing `library(xmsPANDA)` with `library(xmspanda2)`.

## Changes

### 2.1.0

This version fixes bugs that xmsPANDA 1.3.2 also has. **Please run the analysis again if you used one of these functions with xmsPANDA or with an earlier version of xmspanda2.**

- **Fixed: `get_survivalanalysis()` mixed up the samples.** The intensities were sorted by sample ID, but the survival data were not. The results were wrong if the survival table was not already sorted by sample ID. In addition, the models with all features (including the LASSO selection) used the intensities as categories instead of numbers, and the result table was mixed up if the survival table had covariates.
- **Fixed: `limma2wayrepeat` used the subject IDs as factor 1** and the real factor 1 as factor 2. The real factor 2 was not tested. The p-values and the selected features change.
- **Fixed: wrong 95% confidence limits of hazard ratios** in `get_survivalanalysis()` and `get_forestplot()`. They are now calculated on the log scale, `exp(coef ± 1.96 × se)`. The hazard ratios and p-values of the forest plot did not change.
- **Fixed: missing plots with four figures per page** (`multiple.figures.perpanel = TRUE`). Box plots and line plots could leave out the last feature, and spaghetti plots showed only the first quarter of the features.
- **Fixed: the post hoc tables of limma did not have the first comparison**, for example `Factor1Group1-Group2`. This applies to one factor with more than two groups and to two factors. The p-values that are used to select the features did not change.

### 2.0.2

- The code was reorganized and commented. Long `if`/`else` chains use a small `case_when()` helper (same notation as in dplyr, but no new dependency), repeated blocks are now functions, unused code was removed, and everything is formatted with styler. The arguments and results of the functions did not change.
- The package circlize is no longer needed.
- Fixed: `get_hca()` stopped with an error for feature tables with the three columns Name, mz and time. xmsPANDA has the same bug.

### 2.0.1

- **Fixed: clusters were not merged with `similarity.matrix = "TOM"`.** In version 2.0.0, `get_hca()` and `diffexp()` ignored `mergeCutHeight` with this option, so the clustering had too many small clusters. The bug was introduced in 2.0.0 when WGCNA was replaced; xmsPANDA does not have it. The default, `similarity.matrix = "correlation"`, and `diffexp.lite()` were not affected. If you used `"TOM"` with 2.0.0, please run the analysis again.
- Clusters of two features with opposite patterns have no defined direction. With a high `mergeCutHeight` (for example 0.3) and `"TOM"`, they can be merged differently than by WGCNA, where the result also depends on the order of the features.

### 2.0.0

- First version of xmspanda2, see "Differences from xmsPANDA 1.3.2".

## Organization of the code

The first part of the file names in [`R`](R) shows the topic:

| Files | Content |
|---|---|
| `analysis-` | `diffexp()`, `diffexp.lite()` and the complete analysis for one method |
| `preprocess-` | replicates, missing values, normalization, outliers |
| `select-` | statistical tests, regression, PLS and machine learning for feature selection |
| `classify-` | accuracy and ROC curves |
| `network-`, `pathway-` | networks, functional class scoring, KEGG |
| `quantify-` | targeted quantification and matching of features |
| `survival-` | survival analysis |
| `plot-` | figures |
| `helpers-` | PCA and PLS models, statistics, tables and plot layout |
| `shiny-apps.R` | start of the apps; their code is in `inst/shinyapp` and `inst/shinyappLite` |

Tests: `devtools::test()`.

## Credits and license

xmsPANDA was written by Karan Uppal. Please cite the original work and mention this version if you use it.

License: GPL-2, like the original. Some functions are adapted from other GPL or LGPL packages; the comments in the code name them. The databases in [`data`](data) come from the original package. KEGG, Reactome, LIPID MAPS and RefMet have their own terms of use.
