# xmspanda2

Biomarker discovery, network analysis and exploratory data analysis for metabolomics and other omics data, in R.

xmspanda2 is a modernized version of [xmsPANDA](https://github.com/kuppal2/xmsPANDA) by Karan Uppal.

## Why use xmspanda2

> **About 11x faster: 8.5 seconds instead of 94 seconds** for a complete limma analysis of 4,561 features, with all tables and figures.
>
> **29 packages instead of 224**, including indirect ones.
>
> **Same results as the original where the original is correct, and its known bugs are fixed.** Some of these bugs selected wrong features or lost features without a clear warning.

**The code was simplified and reorganized for easier maintenance and better performance.** The functions and arguments are the same: in older scripts, replace `library(xmsPANDA)` with `library(xmspanda2)`.

| | xmsPANDA | xmspanda2 |
|---|---|---|
| **Results** | reference | **the same** for limma, one-way ANOVA, t test and PLS (3,809 features, data not affected by the bugs) |
| **Selected features** | can be wrong if the table is not sorted by m/z | **correct in any order** |
| **Features with the same or nearly the same m/z** | only the first one is kept: **341 of 4,567 features lost** in the H1N1 example data, also the one with the smallest p-value | **all are analyzed** |
| **Speed**, limma, 4,561 features, 10 samples | 94 s | **8.5 s (11x faster)** |
| **Time to load the package** | 4.2 s | 1.0 s |
| **Packages to install**, including indirect ones | 224 | **29**; packages for special methods are optional |
| **Code** | 24,400 lines | **13,600 lines (44% less)**, organized by topic, with comments and tests |

**[See the results side by side](comparison/README.md):** the same example analyses with xmsPANDA 1.3.2 and with xmspanda2.

If you used xmsPANDA before, see [Changes](#changes) for the analyses that should be run again.

Measured on an Apple silicon Mac with R 4.3.2 and the example data `exh1n1`. The times are averages of two runs. xmsPANDA was version 1.3.3, a copy of 1.3.2 that was adapted to run in current versions of R; the lines of code are those of 1.3.2.

Small differences that remain:

- Some figures look slightly different, for example the PCA and PLS score plots. The signs of PLS components can be flipped.
- Correlations are calculated with `stats::cor()` instead of WGCNA. This changes networks and correlation plots only for data with very large values and little variation, where WGCNA lost precision.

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

## Changes

### 2.2.0

This version fixes the bugs that were still left from xmsPANDA 1.3.2. **Please run your analyses again if your feature table is not sorted by m/z, if it has features with the same or nearly the same m/z and different retention times, or if you used one of the functions or settings in the first list.**

- **Fixed: `diffexp()` and `diffexp.lite()` removed features with the same m/z.** The m/z was first rounded to 5 digits. If several features then had the same m/z but different retention times (for example isomers), only the first one was analyzed. The others were removed as "duplicates", without listing them; `diffexp()` wrote this message only to the log file. This applies to all methods. **In the H1N1 example data with the columns `mz` and `time`, 341 of 4,567 features were lost. Eleven of them had p < 0.05, and one had the smallest p-value of all** ([see the comparison](comparison/README.md)). Now all of them are analyzed. Tables are not affected if they have only a `Name` column, or if `sum(duplicated(round(mz, 5)))` is 0.
- **Fixed: `diffexp()` and `diffexp.lite()` reported wrong features as selected if the feature table was not sorted by m/z.** The results were sorted by m/z, but the selected features were then taken by their row numbers in the unsorted table. This changed the table of selected features (`..._selectedfeatures.txt`, `diffexp_metabs`) and everything made from it: box plots, line plots, PCA, ROC curves, accuracy, and the combined results of several methods. The table with all features (`..._allfeatures.txt`) had the correct p-values. In the example data, the limma "selected" features had p-values up to 0.98. Tables that are sorted by m/z and retention time are not affected.

**Results that change**

- **Mixed models with a numeric outcome** (`featselmethod = "lmregrepeat"`): if the model failed for at least one feature, all p-values were wrong (a few numbers were repeated for all features). Now the features without a result are left out, and their number is written to the log file. This happens mostly with random slopes (`lme.modeltype = "lme.RIRS"`), not with the default `"lme.RI"`.
- **SVM-RFE** (`featselmethod = "rfesvm"`): the rank of the features (`diffexp_rank`) was not the rank of the method. This changes the order of the features in the results and plots. The feature weights are now in the result table.
- **MARS** (`featselmethod = "MARS"`): the model with the largest cross-validation error (GCV) was used. Now it is the model with the smallest error.
- **Missing values**: `"randomforest"` and `"QRILC"` did not replace missing values in data without replicates, and `"featuremean"` was ignored in some cases.
- **`o1spls` and `o2spls`** (sparse orthogonal PLS): features were selected by the VIP rules of the non-sparse method. Now the features with a loading that is not zero are selected.
- **PLS with repeated measurements**: the permutation test was skipped without a message. `plsrepeat` and `splsrepeat` now also work for groups, not only for a numeric outcome.
- **Classification accuracy with PLS** (`get_classification.accuracy()`): predictions always used one component. Now the chosen number of components is used. The confidence interval of the AUC in the plot title is also correct now, and `svm.type`, `opt_comp`, `plotroc` and `match_class_dist = FALSE` work.
- **`get_roc()`**: the class probabilities of the support vector machine could belong to the wrong class. Logistic regression with all features together works now. More than two classes give the AUC without a plot (logistic regression: a clear error message).
- **Stable feature selection** (`nefs()`, `diffexp.biomarkers1()`): regression and Boruta also added the best PLS features, the orthogonal correction was made only for the first training set, and regression lost two samples.
- **Correlation networks** (`do_cor()`, used by `diffexp()` with `globalcor = TRUE`, and `metabnet()`): features with, for example, the correlations +0.5 and -0.5 were lost because the sum is zero. With target features, the wrong rows could be left out.
- **Partial correlations** (`networktype = "GGM"`) with `cor.fdrthresh = NA`: no edges were found. Now all edges with p ≤ 0.05 are used.
- **`get_fcs()`**: the p-value of the Z score was calculated from another statistic.
- **`quant()`**: fold changes were matched by row number. Now they are matched by m/z and retention time. The tests in the group plots used the last target instead of the plotted one, and the samples in `targetID` are now marked in the concentration plots.
- **Matching of features** (`find.Overlapping.mzs()`, `getVenn()`): `use.best.match = TRUE` kept the first match instead of the nearest one, and `use.unique.mz = TRUE` removed all features.
- **`runlmreg()`**: the file with the selected features had all features, and the names of the p-value and FDR columns were exchanged. `poisson_reg = TRUE` was ignored.
- **`plsda_cv()`** with `errortype = "AUC"`, and **`diffexplmtwowayanova()`** (reference group of the plots) are corrected.

**Settings that stopped with an error or were ignored**

- Mixed models: the default `modeltype` of `diffexplmonewayanovarepeat()`, and the `nlme` versions.
- `get_kegg_compounds()` for all databases except `"brite"`. In `draw_keggmap()`, compounds with the same fold change were lost.
- `get_hca()` with `input.type = "correlation"`, `get_lineplots()` with one factor, PCA plots with one color, tables with one selected feature in `do_cor()`, and `plot_graph()` with `graphmethod = "BAM"`.
- `nefs()` and `diffexp.biomarkers1()` with more than two classes, `feat.sel.methods = NA`, the methods `rferadial` and `poissonreg`, or your own test set or selected features.
- `get_scatter_plots()` with an input file, and `diffrank_eval()` with feature names.
- An unknown method in `outlier_detect()` gives an error message. Before, all samples were outliers.

**Plots and files**

- Line and PCA plots: symbols of some groups were missing, and groups with numbers as names could be mixed up. `get_lineplots()` no longer closes the plot window or file of the user.
- Bar plots: group names on the x axis were missing for two factors. Individual sample plots: the limits of the y axis could be wrong.
- `get_pca()`: colors could be wrong if a group name has the word "Class".
- `plot.pairwise.correlation()` exchanged png and pdf. The correlation plots of replicates now also work for one factor.
- Headers of the ANOVA tables were shifted if the feature table has names.
- Files with a wrong ending have new names: `heatmap.png` (was `heatmap.jpeg`), `Boxplots_aggregated_selectedfeats.pdf` (was `.png`), `partial_corsig...network.pdf` (was `.tiff`), and `groupwise_concentration_distribution.pdf` (was named "intensity").

**Shiny apps**

- Legend size -1, the PCA page with repeated measurements, and the aggregation method "None" work now. The study design on the PCA page was ignored.
- The page that compares normalization methods ignored its own settings for replicates and filters.
- The fold change limit for the KEGG maps was ignored.
- Many smaller corrections of alerts and visible settings.

**Known limits, not changed**

- `get_hca()`: `show.silhouette` has no effect.
- `getVenn()` leaves out features that have the same m/z as a common feature but another retention time. They are not counted as unique.
- With technical replicates and an imputation method other than `"zeros"`, `"bpca"` or `"featuremean"`, missing values are replaced before the filter for missing values. `all.missing.thresh` and `group.missing.thresh` then have no effect.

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

- First version of xmspanda2: works with R 4.2 and newer and current versions of its packages.
- mixOmics, plsgenomics, pROC, ROCR, qvalue, ggpubr, plyr and many other packages are no longer needed. PCA, PLS, sparse PLS, PLS-DA, multilevel models, VIP, cross-validation and network plots are done with R code in this package, checked against the original packages.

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
