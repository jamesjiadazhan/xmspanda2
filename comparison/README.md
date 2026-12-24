# Results of the original xmsPANDA and of xmspanda2

The same analyses of the same data, with the original xmsPANDA 1.3.2 and with xmspanda2 2.2.0:

- **[Results of the original xmsPANDA 1.3.2](original_xmsPANDA_1.3.2.md)** ([R Markdown](original_xmsPANDA_1.3.2.Rmd))
- **[Results of xmspanda2 2.2.0](xmspanda2_2.2.0.md)** ([R Markdown](xmspanda2_2.2.0.Rmd))

Apart from the introduction and the loaded package, the code of the two documents is the same.

## The original loses features

> **The original `diffexp()` and `diffexp.lite()` remove features that have the same m/z as another feature, for example isomers.** The m/z is first rounded to 5 digits. If several features then have the same m/z, only the first one is analyzed, even if the retention times are different. The others are removed as "duplicates". This applies to all methods.
>
> **In the H1N1 example data, 341 of 4567 features are lost, also the feature with the smallest p-value of all.**

The same H1N1 data in two formats give different results in the original:

| Format of the feature table | Original 1.3.2: analyzed | xmspanda2 2.2.0: analyzed |
|---|---|---|
| Columns `mz` and `time` | **4226 of 4567** | 4567 of 4567 |
| Only a `Name` column | 4567 of 4567 | 4567 of 4567 |

Eleven of the lost features have p < 0.05, see the [list in the first document](original_xmsPANDA_1.3.2.md#real-data-h1n1-metabolomics-4567-features). `diffexp()` only writes "Duplicate features detected" to the log file and does not list the removed features. `diffexp.lite()` shows this message on the screen.

**Are your data affected?** Yes, if the table has the columns `mz` and `time` and this number is not 0:

```r
sum(duplicated(round(feature_table$mz, 5)))
```

## Two more bugs that change results

- **Wrong features are reported as selected** if the feature table is not sorted by m/z.
- **Wrong p-values** of the mixed model with a numeric outcome (`lmregrepeat`), if the model fails for at least one feature. The "p-values" can even be negative.

All three bugs are fixed in xmspanda2 2.2.0. **Data that are not affected give the same results:** for the H1N1 table with only names, all 4567 p-values are the same (compared with 6 digits).

## All results

| | Original 1.3.2 | xmspanda2 2.2.0 |
|---|---|---|
| **Features lost, real data (H1N1, 4567 features)** | **341** | **0** |
| ... of these with p < 0.05 | 11 | 0 |
| **Features lost, small example (120 features)** | **12** | **0** |
| Known difference in the second isomer found | **no** | yes |
| limma: features reported as selected | 58 | 66 |
| limma: reported, but p ≥ 0.05 | 25 | 0 |
| limma: p < 0.05, but not reported | 25 | 0 |
| Largest p-value of a reported feature | 0.97 | 0.038 |
| One-way ANOVA: analyzed / selected / not among the best | 108 / 59 / 26 | 120 / 67 / 0 |
| Random forest: analyzed / selected / not among the best | 108 / 49 / 25 | 120 / 55 / 0 |
| PLS: analyzed / selected / not among the best | 108 / 46 / 24 | 120 / 52 / 0 |
| Mixed model: different p-values | 4 for 108 features | 117 for 117 features |
| Mixed model: features reported as selected | 3 | 81 |
| H1N1, only names (not affected): analyzed / selected | 4567 / 316 | 4567 / 316 |

"Not among the best": if a method selects 50 features, they should be the 50 best ones. This is the number of reported features that are not.

Other changes, for example for MARS and SVM-RFE, are not part of these documents. They are listed in the [main README](../README.md#changes).

## Figures

### Features selected by limma

Every point is a feature. The points above the dashed line (p < 0.05) should be selected (orange), the points below should not.

| Original 1.3.2 | xmspanda2 2.2.0 |
|---|---|
| ![Original: selected and not selected features are mixed](figures/original/limma-plot-1.png) | ![xmspanda2: all features above the line are selected](figures/xmspanda2/limma-plot-1.png) |

### "P-values" of the mixed model

| Original 1.3.2 | xmspanda2 2.2.0 |
|---|---|
| ![Original: the same few values are repeated](figures/original/mixed-plot-1.png) | ![xmspanda2: one p-value for every feature](figures/xmspanda2/mixed-plot-1.png) |

### Heatmap of the H1N1 table with only names: no difference

| Original 1.3.2 | xmspanda2 2.2.0 |
|---|---|
| ![Original](figures/original/h1n1-heatmap.png) | ![xmspanda2](figures/xmspanda2/h1n1-heatmap.png) |

## Run it yourself

Packages: xmspanda2, rmarkdown, randomForest, and the program `pdftoppm` (poppler) for the box plots. The original also needs its own dependencies, for example mixOmics.

```sh
# in the folder "comparison"
Rscript -e 'rmarkdown::render("xmspanda2_2.2.0.Rmd")'

git clone https://github.com/kuppal2/xmsPANDA ~/xmsPANDA
Rscript install_original.R ~/xmsPANDA ~/xmspanda_original_library
XMSPANDA_ORIGINAL_LIB=~/xmspanda_original_library Rscript -e 'rmarkdown::render("original_xmsPANDA_1.3.2.Rmd")'
```

The original does not run in R 4.2 and newer. [`install_original.R`](install_original.R) makes two technical changes in a copy of it: `if()` accepts conditions with more than one value, as in older versions of R, and everything runs in one R session. The code of the analyses is not changed.
