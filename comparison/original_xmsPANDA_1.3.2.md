Results of the original xmsPANDA 1.3.2
================

- [1. Example data](#1-example-data)
- [2. Two groups with limma](#2-two-groups-with-limma)
- [3. Features with the same m/z](#3-features-with-the-same-mz)
- [4. A test with a known answer](#4-a-test-with-a-known-answer)
- [5. Other methods](#5-other-methods)
- [6. Mixed model with a numeric
  outcome](#6-mixed-model-with-a-numeric-outcome)
- [7. Data without these problems](#7-data-without-these-problems)
- [Session](#session)

This document runs `diffexp()` of the original [xmsPANDA
1.3.2](https://github.com/kuppal2/xmsPANDA) by Karan Uppal.

The original stops with an error in R 4.2 and newer.
[`install_original.R`](install_original.R) installs it with two
technical changes: `if()` accepts conditions with more than one value,
as in older versions of R, and everything runs in one R session. The
code of the analyses is not changed.

The same analyses with the other version: [xmspanda2
2.2.0](xmspanda2_2.2.0.md). Side by side: [overview](README.md).

``` r
library(xmsPANDA, lib.loc = Sys.getenv("XMSPANDA_ORIGINAL_LIB")) # installed with install_original.R
packageVersion("xmsPANDA")
```

    ## [1] '1.3.2'

``` r
source("helpers.R") # run_diffexp() calls diffexp() and reads its result files
```

## 1. Example data

The example data of the package: 120 features and 72 samples in two
groups.

``` r
X <- read_example("feature_table_one_or_two_factor_analysis.txt")
Y <- read_example("classlabels_multiclass_comparison.txt")
table(Y$Factor1)
```

    ## 
    ## Group1 Group2 
    ##     36     36

``` r
c(
  features = nrow(X),
  "repeated m/z" = sum(duplicated(X$mz)),
  "repeated m/z and time" = sum(duplicated(X[, c("mz", "time")])),
  "sorted by m/z" = !is.unsorted(X$mz)
)
```

    ##              features          repeated m/z repeated m/z and time 
    ##                   120                    12                     0 
    ##         sorted by m/z 
    ##                     0

All 120 features are different, but 12 of them have the same m/z as an
earlier feature (with another retention time). The table is not sorted
by m/z.

## 2. Two groups with limma

Features with p \< 0.05 should be selected. The missing-value filters
are off, so all 120 features should be analyzed.

``` r
limma_result <- run_diffexp(X, Y, "limma")
all_features <- limma_result$all
selected <- all_features[feature_id(all_features) %in% feature_id(limma_result$selected), ]

limma_counts <- data.frame(
  Count = c(
    "Features in the input" = nrow(X),
    "Features analyzed" = nrow(all_features),
    "Features with p < 0.05" = sum(all_features$P.value < 0.05),
    "Features reported as selected" = nrow(selected),
    "Reported as selected, but p >= 0.05" = sum(selected$P.value >= 0.05),
    "p < 0.05, but not reported" = sum(all_features$P.value < 0.05) - sum(selected$P.value < 0.05)
  )
)
knitr::kable(limma_counts)
```

|                                      | Count |
|:-------------------------------------|------:|
| Features in the input                |   120 |
| Features analyzed                    |   108 |
| Features with p \< 0.05              |    58 |
| Features reported as selected        |    58 |
| Reported as selected, but p \>= 0.05 |    25 |
| p \< 0.05, but not reported          |    25 |

Every point is a feature. All points above the dashed line (p = 0.05)
should be orange, and all points below should be blue.

``` r
plot_selection(limma_result)
```

![](figures/original/limma-plot-1.png)<!-- -->

The reported features with the largest p-values:

``` r
worst <- selected[order(-selected$P.value), c("mz", "time", "fold.change.log2", "P.value")]
knitr::kable(head(worst, 8), row.names = FALSE, digits = c(5, 2, 2, 5))
```

|       mz |   time | fold.change.log2 | P.value |
|---------:|-------:|-----------------:|--------:|
| 123.0553 |  52.82 |             0.01 | 0.97051 |
| 119.0340 | 115.38 |             0.01 | 0.93312 |
| 153.0544 | 152.16 |            -0.03 | 0.91062 |
| 138.0550 |  18.01 |             0.01 | 0.89917 |
| 169.0971 | 103.12 |             0.02 | 0.87597 |
| 169.0483 | 128.94 |             0.04 | 0.81902 |
| 183.0782 | 113.46 |             0.02 | 0.81259 |
| 446.1779 |  79.26 |            -0.03 | 0.79101 |

Messages about duplicates in the log file:

``` r
grep("uplicate", limma_result$log, value = TRUE)
```

    ## [1] "[1] \"Duplicate features detected\""                           
    ## [2] "[1] \"Removing duplicate entries for the following features:\""

Box plots of the reported features, as drawn by the package (last page
of the file, so the features with the lowest rank):

<img src="figures/original/limma-boxplots.png" width="60%" />

## 3. Features with the same m/z

The features that have the same m/z as another feature, and their
p-values in the result table. “missing” = not in the results.

``` r
same_mz <- X[X$mz %in% X$mz[duplicated(X$mz)], c("mz", "time")]
same_mz <- same_mz[order(same_mz$mz, same_mz$time), ]
p_values <- all_features$P.value[match(feature_id(same_mz), feature_id(all_features))]
same_mz$P.value <- ifelse(is.na(p_values), "missing", format(signif(p_values, 3)))
knitr::kable(same_mz, row.names = FALSE)
```

|        mz |   time | P.value  |
|----------:|-------:|:---------|
|  90.05544 | 114.26 | 2.18e-15 |
|  90.05544 | 115.00 | missing  |
| 104.07101 | 114.84 | 7.70e-14 |
| 104.07101 | 115.00 | missing  |
| 118.08645 | 118.25 | 1.37e-01 |
| 118.08645 | 119.00 | missing  |
| 123.05525 | 167.77 | 5.39e-20 |
| 123.05525 | 168.20 | missing  |
| 130.04993 | 122.35 | 2.15e-01 |
| 130.04993 | 123.00 | missing  |
| 193.03409 | 126.72 | 2.78e-08 |
| 193.03409 | 128.00 | missing  |
| 206.08117 | 107.65 | 4.47e-01 |
| 206.08117 | 108.10 | missing  |
| 209.09205 | 111.13 | 5.26e-02 |
| 209.09205 | 112.00 | missing  |
| 258.10637 |  63.26 | 2.59e-07 |
| 258.10637 |  64.00 | missing  |
| 363.21618 |  41.99 | 2.19e-03 |
| 363.21618 |  42.50 | missing  |
| 500.30344 |  47.94 | 6.86e-07 |
| 500.30344 |  48.20 | missing  |
| 500.30408 | 161.08 | 3.88e-08 |
| 500.30408 | 162.00 | missing  |

## 4. A test with a known answer

Random data with 40 features. Features 20 and 21 have the same m/z and
different retention times, like two isomers. **Only feature 21 is
different between the groups**, so the analysis should find it.

``` r
set.seed(1)
known <- as.data.frame(matrix(rnorm(40 * 20, mean = 20), 40, dimnames = list(NULL, paste0("S", 1:20))))
known <- cbind(mz = 100.1 + 1:40, time = 10 + 1:40, known)
known$mz[21] <- known$mz[20]
known[21, 13:22] <- known[21, 13:22] + 8
known_groups <- data.frame(SampleID = paste0("S", 1:20), Class = rep(c("A", "B"), each = 10))

known_result <- run_diffexp(known, known_groups, "limma", normalization.method = "none", input.intensity.scale = "log2",
  pvalue.thresh = 0.001, fdrthresh = 0.001)
known_found <- n_rows(known_result$selected)
if (known_found > 0) {
  knitr::kable(known_result$selected[, c("mz", "time", "fold.change.log2", "P.value")], row.names = FALSE)
} else {
  cat("No features selected.")
}
```

    ## No features selected.

## 5. Other methods

If a method selects 50 features, they should be the 50 best ones. The
last column counts the reported features that are not, according to the
ranks in the table of all features.

``` r
methods <- c(limma = "limma", "One-way ANOVA" = "lm1wayanova", "Random forest" = "RF", PLS = "pls")
method_table <- do.call(rbind, lapply(names(methods), function(name) {
  result <- if (name == "limma") limma_result else run_diffexp(X, Y, methods[[name]])
  ranks <- result$all$diffexp_rank[match(feature_id(result$selected), feature_id(result$all))]
  data.frame(
    Method = name, Analyzed = nrow(result$all), Selected = nrow(result$selected),
    "Selected, but not among the best" = sum(ranks > length(ranks)), check.names = FALSE
  )
}))
knitr::kable(method_table)
```

| Method        | Analyzed | Selected | Selected, but not among the best |
|:--------------|---------:|---------:|---------------------------------:|
| limma         |      108 |       58 |                               25 |
| One-way ANOVA |      108 |       59 |                               26 |
| Random forest |      108 |       49 |                               25 |
| PLS           |      108 |       46 |                               24 |

## 6. Mixed model with a numeric outcome

Repeated measurements with a numeric outcome:
`featselmethod = "lmregrepeat"` with random intercepts and slopes. This
model cannot be fitted for a few features. Every other feature should
have its own p-value.

``` r
Y_numeric <- read_example("classlabels_regression_repeatmeasures.txt")
mixed_result <- run_diffexp(X, Y_numeric, "lmregrepeat",
  analysismode = "regression", pairedanalysis = TRUE, lme.modeltype = "lme.RIRS"
)
mixed_counts <- data.frame(Count = c(
  "Features in the results" = nrow(mixed_result$all),
  "Different p-values" = length(unique(mixed_result$all$pvalues)),
  "Features reported as selected" = n_rows(mixed_result$selected)
))
knitr::kable(mixed_counts)
```

|                               | Count |
|:------------------------------|------:|
| Features in the results       |   108 |
| Different p-values            |     4 |
| Features reported as selected |     3 |

``` r
ggplot2::ggplot(mixed_result$all, ggplot2::aes(seq_along(pvalues), pvalues)) +
  ggplot2::geom_point(color = "#0072B2") +
  ggplot2::labs(x = "Row in the result table", y = '"p-value"') +
  ggplot2::theme_bw(base_size = 12)
```

![](figures/original/mixed-plot-1.png)<!-- -->

## 7. Data without these problems

The H1N1 example data, first 600 features. This table is sorted by m/z
and has no repeated m/z values. Both versions should give the same
results.

``` r
X_h1n1 <- head(read_example("exh1n1_metabolome.txt"), 600)
Y_h1n1 <- read_example("exh1n1_classlabels.txt")
c("repeated m/z" = sum(duplicated(X_h1n1$mz)), "sorted by m/z" = !is.unsorted(X_h1n1$mz))
```

    ##  repeated m/z sorted by m/z 
    ##             0             1

``` r
h1n1_result <- run_diffexp(X_h1n1, Y_h1n1, "limma")
h1n1 <- h1n1_result$all
if (is.null(h1n1$mz)) h1n1[c("mz", "time")] <- do.call(rbind, lapply(strsplit(h1n1$Name, "_"), as.numeric))
c(analyzed = nrow(h1n1), selected = nrow(h1n1_result$selected))
```

    ## analyzed selected 
    ##      600       45

``` r
knitr::kable(head(h1n1[order(h1n1$P.value), c("mz", "time", "fold.change.log2", "P.value")], 8), row.names = FALSE, digits = c(5, 2, 3, 7))
```

|        mz |   time | fold.change.log2 |   P.value |
|----------:|-------:|-----------------:|----------:|
| 114.01622 |  26.21 |           -4.021 | 0.0000052 |
| 111.98408 |  26.39 |           -3.181 | 0.0001070 |
| 116.04693 | 252.50 |           -2.001 | 0.0006157 |
|  89.49073 |  26.30 |           -5.768 | 0.0010094 |
|  96.04409 | 129.38 |            1.048 | 0.0011410 |
|  90.00505 |  26.28 |           -1.852 | 0.0023358 |
| 102.05468 | 234.72 |           -1.679 | 0.0027711 |
|  98.05735 | 226.74 |            3.187 | 0.0039947 |

<img src="figures/original/h1n1-heatmap.png" width="60%" />

## Session

``` r
R.version.string
```

    ## [1] "R version 4.3.2 (2023-10-31)"
