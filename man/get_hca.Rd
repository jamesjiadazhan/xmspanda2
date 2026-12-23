\name{get_hca}
\alias{get_hca}
\title{get_hca}
\description{
This function performs two-way hierarchical clustering analysis and generates a heatmap showing
the clustering results. The input intensity matrix could be transformed
or non-transformed intensities. Sample labels in the class labels file should be
in the same order as the intensity matrix or feature table.
}
\usage{
get_hca(feature_table_file = NA, parentoutput_dir, class_labels_file = NA, X =
  NA, Y = NA, heatmap.col.opt = "RdBu", cor.method = "spearman", is.data.znorm =
  FALSE, analysismode = "classification", sample.col.opt = c( "journal", "npg",
  "nejm", "jco", "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu",
  "brewer.PuOr", "brewer.PRGn", "brewer.PiYG", "brewer.BrBG", "brewer.Set2",
  "brewer.Paired", "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn",
  "brewer.YlOrRd", "brewer.YlOrBr", "brewer.PuBuGn", "brewer.PuRd",
  "brewer.PuBu", "brewer.OrRd", "brewer.GnBu", "brewer.BuPu", "brewer.BuGn",
  "brewer.blues", "black", "grey65", "terrain", "rainbow", "heat", "topo" ),
  plots.width = 8, plots.height = 8, plots.res = 600, plots.type = "cairo",
  alphacol = 1, hca_type = "two-way", newdevice = FALSE, input.type =
  "intensity", mainlab = "", cexRow = 0.5, cexCol = 0.5, plot.bycluster = FALSE,
  color.rows = TRUE, similarity.matrix = "correlation", deepsplit = 4,
  minclustsize = 2, mergeCutHeight = 0.05, num_nodes = 2, alphabetical.order =
  FALSE, pairedanalysis = FALSE, cutree.method = c("dynamic", "default"),
  study.design = c( "multiclass", "onewayanova", "twowayanova",
  "onewayanovarepeat", "twowayanovarepeat" ), labRow.value = FALSE, labCol.value
  = FALSE, power_val = 6, row.col.opt = "journal", show.silhouette = FALSE,
  cexLegend = 0.7, ylab_text = "", xlab_text = "")
}
\arguments{
\item{feature_table_file}{Feature table that includes the mz, retention time, and measured intensity in each sample 
for each analyte. The first 2 columns should be the mz and time. The remaining columns
should correspond to the samples in the class labels file with each column including the intensity profile
of a sample. 
Full path required. Eg: C:/My Documents/test.txt
The feature table should be in a tab-delimited format. An example of the input file is provided under the
"example" folder.}
\item{parentoutput_dir}{Provide full path of the folder where you want the results to be written.
Eg: C:/My Documents/ProjectA/results/}
\item{class_labels_file}{File with class labels information for each sample. Samples should be in the same order
as in the feature table. Please use the same format as in the example folder.}
\item{heatmap.col.opt}{Color scheme for HCA hetmap eg: "RdBu", "topo", "heat", or "terrain"}
\item{cor.method}{Correlation method. Options: "person" or "spearman". Default: "spearman"}
\item{is.data.znorm}{Is the data already auto-scaled or z-scaled? eg: TRUE or FALSE}
\item{analysismode}{"classification" for group-wise comparison (case vs control) or
"regression" for continuous response variables. Default: "classification"}
\item{sample.col.opt}{Color scheme for PCA and heatmap sample axis 
eg: "heat" or "topo" or "rainbow"}
\item{plots.width}{Width of the tiff file. eg: 2000}
\item{plots.height}{Height of the tiff file. eg: 2000}
\item{plots.res}{Resolution of the tiff file. eg: 300}
\item{alphacol}{Color scaling parameter
eg:0.3}
\item{hca_type}{Color scaling parameter
eg:"two-way" or "one-way"}
\item{similarity.matrix}{Correlation or topological overlap matrix 
eg:"correlation" or "TOM"}
\item{X}{Feature table with m/z and time (or names) in the first columns and samples in the remaining columns; alternative to feature_table_file}
\item{Y}{Class labels with the sample names in column A; alternative to class_labels_file}
\item{plots.type}{Type of bitmap device passed to png(), e.g. "cairo"}
\item{newdevice}{Write the plots to a new PDF file: TRUE or FALSE}
\item{input.type}{"intensity" for a feature table or "correlation" for a correlation matrix}
\item{mainlab}{Title of the plot}
\item{cexRow}{Size of the row labels}
\item{cexCol}{Size of the column labels}
\item{plot.bycluster}{Plot the features of each cluster: TRUE or FALSE}
\item{color.rows}{Color the rows by cluster: TRUE or FALSE}
\item{deepsplit}{Sensitivity of the cluster splitting; see cutreeDynamic}
\item{minclustsize}{Minimum number of members in a cluster}
\item{mergeCutHeight}{Dissimilarity below which clusters are merged}
\item{num_nodes}{Number of CPUs to use}
\item{alphabetical.order}{Order the classes alphabetically (TRUE) or by their order in the class labels file (FALSE)}
\item{pairedanalysis}{Is this a paired or repeated measures design: TRUE or FALSE}
\item{cutree.method}{Tree cutting method: "dynamic" or "halfheight"}
\item{study.design}{Study design, e.g. "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat" or "twowayanovarepeat"}
\item{labRow.value}{Show the row labels: TRUE or FALSE}
\item{labCol.value}{Show the column labels: TRUE or FALSE}
\item{power_val}{Soft-thresholding power for the topological overlap}
\item{row.col.opt}{Color option for the rows}
\item{show.silhouette}{Show the silhouette plot: TRUE or FALSE}
\item{cexLegend}{Size of the legend}
\item{ylab_text}{Y-axis label}
\item{xlab_text}{X-axis label}
}
\value{
Heatmap from Two-way hierarchical clustering analysis;
Intensity matrix in the same order as the dendrograms in
heatmap; 
Sample cluster labels
}
\author{Karan Uppal}