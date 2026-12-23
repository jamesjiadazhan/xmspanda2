\name{get_boxplots}
\alias{get_boxplots}
\title{get_boxplots}
\description{
This function generates boxplots for m/z features. The input intensity matrix could be transformed
or non-transformed intensities. Sample labels in the class labels file should be
in the same order as the intensity matrix or feature table.
}
\usage{
get_boxplots(X = NA, Y = NA, feature_table_file, parentoutput_dir,
  class_labels_file, boxplot.col.opt = c( "journal", "npg", "nejm", "jco",
  "lancet", "custom1", "brewer.RdYlBu", "brewer.RdBu", "brewer.PuOr",
  "brewer.PRGn", "brewer.PiYG", "brewer.BrBG", "brewer.Set2", "brewer.Paired",
  "brewer.Dark2", "brewer.YlGnBu", "brewer.YlGn", "brewer.YlOrRd",
  "brewer.YlOrBr", "brewer.PuBuGn", "brewer.PuRd", "brewer.PuBu", "brewer.OrRd",
  "brewer.GnBu", "brewer.BuPu", "brewer.BuGn", "brewer.blues", "black",
  "grey65", "terrain", "rainbow", "heat", "topo" ), alphacol = 1, newdevice =
  TRUE, cex.plots = 0.8, replace.by.NA = FALSE, pairedanalysis = FALSE, filename
  = "", ylabel = "Intensity", alphabetical.order = FALSE, name = NA, add.jitter
  = FALSE, add.pvalues = FALSE, class.levels = NA, fill.plots = TRUE,
  connectpairedsamples = FALSE, boxplot.type = "ggplot", study.design = c(
  "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat",
  "twowayanovarepeat" ), multiple.figures.perpanel = FALSE, ggplot.type1 = TRUE,
  replace.outliers = FALSE, plot.height = 8, plot.width = 8, extra_text = NA,
  group_by_mat = NA, position_dodge_width = 0.75, numnodes = 2,
  hightlight.points = FALSE, ref.group.val = FALSE, facet.nrow = 1, facet.ncol =
  NULL, ylim.val = NA, \dots)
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
\item{boxplot.col.opt}{Color scheme for PCA and heatmap sample axis 
eg: "heat" or "topo"}
\item{alphacol}{Color scaling parameter
eg:0.3}
\item{X}{Feature table with m/z and time (or names) in the first columns and samples in the remaining columns; alternative to feature_table_file}
\item{Y}{Class labels with the sample names in column A; alternative to class_labels_file}
\item{newdevice}{Write the plots to a new PDF file: TRUE or FALSE}
\item{cex.plots}{Size of the text in the plots}
\item{replace.by.NA}{Replace outliers by NA: TRUE or FALSE}
\item{pairedanalysis}{Is this a paired or repeated measures design: TRUE or FALSE}
\item{filename}{Name of the output file}
\item{ylabel}{Y-axis label}
\item{alphabetical.order}{Order the classes alphabetically (TRUE) or by their order in the class labels file (FALSE)}
\item{name}{Names of the features used as plot titles, or NA}
\item{add.jitter}{Add the individual samples to the plot: TRUE or FALSE}
\item{add.pvalues}{Add p-values to the plot: TRUE or FALSE}
\item{class.levels}{Order of the classes, or NA}
\item{fill.plots}{Fill the boxes with color: TRUE or FALSE}
\item{connectpairedsamples}{Connect the paired samples by lines: TRUE or FALSE}
\item{boxplot.type}{"ggplot" or "simple"}
\item{study.design}{Study design, e.g. "multiclass", "onewayanova", "twowayanova", "onewayanovarepeat" or "twowayanovarepeat"}
\item{multiple.figures.perpanel}{Put multiple plots on a page: TRUE or FALSE}
\item{ggplot.type1}{Layout of the ggplot boxplots for two factors: TRUE, FALSE or NA}
\item{replace.outliers}{Replace outliers: TRUE or FALSE}
\item{plot.height}{Height of the plots in inches}
\item{plot.width}{Width of the plots in inches}
\item{extra_text}{Additional text for the plot titles}
\item{group_by_mat}{Optional data frame used to group the samples, or NA}
\item{position_dodge_width}{Distance between neighbouring boxes}
\item{numnodes}{Number of CPUs to use}
\item{hightlight.points}{Highlight the individual points: TRUE or FALSE}
\item{ref.group.val}{Compare the groups with a reference group: TRUE or FALSE}
\item{facet.nrow}{Number of rows of the panels}
\item{facet.ncol}{Number of columns of the panels}
\item{ylim.val}{Limits of the y-axis, or NA}
\item{\dots}{Additional arguments, see diffexp}
}
\value{
Creates a PDF with boxplots for each m/z feature.
}
\author{Karan Uppal}