\name{get_roc}
\alias{get_roc}
\title{get_roc}
\description{
This function generates Receiver Operating Characteristic curves
using SVM and Logistic Regression as classifiers.
}
\usage{
get_roc(dataA, classlabels, classifier = "svm", kname = "radial", rocfeatlist =
  c(1, 2, 3, 4, 5), rocfeatincrement = TRUE, testset = NA, testclasslabels = NA,
  mainlabel = NA, col_lab = c("black"), legend = TRUE, newdevice = FALSE,
  mz_names = NA, svm.type = "C-classification")
}
\arguments{
\item{dataA}{R object for feature table with only differentially expressed features. 
This is the training set. The first two columns should be m/z and time.}
\item{classlabels}{Class labels vector. e.g. c("case","control","case")}
\item{classifier}{Classification algorithm to be used for ROC analysis. 
svm: Support Vector Machine
logitreg: Logistic Regression
eg: "svm" or "logitreg"}
\item{kname}{Kernel for SVM. eg: "radial"}
\item{rocfeatlist}{Vector indicating number of features to be used for ROC
evaluation: eg: c(2,4,6) will generate ROC for top 2, top 4,
and top 6 feautres. Default: seq(2,10,1)}
\item{rocfeatincrement}{Turns on or off forward selection. eg: TRUE or FALSE}
\item{testset}{R object for test feature table with only differentially expressed features. 
This is the test set. The first two columns should be m/z and time. The
order of features should be same as the training set.}
\item{testclasslabels}{Class labels vector for samples in the test set.}
\item{mainlabel}{Main text label for the ROC plot. 
eg: "Group A vs B ROC curve"}
\item{col_lab}{Colors of the curves, or NA}
\item{legend}{Show the legend: TRUE or FALSE}
\item{newdevice}{Write the plots to a new PDF file: TRUE or FALSE}
\item{mz_names}{Names of the features, or NA}
\item{svm.type}{Type of the SVM; see svm in the e1071 package}
}
\details{
Function to perform ROC curve analysis
using only traning set or using both
training and test set.
}
\value{
List with the classifier results; \code{auc} is the area under the curve.
The ROC curve is plotted (for two classes), as a file or in the current plot window.
}
\author{
Karan Uppal
}