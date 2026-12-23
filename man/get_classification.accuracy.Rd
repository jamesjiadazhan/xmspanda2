\name{get_classification.accuracy}
\alias{get_classification.accuracy}
\title{get_classification.accuracy}
\description{
This function performs classification accuracy analysis using the training and 
test sets. Users can choose support vector machine, logistic regression,
random forest, and naive bayes as classifiers. The performance evaluation
is determined based on the total classification rate, balanced accuracy rate,
and AUC.  
}
\usage{
get_classification.accuracy(kfold, featuretable, classlabels, kernelname =
  "radial", errortype = "AUC", conflevel = 95, classifier = "svm", seednum =
  555, testfeaturetable = NA, testclasslabels = NA, match_class_dist = TRUE,
  plotroc = TRUE, svm.cost = NA, svm.gamma = NA, opt_comp = NA, column.rm.index
  = c(1), svm.type = "nu-classification", num.iter.cv = 10)
}
\arguments{
\item{kfold}{Number of folds for cross-validation. e.g. 5 or 10}
\item{featuretable}{R object for feature table with only differentially expressed features. 
This is the training set. The first two columns should be m/z and time.}
\item{classlabels}{Class labels vector. e.g. c("case","control","case")}
\item{kernelname}{Kernel for SVM: e.g. "radial" or "linear"}
\item{errortype}{total: total classification accuracy rate;
(number of correct classifications/total N)
BAR: balanced accuracy rate; accounts of number of 
correct classification per class; 
BAR=(1/m)*((C1/N1)+(C2/N2)+...+(Cm/Nm))
where m is the number of classes, Cm is the number of
correct classifications in class m, and Nm is the total
number of subjects in class m.
AUC: area under the curve}
\item{conflevel}{Confidence level for k-fold classification accuracy
e.g: 95}
\item{classifier}{Classification algorithm to be used for ROC analysis. 
svm: Support Vector Machine
logitreg: Logistic Regression
rf: random forest
naivebayes: naive bayes
eg: "svm", "logitreg", "rf", "naivebayes"}
\item{seednum}{Starting point used in the generation of a sequence of
random numbers. e.g. 555}
\item{testfeaturetable}{R object for test feature table with only differentially expressed features. 
This is the test set. The first two columns should be m/z and time. The
order of features should be same as the training set.}
\item{testclasslabels}{Class labels vector for samples in the test set.}
\item{match_class_dist}{Keep the class proportions in the cross-validation sets: TRUE or FALSE}
\item{plotroc}{Plot the ROC curve: TRUE or FALSE}
\item{svm.cost}{Cost parameter of the SVM, or NA for the default}
\item{svm.gamma}{Gamma parameter of the SVM, or NA for the default}
\item{opt_comp}{Number of PLS components, or NA to select it by cross-validation}
\item{column.rm.index}{Index of the non-sample columns to remove from the feature tables, or NA}
\item{svm.type}{Type of the SVM; see svm in the e1071 package}
\item{num.iter.cv}{Number of repetitions of the cross-validation}
}
\details{
Function to evaluate classification.
This function performs classification accuracy analysis using the training and 
test sets. Users can choose support vector machine, logistic regression,
random forest, and naive bayes as classifiers. The performance evaluation
is determined based on the total classification rate, balanced accuracy rate,
and AUC. 

}
\value{
Classification accuracy in training and test sets
}
\author{
Karan Uppal
}
