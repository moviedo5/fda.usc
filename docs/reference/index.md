# Package index

## Functional Data Analysis and Utilities for Statistical Computings

Routines for exploratory and descriptive analysis of functional data
such as depth measurements, atypical curves detection, regression
models, supervised classification, unsupervised classification and
functional analysis of variance.

- [`fda.usc-package`](https://moviedo5.github.io/fda.usc/reference/fda.usc-package.md)
  [`fda.usc`](https://moviedo5.github.io/fda.usc/reference/fda.usc-package.md)
  : Functional Data Analysis and Utilities for Statistical Computing
  (fda.usc)

## fdata Creation

- [`fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.md) :
  Converts raw data or other functional data classes into fdata class.

## Utilites for fdata class

- [`fdata2fd()`](https://moviedo5.github.io/fda.usc/reference/fdata2fd.md)
  : Converts fdata class object into fd class object
- [`fdata.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md)
  : Bootstrap samples of a functional statistic
- [`fdata.cen()`](https://moviedo5.github.io/fda.usc/reference/fdata.cen.md)
  : Functional data centred (subtract the mean of each discretization
  point)
- [`fdata.deriv()`](https://moviedo5.github.io/fda.usc/reference/fdata.deriv.md)
  : Computes the derivative of functional data object.

## fdata S3 Methods

- [`Math(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md)
  [`Ops(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md)
  [`Summary(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md)
  [`split(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md)
  [`order.fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md)
  [`is.fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md)
  : fdata S3 Group Generic Functions

## Functional PCA and PLS

- [`fdata2pc()`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md)
  : Principal components for functional data
- [`fdata2pls()`](https://moviedo5.github.io/fda.usc/reference/fdata2pls.md)
  : Partial least squares components for functional data.
- [`summary(`*`<fdata.comp>`*`)`](https://moviedo5.github.io/fda.usc/reference/summary.fdata.comp.md)
  : Correlation for functional data by Principal Component Analysis

## Functional Descriptives

- [`func.mean()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.var()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trim.FM()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trim.mode()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trim.RP()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trim.RT()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trim.RPD()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.med.FM()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.med.mode()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.med.RP()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.med.RT()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.med.RPD()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trimvar.FM()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trimvar.mode()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trimvar.RP()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trimvar.RPD()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.trimvar.RT()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  [`func.mean.formula()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  : Descriptive measures for functional data.
- [`Var.y()`](https://moviedo5.github.io/fda.usc/reference/Var.y.md) :
  Sampling Variance estimates

## Create Functional Basis

- [`create.fdata.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
  [`create.pc.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
  [`create.pls.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
  [`create.raw.fdata()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
  : Create Basis Set for Functional Data of fdata class
- [`fdata2basis()`](https://moviedo5.github.io/fda.usc/reference/fdata2basis.md)
  [`summary(`*`<basis.fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fdata2basis.md)
  : Compute fucntional coefficients from functional data represented in
  a base of functions

## Functional Depth

- [`depth.mode()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  [`depth.RP()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  [`depth.RPD()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  [`depth.RT()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  [`depth.KFSD()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  [`depth.FSD()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  [`depth.FM()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  : Computation of depth measures for functional data

## Multivariate Depth

- [`mdepth.LD()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  [`mdepth.HS()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  [`mdepth.RP()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  [`mdepth.MhD()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  [`mdepth.KFSD()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  [`mdepth.FSD()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  [`mdepth.FM()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  [`mdepth.TD()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  [`mdepth.SD()`](https://moviedo5.github.io/fda.usc/reference/depth.mdata.md)
  : Provides the depth measure for multivariate data

## Multivariate Functional Depth

- [`depth.modep()`](https://moviedo5.github.io/fda.usc/reference/depth.mfdata.md)
  [`depth.RPp()`](https://moviedo5.github.io/fda.usc/reference/depth.mfdata.md)
  [`depth.FMp()`](https://moviedo5.github.io/fda.usc/reference/depth.mfdata.md)
  : Provides the depth measure for a list of p–functional data objects

## Functional Smoothing

- [`optim.basis()`](https://moviedo5.github.io/fda.usc/reference/optim.basis.md)
  : Select the number of basis using GCV method.
- [`optim.np()`](https://moviedo5.github.io/fda.usc/reference/optim.np.md)
  : Smoothing of functional data using nonparametric kernel estimation
- [`S.basis()`](https://moviedo5.github.io/fda.usc/reference/S.basis.md)
  : Smoothing matrix with roughness penalties by basis representation.
- [`S.LLR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md)
  [`S.LPR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md)
  [`S.LCR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md)
  [`S.KNN()`](https://moviedo5.github.io/fda.usc/reference/S.np.md)
  [`S.NW()`](https://moviedo5.github.io/fda.usc/reference/S.np.md) :
  Smoothing matrix by nonparametric methods

## Distance Metrics (Functional Proximities)

- [`metric.dist()`](https://moviedo5.github.io/fda.usc/reference/metric.dist.md)
  : Distance Matrix Computation
- [`metric.DTW()`](https://moviedo5.github.io/fda.usc/reference/metric.DTW.md)
  [`metric.WDTW()`](https://moviedo5.github.io/fda.usc/reference/metric.DTW.md)
  [`metric.TWED()`](https://moviedo5.github.io/fda.usc/reference/metric.DTW.md)
  : DTW: Dynamic time warping
- [`metric.hausdorff()`](https://moviedo5.github.io/fda.usc/reference/metric.hausdorff.md)
  : Compute the Hausdorff distances between two curves.
- [`metric.kl()`](https://moviedo5.github.io/fda.usc/reference/metric.kl.md)
  : Kullback–Leibler distance
- [`metric.ldata()`](https://moviedo5.github.io/fda.usc/reference/metric.ldata.md)
  : Distance Matrix Computation for ldata and mfdata class object
- [`metric.lp()`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md)
  : Approximates Lp-metric distances for functional data.
- [`semimetric.basis()`](https://moviedo5.github.io/fda.usc/reference/semimetric.basis.md)
  : Proximities between functional data
- [`semimetric.deriv()`](https://moviedo5.github.io/fda.usc/reference/semimetric.NPFDA.md)
  [`semimetric.fourier()`](https://moviedo5.github.io/fda.usc/reference/semimetric.NPFDA.md)
  [`semimetric.hshift()`](https://moviedo5.github.io/fda.usc/reference/semimetric.NPFDA.md)
  [`semimetric.mplsr()`](https://moviedo5.github.io/fda.usc/reference/semimetric.NPFDA.md)
  [`semimetric.pca()`](https://moviedo5.github.io/fda.usc/reference/semimetric.NPFDA.md)
  : Proximities between functional data (semi-metrics)

## Functional Plotting

- [`plot(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  [`lines(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  [`title.fdata()`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  [`plot(`*`<mdepth>`*`)`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  [`plot(`*`<depth>`*`)`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  [`plot(`*`<bifd>`*`)`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  [`plot(`*`<lfdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  : Plot functional data: fdata class object

## fdata NA Handling

- [`na.omit(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/na.omit.fdata.md)
  [`na.fail(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/na.omit.fdata.md)
  : A wrapper for the na.omit and na.fail function for fdata object

## Data sets

- [`aemet`](https://moviedo5.github.io/fda.usc/reference/aemet.md) :
  aemet data
- [`MCO`](https://moviedo5.github.io/fda.usc/reference/MCO.md) :
  Mithochondiral calcium overload (MCO) data set
- [`phoneme`](https://moviedo5.github.io/fda.usc/reference/phoneme.md) :
  phoneme data
- [`poblenou`](https://moviedo5.github.io/fda.usc/reference/poblenou.md)
  : poblenou data
- [`tecator`](https://moviedo5.github.io/fda.usc/reference/tecator.md) :
  tecator data

## Functional Outliers

- [`outliers.depth.pond()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md)
  [`outliers.depth.trim()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md)
  [`outliers.lrt()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md)
  [`outliers.thres.lrt()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md)
  : outliers for functional dataset

## Functional ANOVA

- [`fanova.hetero()`](https://moviedo5.github.io/fda.usc/reference/fanova.hetero.md)
  : ANOVA for heteroscedastic data
- [`fanova.onefactor()`](https://moviedo5.github.io/fda.usc/reference/fanova.onefactor.md)
  : One–way anova model for functional data
- [`fanova.RPm()`](https://moviedo5.github.io/fda.usc/reference/fanova.RPm.md)
  [`summary(`*`<fanova.RPm>`*`)`](https://moviedo5.github.io/fda.usc/reference/fanova.RPm.md)
  : Functional ANOVA with Random Project.

## Distance Correlation

- [`dcor.xy()`](https://moviedo5.github.io/fda.usc/reference/dcor.xy.md)
  [`dcor.dist()`](https://moviedo5.github.io/fda.usc/reference/dcor.xy.md)
  [`bcdcor.dist()`](https://moviedo5.github.io/fda.usc/reference/dcor.xy.md)
  [`dcor.test()`](https://moviedo5.github.io/fda.usc/reference/dcor.xy.md)
  : Distance Correlation Statistic and t-Test

## Functional Regression: scalar response and functional covariate

- [`fregre.basis.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md)
  : Cross-validation Functional Regression with scalar response using
  basis representation.
- [`fregre.basis()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.md)
  : Functional Regression with scalar response using basis
  representation.
- [`fregre.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fregre.bootstrap.md)
  : Bootstrap regression
- [`fregre.np.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.cv.md)
  : Cross-validation functional regression with scalar response using
  kernel estimation.
- [`fregre.np()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.md)
  : Functional regression with scalar response using non-parametric
  kernel estimation
- [`fregre.pc.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.cv.md)
  : Functional penalized PC regression with scalar response using
  selection of number of PC components
- [`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md)
  : Functional Regression with scalar response using Principal
  Components Analysis
- [`fregre.pls.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.cv.md)
  : Functional penalized PLS regression with scalar response using
  selection of number of PLS components
- [`fregre.pls()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.md)
  : Functional Penalized PLS regression with scalar response

## Functional Regression: scalar response and functional covariates

- [`fregre.gkam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gkam.md)
  : Fitting Functional Generalized Kernel Additive Models.
- [`fregre.glm()`](https://moviedo5.github.io/fda.usc/reference/fregre.glm.md)
  : Fitting Functional Generalized Linear Models
- [`fregre.gls()`](https://moviedo5.github.io/fda.usc/reference/fregre.gls.md)
  : Fit Functional Linear Model Using Generalized Least Squares
- [`fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.md)
  : Fitting Functional Generalized Spectral Additive Models
- [`fregre.igls()`](https://moviedo5.github.io/fda.usc/reference/fregre.igls.md)
  : Fit of Functional Generalized Least Squares Model Iteratively
- [`fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/fregre.lm.md)
  : Fitting Functional Linear Models
- [`fregre.plm()`](https://moviedo5.github.io/fda.usc/reference/fregre.plm.md)
  : Semi-functional partially linear model with scalar response.

## Functional Regression: Variable Selection

- [`fregre.glm.vs()`](https://moviedo5.github.io/fda.usc/reference/fregre.glm.vs.md)
  : Variable Selection using Functional Linear Models
- [`fregre.gsam.vs()`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.vs.md)
  : Variable Selection using Functional Additive Models
- [`LMDC.select()`](https://moviedo5.github.io/fda.usc/reference/LMDC.select.md)
  [`LMDC.regre()`](https://moviedo5.github.io/fda.usc/reference/LMDC.select.md)
  : Impact points selection of functional predictor and regression using
  local maxima distance correlation (LMDC)

## Functional Response Regression

- [`fregre.basis.fr()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.fr.md)
  : Functional Regression with functional response using basis
  representation.

## False Discovery Rate

- [`FDR()`](https://moviedo5.github.io/fda.usc/reference/FDR.md)
  [`pvalue.FDR()`](https://moviedo5.github.io/fda.usc/reference/FDR.md)
  : False Discorvery Rate (FDR)

## DFV Test

- [`dfv.statistic()`](https://moviedo5.github.io/fda.usc/reference/dfv.test.md)
  [`dfv.test()`](https://moviedo5.github.io/fda.usc/reference/dfv.test.md)
  : Delsol, Ferraty and Vieu test for no functional-scalar interaction

## Functional Distribution Tests

- [`XYRP.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md)
  [`MMD.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md)
  [`MMDA.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md)
  [`fEqDistrib.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md)
  : Tests for checking the equality of distributions between two
  functional populations.

## Functional Mean and Covariance Tests

- [`fmean.test.fdata()`](https://moviedo5.github.io/fda.usc/reference/fEqMoments.test.md)
  [`cov.test.fdata()`](https://moviedo5.github.io/fda.usc/reference/fEqMoments.test.md)
  : Tests for checking the equality of means and/or covariance between
  two populations under gaussianity.

## Functional F-test, PCvM Statistic and Random Projections

- [`Ftest.statistic()`](https://moviedo5.github.io/fda.usc/reference/flm.Ftest.md)
  [`flm.Ftest()`](https://moviedo5.github.io/fda.usc/reference/flm.Ftest.md)
  : F-test for the Functional Linear Model with scalar response
- [`flm.test()`](https://moviedo5.github.io/fda.usc/reference/flm.test.md)
  : Goodness-of-fit test for the Functional Linear Model with scalar
  response
- [`Adot()`](https://moviedo5.github.io/fda.usc/reference/PCvM.statistic.md)
  [`PCvM.statistic()`](https://moviedo5.github.io/fda.usc/reference/PCvM.statistic.md)
  : PCvM statistic for the Functional Linear Model with scalar response
- [`rp.flm.statistic()`](https://moviedo5.github.io/fda.usc/reference/rp.flm.statistic.md)
  : Statistics for testing the functional linear model using random
  projections
- [`rp.flm.test()`](https://moviedo5.github.io/fda.usc/reference/rp.flm.test.md)
  : Goodness-of fit test for the functional linear model using random
  projections

## Functional Classification

- [`classif.DD()`](https://moviedo5.github.io/fda.usc/reference/classif.DD.md)
  : DD-Classifier Based on DD-plot
- [`classif.depth()`](https://moviedo5.github.io/fda.usc/reference/classif.depth.md)
  : Classifier from Functional Data
- [`classif.gkam()`](https://moviedo5.github.io/fda.usc/reference/classif.gkam.md)
  : Classification Fitting Functional Generalized Kernel Additive Models
- [`classif.glm()`](https://moviedo5.github.io/fda.usc/reference/classif.glm.md)
  : Classification Fitting Functional Generalized Linear Models
- [`classif.gsam()`](https://moviedo5.github.io/fda.usc/reference/classif.gsam.md)
  : Classification Fitting Functional Generalized Additive Models
- [`classif.gsam.vs()`](https://moviedo5.github.io/fda.usc/reference/classif.gsam.vs.md)
  : Variable Selection in Functional Data Classification
- [`classif.kfold()`](https://moviedo5.github.io/fda.usc/reference/classif.kfold.md)
  : Functional Classification usign k-fold CV
- [`classif.nnet()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.rpart()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.svm()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.ksvm()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.randomForest()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.lda()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.qda()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.naiveBayes()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.cv.glmnet()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  [`classif.gbm()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  : Functional classification using ML algotithms
- [`classif.np()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md)
  [`classif.knn()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md)
  [`classif.kernel()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md)
  : Kernel Classifier from Functional Data

## Functional Prediction

- [`predict(`*`<classif.DD>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.classif.DD.md)
  : Predicts from a fitted classif.DD object.
- [`predict(`*`<classif>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.classif.md)
  : Predicts from a fitted classif object.
- [`predict(`*`<fregre.fd>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.fd.md)
  : Predict method for functional linear model (fregre.fd class)
- [`predict(`*`<fregre.fr>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.fr.md)
  : Predict method for functional response model
- [`predict(`*`<fregre.gls>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.gls.md)
  [`predict(`*`<fregre.igls>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.gls.md)
  : Predictions from a functional gls object
- [`predict(`*`<fregre.gkam>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
  [`predict(`*`<fregre.glm>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
  [`predict(`*`<fregre.gsam>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
  [`predict(`*`<fregre.lm>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
  [`predict(`*`<fregre.plm>`*`)`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
  : Predict method for functional linear model

## Classification and Regression Summary

- [`summary(`*`<classif>`*`)`](https://moviedo5.github.io/fda.usc/reference/summary.classif.md)
  [`print(`*`<classif>`*`)`](https://moviedo5.github.io/fda.usc/reference/summary.classif.md)
  : Summarizes information from kernel classification methods.
- [`summary(`*`<fregre.fd>`*`)`](https://moviedo5.github.io/fda.usc/reference/summary.fregre.fd.md)
  : Summarizes information from fregre.fd objects.
- [`summary(`*`<fregre.gkam>`*`)`](https://moviedo5.github.io/fda.usc/reference/summary.fregre.gkam.md)
  : Summarizes information from fregre.gkam objects.

## Functional Influence Measures

- [`influence(`*`<fregre.fd>`*`)`](https://moviedo5.github.io/fda.usc/reference/influence.fregre.fd.md)
  : Functional influence measures
- [`influence_quan()`](https://moviedo5.github.io/fda.usc/reference/influence_quan.md)
  : Quantile for influence measures

## Functional K-Means

- [`kmeans.center.ini()`](https://moviedo5.github.io/fda.usc/reference/kmeans.fd.md)
  [`kmeans.fd()`](https://moviedo5.github.io/fda.usc/reference/kmeans.fd.md)
  : K-Means Clustering for functional data

## Functional Inner Products and Norm

- [`inprod.fdata()`](https://moviedo5.github.io/fda.usc/reference/inprod.fdata.md)
  : Inner products of Functional Data Objects o class (fdata)
- [`int.simpson()`](https://moviedo5.github.io/fda.usc/reference/int.simpson.md)
  [`int.simpson2()`](https://moviedo5.github.io/fda.usc/reference/int.simpson.md)
  : Simpson integration
- [`norm.fdata()`](https://moviedo5.github.io/fda.usc/reference/norm.fdata.md)
  [`norm.fd()`](https://moviedo5.github.io/fda.usc/reference/norm.fdata.md)
  : Approximates Lp-norm for functional data.

## Functional Data Generation and Random Directions

- [`rcombfdata()`](https://moviedo5.github.io/fda.usc/reference/rcombfdata.md)
  [`gridfdata()`](https://moviedo5.github.io/fda.usc/reference/rcombfdata.md)
  : Utils for generate functional data
- [`r.ou()`](https://moviedo5.github.io/fda.usc/reference/r.ou.md) :
  Ornstein-Uhlenbeck process
- [`rdir.pc()`](https://moviedo5.github.io/fda.usc/reference/rdir.pc.md)
  : Data-driven sampling of random directions guided by sample of
  functional data
- [`rproc2fdata()`](https://moviedo5.github.io/fda.usc/reference/rproc2fdata.md)
  : Simulate several random processes.
- [`rwild()`](https://moviedo5.github.io/fda.usc/reference/rwild.md) :
  Wild bootstrap residuals

## ldata and mfdata Class

- [`mfdata()`](https://moviedo5.github.io/fda.usc/reference/mfdata.md)
  [`names(`*`<mfdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/mfdata.md)
  [`subset(`*`<mfdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/mfdata.md)
  : mfdata class definition and utilities
- [`ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  [`names(`*`<ldata>`*`)`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  [`is.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  [`` `[`( ``*`<ldata>`*`)`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  [`subset(`*`<ldata>`*`)`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  [`plot(`*`<ldata>`*`)`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  : ldata class definition and utilities

## Performance measures

- [`cat2meas()`](https://moviedo5.github.io/fda.usc/reference/accuracy.md)
  [`tab2meas()`](https://moviedo5.github.io/fda.usc/reference/accuracy.md)
  [`pred.MSE()`](https://moviedo5.github.io/fda.usc/reference/accuracy.md)
  [`pred.RMSE()`](https://moviedo5.github.io/fda.usc/reference/accuracy.md)
  [`pred.MAE()`](https://moviedo5.github.io/fda.usc/reference/accuracy.md)
  [`pred2meas()`](https://moviedo5.github.io/fda.usc/reference/accuracy.md)
  : Performance measures for regression and classification models
- [`weights4class()`](https://moviedo5.github.io/fda.usc/reference/weights4class.md)
  : Weighting tools

## fda.usc Internals

- [`trace.matrix()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`argvals.equi()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `+`( ``*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `-`( ``*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `*`( ``*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `/`( ``*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `[`( ``*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `!=`( ``*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `==`( ``*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `^`( ``*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`dim(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`ncol.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`nrow.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`length(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`NROW.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`NCOL.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`rownames.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`colnames.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`c(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`argvals()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`rangeval()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`` `[`( ``*`<fdist>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`is.na(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`anyNA(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`count.na.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  [`unlist_fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  : fda.usc internal functions
- [`subset(`*`<fdata>`*`)`](https://moviedo5.github.io/fda.usc/reference/subset.fdata.md)
  : Subsetting

## fda.usc Options

- [`ops.fda.usc()`](https://moviedo5.github.io/fda.usc/reference/ops.fda.usc.md)
  : ops.fda.usc Options Settings

## Conditional Distribution, Mode and Quantile Functions

- [`cond.F()`](https://moviedo5.github.io/fda.usc/reference/cond.F.md) :
  Conditional Distribution Function
- [`cond.mode()`](https://moviedo5.github.io/fda.usc/reference/cond.mode.md)
  : Conditional mode
- [`cond.quantile()`](https://moviedo5.github.io/fda.usc/reference/cond.quantile.md)
  : Conditional quantile

## Utilities

Other utilities and internal functions.

- [`CV.S()`](https://moviedo5.github.io/fda.usc/reference/CV.S.md) : The
  cross-validation (CV) score
- [`GCV.S()`](https://moviedo5.github.io/fda.usc/reference/GCV.S.md) :
  The generalized correlated cross-validation (GCCV) score
- [`GCCV.S()`](https://moviedo5.github.io/fda.usc/reference/GCCV.S.md) :
  The generalized correlated cross-validation (GCCV) score.
- [`dev.S()`](https://moviedo5.github.io/fda.usc/reference/dev.S.md) :
  The deviance score
- [`dis.cos.cor()`](https://moviedo5.github.io/fda.usc/reference/dis.cos.cor.md)
  : Proximities between functional data
- [`h.default()`](https://moviedo5.github.io/fda.usc/reference/h.default.md)
  : Calculation of the smoothing parameter (h) for a functional data
- [`Kernel.asymmetric()`](https://moviedo5.github.io/fda.usc/reference/Kernel.asymmetric.md)
  : Asymmetric Smoothing Kernel
- [`Kernel.integrate()`](https://moviedo5.github.io/fda.usc/reference/Kernel.integrate.md)
  : Integrate Smoothing Kernels.
- [`Kernel()`](https://moviedo5.github.io/fda.usc/reference/Kernel.md) :
  Symmetric Smoothing Kernels.
- [`P.penalty()`](https://moviedo5.github.io/fda.usc/reference/P.penalty.md)
  : Penalty matrix for higher order differences
