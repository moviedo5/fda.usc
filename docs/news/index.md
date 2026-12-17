# Changelog

## fda.usc 2.2.1

### Changes in behaviour

- [`fdata2pc()`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md)
  computes the principal components with quadrature weights (M.
  Febrero-Bande): the basis functions are orthonormal in L2, `d` are the
  square roots of the eigenvalues of the sample covariance operator and
  the scores are `sqrt(n - 1) * u * d`. Scores and `d` are on a
  different scale than in 2.2.0 and the argument `norm` is no longer
  used.
- [`depth.RP()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md):
  the default `nproj` changes from 50 to 20.
  [`depth.RT()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md):
  the default `nproj` changes from 10 to 20.
- [`fdata.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md)
  gains the argument `par.metric` to control the metric used to compute
  the bootstrap confidence ball (`par.metric$metric`, by default
  `metric.lp`; the remaining components are passed to the metric). The
  `...` arguments are now passed only to `statistic` and no longer to
  the metric: code that used `...` to set metric arguments (e.g. `lp`)
  must now use `par.metric = list(lp = ...)` (pull request
  [\#13](https://github.com/moviedo5/fda.usc/issues/13)).
- [`fdata.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md):
  the resample indices and the smoothing noise are drawn in the main
  process, in the same order as in 2.2.0, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) gives the same
  resamples as before, also in parallel when `statistic` does not use
  random numbers. With `smo > 0` the eigendecomposition of the
  covariance matrix is computed once instead of in every resample. The
  legend of the plot is placed with `"topleft"`.
- [`fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.md):
  the output component `bsp` is renamed `fix.b` (used by
  [`predict.fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)).
- [`cond.F()`](https://moviedo5.github.io/fda.usc/reference/cond.F.md):
  the description of the arguments `h` and `g` was swapped.

### Bug fixes

- [`CV.S()`](https://moviedo5.github.io/fda.usc/reference/CV.S.md): with
  functional response, the deleted residuals used integer division
  (`%/%`) instead of `/`; with scalar response and `trim > 0` the
  trimmed criterion was computed and then overwritten by the untrimmed
  one.

- `quantile_outliers_trim()` (used by
  [`outliers.depth.trim()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md))
  and
  [`outliers.thres.lrt()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md):
  the trimmed reference sample kept one curve too many (`rid >= ntrim`
  instead of `rid > ntrim`).

- [`create.pc.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md):
  `fdata.est` is now reconstructed from the scores
  (`pc$coefs %*% basis`); with the current
  [`fdata2pc()`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md)
  it was scaled by `1/sqrt(n - 1)`. If `l` asks for more components than
  `min(n - 1, J)`, they are dropped with a warning instead of an error.

- [`fdata2pc()`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md):
  works with a single component (`diag(d[l], nrow = length(l))`) and
  truncates `ncomp` to `min(n - 1, J)` with a warning.

- [`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md),
  [`fregre.basis()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.md),
  [`fregre.pc.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.cv.md),
  [`fregre.basis.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md):
  the hat matrix `H` now includes the weights (and the intercept in
  [`fregre.basis()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.md)),
  and `sr2` and the GCV criterion are weighted.
  [`fregre.basis.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md)
  names the coefficients of the selected basis.

- [`fregre.basis()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.md)
  with `lambda > 0` and `weights`: the coefficients were computed
  without the weights (the fitted values used them).

- [`fregre.basis.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md):
  the penalty matrix was zero, so all values of `lambda` gave the same
  CV value and the first one was selected.

- [`classif.gkam()`](https://moviedo5.github.io/fda.usc/reference/classif.gkam.md):
  the weights were passed as `weigths` and ignored with more than two
  groups (`type = "1vsall"` and `"majority"`). Duplicated internal
  `kgam.H()` removed.

- [`create.pc.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
  with `basis`: `values` and `varprop` used a component that
  [`fdata2pc()`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md)
  does not return (`newd`) and were empty; they now use `d`. If no
  component remains in `l`, an explicit error is given.

- [`fdata2pls()`](https://moviedo5.github.io/fda.usc/reference/fdata2pls.md):
  a numeric matrix as `fdataobj` failed (`fdataobj()` was called instead
  of
  [`fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.md)).

- [`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md)
  with `lambda > 0`: unused computations based on `newd` removed.

- [`GCV.S()`](https://moviedo5.github.io/fda.usc/reference/GCV.S.md)
  with functional `y` and `trim > 0`: the trace of `S` was averaged over
  the diagonal positions given by the indices of the retained curves
  instead of over all discretization points.
  [`GCCV.S()`](https://moviedo5.github.io/fda.usc/reference/GCCV.S.md)
  with functional `y`: `trim` was ignored. Both affect
  [`optim.basis()`](https://moviedo5.github.io/fda.usc/reference/optim.basis.md)
  and
  [`optim.np()`](https://moviedo5.github.io/fda.usc/reference/optim.np.md)
  with `par.CV$trim > 0`.

- [`S.LLR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md) and
  [`S.LPR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md): the
  weights `w` multiplied the rows of `S`, which are then normalized, so
  they had no effect; they are now case weights in the local fit (as in
  [`S.NW()`](https://moviedo5.github.io/fda.usc/reference/S.np.md)).
  With a one-column matrix as `tt`, the differences are now signed, as
  with a vector (they were absolute values).
  [`S.LCR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md)
  ignored `Ker`.
  [`S.NW()`](https://moviedo5.github.io/fda.usc/reference/S.np.md) with
  `h = NULL` failed when the 15% quantile of the distances was 0; if all
  distances are 0, `h = 1` is used.

- [`fdata.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md):
  the `(1 - alpha)` quantile of the distances (`dband`) left out tied
  values at the boundary and was `-Inf` when `floor((1 - alpha) * nb)`
  was 0.

### Changes

- [`is.na.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  is exported (it was only registered as the `is.na` method).
- Documentation: names of the values returned by
  [`outliers.depth.pond()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md)
  and
  [`outliers.depth.trim()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md)
  (`iteration`, `Dep`), the component `iter` of
  [`fregre.gkam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gkam.md),
  and the argument `norm` of
  [`fdata2pc()`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md)
  and
  [`create.pc.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md),
  which is ignored.
- Documentation of
  [`fdata.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md):
  the returned component is `resample` (not `resamples`), `draw.control`
  uses three elements, the alias `fdata.bootstrap2` (no such function)
  is removed and the examples use `\donttest`.

## fda.usc 2.2.0

- Modification in several Rd fiels: Lost braces in itemize.
- classif.DD.aux.r, `solve.ab` has been renamed to `solve_ab`.
- classif.kfold.R, `all.vars1` has been renamed to `all_vars1`.
- kmeans.fd.dist.R, `predict.kmeans.fd` has been renamed to
  `predict_kmeans.fd`.
- kmeans.fd.R, `kmeans.assig.groups` has been renamed to
  `kmeans_assig_groups`.
- kmeans.fd.R, `kmeans.centers.update` has been renamed to
  `kmeans_centers_update`.
- kmeans.assig.groups.R, `kmeans.assig.groups` has been renamed to
  `kmeans_assig_groups`.
- kmeans.assig.groups.R, `kmeans.assig.groups` has been renamed to
  `kmeans_assig_groups`.
- plot.fdata.R, `image.scale` has been renamed to `image_scale`.
- predict.gls.nlme.r, `predict.gls` has been renamed to `predict_gls`.
- predict.gls.nlme.r, `predict.mregre` has been renamed to
  `predict_._mregre`.
- predict.mfregre.r, `predict.gls` has been renamed to `predict_gls`.
- quantile.outliers.pond.r, `quantile_outliers.pond` has been renamed to
  `quantile_outliers_pond`.
- quantile.outliers.trim.r, `quantile_outliers.trim` has been renamed to
  `quantile_outliers_trim`.
- the `plot.lfdata` function is exported, no longer internal

## fda.usc 2.1.0

- fda.usc 2.1.0 is a major release with several new feature and fixed
  bugs.

- [`fdata2basis()`](https://moviedo5.github.io/fda.usc/reference/fdata2basis.md)
  always return centred fdataobj and mean. The mean is computed using
  the basis.

- New funtions:
  [`fEqMoments.test()`](https://moviedo5.github.io/fda.usc/reference/fEqMoments.test.md),
  [`fmean.test.fdata()`](https://moviedo5.github.io/fda.usc/reference/fEqMoments.test.md),
  [`cov.test.fdata()`](https://moviedo5.github.io/fda.usc/reference/fEqMoments.test.md)
  for checking the equality of means and/or covariance between two
  populations under gaussianity.

- New funtions:
  [`fEqDistrib.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md),
  [`XYRP.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md),
  [`MMD.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md),
  [`MMDA.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md),
  [`fEqDistrib.test()`](https://moviedo5.github.io/fda.usc/reference/fEqDistrib.test.md)
  for checking the equality of distributions between two functional
  populations.

- The wavelength units in the Tecator dataset are labeled as nm in
  dataset description, but they are nm in the original description. (bug
  detected by vnmabus)

## fda.usc 2.0.3

- Several changes on
  [`summary.fdata.comp()`](https://moviedo5.github.io/fda.usc/reference/summary.fdata.comp.md)
- Now, we uses `data.matrix` (instead of as.matrix) to convert
  data.table in a matrix class object, option recommended when
  data.frame contains characters.
- [`classif.cv.glmnet()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
  and
  [`classif.gbm()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md),
  functional basis classsification using `cv.glmnet()`, require glmnet
  package, and `gbm()`, require gbm package.
- [`h.default()`](https://moviedo5.github.io/fda.usc/reference/h.default.md),
  new argument ‘Ker’
- [`mfdata()`](https://moviedo5.github.io/fda.usc/reference/mfdata.md),
  new class object for multivariate functional data
- [`fregre.basis.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md),
  [`fregre.basis.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md)
  and
  [`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md)
  return df.residual object
- Bug corrected in
  [`S.LPR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md) and
  [`S.LLR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md)
- `classif.gsam.vs`, new function for variable selection in additive
  classifier
- [`fdata2basis()`](https://moviedo5.github.io/fda.usc/reference/fdata2basis.md)
  is used in
  [`fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/fregre.lm.md)
  and
  [`predict.fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
- summary for
  [`fdata2basis()`](https://moviedo5.github.io/fda.usc/reference/fdata2basis.md)

## fda.usc 2.0.2

- [`fdata.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md)
  and
  [`fregre.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fregre.bootstrap.md)
  functions addapted to parallel backend.
- Corrected bug in
  [`kmeans.fd()`](https://moviedo5.github.io/fda.usc/reference/kmeans.fd.md)
  function.
- Bug corrected in
  [`predict.fregre.glm()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md),
  [`predict.fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
  and `predict.gsam()`, now works with type=“effects”.
- The “main”, “xlab” and “ylab” arguments can be used in the
  [`plot.bifd()`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  function.
- [`plot.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  draws each curve according to the factor indicated in the argument
  “var.name”.
- Minor changes in
  [`ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md),
  “na.rm = T” is removed in the sweep function.
- The documentation for the argument ‘…’ that is not included in the
  “usage” was deleted.
- Modification in internal function `wmestadis()` used in
  [`fanova.onefactor()`](https://moviedo5.github.io/fda.usc/reference/fanova.onefactor.md),
  now it replicates the statistic defined by Cuevas, 2004.
- Deleted arguments “y” and “corplot” in
  [`summary.fdata.comp()`](https://moviedo5.github.io/fda.usc/reference/summary.fdata.comp.md)
  function.
- Deleted [`dev.new()`](https://rdrr.io/r/grDevices/dev.html) in code of
  [`summary.fdata.comp()`](https://moviedo5.github.io/fda.usc/reference/summary.fdata.comp.md)
  function.

## fda.usc 2.0.1

- Modification in
  [`fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.md)
  function to avoid class()== and class()!= instead use `is()`,

- [`kmeans.fd()`](https://moviedo5.github.io/fda.usc/reference/kmeans.fd.md)
  function:

  1.  “par.ini” argument is depreciated, the user can use “method”
      argument.
  2.  “cluster.size” argument are added.
  3.  New internal function `predict.kmeans.fd`.

- Bug corrected in internal function `pred2glm2boost()`, it is used for
  predictions of `classiff.DD()` outputs

- New functions:
  [`Ops.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md),
  [`Math.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md),
  [`Summary.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md),
  [`mean.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  and
  [`mean.fdata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
  (deprecated `ldata.mean()`, `mfdata.mean()`)

- Modifications in
  [`ldata.cen()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)

- A bug in
  [`S.LPR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md) has
  been fixed.

- A bug in internal function `wmestadis()` used in
  [`fanova.onefactor()`](https://moviedo5.github.io/fda.usc/reference/fanova.onefactor.md)
  has been fixed.

## fda.usc 2.0.0

Version 2.0.0 is a major release with several new features, including:

- [`inprod.fdata()`](https://moviedo5.github.io/fda.usc/reference/inprod.fdata.md)
  and `metric.lp` funcitons addapted to parallel backend.

- zzz.R file includes `.onAttach()` function (welcome package message)

- ops.fda.usc.R file includes
  [`ops.fda.usc()`](https://moviedo5.github.io/fda.usc/reference/ops.fda.usc.md)
  function that control general parameters of packages such as ncores
  argument.

- par.fda.usc.R file is deleted: par.fda.usc is now an internal object
  created and modified by
  [`ops.fda.usc()`](https://moviedo5.github.io/fda.usc/reference/ops.fda.usc.md)

- New function
  [`metric.DTW()`](https://moviedo5.github.io/fda.usc/reference/metric.DTW.md)
  computes distances between functional data using dynamic time warping
  (DTW)
  [`metric.WDTW()`](https://moviedo5.github.io/fda.usc/reference/metric.DTW.md)
  and
  [`metric.TWED()`](https://moviedo5.github.io/fda.usc/reference/metric.DTW.md)
  are extended version (not parallelized yet, pending to completed the
  Rd document)

- New functions
  [`S.LPR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md) and
  [`S.LCR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md) for
  computing smoothing matrix S by nonparametric method.

- The functions anova.hetero(), anova.onefactor(), anova.RPm(),
  influence.fdata(), influence.quan(), min.basis(), min.np() and
  unlist.fdata() are renamed fanova.hetero(), fanova.onefactor(),
  fanova.RPm(),
  [`influence.fregre.fd()`](https://moviedo5.github.io/fda.usc/reference/influence.fregre.fd.md),
  influence_quan(),
  [`optim.basis()`](https://moviedo5.github.io/fda.usc/reference/optim.basis.md),
  [`optim.np()`](https://moviedo5.github.io/fda.usc/reference/optim.np.md)
  and
  [`unlist_fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)

- optim.np() (deprecated min.np()) allows Local polynomial regression
  with correlated errors using the new parameter (correl=TRUE)

- `Kernel.correlated()` new functions

- New class: “ldata”:

1.  [`ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
    class definition.

2.  Redefined
    [`metric.ldata()`](https://moviedo5.github.io/fda.usc/reference/metric.ldata.md),
    it computes distance for ldata object: list with m functional data
    [`mfdata()`](https://moviedo5.github.io/fda.usc/reference/mfdata.md)
    and univariate data included in a data frame called “df”

3.  New function
    [`metric.mfdata()`](https://moviedo5.github.io/fda.usc/reference/metric.ldata.md):
    compute distance for mfdata class object: list with m functional
    data

4.  [`plot.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md):
    plots for ldata object, it allows drawing using a color bar.

5.  [`plot.mfdata()`](https://moviedo5.github.io/fda.usc/reference/mfdata.md):
    plot formfdata object (internal function, pending to completed the
    Rd document)

6.  [`depth.modep()`](https://moviedo5.github.io/fda.usc/reference/depth.mfdata.md),
    depth.mode() call
    [`metric.lp()`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md)
    and
    [`metric.ldata()`](https://moviedo5.github.io/fda.usc/reference/metric.ldata.md)
    propperly

7.  New functions:
    [`subset.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md),
    `is.lfdata()`, `[.lfdata()`, `[.ldata`,
    [`is.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md),
    [`names.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)
    and
    [`c.ldata()`](https://moviedo5.github.io/fda.usc/reference/ldata.md)

- `classic.tree()` is replaced by the `classic.rpart()` (which requires
  the rpart library to be installed). The internal function
  `classif.tree2boost()` and the dependency of the rpart package are
  also removed

- New functions and utilities in accuracy.r file.

- New functions related with Machine Learning procedures (rdepend on
  packages not included in “fda.usc”):

  - [`classif.svm()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
    and
    [`classif.naiveBayes()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
    (e1071 pkg),
    [`classif.ksvm()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
    (personalized pkg),
  - [`classif.rpart()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
    (rpart pkg),
    [`classif.nnet()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
    (nnet pkg),
    [`classif.multinom()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
    (nnet pkg),
  - [`classif.randomForest()`](https://moviedo5.github.io/fda.usc/reference/classif.ML.md)
    (randomForest)
  - `clasiff.univariante()` is used in classif.DD and allow multiclass
    labels
  - [`classif.kfold()`](https://moviedo5.github.io/fda.usc/reference/classif.kfold.md)
    selects the parameters using k-fold cross-validation

- Minor changes in
  [`classif.gkam()`](https://moviedo5.github.io/fda.usc/reference/classif.gkam.md)
  and
  [`fregre.gkam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gkam.md)

- Settings in
  [`fregre.np()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.md),
  [`fregre.np.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.cv.md)
  with type.S = S.KNN

- New script file: FDA_REviewClasif_V2 classification example

- Bug corrected in
  [`h.default()`](https://moviedo5.github.io/fda.usc/reference/h.default.md)
  (specially using k-nearest neighbors smoothing, type.S=“S.KNN”)

- “type.CV” and “par.CV()” arguments are removed in
  [`classif.np()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md),
  [`classif.kernel()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md)
  and
  [`classif.knn()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md)

- dcor.xy.r/.Rd includes Rdnames

- fdata2model.R shortcut to use in classif and fregre method

## fda.usc 1.5.0

- This version was released in Jan. 2019 to accompany Manuel Oviedo de
  la Fuente PhD Thesis, see Minerva (University of Santiago de
  Compostela) repository.

- New function implemented: fregre.gsam.vs() accompany paper:
  Febrero-Bande, M., Gonz'{a}lez-Manteiga, W. and Oviedo de la
  Fuente, M. Variable selection in functional additive regression
  models, (2018).\
  Computational Statistics, 1-19. DOI: 10.1007/s00180-018-0844-5

- The current function
  [`fregre.basis.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md)
  returns an object called fregre.basis (same output as if the
  [`fregre.basis()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.md)
  function had been used) that uses the selected parameters according to
  the indicated criteria (see example below). The previous function
  version (up to version 1.5.0) has been renamed in the function
  “fregre.basis.cv.old”. It is marked as deprecated in the current
  version and will be deleted in the next version of the package, thanks
  to Beatriz Bueno.

- New functions: plot.fregre.lm and summary.fregre.lm() solve errors in
  the summary of the in
  [`fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/fregre.lm.md)
  function, thanks to Prof. Andros Kourtellos.

- A bug in
  [`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md)
  has been fixed (thanks to Prof. Eduardo Garcia-Portugues).

## fda.usc 1.4.0

- This was published in December 2017 to accompany the document:

- Ordonez, C., Oviedo de la Fuente, M., Roca-Pardinas, J.,
  Rodriguez-Perez, J. R. (2017). Determining optimum wavelengths for
  leaf water content estimation from reflectance: A distance correlation
  approach. , (2018) 173,41-50 DOI: 10.1016/j.chemolab.2017.12.001.

- New functions implemented:
  [`LMDC.select()`](https://moviedo5.github.io/fda.usc/reference/LMDC.select.md)
  and `LMDC.regression()`.

- Oviedo de la Fuente M, Febrero-Bande M, Muñoz MP, Domínguez À (2018)
  Predicting seasonal influenza transmission using functional regression
  models with temporal dependence. PLoS ONE 13(4): e0194250. DOI:
  10.1371/journal.pone.0194250

  - The functions fregre.gls and fregre.igls implement the functional
    linear model with dependent errors (functional GLs and functional
    iterative GLS respectively).
  - The “fda.usc/inst/script/” folder contains the code that reproduces
    the results of the paper (see the scripts whose prefix is “PLOS”).

- This package version also companion for the paper:

- “Goodness-of-fit tests for the functional linear model based on
  randomly projected empirical processes” Cuesta-Albertos et al., 2017).
  The package implements goodness-of-fit tests for the functional linear
  model with scalar response.

- A bug in functional derivative by raw derivation (function
  [`fdata.deriv()`](https://moviedo5.github.io/fda.usc/reference/fdata.deriv.md)
  with method=“diff”) has been fixed, thanks to Marcos Matabuena.

- A bug in
  [`classif.knn()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md)
  and predict.classif() has been fixed, thanks to Ricardo Recarey.

- A bug in
  [`CV.S()`](https://moviedo5.github.io/fda.usc/reference/CV.S.md)
  function has been fixed, thanks to Miquel Carbajo.

- A bug in
  [`anova.hetero()`](https://moviedo5.github.io/fda.usc/reference/fanova.hetero.md)
  has been fixed, thanks to Beatriz Bueno.

## fda.usc 1.3.0

- Beta version functions to Fit Functional Linear Model Using
  Generalized Least Squares:
  [`fregre.gls()`](https://moviedo5.github.io/fda.usc/reference/fregre.gls.md),
  [`fregre.igls()`](https://moviedo5.github.io/fda.usc/reference/fregre.igls.md),
  [`GCCV.S()`](https://moviedo5.github.io/fda.usc/reference/GCCV.S.md),
  [`predict.fregre.gls()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.gls.md)
  and
  [`predict.fregre.igls()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.gls.md).
  Internal function “auxiliar”, “corSigma()”, “corStruct()”.

- The functionality of the functions “+.fdata()”, “-.fdata()”,
  “\*.fdata()” an “/.fdata” has been improved.

- S3 functions for fdata class calculations:
  [`is.na.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md)
  and `anyNA.fdata`. Function “count.na.fdata()” returns a vector with
  the number of “NA” of each curve.

- Internal function “count.na” is deprecated.

- fdata function converts “xtab” and “ftable” class object into “fdata”
  class object.

## fda.usc 1.2.3

- Modification of
  [`classif.DD()`](https://moviedo5.github.io/fda.usc/reference/classif.DD.md)
  function for DDk classifier.
- New functions
  [`length.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md),
  [`NROW.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md),
  [`NCOL.fdata()`](https://moviedo5.github.io/fda.usc/reference/fda.usc.internal.md),
  [`gridfdata()`](https://moviedo5.github.io/fda.usc/reference/rcombfdata.md)
  and
  [`rcombfdata()`](https://moviedo5.github.io/fda.usc/reference/rcombfdata.md).
  [`depth.KFSD()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  function implements a depth measure based on Kernelized Functional
  Spatial Depth.\
  [`depth.FSD()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  function implements a depth measure based on Functional Spatial
  Depth.\
- A bug in
  [`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md)
  function has been fixed.
- A bug in
  [`depth.RPD()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  function has been fixed.

## fda.usc 1.2.2

- Warning message in
  [`fregre.basis.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md),
  [`fregre.pc.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.cv.md)
  and
  [`fregre.pls.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.cv.md),
  [`fregre.basis()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.md),
  [`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md)
  and
  [`fregre.pls()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.md)
  functions when system is computationally singular.
- A bug in predict.classif() function using a fitted object by
  classif.knn() has been fixed.
- The argument “trim” is modified from 0.1 to 0.25 in the function
  quantile.outliers.trim
- The internal distance functions: euclidean, manhattan, minkowski and
  maximum allow a vector of weights.
- In
  [`classif.DD()`](https://moviedo5.github.io/fda.usc/reference/classif.DD.md)
  function, the polynomial classifier (“DD1”, “DD2” and “DD3”) uses the
  original procedure proposed by Li et al. (2012), rotating the DD-plot
  (to exchange abscise and ordinate). The procedure extend to
  multi-class problems by incorporating the method of majority voting in
  the case of polynomial classifier and the method One vs the Rest in
  the logistic case (“glm” and “gam”).
- The
  [`fregre.gkam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gkam.md)
  function only considers functional covariates (not implemented for
  non-functional covariates).
- In the
  [`depth.FM()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
  function it has been renamed the argument “dfunc” by “dfunc2”.
  [`subset.fdata()`](https://moviedo5.github.io/fda.usc/reference/subset.fdata.md)
  is a wrapper function of subset function.

## fda.usc 1.2.1

- The functions `dcor.xy`,
  [`dcor.test()`](https://moviedo5.github.io/fda.usc/reference/dcor.xy.md),
  [`bcdcor.dist()`](https://moviedo5.github.io/fda.usc/reference/dcor.xy.md)
  and
  [`dcor.dist()`](https://moviedo5.github.io/fda.usc/reference/dcor.xy.md)
  (wrapper function of energy package) are added.
  [`fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.md)
  function can be used without smoothed vairables.
- A bug in “selec” argument of
  [`summary.fregre.gkam()`](https://moviedo5.github.io/fda.usc/reference/summary.fregre.gkam.md)
  has been fixed.
- A bug in “h” argument of fregre.plm() has been fixed.
- A bug in sigma=“vexponential” of
  [`rproc2fdata()`](https://moviedo5.github.io/fda.usc/reference/rproc2fdata.md)
  has been fixed. The default values depth.RPp, depth.RP and
  [`rproc2fdata()`](https://moviedo5.github.io/fda.usc/reference/rproc2fdata.md)
  have been modified.
- A
  [`classif.DD()`](https://moviedo5.github.io/fda.usc/reference/classif.DD.md)
  function uses the same bandwidth “h” for k groups in modal depth and
  same projections “proj” for k groups in RP depth.
- A bug in
  [`predict.fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
  when PLS are previously estimated using norm=TRUE has been fixed.

## fda.usc 1.2.0

New functions:

- [`classif.DD()`](https://moviedo5.github.io/fda.usc/reference/classif.DD.md),
  fits Nonparametric Classification Procedure Based on DD-plot
  (depth-versus-depth plot) for G groups.
- [`depth.FMp()`](https://moviedo5.github.io/fda.usc/reference/depth.mfdata.md),
  `depth.modep` and
  [`depth.RPp()`](https://moviedo5.github.io/fda.usc/reference/depth.mfdata.md)
  functions provide the depth measure for a list of p–functional data
  objects.
- [`metric.ldata()`](https://moviedo5.github.io/fda.usc/reference/metric.ldata.md),
  computes distance for a list of p–functional data objects.
- [`metric.hausdorff()`](https://moviedo5.github.io/fda.usc/reference/metric.hausdorff.md),
  computes hausdorff distance.
- Multivariate depth functions have been renamed: “depth.” to “mdepth.”.

## fda.usc 1.1.0

New functions:

- [`fregre.basis.fr()`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.fr.md)
  fits functional response model.
- [`metric.kl()`](https://moviedo5.github.io/fda.usc/reference/metric.kl.md)
  computes Kullback–Leibler distance.
- [`anova.onefactor()`](https://moviedo5.github.io/fda.usc/reference/fanova.onefactor.md):
  tests one–way anova model for functional data.
- [`split.fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md),
  `unlist.fdata()`: A wrapper functions of the split and unlist function
  for functional data.
- [`func.mean.formula()`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  computes the mean curve for the each level of grouping variable.

New dataset: Mithochondiral calcium overload (MCO) data set.

New utilities:

- [`fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.md)
  converts arrays of 3 dimension in a functional data of 2 dimension
  [`plot.fdata()`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md)
  allows functional data of 2 dimension.
- The functions fdata2ppc(), fdata2ppls(), fregre.ppc(), fregre.ppls(),
  fregre.ppc.cv(), fregre.ppls.cv() are deprecated in favor of
  [`fdata2pc()`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md),
  [`fdata2pls()`](https://moviedo5.github.io/fda.usc/reference/fdata2pls.md),
  [`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md),
  [`fregre.pc.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.cv.md),
  [`fregre.pls()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.md),
  [`fregre.pls.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.cv.md).
  These latter functions include penalty arguments.

## fda.usc 1.0.5

- “pls” package dependency has been removed.
- A bug in `outlier.ltr()` function has been fixed in the case of the
  rownames (of fdata) can not be converted to numeric values.
- A bug in
  [`fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/fregre.lm.md)
  function has been fixed in the case of one of the covariates is a
  factor and penalization argument is required (rn or lambda greater
  than zero).
- The new argument “lambda” in
  [`fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/fregre.lm.md)
  penalizes the derivative of second order of the functional data.
- New arguments in
  [`predict.fregre.fd()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.fd.md)
  and
  [`predict.fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
  produce confidence or prediction intervals at the specified level
  mimicking [`predict.lm()`](https://rdrr.io/r/stats/predict.lm.html).
- New argument “verbose” in min.basis(), min.np() and
  [`rproc2fdata()`](https://moviedo5.github.io/fda.usc/reference/rproc2fdata.md).
- The argument “mu” in
  [`rproc2fdata()`](https://moviedo5.github.io/fda.usc/reference/rproc2fdata.md)
  allows vector and also fdata class object.

## fda.usc 1.0.4

- A bug in
  [`fregre.pls()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.md)
  function has been fixed in the case of the FPLS basis are created with
  the argument norm is TRUE (the curves are centred and scaled).
- A bug in
  [`outliers.depth.trim()`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md)
  function has been fixed in the case of the procedure requires more
  than one iteration step.

## fda.usc 1.0.3

- This version introduces new function
  [`classif.depth()`](https://moviedo5.github.io/fda.usc/reference/classif.depth.md)
  that fits a nonparametric classification procedure based on maximum
  depth measure.
- Penalized FPC an FPLS basis are computed in
  [`create.pc.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
  and
  [`create.pls.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
  by the new arguments “lambda” and “P”.
- A bug in
  [`predict.fregre.fd()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.fd.md)
  function has been fixed (in the case of the “object” is fitted using
  funtional partial least square basis).

## fda.usc 1.0.2

- Release 1.0.2 introduces new functions:
- New argument “se.fit” in predict.fregre.fd() and predict.fregre.lm()
  function.
- A bug in
  [`CV.S()`](https://moviedo5.github.io/fda.usc/reference/CV.S.md)
  function when “y” argument is a fdata object has been fixed.
- This “bug” has involved the min.np() function.
- In
  [`metric.lp()`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md)
  function NA values are returned, if the fdata has NA’s values.
- In
  [`metric.lp()`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md)
  function supremum distance is computed, if “lp” argument is 0.

## fda.usc 1.0.1

New functions:

- New depth functions and its corresponding shortcut functions (see
  [`help(Descriptive)`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  form more details):

- `depth.SD()` provides the simplicial depth measure for bivariate data.

- `depth.PD()` provides the depth measure using random projections for
  multivariate data.

- `depth.MhD()` provides the Mahalanobis depth measure for multivariate
  data.

- `depth.HD()` provides the half-space depth measure for multivariate
  data.

- It introduces a new functions for functional PC and PLS regression:

- fregre.ppc, fregre.ppls, fregre.ppc.cv, fregre.ppls.cv, and the
  auxiliary functions: fdata2ppc, fdata2ppls, P.penalty.

- The function rber.gold() has been renamed by
  [`rwild()`](https://moviedo5.github.io/fda.usc/reference/rwild.md)
  function.

- ow, r`wild()` contructs the Wild bootstrap residuals.

- [`order.fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md)
  is a wrapper function of order function.

New arguments and options:

*New arguments “wild” and “type.wild” in
[`fregre.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fregre.bootstrap.md).*
In
[`fregre.glm()`](https://moviedo5.github.io/fda.usc/reference/fregre.glm.md),
[`fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.md),
classif.glm2boost(), classif.gsam2boost() the “fdataobj” argument allows
a multivariate data or functional data. \*
[`fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/fregre.lm.md)
allows penalization by “rn” parameter (ridge regression). \*
[`fregre.pc()`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md)
and fregre.basis() allow weighted least squares by “weights” argument.

- Correction of bugs:
- A bug in “draw” argument of
  [`fdata.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md)
  has been fixed.
- A bug in
  [`predict.classif()`](https://moviedo5.github.io/fda.usc/reference/predict.classif.md)
  function ussing a fitted object by
  [`classif.knn()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md)
  has been fixed.
- A bug in
  [`create.pc.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
  function when “l” argument has length 1 has been fixed.
- This “bug” has involved the following functions:
  [`fregre.lm()`](https://moviedo5.github.io/fda.usc/reference/fregre.lm.md),
  [`fregre.glm()`](https://moviedo5.github.io/fda.usc/reference/fregre.glm.md)
  and
  [`fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.md).

## fda.usc 1.0.0

- Release 1.0.0 was released in Oct. 2012 as the working version to
  accompany ’Febrero-Bande, M. and Oviedo de la Fuente, M. (2012).
  ’Statistical Computing in Functional Data Analysis: The R Package
  fda.usc. Journal of Statistical Software, 51(4), 1-28., URL
  <https://www.jstatsoft.org/article/view/v051i04>

- New functions added:

  - [`depth.RT()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
    implements a random Tukey depth (RT) and its corresponding some
    shortcut functions.
    [`metric.dist()`](https://moviedo5.github.io/fda.usc/reference/metric.dist.md)
    methods as wrappers for dist(),
  - New arguments in
    [`depth.FM()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md),
    [`depth.RP()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md),
    [`depth.mode()`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md)
    and
    [`fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.md).

- The functions:
  [`fregre.glm()`](https://moviedo5.github.io/fda.usc/reference/fregre.glm.md),
  [`fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.md),
  [`fregre.gkam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gkam.md),
  [`classif.np()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md),
  [`classif.glm()`](https://moviedo5.github.io/fda.usc/reference/classif.glm.md),
  `classi.glm()` allow functional and multivariate analysis.

## fda.usc 0.9.8.1

Release 0.9.8.1 introduces new functions flm.Ftest() and dfv.test(). The
first performs a functional F-test and the second implements the test of
Delsol, Ferraty and Vieu (2010).

Function
[`flm.test()`](https://moviedo5.github.io/fda.usc/reference/flm.test.md)
now has a better computational performance and function Aijr() has been
replaced by
[`Adot()`](https://moviedo5.github.io/fda.usc/reference/PCvM.statistic.md).

New argument “lambda” in
[`fdata2fd()`](https://moviedo5.github.io/fda.usc/reference/fdata2fd.md)
function.

New argument “rn” in
[`create.pc.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
function.

fregre.kgam() has been renamed to
[`fregre.gkam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gkam.md).

## fda.usc 0.9.8

Release 0.9.8 introduces a new function
[`flm.test()`](https://moviedo5.github.io/fda.usc/reference/flm.test.md)
that allows to test for the Functional Linear Model with scalar response
for a given dataset. Is based on the new functions
[`PCvM.statistic()`](https://moviedo5.github.io/fda.usc/reference/PCvM.statistic.md),
Aijr() and rber.gold().

A bug in fregre.kgam() has been fixed.

## fda.usc 0.9.7

- New functions:

- fregre.kgam(), classif.kgam(), dev.S(),

- predict.fregre.kgam(), print.fregre.kgam(),

- summary.fregre.kgam(),
  [`fregre.gsam()`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.md),

- [`classif.np()`](https://moviedo5.github.io/fda.usc/reference/classif.np.md),
  classif.kgam(),
  [`classif.gsam()`](https://moviedo5.github.io/fda.usc/reference/classif.gsam.md).

- New argument “par.S” in:
  [`fregre.np()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.md),
  [`fregre.np.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.cv.md),
  [`fregre.plm()`](https://moviedo5.github.io/fda.usc/reference/fregre.plm.md),
  [`S.NW()`](https://moviedo5.github.io/fda.usc/reference/S.np.md),
  [`S.KNN()`](https://moviedo5.github.io/fda.usc/reference/S.np.md),
  [`S.LLR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md).

- New attributes for:
  [`metric.lp()`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md),
  [`semimetric.basis()`](https://moviedo5.github.io/fda.usc/reference/semimetric.basis.md)
  and
  [`semimetric.NPFDA()`](https://moviedo5.github.io/fda.usc/reference/semimetric.NPFDA.md)

## fda.usc 0.9.6

- Release 0.9.6 renames the functions:

- pc.fdata()–\>[`fdata2pc()`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md)

- pls.fdata()–\>[`fdata2pls()`](https://moviedo5.github.io/fda.usc/reference/fdata2pls.md)

- pc.cor()–\>[`summary.fdata.comp()`](https://moviedo5.github.io/fda.usc/reference/summary.fdata.comp.md)

- pc.fdata()–\>[`summary.fdata.comp()`](https://moviedo5.github.io/fda.usc/reference/summary.fdata.comp.md)

- It added
  [`create.pls.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md),
  [`Math.fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md),
  [`Ops.fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md),
  [`Summary.fdata()`](https://moviedo5.github.io/fda.usc/reference/fdata.methods.md)
  and
  [`dis.cos.cor()`](https://moviedo5.github.io/fda.usc/reference/dis.cos.cor.md)
  function.

- New argument par.S in:
  [`fregre.np()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.md),
  [`fregre.np.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.cv.md),
  [`fregre.plm()`](https://moviedo5.github.io/fda.usc/reference/fregre.plm.md),
  New argument cv in:
  [`S.NW()`](https://moviedo5.github.io/fda.usc/reference/S.np.md),
  [`S.KNN()`](https://moviedo5.github.io/fda.usc/reference/S.np.md),
  [`S.LLR()`](https://moviedo5.github.io/fda.usc/reference/S.np.md)

- In
  [`metric.lp()`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md)
  the argument p now is called lp.

## fda.usc 0.9.5

Release 0.9.5 improves
[`fdata.bootstrap()`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md)
function (better computational efficiency). It introduces a new
functions: for Partial Linear Square (pls.fdata(),
[`fregre.pls()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.md)
and
[`fregre.pls.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.cv.md))
and Simpson integration (int.simpson() and int.simpson2()). It modifies
the functions
[`metric.lp()`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md),
[`inprod.fdata()`](https://moviedo5.github.io/fda.usc/reference/inprod.fdata.md),
[`summary.fregre.fd()`](https://moviedo5.github.io/fda.usc/reference/summary.fregre.fd.md)
and
[`predict.fregre.fd()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.fd.md).

## fda.usc 0.9.4

Release 0.9.4 added 3 script files: Outliers_fdata.R,
flm_beta_estimation_brownian_data.R and Classif_phoneme.R. It has
introduced the functions
[`fregre.glm()`](https://moviedo5.github.io/fda.usc/reference/fregre.glm.md)
and
[`predict.fregre.glm()`](https://moviedo5.github.io/fda.usc/reference/predict.fregre.lm.md)
which allow fit and predict respectively Functional Generalized Linear
Models. It has introduced the functions create.pc.basis and
[`create.fdata.basis()`](https://moviedo5.github.io/fda.usc/reference/create.fdata.basis.md)
which allow to create basis objects for functional data of class
“fdata”.

## fda.usc 0.9

Release 0.9 introduces a new function
[`h.default()`](https://moviedo5.github.io/fda.usc/reference/h.default.md)
that simplifies the calculation of the bandwidth parameter “h” in the
functions:
[`fregre.np()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.md),
[`fregre.np.cv()`](https://moviedo5.github.io/fda.usc/reference/fregre.np.cv.md)
and
[`fregre.plm()`](https://moviedo5.github.io/fda.usc/reference/fregre.plm.md).\
In most of the functions has added a stop control when the dataset has
missing data (NA’s). It adds the attribute “call” to the distance matrix
calculated in
[`metric.lp()`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md),
[`semimetric.basis()`](https://moviedo5.github.io/fda.usc/reference/semimetric.basis.md)
and
[`semimetric.NPFDA()`](https://moviedo5.github.io/fda.usc/reference/semimetric.NPFDA.md)
functions.
