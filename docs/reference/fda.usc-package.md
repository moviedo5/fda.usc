# Functional Data Analysis and Utilities for Statistical Computing (fda.usc)

This devel version carries out exploratory and descriptive analysis of
functional data exploring its most important features: such as depth
measurements or functional outliers detection, among others.\
It also helps to explain and model the relationship between a dependent
variable and independent (regression models) and make predictions.
Methods for supervised or unsupervised classification of a set of
functional data regarding a feature of the data are also included.
Finally, it can perform analysis of variance model (ANOVA) for
functional data.

## Details

Sections of fda.usc-package:\

|     |                                              |
|-----|----------------------------------------------|
|     | A.- Functional Data Representation           |
|     | B.- Functional Outlier Detection             |
|     | C.- Functional Regression Model              |
|     | D.- Functional Supervised Classification     |
|     | E.- Functional Non-Supervised Classification |
|     | F.- Functional ANOVA                         |
|     | G.- Auxiliary functions                      |

A.- Functional Data Representation\
The functions included in this section allow to define, transform,
manipulate and represent a functional dataset in many ways including
derivatives, non-parametric kernel methods or basis representation.\

|  |  |
|----|----|
|  | [`fdata`](https://moviedo5.github.io/fda.usc/reference/fdata.md) |
|  | [`plot.fdata`](https://moviedo5.github.io/fda.usc/reference/plot.fdata.md) |
|  | [`fdata.deriv`](https://moviedo5.github.io/fda.usc/reference/fdata.deriv.md) |
|  | [`CV.S`](https://moviedo5.github.io/fda.usc/reference/CV.S.md) |
|  | [`GCV.S`](https://moviedo5.github.io/fda.usc/reference/GCV.S.md) |
|  | [`optim.np`](https://moviedo5.github.io/fda.usc/reference/optim.np.md) |
|  | [`optim.basis`](https://moviedo5.github.io/fda.usc/reference/optim.basis.md) |
|  | [`S.NW`](https://moviedo5.github.io/fda.usc/reference/S.np.md) |
|  | [`S.LLR`](https://moviedo5.github.io/fda.usc/reference/S.np.md) |
|  | [`S.basis`](https://moviedo5.github.io/fda.usc/reference/S.basis.md) |
|  | [`Var.e`](https://moviedo5.github.io/fda.usc/reference/Var.y.md) |
|  | [`Var.y`](https://moviedo5.github.io/fda.usc/reference/Var.y.md) |

B.- Functional Depth and Functional Outlier Detection\

The functional data depth calculated by the different depth functions
implemented that could be use as a measure of centrality or
outlyingness.\
\
B.1-Depth methods
[`Depth`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md):\

|  |  |
|----|----|
|  | [`depth.FM`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md) |
|  | [`depth.mode`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md) |
|  | [`depth.RP`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md) |
|  | [`depth.RT`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md) |
|  | [`depth.RPD`](https://moviedo5.github.io/fda.usc/reference/depth.fdata.md) |
|  | [`Descriptive`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md) |

B.2-Functional Outliers detection methods:\

|  |  |
|----|----|
|  | [`outliers.depth.trim`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md) |
|  | [`outliers.depth.pond`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md) |
|  | [`outliers.thres.lrt`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md) |
|  | [`outliers.lrt`](https://moviedo5.github.io/fda.usc/reference/Outliers.fdata.md) |

C.- Functional Regression Models\

C.1. Functional explanatory covariate and scalar response\
The functions included in this section allow the estimation of different
functional regression models with a scalar response and a single
functional explicative covariate.\

|  |  |
|----|----|
|  | [`fregre.pc`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.md) |
|  | [`fregre.pc.cv`](https://moviedo5.github.io/fda.usc/reference/fregre.pc.cv.md) |
|  | [`fregre.pls`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.md) |
|  | [`fregre.pls.cv`](https://moviedo5.github.io/fda.usc/reference/fregre.pls.cv.md) |
|  | [`fregre.basis`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.md) |
|  | [`fregre.basis.cv`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.cv.md) |
|  | [`fregre.np`](https://moviedo5.github.io/fda.usc/reference/fregre.np.md) |
|  | [`fregre.np.cv`](https://moviedo5.github.io/fda.usc/reference/fregre.np.cv.md) |

C.2. Test for the functional linear model (FLM) with scalar response.\

|  |  |
|----|----|
|  | [`flm.Ftest`](https://moviedo5.github.io/fda.usc/reference/flm.Ftest.md), F-test for the FLM with scalar response |
|  | [`flm.test`](https://moviedo5.github.io/fda.usc/reference/flm.test.md), Goodness-of-fit test for the FLM with scalar response |
|  | [`PCvM.statistic`](https://moviedo5.github.io/fda.usc/reference/PCvM.statistic.md), PCvM statistic for the FLM with scalar response |

C.3. Functional and non functional explanatory covariates.\
The functions in this section extends those regression models in
previous section in several ways.

|  |  |
|----|----|
|  | [`fregre.plm`](https://moviedo5.github.io/fda.usc/reference/fregre.plm.md): Semifunctional Partial Linear Regression (an extension of [`lm`](https://rdrr.io/r/stats/lm.html) model) |
|  | [`fregre.lm`](https://moviedo5.github.io/fda.usc/reference/fregre.lm.md): Functional Linear Regression (an extension of [`lm`](https://rdrr.io/r/stats/lm.html) model) |
|  | [`fregre.glm`](https://moviedo5.github.io/fda.usc/reference/fregre.glm.md): Functional Generalized Linear Regression (an extension of [`glm`](https://rdrr.io/r/stats/glm.html) model) |
|  | [`fregre.gsam`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.md): Functional Generalized Spectral Additive Regression (an extension of [gam](https://rdrr.io/pkg/mgcv/man/gam.html) model) |
|  | [`fregre.gkam`](https://moviedo5.github.io/fda.usc/reference/fregre.gkam.md): Functional Generalized Kernel Additive Regression (an extension of [`fregre.np`](https://moviedo5.github.io/fda.usc/reference/fregre.np.md) model) |

C.4. Functional response model
([`fregre.basis.fr`](https://moviedo5.github.io/fda.usc/reference/fregre.basis.fr.md))
allows the estimation of functional regression models with a functional
response and a single functional explicative covariate.\

C.5.
[`fregre.gls`](https://moviedo5.github.io/fda.usc/reference/fregre.gls.md)
fits functional linear model using generalized least squares.
[`fregre.igls`](https://moviedo5.github.io/fda.usc/reference/fregre.igls.md)
fits iteratively a functional linear model using generalized least
squares.\

C.6.
[`fregre.gsam.vs`](https://moviedo5.github.io/fda.usc/reference/fregre.gsam.vs.md),
Variable Selection using Functional Additive Models\

D.- Functional Supervised Classification\
This section allows the estimation of the groups in a training set of
functional data `fdata` class by different nonparametric methods of
supervised classification. Once these classifiers have been trained,
they can be used to predict on new functional data.\
\
Package allows the estimation of the groups in a training set of
functional data by different methods of supervised classification.\
\

D.1 Univariate predictor (x,y arguments, fdata class)

|  |  |
|----|----|
|  | [`classif.knn`](https://moviedo5.github.io/fda.usc/reference/classif.np.md) |
|  | [`classif.kernel`](https://moviedo5.github.io/fda.usc/reference/classif.np.md) |

D.2 Multiple predictors (formula,data arguments, ldata class)

|  |  |
|----|----|
|  | [`classif.glm`](https://moviedo5.github.io/fda.usc/reference/classif.glm.md) |
|  | [`classif.gsam`](https://moviedo5.github.io/fda.usc/reference/classif.gsam.md) |
|  | [`classif.gkam`](https://moviedo5.github.io/fda.usc/reference/classif.gkam.md) |

D.3 Depth classifiers (fdata or ldata class)

|  |  |
|----|----|
|  | [`classif.DD`](https://moviedo5.github.io/fda.usc/reference/classif.DD.md) |
|  | [`classif.depth`](https://moviedo5.github.io/fda.usc/reference/classif.depth.md) |

D.4 Functional Classification usign k-fold CV

|  |  |
|----|----|
|  | [`classif.kfold`](https://moviedo5.github.io/fda.usc/reference/classif.kfold.md) |

E.- Functional Non-Supervised Classification\
This section allows the estimation of the groups in a functional data
set `fdata` class by kmeans method.\

|  |  |
|----|----|
|  | [`kmeans.fd`](https://moviedo5.github.io/fda.usc/reference/kmeans.fd.md) |

F.- Functional ANOVA\

|  |  |
|----|----|
|  | [`fanova.onefactor`](https://moviedo5.github.io/fda.usc/reference/fanova.onefactor.md) |
|  | [`fanova.RPm`](https://moviedo5.github.io/fda.usc/reference/fanova.RPm.md) |
|  | [`fanova.hetero`](https://moviedo5.github.io/fda.usc/reference/fanova.hetero.md) |

G.- Utilities and auxiliary functions:\

|  |  |
|----|----|
|  | [`fdata.bootstrap`](https://moviedo5.github.io/fda.usc/reference/fdata.bootstrap.md) |
|  | [`fdata2fd`](https://moviedo5.github.io/fda.usc/reference/fdata2fd.md) |
|  | [`fdata2pc`](https://moviedo5.github.io/fda.usc/reference/fdata2pc.md) |
|  | [`fdata2pls`](https://moviedo5.github.io/fda.usc/reference/fdata2pls.md) |
|  | [`summary.fdata.comp`](https://moviedo5.github.io/fda.usc/reference/summary.fdata.comp.md) |
|  | [`cond.F`](https://moviedo5.github.io/fda.usc/reference/cond.F.md) |
|  | [`cond.quantile`](https://moviedo5.github.io/fda.usc/reference/cond.quantile.md) |
|  | [`cond.mode`](https://moviedo5.github.io/fda.usc/reference/cond.mode.md) |
|  | [`FDR`](https://moviedo5.github.io/fda.usc/reference/FDR.md) |
|  | [`Kernel`](https://moviedo5.github.io/fda.usc/reference/Kernel.md) |
|  | [`Kernel.asymmetric`](https://moviedo5.github.io/fda.usc/reference/Kernel.asymmetric.md) |
|  | [`Kernel.integrate`](https://moviedo5.github.io/fda.usc/reference/Kernel.integrate.md) |
|  | [`metric.lp`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md) |
|  | [`metric.kl`](https://moviedo5.github.io/fda.usc/reference/metric.kl.md) |
|  | [`metric.DTW`](https://moviedo5.github.io/fda.usc/reference/metric.DTW.md) |
|  | [`metric.hausdorff`](https://moviedo5.github.io/fda.usc/reference/metric.hausdorff.md) |
|  | [`metric.dist`](https://moviedo5.github.io/fda.usc/reference/metric.dist.md) |
|  | [`semimetric.NPFDA`](https://moviedo5.github.io/fda.usc/reference/semimetric.NPFDA.md) |
|  | [`semimetric.basis`](https://moviedo5.github.io/fda.usc/reference/semimetric.basis.md) |

|           |            |
|-----------|------------|
| Package:  | fda.usc    |
| Type:     | Package    |
| Version:  | 2.0.3      |
| Date:     | 2021-06-03 |
| License:  | GPL-2      |
| LazyLoad: | yes        |

## References

Febrero-Bande, M., Oviedo de la Fuente, M. (2012). *Statistical
Computing in Functional Data Analysis: The R Package fda.usc.* Journal
of Statistical Software, 51(4), 1-28.
[doi:10.18637/jss.v051.i04](https://doi.org/10.18637/jss.v051.i04)

## Author

*Authors:* Manuel Febrero Bande <manuel.febrero@usc.es> and Manuel
Oviedo de la Fuente <manuel.oviedo@udc.es>

*Contributors:* Pedro Galeano, Alicia Nieto-Reyes, Eduardo
Garcia-Portugues <eduardo.garcia@usc.es> and STAPH group
<https://www.math.univ-toulouse.fr/~ferraty/>

*Maintainer:* Manuel Oviedo de la Fuente <manuel.oviedo@udc.es>
