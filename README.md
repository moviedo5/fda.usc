
<!-- README.md is generated from README.Rmd. Please edit that file -->


# fda.usc: Functional Data Analysis and Utilities for Statistical Computing 

<!-- ![](inst/figures/fda.usc.png)
pkgdown::build_site()
-->

[![CRAN\_Status\_Badge](https://www.r-pkg.org/badges/version/fda.usc)](https://cran.r-project.org/package=fda.usc)
[![Licence](https://img.shields.io/badge/licence-GPL--2-blue.svg)](https://www.gnu.org/licenses/gpl-2.0.en.html)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/fda.usc)](https://cran.r-project.org/package=fda.usc)

## Package overview

**fda.usc** package carries out exploratory and descriptive analysis of
functional data exploring its most important features such as depth
measurements or functional outliers detection, among others. It also
helps to explain and model the relationship between a dependent variable
and independent (regression models) and make predictions. Methods for
supervised or unsupervised classification of a set of functional data
regarding a feature of the data are also included. It can perform
functional ANOVA, hypothesis testing, functional response models and
many others.

## Installation

You can install the current fda.usc version from CRAN with:

``` r
install.packages("fda.usc")
```

or the latest patched version from Github with:

``` r
library(devtools)
devtools::install_github("moviedo5/fda.usc")
```

## Issues & Feature Requests

For issues, bugs, feature requests etc. please use the [Github
Issues](https://github.com/moviedo5/fda.usc/issues). Input is always
welcome.

<!--
## Documentation

A hands on introduction to  can be found in the reference
[vignette](https://www.jstatsoft.org/article/view/v051i04/).

Details on specific functions are in the [reference
manual](docs/fda.usc-manual.pdf). para evitar subirlo a mano, ahora con el pagedown ya no hace falta el PDF

Cheatsheet [fda.usc reference
card](https://zenodo.org/record/3386752/files/RefCard_fda.usc_v1.pdf?download=1).
-->

## Documentation

A hands-on introduction to fda.usc can be found in the
[JSS paper](https://www.jstatsoft.org/article/view/v051i04/) (Febrero-Bande and Oviedo de la Fuente, 2012).

Details on specific functions are in the
[reference manual](https://cran.r-project.org/web/packages/fda.usc/fda.usc.pdf)
and on the [package website](https://moviedo5.github.io/fda.usc/reference/).

Cheatsheet: [fda.usc reference card](https://zenodo.org/record/3386752/files/RefCard_fda.usc_v1.pdf?download=1)
(2019; some functions have been renamed since then, e.g. `min.basis()` is now `optim.basis()`
and `anova.onefactor()` is now `fanova.onefactor()`).

## References

Febrero-Bande, M. and Oviedo de la Fuente, M. (2012). Statistical
Computing in Functional Data Analysis: The R Package fda.usc. *Journal
of Statistical Software*, 51(4):1-28.
<https://dx.doi.org/10.18637/jss.v051.i04>

<!-- 
<https://www.jstatsoft.org/v51/i04/>
library(roxygen2)
# setwd("D:/Users/moviedo/github/fda.usc/")
getwd()
pkgbuild::compile_dll()
roxygenize()
devtools::document() 

tools::checkRd("man/classif.ML.Rd")

library(devtools)
devtools::build()
devtools::check(manual = TRUE) 
devtools::install()
devtools::build_win()

devtools::install_github("moviedo5/fda.usc",auth_user="moviedo5")

# devtools::install_github("moviedo5/fda.usc",auth_user="moviedo5")

R CMD build fda.usc
R CMD check fda.usc_2.2.0.tar.gz --as-cran
R CMD INSTALL fda.usc_2.2.0.tar.gz --build
R-wind-builder fda.usc_2.2.0.tar.gz --as-cran

library(pkgdown)
# usethis::use_pkgdown()
# Build website:
#pkgdown::build_site()
build_site(new_process = TRUE)

-->


