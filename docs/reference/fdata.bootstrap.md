# Bootstrap samples of a functional statistic

Provides bootstrap samples for functional data.

## Usage

``` r
fdata.bootstrap(
  fdataobj,
  statistic = func.mean,
  alpha = 0.05,
  nb = 200,
  smo = 0,
  draw = FALSE,
  draw.control = NULL,
  ...,
  par.metric = list()
)
```

## Arguments

- fdataobj:

  `fdata` class object.

- statistic:

  Sample statistic. It must be a function that returns an object of
  class `fdata`. By default, it uses sample mean
  [`func.mean`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md).
  See
  [`Descriptive`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)
  for other statistics.

- alpha:

  Significance value.

- nb:

  Number of bootstrap resamples.

- smo:

  The smoothing parameter for the bootstrap samples as a proportion of
  the sample variance matrix.

- draw:

  If `TRUE`, plot the bootstrap samples and the statistic.

- draw.control:

  List specifying the `col`, `lty` and `lwd` for objects: `fdataobj`,
  `statistic` and the bootstrap curves inside the confidence ball
  (`IN`).

- ...:

  Further arguments passed to `statistic` (not to the metric, see
  `par.metric`).

- par.metric:

  List of arguments for the metric used to compute the distances between
  the bootstrap replicates and the statistic. The component `metric`
  sets the metric function (by default
  [`metric.lp`](https://moviedo5.github.io/fda.usc/reference/metric.lp.md))
  and the remaining components are passed to it, e.g.
  `par.metric = list(lp = 1)` or
  `par.metric = list(metric = semimetric.deriv, nderiv = 1)`.

## Value

- `statistic`: `fdata` class object with the statistic computed on the
  original sample.

- `dband`: Radius of the confidence ball, given by the ordered distance
  at position `max(1, floor((1 - alpha) * nb))`.

- `rep.dist`: Distance from every replicate.

- `resample`: `fdata` class object with the bootstrap resamples.

- `fdataobj`: `fdata` class object.

## Details

The `fdata.bootstrap` computes a confidence ball using bootstrap in the
following way:

- Let \\X_1(t),\ldots,X_n(t)\\ be the original data and
  \\T=T(X_1(t),\ldots,X_n(t))\\ be the sample statistic.

- Calculate the `nb` bootstrap resamples
  \\\left\\X\_{1}^{\*}(t),\cdots,X_n^\*(t)\right\\\\, using the
  following scheme: \\X_i^\*(t)=X\_{I_i}(t)+Z_i(t)\\, where the indices
  are sampled uniformly with replacement and each \\Z_i(t)\\ is
  independent and normally distributed with mean 0 and covariance matrix
  \\\gamma\Sigma_x\\, where \\\Sigma_x\\ is the covariance matrix of
  \\\left\\X_1(t),\ldots,X_n(t)\right\\\\ and \\\gamma\\ is the
  smoothing parameter.

- Let \\T^{\*j}=T(X^{\*j}\_1(t),...,X^{\*j}\_n(t))\\ be the estimate
  using the \\j\\ resample.

- Compute \\d(T,T^{\*j})\\, \\j=1,\ldots,nb\\. Define the bootstrap
  confidence ball of level \\1-\alpha\\ as \\CB(\alpha)=X\in E\\ such
  that \\d(T,X)\leq d\_{\alpha}\\ being \\d\_{\alpha}\\ the quantile
  \\(1-\alpha)\\ of the distances between the bootstrap resamples and
  the sample estimate.

The `fdata.bootstrap` function allows us to define a statistic
calculated on the `nb` resamples, control the degree of smoothing by
`smo` argument and represent the confidence ball with level \\1-\alpha\\
as those resamples that fulfill the condition of belonging to
\\CB(\alpha)\\. The `statistic` used by default is the mean
([`func.mean`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md))
but also other depth-based functions can be used (see
[`help(Descriptive)`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)).

The resamples are computed with `foreach`, in parallel if a backend is
registered (see
[`ops.fda.usc`](https://moviedo5.github.io/fda.usc/reference/ops.fda.usc.md)).
The resample indices and the smoothing noise are drawn in the main
process, in the same order as in previous versions, so
[`set.seed()`](https://rdrr.io/r/base/Random.html) gives the same
resamples as before, also in parallel. If `statistic` uses random
numbers (e.g. random projection depths), the parallel results depend on
the backend.

## References

Cuevas A., Febrero-Bande, M. and Fraiman, R. (2007). *Robust estimation
and classification for functional data via projection-based depth
notions.* Computational Statistics 22, 3: 481-496.

Cuevas A., Febrero-Bande, M., Fraiman R. 2006. *On the use of bootstrap
for estimating functions with functional data.* Computational Statistics
and Data Analysis 51: 1063-1074.

Febrero-Bande, M., Oviedo de la Fuente, M. (2012). *Statistical
Computing in Functional Data Analysis: The R Package fda.usc.* Journal
of Statistical Software, 51(4), 1-28.
<https://www.jstatsoft.org/v51/i04/>

## See also

See Also as
[`Descriptive`](https://moviedo5.github.io/fda.usc/reference/Descriptive.md)

## Author

Manuel Febrero-Bande, Manuel Oviedo de la Fuente <manuel.oviedo@udc.es>

## Examples

``` r
# \donttest{
data(tecator)
absorp <- tecator$absorp.fdata
# Bootstrap for Trimmed Mean with Fraiman-Muniz depth
out.boot <- fdata.bootstrap(absorp, statistic = func.trim.FM, nb = 50,
                            draw = TRUE)

names(out.boot)
#> [1] "statistic" "dband"     "rep.dist"  "resample"  "fdataobj" 
# Bootstrap for Median with modal depth
control <- list("col" = c("grey", "blue", "cyan"), "lty" = c(2, 1, 1),
                "lwd" = c(1, 3, 1))
out.boot <- fdata.bootstrap(absorp, statistic = func.med.mode, nb = 50,
                            draw = TRUE, draw.control = control)

# Bootstrap for Trimmed Mean with distances based on the second derivative
out.boot <- fdata.bootstrap(absorp, statistic = func.trim.FM, nb = 50,
                            draw = TRUE,
                            par.metric = list(metric = semimetric.deriv,
                                              nderiv = 2))

# }
```
