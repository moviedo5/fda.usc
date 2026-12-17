# PCvM statistic for the Functional Linear Model with scalar response

Projected Cramer-von Mises statistic (PCvM) for the Functional Linear
Model with scalar response (FLM): \\Y=\big\<X,\beta\big\>+\varepsilon\\.

## Usage

``` r
Adot(X, inpr)

PCvM.statistic(X, residuals, p, Adot.vec)
```

## Arguments

- X:

  Functional covariate for the FLM. The object must be either in the
  class [`fdata`](https://moviedo5.github.io/fda.usc/reference/fdata.md)
  or in the class [fd](https://rdrr.io/pkg/fda/man/fd.html). It is used
  to compute the matrix of inner products.

- inpr:

  Matrix of inner products of `X`. Computed if not given.

- residuals:

  Residuals of the estimated FLM.

- p:

  Number of elements of the functional basis where the functional
  covariate is represented.

- Adot.vec:

  Output from the `Adot` function (see Details). Computed if not given.

## Value

For `PCvM.statistic`, the value of the statistic. For `Adot`, a suitable
output to be used in the argument `Adot.vec`.

## Details

In order to optimize the computation of the statistic, the critical
parts of these two functions are coded in FORTRAN. The hardest part
corresponds to the function `Adot`, which involves the computation of a
symmetric matrix of dimension \\n\times n\\ where each entry is a sum of
\\n\\ elements. As this matrix is symmetric, the order of the method can
be reduced from \\O(n^3)\\ to \\O\big(\frac{n^3-n^2}{2}\big)\\. The
memory requirement can also be reduced to
\\O\big(\frac{n^2-n+2}{2}\big)\\. The value of `Adot` is a vector of
length \\\frac{n^2-n+2}{2}\\ where the first element is the common
diagonal element and the rest are the lower triangle entries of the
matrix, sorted by rows (see Examples).

## Note

No NA's are allowed in the functional covariate.

## References

Escanciano, J. C. (2006). A consistent diagnostic test for regression
models using projections. Econometric Theory, 22, 1030-1051.
[doi:10.1017/S0266466606060506](https://doi.org/10.1017/S0266466606060506)

Garcia-Portugues, E., Gonzalez-Manteiga, W. and Febrero-Bande, M.
(2014). A goodness–of–fit test for the functional linear model with
scalar response. Journal of Computational and Graphical Statistics,
23(3), 761-778.
[doi:10.1080/10618600.2013.812519](https://doi.org/10.1080/10618600.2013.812519)

## See also

[`flm.test`](https://moviedo5.github.io/fda.usc/reference/flm.test.md)

## Author

Eduardo Garcia-Portugues. Please, report bugs and suggestions to
<eduardo.garcia.portugues@uc3m.es>

## Examples

``` r
# Functional process
X=rproc2fdata(n=10,t=seq(0,1,l=101))
# Adot
Adot.vec=Adot(X)

# Obtain the entire matrix Adot
Ad=diag(rep(Adot.vec[1],dim(X$data)[1]))
Ad[upper.tri(Ad,diag=FALSE)]=Adot.vec[-1]
Ad=t(Ad)
Ad=Ad+t(Ad)-diag(diag(Ad))
Ad
#>           [,1]     [,2]     [,3]     [,4]     [,5]     [,6]     [,7]     [,8]
#>  [1,] 34.55752 23.13075 22.60832 23.00373 23.08801 23.06044 22.79767 23.04894
#>  [2,] 23.13075 34.55752 23.42969 22.12174 22.74283 23.14956 22.20590 24.12889
#>  [3,] 22.60832 23.42969 34.55752 22.83807 22.38605 23.42462 22.24459 24.43955
#>  [4,] 23.00373 22.12174 22.83807 34.55752 22.80161 23.15034 22.25423 23.92349
#>  [5,] 23.08801 22.74283 22.38605 22.80161 34.55752 22.91767 22.36798 23.52254
#>  [6,] 23.06044 23.14956 23.42462 23.15034 22.91767 34.55752 22.45057 24.07053
#>  [7,] 22.79767 22.20590 22.24459 22.25423 22.36798 22.45057 34.55752 23.76067
#>  [8,] 23.04894 24.12889 24.43955 23.92349 23.52254 24.07053 23.76067 34.55752
#>  [9,] 24.00666 22.94440 22.72429 22.55756 23.34983 22.12715 23.68296 23.04248
#> [10,] 22.73951 22.49547 23.34584 22.57577 23.75771 23.20922 22.63269 23.92351
#>           [,9]    [,10]
#>  [1,] 24.00666 22.73951
#>  [2,] 22.94440 22.49547
#>  [3,] 22.72429 23.34584
#>  [4,] 22.55756 22.57577
#>  [5,] 23.34983 23.75771
#>  [6,] 22.12715 23.20922
#>  [7,] 23.68296 22.63269
#>  [8,] 23.04248 23.92351
#>  [9,] 34.55752 22.54161
#> [10,] 22.54161 34.55752
# Statistic
PCvM.statistic(X,residuals=rnorm(10),p=5)
#> [1] 30.14991
```
