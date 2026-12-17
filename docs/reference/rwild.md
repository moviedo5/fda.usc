# Wild bootstrap residuals

The wild bootstrap residuals are computed as \\residuals\*V\\, where
\\V\\ is a sampling from a random variable (see details section).

## Usage

``` r
rwild(residuals, type = "golden")
```

## Arguments

- residuals:

  residuals

- type:

  Type of distribution of V.

## Value

The wild bootstrap residuals computed using a sample of the random
variable \\V\\.

## Details

For the construction of wild bootstrap residuals, sampling from a random
variable \\V\\ such that \\E\[V^2\]=0\\ and \\E\[V\]=0\\ is needed. A
simple and suitable \\V\\ is obtained with a discrete variable of the
form:

- “golden”, Sampling from golden section bootstrap values suggested by
  Mammen (1993). \$\$P\Bigg\\ V=\frac{1-\sqrt{5}}{2} \Bigg\\ =
  \frac{5+\sqrt{5}}{10} \\ and \\ P\Bigg\\ V=\frac{1+\sqrt{5}}{2}
  \Bigg\\ = \frac{5-\sqrt{5}}{10},\$\$ which leads to the *golden
  section bootstrap*.

- “Rademacher”, Sampling from Rademacher distribution values
  \\\big\\-1,\\1\big\\\\ with probabilities
  \\\big\\\frac{1}{2},\\\frac{1}{2}\big\\\\, respectively.

- “normal”, Sampling from a standard normal distribution.

## References

Mammen, E. (1993). *Bootstrap and wild bootstrap for high dimensional
linear models*. Annals of Statistics 21, 255 285. Davidson, R. and E.
Flachaire (2001). *The wild bootstrap, tamed at last*. working paper
IER1000, Queens University.

## See also

[`flm.test`](https://moviedo5.github.io/fda.usc/reference/flm.test.md),
[`flm.Ftest`](https://moviedo5.github.io/fda.usc/reference/flm.Ftest.md),
[`dfv.test`](https://moviedo5.github.io/fda.usc/reference/dfv.test.md),
[`fregre.bootstrap`](https://moviedo5.github.io/fda.usc/reference/fregre.bootstrap.md)

## Author

Eduardo Garcia-Portugues, Manuel Febrero-Bande and Manuel Oviedo de la
Fuente <manuel.oviedo@udc.es>.

## Examples

``` r
n<-100
# For golden wild bootstrap variable
e.boot0=rwild(rep(1,len=n),"golden")
# Construction of wild bootstrap residuals
e=rnorm(n)
e.boot1=rwild(e,"golden")
e.boot2=rwild(e,"Rademacher")
e.boot3=rwild(e,"normal")
summary(e.boot1)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -3.61655 -0.51135 -0.01980  0.01736  0.56162  2.43977 
summary(e.boot2)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -2.34334 -0.69649 -0.08458  0.02673  0.57564  2.48898 
summary(e.boot3)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -2.89327 -0.44435 -0.02611 -0.04113  0.22368  3.56226 
             
```
