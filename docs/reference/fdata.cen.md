# Functional data centred (subtract the mean of each discretization point)

The function fdata.cen centres the curves by subtracting the functional
mean.

## Usage

``` r
fdata.cen(fdataobj, meanX = func.mean(fdataobj))
```

## Arguments

- fdataobj:

  [`fdata`](https://moviedo5.github.io/fda.usc/reference/fdata.md) class
  object.

- meanX:

  The functional mean subtracted in the `fdatobj`.

## Value

Return:\
two `fdata` class objects with:

- Xcen:

  The centered fdata.

- meanX:

  Functional mean substracted.

## See also

See Also as
[`fdata`](https://moviedo5.github.io/fda.usc/reference/fdata.md)

## Author

Manuel Febrero-Bande, Manuel Oviedo de la Fuente <manuel.oviedo@udc.es>

## Examples

``` r
if (FALSE) { # \dontrun{
data(phoneme)
mlearn<-phoneme[["learn"]][13:15,]
fdata.c=fdata.cen(mlearn)$Xcen
par(mfrow=c(1,2))
plot(mlearn,type="l")
plot(fdata.c,type="l")
} # }
```
