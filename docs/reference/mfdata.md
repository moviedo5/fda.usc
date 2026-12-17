# mfdata class definition and utilities

mfdata is a list with fdata type of object:

- `...` fdata objects of class `fdata` with n rows.

## Usage

``` r
mfdata(...)

# S3 method for class 'mfdata'
names(x)

# S3 method for class 'mfdata'
subset(x, subset, ...)
```

## Arguments

- ...:

  Further arguments passed to methods.

- x:

  object of class `mfdata`

- subset:

  subset

## Examples

``` r
data(tecator)
ab0 <- tecator$absorp.fdata
ab1 <- fdata.deriv(ab0)
ab2 <- fdata.deriv(ab0,nderiv=2)
mdat <- mfdata(ab0, ab1, ab2)
is.ldata(mdat)
#> [1] FALSE
class(mdat)
#> [1] "mfdata" "list"  
plot(mdat[[1]])

plot(mdat[[2]]) 

plot(mdat, var.name="Fat")
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
#> Warning: "var.name" is not a graphical parameter
```
