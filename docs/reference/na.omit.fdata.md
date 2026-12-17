# A wrapper for the na.omit and na.fail function for fdata object

`na.fail` returns the object if it does not contain any missing values,
and signals an error otherwise. `na.omit` returns the object with
incomplete cases removed. If `na.omit.fdata` removes cases, the row
numbers of the cases form the `"na.action"` attribute of the result, of
class `"omit"`, see generic function
[`na.omit`](https://rdrr.io/r/stats/na.fail.html).

## Usage

``` r
# S3 method for class 'fdata'
na.omit(object, ...)

# S3 method for class 'fdata'
na.fail(object, ...)
```

## Arguments

- object:

  an `fdata` object.

- ...:

  further potential arguments passed to methods.

## Value

The value returned from `omit` is a `fdata` object with incomplete cases
removed.

## Author

Manuel Febrero Bande and Manuel Oviedo

## Examples

``` r
if (FALSE) { # \dontrun{
fdataobj<-fdata(MontrealTemp)
fdataobj$data[3,3]<-NA
fdataobj$data[10,]<-NA
fdastaobj2<-na.omit(fdataobj)
} # } 
```
