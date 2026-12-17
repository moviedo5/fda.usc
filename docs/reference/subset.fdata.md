# Subsetting

Return subsets of `fdata` which meet conditions.

## Usage

``` r
# S3 method for class 'fdata'
subset(x, subset, select, drop = TRUE, ...)
```

## Arguments

- x:

  object to be subsetted (`fdata` class).

- subset:

  logical expression indicating elements or rows to keep.

- select:

  logical expression indicating points or columns to keep.

- drop:

  passed on to `[` indexing operator.

- ...:

  Further arguments passed to or from other methods.

## Value

An object similar to `x` contain just the selected elements.

## See also

See [`subset`](https://rdrr.io/r/base/subset.html) and
[`fdata`](https://moviedo5.github.io/fda.usc/reference/fdata.md).
