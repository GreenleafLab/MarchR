# Get the default number of threads for MarchR functions

Get the default number of threads for MarchR functions

## Usage

``` r
get_threads()
```

## Value

(integer) The session-global thread count, or 1 if unset.

## Details

Reads the `MarchR.threads` option set by
[`set_threads()`](https://greenleaflab.github.io/MarchR/reference/set_threads.md).
Returns `1L` when unset.
