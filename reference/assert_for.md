# Allow for type checking of either single objects, or a list of objects whether they are of a certain type. If x is a list, every item is checked to be that certain type.

Allow for type checking of either single objects, or a list of objects
whether they are of a certain type. If x is a list, every item is
checked to be that certain type.

## Usage

``` r
assert_for(x, type)
```

## Arguments

- x:

  (any) object to check the type of. If `x` is a vector or list, will
  check every element inside to compare against `type`.

- type:

  (character) Either a single type, or a vector of types that x can be.
