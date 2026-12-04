# Load a MarchRProject saved by save_project()

Load a MarchRProject saved by save_project()

## Usage

``` r
load_project(path)
```

## Arguments

- path:

  (character) A project directory previously written by
  [`save_project`](https://greenleaflab.github.io/MarchR/reference/save_project.md).

## Value

The reconstructed `MarchRProject` with lazy, disk-backed matrices and
fragments re-opened from where they were saved. A project saved with
`copy = FALSE` gets back the working `dir` it had when saved, if that
directory still exists; otherwise `dir` is `path`.
