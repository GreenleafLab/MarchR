# Import 10x fragment files as datasets

Writes each 10x Genomics fragment file (`fragments.tsv.gz`) to BPCells'
on-disk format inside the project and adds it as its own dataset: the
same `open_fragments_10x()`, `write_fragments_dir()` and
[`add_fragments()`](https://greenleaflab.github.io/MarchR/reference/add_fragments.md)
steps as the tutorials, for many files at once.

## Usage

``` r
import_fragments_10x(
  proj,
  files,
  frags_name = "ATAC",
  cells = NULL,
  threads = get_threads()
)
```

## Arguments

- proj:

  (MarchRProject) Project to add the datasets to.

- files:

  (character) Fragment files, named by the dataset each one becomes.

- frags_name:

  (character) Name of the fragment assay in each dataset. Default
  `"ATAC"`.

- cells:

  (list; optional) Cell barcodes to keep, one character vector per
  dataset, named like `files`. Datasets it leaves out keep all their
  cells.

- threads:

  (integer) Number of threads to fork file imports. Default
  [`get_threads()`](https://greenleaflab.github.io/MarchR/reference/get_threads.md).
  Each worker needs about 2 GB of memory, so memory grows with
  `threads`; set `threads = 1` to run serially and save memory.

## Value

The project with one new dataset per file.

## Details

Each file is written to
`<proj$dir>/datasets/<dataset>/fragments/<frags_name>`, replacing
anything already there. Cell names get the usual `dataset#` prefix when
added.

## See also

[`add_fragments()`](https://greenleaflab.github.io/MarchR/reference/add_fragments.md),
[`qc_fragments()`](https://greenleaflab.github.io/MarchR/reference/qc_fragments.md)
