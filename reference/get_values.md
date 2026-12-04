# Retrieve one assay's matrix from a project or dataset.

Retrieve one assay's matrix from a project or dataset.

## Arguments

- proj:

  (MarchRProject or MarchRDataset) The project or dataset to retrieve
  values from. Each dataset must hold a single assay.

- ...:

  Additional arguments passed to specific methods.

## Value

(IterableMatrix) The dataset's matrix or, for a project, the datasets'
matrices for that assay
