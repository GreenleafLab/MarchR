# Perform latent semantic indexing (LSI) on a matrix.

Given a `(features x cells)` counts matrix, perform LSI, which
sequentially executes TF-IDF normalization and SVD to create a
latent-space representation of shape `(cells, retained dimensions)`.
Returns both the fitted-cell embeddings and a reusable `DimReduction`
object for projecting new matrices with the same features.

## Usage

``` r
# Default S3 method
LSI(
  x,
  n_dimensions = 50L,
  corr_cutoff = 1,
  scale_factor = 10000,
  lsi_method = 2,
  binarize = FALSE,
  depth = NULL,
  outlier_quantiles = c(0.02, 0.98),
  drop_zero_cells = TRUE,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE)
)

# S3 method for class 'MarchRProject'
LSI(
  x,
  assay_name = character(0),
  dataset_names = character(0),
  output_assay_name = "LSI",
  dim_reduction_name = "LSI",
  n_dimensions = 50L,
  corr_cutoff = 1,
  scale_factor = 10000,
  lsi_method = 2,
  depth = NULL,
  outlier_quantiles = c(0.02, 0.98),
  drop_zero_cells = TRUE,
  overwrite = FALSE,
  threads = get_threads(),
  verbose = getOption("MarchR.verbose", FALSE)
)

# S3 method for class 'LSI'
project(x, mat, threads = NULL, drop_zero_cells = TRUE, ...)
```

## Arguments

- x:

  (IterableMatrix;
  [`MarchR::MarchRDataset`](https://greenleaflab.github.io/MarchR/reference/MarchRDataset.md),
  or
  [`MarchR::MarchRProject`](https://greenleaflab.github.io/MarchR/reference/MarchRProject.md))
  Input to apply LSI to.

  If Matrix-like, counts matrix with dimensions `(features x cells)`.

  If `MarchRDataset` or `MarchRProject`, objects with a matrix assay.

- n_dimensions:

  (integer) Number of dimensions to keep during PCA.

- corr_cutoff:

  (numeric) Numeric filter for the correlation of a PC to the sequencing
  depth. If the PC has a correlation that is greater or equal to the
  corr_cutoff, it will be excluded from the final PCA matrix.

- scale_factor:

  (numeric) Scaling factor to multiply matrix by during tf-idf
  normalization.

- lsi_method:

  (integer or character) TF-IDF normalization method:

  - `1` or `"tf-logidf"`: Term frequency multiplied by log(inverse
    document frequency) - (Adapted from Cusanovich et al. 2018)

  - `2` or `"log(tf-idf)"`: Log of (term frequency x inverse document
    frequency) - Default (Stuart et al. 2019)

  - `3` or `"logtf-logidf"`: Log(term frequency) multiplied by
    log(inverse document frequency)

  - `4` or `"logtf-idf"`: Log(term frequency) multiplied by inverse
    document frequency

- binarize:

  (logical) If TRUE, binarize the input matrix before running LSI.
  Default is FALSE.

- depth:

  (numeric vector or NULL) Per-cell fragment counts for depth
  correlation filtering. The MarchRProject method extracts `nFrags` from
  fragment QC. Default NULL uses raw column sums.

- outlier_quantiles:

  (numeric vector or NULL) Quantile bounds for filtering extreme cells
  before SVD. Default `c(0.02, 0.98)`. NULL to disable.

- drop_zero_cells:

  (logical) Drop cells with 0 counts in the selected features (warns)
  before LSI; FALSE retains them with depth floored to 1. Default TRUE.

- threads:

  (integer) Threads for the SVD in `LSI()`. Default is
  [`get_threads()`](https://greenleaflab.github.io/MarchR/reference/get_threads.md).
  Other passes and
  [`project()`](https://greenleaflab.github.io/MarchR/reference/DimReduction.md)
  run single-threaded by default (optimal)

- verbose:

  (logical) Print progress messages. Default
  `getOption("MarchR.verbose", FALSE)`.

- assay_name:

  (character) Name of the assay to apply the function to. If not
  provided, defaults to the first assay in the dataset.

- dataset_names:

  (character) Names of the datasets to apply the function to. If not
  provided, defaults to all datasets in the project.

- output_assay_name:

  (character) Name of the assay to store the results in. If not
  provided, overwrites the original assay with the results.

- dim_reduction_name:

  (character) Name to store the DimReduction result. Defaults to "LSI".

- overwrite:

  (logical) If `TRUE`, overwrites existing DimReduction with the same
  name.

## Value

A list with the following items:

- `cell_embeddings`: The projected data as a matrix of shape
  `(cells, n_dimensions)`

- `dim_reduction`: An object of class `c("LSI", "DimReduction")` with
  the following attributes:

  - `fitted_params`: A named list of the parameters used for LSI,
    including the following:

    - `scale_factor`: The scale factor used for tf-idf normalization

    - `feature_means`: The means of the features used for normalization

    - `pcs_to_keep`: The PCs that were kept after filtering by
      correlation to sequencing depth

    - `feature_loadings`: SVD component with dimension
      `(n_variable_features, n_dimensions)` used to linearly transform
      input data into cell embeddings

    - `n_dimensions`: The number of dimensions in the cell embeddings

  - `feature_names`: The names of the features in the matrix

[`project()`](https://greenleaflab.github.io/MarchR/reference/DimReduction.md)
A matrix of projected data with shape `(ncol(mat), n_dimensions)`.

## Details

Compute LSI through first doing a specified tf-idf transform, z-score
normalization, then PCA.

Running on a 2600 cell dataset with 50000 peaks and 4 threads, as an
example:

- 17.1 MB memory usage, 25.1 seconds runtime

## See also

[`project()`](https://greenleaflab.github.io/MarchR/reference/DimReduction.md)
[`DimReduction()`](https://greenleaflab.github.io/MarchR/reference/DimReduction.md)
[`normalize_tfidf()`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
[`normalize_log()`](https://greenleaflab.github.io/MarchR/reference/normalize.md)
[`svds()`](https://bnprks.github.io/BPCells/reference/svds.html)

## Examples

``` r
nrows <- 50
ncols <- 1000
mat <- matrix(1:(nrows*ncols), nrow = nrows) %>% as("IterableMatrix")
rownames(mat) <- paste0("feat", seq(nrows))
colnames(mat) <- paste0("cell", seq(ncols))


######################################################################
## LSI() example
######################################################################
lsi_result <- LSI(mat, n_dimensions = 10)
lsi_result
#> $cell_embeddings
#>                [,1]          [,2]          [,3]          [,4]          [,5]
#> cell1    0.05627158 -3.169335e-02  3.753389e-05 -2.564640e-05 -2.435066e-05
#> cell2    0.05633439 -1.066073e-02  4.130363e-06 -2.827057e-06 -2.684347e-06
#> cell3    0.05633950 -6.387263e-03  1.441341e-06 -9.876165e-07 -9.376007e-07
#> cell4    0.05634091 -4.548822e-03  7.096051e-07 -4.868331e-07 -4.624578e-07
#> cell5    0.05634149 -3.525656e-03  4.136703e-07 -2.834878e-07 -2.699543e-07
#> cell6    0.05634178 -2.873875e-03  2.661707e-07 -1.828036e-07 -1.741096e-07
#> cell7    0.05634194 -2.422334e-03  1.829882e-07 -1.254433e-07 -1.194876e-07
#> cell8    0.05634204 -2.091045e-03  1.312872e-07 -9.082144e-08 -8.631866e-08
#> cell9    0.05634211 -1.837614e-03  9.747861e-08 -6.802920e-08 -6.500823e-08
#> cell10   0.05634216 -1.637480e-03  7.435122e-08 -5.147091e-08 -4.975832e-08
#> cell11   0.05634219 -1.475432e-03  5.795515e-08 -4.031039e-08 -3.887016e-08
#> cell12   0.05634222 -1.341541e-03  4.595776e-08 -3.188486e-08 -3.031403e-08
#> cell13   0.05634224 -1.229055e-03  3.669436e-08 -2.599410e-08 -2.520167e-08
#> cell14   0.05634225 -1.133222e-03  3.020118e-08 -2.110337e-08 -1.966734e-08
#> cell15   0.05634227 -1.050598e-03  2.421444e-08 -1.732560e-08 -1.617170e-08
#> cell16   0.05634228 -9.786282e-04  1.926855e-08 -1.411385e-08 -1.387369e-08
#> cell17   0.05634228 -9.153764e-04  1.621992e-08 -1.154195e-08 -1.122950e-08
#> cell18   0.05634229 -8.593500e-04  1.412689e-08 -1.013613e-08 -9.468851e-09
#> cell19   0.05634230 -8.093775e-04  1.184456e-08 -8.480002e-09 -7.875312e-09
#> cell20   0.05634230 -7.645265e-04  1.041689e-08 -7.081899e-09 -5.482375e-09
#> cell21   0.05634231 -7.240505e-04  7.640403e-09 -6.660367e-09 -5.626226e-09
#> cell22   0.05634231 -6.873380e-04  6.403037e-09 -4.530157e-09 -4.794469e-09
#> cell23   0.05634231 -6.538851e-04  5.646316e-09 -4.792825e-09 -3.568300e-09
#> cell24   0.05634231 -6.232800e-04  4.137610e-09 -3.391837e-09 -3.540608e-09
#> cell25   0.05634232 -5.951718e-04  2.747896e-09 -2.843728e-09 -2.583511e-09
#> cell26   0.05634232 -5.692665e-04  2.844563e-09 -1.552939e-09 -1.971166e-09
#> cell27   0.05634232 -5.453174e-04  2.410215e-09 -1.600089e-09 -1.487914e-09
#> cell28   0.05634232 -5.231076e-04  3.105764e-09 -1.072319e-09 -1.968926e-10
#> cell29   0.05634232 -5.024571e-04  1.735332e-09 -9.060491e-10 -1.095681e-09
#> cell30   0.05634232 -4.832062e-04  1.489652e-09 -5.286292e-10 -5.608464e-10
#> cell31   0.05634232 -4.652167e-04  1.102297e-09 -2.383007e-10 -4.543072e-10
#> cell32   0.05634233 -4.483690e-04 -2.867182e-10 -1.177987e-09 -7.518234e-10
#> cell33   0.05634233 -4.325580e-04 -9.237016e-11 -3.436491e-10 -7.320835e-11
#> cell34   0.05634233 -4.176908e-04 -1.301214e-09 -1.016016e-09 -4.692339e-10
#> cell35   0.05634233 -4.036843e-04  1.635260e-10  3.348064e-10  3.773433e-10
#> cell36   0.05634233 -3.904678e-04  2.112962e-10 -1.824401e-11 -1.954337e-10
#> cell37   0.05634233 -3.779748e-04 -3.559290e-10  5.752927e-10  8.362677e-10
#> cell38   0.05634233 -3.661474e-04 -7.413006e-10  5.233610e-10  1.027740e-09
#> cell39   0.05634233 -3.549354e-04 -1.334032e-09  5.301450e-10  3.290082e-10
#> cell40   0.05634233 -3.442894e-04 -8.923407e-10  1.030186e-09 -5.637838e-11
#> cell41   0.05634233 -3.341711e-04 -1.563990e-09  4.541377e-10  4.437927e-10
#> cell42   0.05634233 -3.245382e-04 -1.258521e-09  6.882128e-10  1.083081e-09
#> cell43   0.05634233 -3.153595e-04 -8.909411e-10  1.058328e-10  1.591677e-09
#> cell44   0.05634233 -3.066031e-04 -8.509021e-10  7.217526e-10  1.019169e-09
#> cell45   0.05634233 -2.982392e-04 -1.361537e-09 -7.855797e-10  1.652558e-09
#> cell46   0.05634233 -2.902435e-04 -1.370436e-09  5.154937e-10  1.431845e-09
#> cell47   0.05634233 -2.825920e-04 -7.136701e-10  4.682145e-10  6.497774e-10
#> cell48   0.05634233 -2.752613e-04 -1.471356e-09  8.931386e-10  3.960116e-10
#> cell49   0.05634233 -2.682338e-04 -9.264864e-10  8.973529e-10  5.194622e-11
#> cell50   0.05634233 -2.614896e-04 -1.127791e-09  6.659186e-10  9.096662e-10
#> cell51   0.05634233 -2.550132e-04 -1.446729e-09  8.532962e-10  7.008996e-10
#> cell52   0.05634233 -2.487881e-04 -1.614834e-09  1.941088e-10  1.116483e-09
#> cell53   0.05634233 -2.427997e-04 -1.113325e-09  1.778987e-09  1.117267e-09
#> cell54   0.05634233 -2.370356e-04 -1.813578e-09  1.126607e-09  1.202388e-09
#> cell55   0.05634233 -2.314822e-04 -2.632147e-09  1.301098e-09  9.715811e-10
#> cell56   0.05634233 -2.261294e-04 -2.492337e-09  9.905010e-10  1.079320e-09
#> cell57   0.05634233 -2.209666e-04 -2.796572e-09  6.077026e-10  1.520096e-09
#> cell58   0.05634233 -2.159824e-04 -1.276468e-09  1.164265e-09  1.541042e-09
#> cell59   0.05634233 -2.111691e-04 -1.466869e-09  3.388977e-10  9.666503e-10
#> cell60   0.05634233 -2.065175e-04 -1.822520e-09  1.393677e-09  9.353462e-10
#> cell61   0.05634233 -2.020195e-04 -1.816709e-09  2.125037e-09  2.794137e-10
#> cell62   0.05634233 -1.976682e-04 -1.853300e-09  1.099973e-09  3.676506e-10
#> cell63   0.05634233 -1.934557e-04 -1.423651e-09  1.191053e-09  1.177211e-09
#> cell64   0.05634233 -1.893755e-04 -1.436057e-09  1.278324e-09  1.496369e-09
#> cell65   0.05634234 -1.854231e-04 -1.898160e-09  1.416201e-09  1.255071e-09
#> cell66   0.05634233 -1.815903e-04 -2.240888e-09  7.548308e-10  1.401319e-09
#> cell67   0.05634233 -1.778720e-04 -1.361935e-09  1.305401e-09  7.771307e-10
#> cell68   0.05634233 -1.742651e-04 -1.474166e-09  1.174332e-09  9.760378e-10
#> cell69   0.05634233 -1.707629e-04 -2.247510e-09  1.588154e-09  8.937057e-10
#> cell70   0.05634233 -1.673617e-04 -1.322646e-09  6.725950e-10  9.155331e-10
#> cell71   0.05634233 -1.640571e-04 -1.376913e-09  5.823075e-10  1.323623e-09
#> cell72   0.05634234 -1.608452e-04 -1.612751e-09  6.105047e-10  1.402932e-09
#> cell73   0.05634234 -1.577216e-04 -9.893238e-10  4.571123e-10  1.034437e-09
#> cell74   0.05634234 -1.546826e-04 -1.469769e-09  1.071268e-09  4.035079e-10
#> cell75   0.05634234 -1.517264e-04 -2.240761e-09  1.104251e-09  9.089595e-10
#> cell76   0.05634234 -1.488469e-04 -2.220918e-09  6.819601e-10  1.091715e-09
#> cell77   0.05634234 -1.460429e-04 -1.708342e-09  1.175444e-09  1.014619e-09
#> cell78   0.05634234 -1.433118e-04 -1.733257e-09  1.728055e-09  1.333788e-09
#> cell79   0.05634234 -1.406502e-04 -2.226840e-09  1.892025e-09  7.281251e-11
#> cell80   0.05634234 -1.380559e-04 -1.126493e-09  1.741035e-09  1.058132e-09
#> cell81   0.05634234 -1.355275e-04 -1.306923e-09  1.161350e-09  9.436024e-10
#> cell82   0.05634234 -1.330576e-04 -2.557459e-09  1.216001e-09  4.589287e-10
#> cell83   0.05634234 -1.306496e-04 -1.482687e-09  9.060152e-10  9.178031e-10
#> cell84   0.05634234 -1.282984e-04 -1.362076e-09  9.137615e-10  1.014948e-09
#> cell85   0.05634234 -1.260033e-04 -1.468295e-09  1.126999e-09  1.651549e-10
#> cell86   0.05634234 -1.237628e-04 -1.080306e-09  8.150775e-10  8.502758e-10
#> cell87   0.05634234 -1.215729e-04 -1.916546e-09  1.021517e-09  7.903262e-10
#> cell88   0.05634233 -1.194340e-04 -1.138431e-09  1.546972e-09  4.858053e-10
#> cell89   0.05634234 -1.173421e-04 -1.639165e-09  1.493331e-09  1.672905e-10
#> cell90   0.05634234 -1.152979e-04 -1.326573e-09  1.445895e-09  3.641669e-10
#> cell91   0.05634234 -1.132991e-04 -1.256876e-09  8.471865e-10  1.050250e-09
#> cell92   0.05634234 -1.113443e-04 -6.367860e-10  1.185475e-09  1.151966e-09
#> cell93   0.05634234 -1.094297e-04 -9.451277e-10  6.404935e-10  1.369541e-09
#> cell94   0.05634234 -1.075577e-04 -1.977296e-09  3.423727e-10  1.537411e-09
#> cell95   0.05634234 -1.057257e-04 -1.342328e-09  9.364584e-10  2.519409e-10
#> cell96   0.05634234 -1.039305e-04 -1.725321e-09  7.635488e-10  6.775909e-10
#> cell97   0.05634234 -1.021734e-04 -2.026563e-09  4.847236e-11  8.499814e-10
#> cell98   0.05634234 -1.004522e-04 -1.646146e-09  6.791362e-10  2.791496e-10
#> cell99   0.05634234 -9.876590e-05 -1.306177e-09  1.073946e-09  3.565111e-10
#> cell100  0.05634234 -9.711364e-05 -1.158467e-09  1.349921e-09  3.090422e-10
#>                   [,6]          [,7]          [,8]          [,9]         [,10]
#> cell1     1.945470e-05  1.989004e-05 -4.232729e-06 -1.573281e-07  2.954316e-06
#> cell2     2.141289e-06  2.191149e-06 -4.690377e-07 -2.391814e-08  3.221086e-07
#> cell3     7.474116e-07  7.650763e-07 -1.637828e-07 -9.299065e-09  1.129717e-07
#> cell4     3.681169e-07  3.772192e-07 -8.114866e-08 -5.572207e-09  5.601147e-08
#> cell5     2.139709e-07  2.208254e-07 -4.652721e-08 -2.995997e-09  3.172107e-08
#> cell6     1.374371e-07  1.422670e-07 -3.065892e-08 -3.039517e-09  2.155564e-08
#> cell7     9.455207e-08  9.721057e-08 -2.114581e-08 -1.437315e-09  1.418031e-08
#> cell8     6.793280e-08  7.062040e-08 -1.504179e-08 -1.339943e-09  9.859040e-09
#> cell9     5.140051e-08  5.312043e-08 -1.153895e-08 -1.335536e-09  8.615783e-09
#> cell10    3.907407e-08  4.049995e-08 -8.545260e-09 -8.165922e-10  6.483622e-09
#> cell11    3.086283e-08  3.100468e-08 -6.487944e-09 -9.302726e-10  5.080893e-09
#> cell12    2.385570e-08  2.486099e-08 -5.628071e-09 -9.604684e-10  4.573535e-09
#> cell13    1.843766e-08  1.894855e-08 -3.396012e-09 -1.015090e-09  3.230151e-09
#> cell14    1.563649e-08  1.612059e-08 -2.681805e-09 -1.424490e-10  1.604779e-09
#> cell15    1.272605e-08  1.379052e-08 -2.635217e-09 -2.839452e-10  2.436331e-09
#> cell16    1.029996e-08  1.133734e-08 -2.364940e-09 -5.428951e-10  1.235375e-09
#> cell17    8.774519e-09  9.414110e-09 -2.162616e-09  7.109240e-10  1.764125e-09
#> cell18    8.051392e-09  7.741362e-09 -2.339603e-09 -4.152562e-10  9.795615e-10
#> cell19    6.052662e-09  6.423622e-09 -1.308928e-09 -2.568814e-10  8.814003e-10
#> cell20    5.379551e-09  5.029647e-09 -5.202054e-10 -6.678129e-10 -5.305389e-11
#> cell21    4.564206e-09  3.696664e-09 -5.497671e-10 -6.911213e-10 -5.906912e-11
#> cell22    4.141003e-09  3.225489e-09 -3.915625e-10 -4.064612e-10  3.419275e-10
#> cell23    2.376880e-09  3.251259e-09 -1.492796e-09 -8.595115e-10  6.343713e-10
#> cell24    2.944726e-09  2.306017e-09 -1.077480e-09 -9.687102e-10  1.167700e-09
#> cell25    2.204980e-09  3.270276e-09 -5.269056e-10 -2.121665e-10 -3.551025e-10
#> cell26    1.649094e-09  1.806697e-09 -2.253893e-10  1.875791e-10  4.366825e-10
#> cell27    1.611304e-09  5.923348e-10 -4.910337e-10  5.445684e-10  8.060158e-10
#> cell28    1.038221e-09  4.702614e-10  2.896852e-12  8.804568e-11  1.124359e-10
#> cell29    4.650601e-10  8.617192e-10  6.401633e-10  1.323824e-11  7.427571e-10
#> cell30    7.800063e-10  7.433232e-10 -1.897991e-10 -9.187446e-10  2.402665e-10
#> cell31   -7.191094e-10  2.837559e-10  7.036660e-10 -1.453210e-10 -5.734056e-11
#> cell32   -2.339828e-10  6.736156e-10  2.003847e-11 -1.803723e-10  6.304153e-10
#> cell33    6.071132e-10 -2.577178e-10 -3.221761e-10  8.080209e-10  8.065828e-10
#> cell34    5.888513e-10  4.265354e-10 -2.109174e-10 -7.390572e-10  2.108799e-10
#> cell35    7.256421e-10  1.213224e-10 -9.618322e-11 -8.030141e-11  1.334086e-09
#> cell36   -4.185434e-10 -3.477968e-10 -1.170197e-09 -5.858892e-10  1.598604e-10
#> cell37    2.732466e-10 -2.763627e-10 -1.116140e-09 -9.777077e-10 -8.412193e-10
#> cell38   -2.157994e-10 -7.127085e-10  1.261335e-10 -5.319948e-10 -1.704862e-10
#> cell39    1.828415e-10 -8.426960e-10  5.694575e-10 -1.255179e-10 -6.713271e-10
#> cell40   -5.035365e-10 -4.529637e-10  9.126544e-10 -4.474736e-10  2.493922e-10
#> cell41   -6.343521e-10 -3.216431e-10  2.430688e-10 -5.300893e-10  4.948860e-11
#> cell42   -6.677599e-10 -5.422883e-10 -1.553919e-10  1.362874e-10 -1.929106e-10
#> cell43   -1.461007e-10 -1.021861e-09  1.379167e-09  8.193551e-10 -2.567219e-10
#> cell44   -4.447122e-10 -1.141784e-09 -1.532168e-10  2.815792e-10 -1.055910e-09
#> cell45   -3.430633e-10 -2.855283e-11  1.221107e-09  1.543784e-10  5.615962e-11
#> cell46   -1.973638e-11 -6.910903e-10 -8.598553e-10  3.657800e-11 -3.603757e-10
#> cell47   -8.750738e-10 -5.184618e-10 -7.523512e-10 -2.209106e-10 -8.217611e-10
#> cell48   -1.409966e-09 -3.124394e-10  2.878889e-10  5.135671e-10 -9.883963e-10
#> cell49   -2.220885e-10 -7.448158e-10 -3.230998e-11  8.959374e-11  1.013601e-10
#> cell50   -1.276819e-09 -7.008270e-10  4.071744e-10  3.657020e-10  7.325162e-11
#> cell51   -7.937298e-10 -7.474685e-10  4.829128e-10  7.729251e-11  2.160153e-10
#> cell52   -5.744641e-10 -5.809596e-10  1.080062e-10  2.573063e-11 -4.080698e-10
#> cell53   -1.228959e-10 -1.431361e-09 -2.157761e-10  1.525449e-10 -2.546617e-10
#> cell54   -7.740025e-10 -7.844070e-10 -3.856384e-10  1.484548e-10 -2.051678e-10
#> cell55   -1.065915e-09  9.888844e-11  5.320417e-10  2.214620e-10  5.295804e-10
#> cell56   -1.190007e-09 -1.332826e-09 -1.000006e-10 -4.409349e-10 -5.478109e-11
#> cell57   -8.954679e-10 -8.909418e-10 -1.077428e-10  2.849319e-10  6.847952e-10
#> cell58   -1.060928e-09 -1.222071e-09  5.745029e-10 -7.613648e-11 -7.886807e-11
#> cell59   -1.470174e-09 -1.113383e-09 -5.255753e-10 -8.009070e-10 -6.000982e-10
#> cell60   -1.044914e-09 -6.978029e-10 -8.325023e-10 -2.328907e-10 -1.715060e-10
#> cell61   -1.283577e-09 -2.354176e-10 -3.246794e-10  6.894794e-10  1.356423e-10
#> cell62   -7.062921e-10 -1.267753e-09  5.994294e-10  3.904771e-10 -1.414206e-09
#> cell63   -1.154768e-09 -2.085566e-10 -4.548891e-10 -4.037525e-10 -1.030947e-09
#> cell64   -4.527973e-10 -9.539044e-10  7.164972e-11 -3.346436e-10 -4.148612e-10
#> cell65   -1.299927e-09 -1.446568e-10  4.860010e-10  5.839172e-11  1.565988e-10
#> cell66   -8.734605e-10 -7.993304e-10  1.179265e-10  7.842551e-10 -5.939860e-10
#> cell67   -1.213694e-09 -1.875219e-09 -3.767660e-10  3.623291e-10 -5.459679e-10
#> cell68   -8.235400e-10 -3.476161e-10  9.690199e-10  3.490050e-10 -2.034021e-10
#> cell69   -3.392812e-10 -6.406404e-10 -3.876336e-11 -1.329772e-10 -9.249812e-10
#> cell70   -1.026417e-09 -1.149252e-09  6.200097e-10  2.584452e-10 -5.579047e-10
#> cell71   -7.788285e-10 -5.708493e-10  6.392576e-10  9.771436e-10 -4.857402e-10
#> cell72   -1.253157e-09 -9.561108e-10  6.375464e-10  1.112230e-09 -1.795568e-10
#> cell73   -1.096901e-09 -1.348411e-09  8.495590e-10  7.969798e-11  6.363350e-10
#> cell74   -8.570962e-10 -8.727937e-10  3.155385e-10  3.274121e-10 -4.114755e-10
#> cell75   -7.632484e-10 -1.041898e-09  7.529420e-10 -2.952441e-10 -1.817162e-10
#> cell76   -1.085355e-09 -1.145300e-09 -1.091686e-11 -4.590432e-10  4.049421e-10
#> cell77   -6.334047e-10 -1.105722e-09  7.608279e-10 -2.762606e-10  2.222111e-10
#> cell78   -1.604659e-09 -1.251991e-09  1.314086e-09  2.091379e-10  3.899813e-10
#> cell79   -1.855254e-10 -9.540577e-10 -5.165976e-10  7.079548e-11  1.278184e-10
#> cell80   -1.111459e-09 -6.280112e-10  1.519355e-11  1.631243e-10  2.465136e-11
#> cell81   -7.865770e-10 -8.110656e-10 -4.395572e-10 -1.915386e-11 -1.315592e-09
#> cell82   -1.052884e-09 -6.876661e-10 -9.482197e-11  3.112173e-10 -6.473532e-10
#> cell83   -9.727729e-10 -5.831852e-10 -4.285199e-10 -1.607145e-10 -1.215542e-09
#> cell84   -8.948017e-10 -5.655222e-10 -4.520971e-10  3.105707e-10 -1.054647e-09
#> cell85   -1.563637e-09 -5.728463e-11  1.468856e-10  8.361703e-10 -4.837453e-10
#> cell86   -1.013716e-09 -6.047395e-10 -1.561049e-11  3.854838e-10 -1.169647e-10
#> cell87   -8.749249e-10 -5.773428e-10 -2.476719e-10  3.918794e-10  3.630087e-10
#> cell88   -7.340339e-10 -4.459335e-10  1.023434e-09  7.597951e-10  6.432920e-11
#> cell89   -1.216304e-09 -1.137767e-09  2.674657e-10 -5.813450e-10 -1.052046e-10
#> cell90   -1.093605e-09 -4.408049e-10 -1.270480e-10  6.275390e-10 -8.638937e-10
#> cell91   -5.282043e-10 -5.772127e-10 -8.393771e-10  7.134660e-11  4.446651e-10
#> cell92   -9.715653e-10  4.287886e-12 -4.606675e-10  8.805258e-10 -8.410470e-10
#> cell93   -4.321468e-10 -8.422244e-10  2.859463e-10  2.595868e-10  5.901102e-10
#> cell94   -8.940813e-10 -9.385748e-10 -3.246374e-10  6.519932e-10 -2.520653e-12
#> cell95   -1.235564e-09 -4.131090e-10  4.187170e-10 -3.791752e-10  1.545609e-10
#> cell96   -1.539409e-09 -4.656418e-10  1.893855e-11  2.452607e-10  2.366184e-11
#> cell97   -4.932683e-10  9.572131e-11  4.456982e-10 -2.124730e-10  4.184881e-10
#> cell98   -4.892549e-10 -3.830266e-10 -7.382614e-10 -5.993999e-11  2.731781e-10
#> cell99   -5.467247e-11 -1.032373e-09 -9.334627e-10  1.950047e-10  1.437837e-10
#> cell100  -1.684363e-10 -8.915175e-10 -1.746487e-10  3.344172e-10  4.639938e-11
#>  [ reached 'max' / getOption("max.print") -- omitted 900 rows ]
#> 
#> $dim_reduction
#> Fitted <LSI> dimensionality reduction
#> 
#> Number of features: 50 
#> Input feature names: feat1, feat2 ... feat50 
#> Number of recorded embedding dimensions: 10
#> fitted_params:  scale_factor, lsi_method, feature_means, pcs_to_keep,
#>   feature_loadings, n_dimensions, depth_correlations 
#> 


#######################################################################
## project(<LSI>) example
#######################################################################
dim(project(lsi_result$dim_reduction, mat))
#> [1] 1000   10
```
