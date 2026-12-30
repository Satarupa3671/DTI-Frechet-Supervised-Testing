# ADNI Diffusion Tensor Data Analysis

This directory contains the R implementations and execution scripts for three supervised homogeneity tests applied to diffusion tensor imaging (DTI) data from the Alzheimer's Disease Neuroimaging Initiative (ADNI). Diffusion tensors are represented as voxelwise 3 × 3 symmetric positive-definite matrices. The analysis uses the log-Cholesky framework.

The scripts are research code accompanying the **DTI-Frechet-Supervised-Testing** repository. They are intended to document and reproduce the specified analysis.

## Directory structure

``` text
data_analysis/
├── README.md
├── R/
│   ├── Test1.R
│   ├── Test2.R
│   ├── Test3.R
│   └── voxel_removal.R
└── examples/
    ├── Execute_test1.R
    ├── Execute_test2.R
    └── Execute_test3.R
```

All execution scripts use paths relative to the repository root. Run the analyses with the repository root as the working directory. The required preprocessed dataset, `data.adni.final_removed.Rda`, must be available in that directory.

The ADNI datasets are not included in the public repository.

## Analysis overview

| Script | Analysis | Main function |
|------------------------|------------------------|------------------------|
| `R/Test1.R` | Covariate-adjusted Fréchet mean–variance homogeneity test | `frechet_mv_test()` |
| `R/Test2.R` | Homogeneity of standardized residual distributions, using Kolmogorov–Smirnov (KS) or Cramér–von Mises (CvM) statistics | `frechet_residual_test()` |
| `R/Test3.R` | Three-group whole-field angular homogeneity test using groupwise nearest neighbors and a spectral reference distribution | `run_adni_test3()` |
| `R/voxel_removal.R` | Common voxel-removal preprocessing | `preprocess_adni_voxels()` |

### Test I: Fréchet mean–variance homogeneity

`Test1.R` fits groupwise and pooled Fréchet regressions under the log-Cholesky metric and computes the mean and variance components of the homogeneity statistic. The ADNI execution script evaluates the test at the **observed covariate profile selected by the 10th percentile of the Frobenius norms of the full covariate rows**.

### Test II: Residual-distribution homogeneity

`Test2.R` computes leave-one-out Fréchet regression residual distances, standardizes them using a covariate-dependent kernel estimate, and compares their empirical distributions across groups. The supplied ADNI execution script uses the **KS** option. The implementation also supports **CvM**. The p-value is estimated from a simulated Gaussian reference distribution.

### Test III: Whole-field angular homogeneity

`Test3.R` uses log-Cholesky coordinates for the tensor field, angular-cap features, within-group covariate nearest neighbors, and a spectral reference distribution. The ADNI wrapper selects a 10th-percentile target profile by default. It supports fixed default probes or an optional atlas-based provider constructed with `make_dti_atlas_probe_provider()`. Its default spectral method is `"davies"`.

## Data and access

The analyses expect two local R data files:

- `data.adni.final.Rda`: the input to voxel-removal preprocessing, containing an object named `data_final`.
- `data.adni.final_removed.Rda`: the preprocessed analysis dataset, containing an object named `data_adni`.

The `data_adni` object includes `id`, `n`, `v`, `resp_all_voxels`, and `cova`. Each element of `resp_all_voxels` corresponds to a subject and contains an ordered list of voxelwise 3 × 3 diffusion tensors. Covariate rows must align with subject order.

The `.gitignore` in the repository root should exclude `.Rda`, `.rda`, `.rds`, and `.RDS` files as appropriate.

## Preprocessing

The preprocessing script removes a voxel **from every subject** if the minimum eigenvalue of that voxel's tensor is **strictly less than `1e-15` for at least one subject**. Retained voxels preserve their original ordering. This is a voxel-exclusion rule, not a tensor-repair rule.

Run from the repository root directory.

``` r
source("data_analysis/R/voxel_removal.R")

preprocessing <- preprocess_adni_voxels(
  input_file = "data.adni.final.Rda",
  output_file = "data.adni.final_removed.Rda",
  removal_index_file = NULL,
  verbose = TRUE
)
```

The `removal_index_file` argument is optional; set it to `NULL` to skip saving the removed voxel indices. This preprocessing step only needs to be rerun if regenerating the processed dataset.

## Requirements

The scripts use **R** and the following packages:

``` r
install.packages(c("frechet", "Matrix", "CompQuadForm"))
```

- `frechet`: Fréchet regression used in Tests I and II.
- `Matrix`: positive-definite matrix operations and preprocessing.
- `CompQuadForm`: Davies' method for the default Test III spectral calculation.

For reproducibility, record your R version and package versions, for example with `sessionInfo()`.


## Running the ADNI analyses

After preprocessing, run the following commands from the repository root directory:

```r
source("data_analysis/examples/Execute_test1.R")
source("data_analysis/examples/Execute_test2.R")
source("data_analysis/examples/Execute_test3.R")
```

Each execution script sources its corresponding implementation from `data_analysis/R/` and loads the preprocessed dataset `data.adni.final_removed.Rda` from the repository root.

The analyses can be executed separately.

**Important:** The Test I and Test III percentile-selection code computes a matrix norm from the full covariate row. Those rows must be numeric for `norm()` to work; check the covariate types in your local dataset. Any changes to the covariate selection rule should be documented because they may affect the target profile.

The computations may be time- and memory-intensive, particularly for the full tensor fields and the Gaussian simulation in Test II.

## Reproducibility notes

- Keep subject order, covariate order, group membership, and voxel order aligned.
- Record the package versions, random seeds, analysis options, and any deviations from the supplied execution scripts.
- Test II in this directory uses the covariance and simulation conventions present in the uploaded `Test2.R` implementation; do not substitute a different implementation without documenting the change.
- The scripts have not been validated here by running them on the restricted ADNI dataset; numerical reproducibility should be checked in the analysis environment.
- Random seed: Test II uses seed `1234` for its Gaussian reference simulations. Test III uses internally specified seeds for probe generation and spectral simulation. Test I does not require a random seed for its deterministic calculations.

## Repository

Main project: [DTI-Frechet-Supervised-Testing](https://github.com/Satarupa3671/DTI-Frechet-Supervised-Testing).
