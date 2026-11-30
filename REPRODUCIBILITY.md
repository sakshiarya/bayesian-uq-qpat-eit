## Reproducibility of Numerical Experiments

The saved .mat files provided in this repository correspond to the numerical experiments presented in the paper.

For convenience, the number of posterior samples in the distributed MATLAB scripts may be set to a small value (e.g., Nsamp_post = 2 in the OOEIT implementation) to enable a quick verification of the installation, dependencies, and functionality of the computational pipeline.

To reproduce the posterior uncertainty quantification results reported in the paper, users should set the number of posterior samples to 100 in the corresponding scripts. Alternatively, users may increase this number according to their desired sampling accuracy and available computational resources.

The supplied .mat files contain the precomputed results from the numerical experiments reported in the paper, including the posterior conductivity realizations and associated uncertainty estimates. These files can be used directly for visualization and analysis without rerunning the computationally expensive reconstruction procedures.

## Software

The supplied SLURM scripts use MATLAB R2023a. For the closest reproduction of the reported numerical results, MATLAB R2023a is recommended. Small floating-point differences may occur with other MATLAB versions, operating systems, BLAS/LAPACK implementations, or parallel execution environments.

## Random-number seeds

The public experiment scripts use fixed MATLAB seeds:

| Experiment | Seed |
|---|---:|
| QPAT experiment | `rng(1,'twister')` |
| D-bar prior generation | `rng(1)` |
| D-bar posterior experiment | `rng(2)` |
| OOEIT prior generation | `rng(1)` |
| OOEIT posterior experiment | `rng(2)` |

The QPAT seed is set explicitly in `QPAT/run_qpat.m` so that newly generated noise and posterior draws are repeatable. The repository's included reference figures should be treated as the comparison outputs from the authors' saved runs.

## Quick reproduction

This route uses the supplied EIT measurement-space priors and therefore avoids the most expensive prior-generation stage.

### QPAT

```matlab
cd QPAT
run_qpat
```

The script performs the complete synthetic QPAT experiment, including empirical-Bayes hyperparameter estimation, posterior sampling, pushforward reconstruction, and figure generation. Outputs are written to `QPAT/figures/`.

### EIT: D-bar

```matlab
cd EIT/Dbar_continuum
run_eit_dbar
```

The supplied prior is located in `data/prior_NtD_gaussian_conductivity.mat`. The script generates noisy synthetic data, computes the reduced measurement-space posterior, samples NtD data, applies the D-bar reconstruction, and saves posterior conductivity summaries. Use `plots_EIT.m` for plotting saved results where applicable.

### EIT: OOEIT

```matlab
cd EIT/OOEIT/OOEIT-main
InitializeOOEIT
run_eit_ooeit
```

The supplied measurement-space prior is `ooeit_measurement_prior.mat`. The script computes the measurement posterior, samples electrode data, reconstructs conductivities with OOEIT, and saves uncertainty summaries. Use `plots_ooeit.m` for plotting saved results where applicable.

## Full reproduction from scratch

### QPAT

QPAT does not require a separately precomputed measurement-space prior. Run:

```matlab
cd QPAT
run_qpat
```

### EIT: D-bar

Regenerate the empirical NtD prior first:

```matlab
cd EIT/Dbar_continuum
generate_prior_NtD_using_inclusion_conductivity_fixed
run_eit_dbar
```

The prior-generation stage performs many forward EIT solves and is substantially more expensive than loading the supplied prior.

### EIT: OOEIT

Regenerate the measurement-space prior first:

```matlab
cd EIT/OOEIT/OOEIT-main
InitializeOOEIT
generate_prior_using_gaussian_conductivity
run_eit_ooeit
```

The prior-generation stage performs repeated OOEIT forward solves and may require substantial runtime and memory.

## Reference outputs

Selected figures and saved EIT posterior results are retained so that a fresh run can be compared against representative outputs from the paper experiments. The very large top-level `QPAT/results.mat` file from the working archive is intentionally not included in this downloadable package because it is not loaded by `run_qpat.m` and is not required to regenerate the QPAT experiment. The QPAT script saves the quantities it needs for subsequent inspection into its output directory.

## Reproducibility checklist

1. Use MATLAB R2023a when possible.
2. Run MATLAB from the experiment directory indicated above.
3. Do not change the fixed random-number seeds when checking numerical reproducibility.
4. For a quick reproduction, use the supplied EIT prior `.mat` files.
5. For a full independent reproduction, regenerate each EIT prior before running its posterior experiment.
6. Keep the bundled D-bar and OOEIT source directories on the MATLAB path as expected by the experiment scripts.
7. Compare newly generated figures and saved posterior summaries with the included reference outputs rather than expecting byte-identical files across platforms.

## Third-party solvers

The D-bar and OOEIT source code used by the EIT experiments is bundled for the experiment workflows. See `THIRD_PARTY_NOTICES.md` and the original solver documentation/licenses in their respective directories before redistribution.
