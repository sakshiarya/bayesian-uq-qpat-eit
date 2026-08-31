# Efficient Bayesian Uncertainty Quantification for QPAT and EIT

MATLAB code accompanying:

**Anuj Abhishek, Sakshi Arya, and Madhu Gupta, “An Efficient Bayesian Framework for Uncertainty Quantification in Nonlinear Imaging Inverse Problems.”**  
[arXiv:2607.10817](https://arxiv.org/abs/2607.10817)

This repository contains the numerical experiments for **quantitative photoacoustic tomography (QPAT)** and **electrical impedance tomography (EIT)**. The framework performs Bayesian inference in an auxiliary/measurement space where the posterior is computationally tractable, then pushes posterior samples through a deterministic reconstruction map to quantify uncertainty in the physical parameter. This avoids running MCMC directly on the nonlinear PDE-based inverse problem.

## Repository layout

```text
QPATEITcode_public/
├── README.md
├── THIRD_PARTY_NOTICES.md
├── QPAT/
│   ├── run_qpat.m
│   ├── run_matlab.slurm
│   └── figures/
└── EIT/
    ├── Dbar_continuum/
    │   ├── run_eit_dbar.m
    │   ├── generate_prior_NtD_using_inclusion_conductivity_fixed.m
    │   ├── plots_EIT.m
    │   ├── run_matlab_EIT.slurm
    │   ├── data/
    │   └── D-bar solver/source files
    └── OOEIT/
        └── OOEIT-main/
            ├── run_eit_ooeit.m
            ├── generate_prior_using_gaussian_conductivity.m
            ├── for_Madhu_posterior_and_reconstruct.m
            ├── plots_ooeit.m
            ├── run_matlab_OOEIT.slurm
            ├── ForwardProblemSolvers/
            ├── InverseSolvers/
            ├── Priors/
            ├── MiscClasses/
            ├── MiscFunctions/
            └── meshfiles/
```



## Reproducibility

For exact run order, fixed random-number seeds, the quick reproduction route using supplied EIT priors, and the full from-scratch workflow, see [`REPRODUCIBILITY.md`](REPRODUCIBILITY.md).

The downloadable reproducibility package intentionally omits the approximately 296 MB working file `QPAT/results.mat` because `run_qpat.m` does not load it and it is not required to regenerate the QPAT experiment. Required EIT prior files, solver source, mesh files, selected posterior results, and reference figures are retained.

## QPAT

The QPAT experiment is in `QPAT/`. The unknown absorption coefficient is reconstructed from noisy absorbed-energy data. The code first computes a Gaussian posterior for the auxiliary absorbed-energy variable and then pushes samples through the deterministic QPAT inversion to obtain posterior samples and uncertainty summaries for the absorption coefficient.

### Run

From MATLAB, change to the `QPAT/` directory and run:

```matlab
run_qpat
```

The main script handles the synthetic phantom, noisy observations, empirical-Bayes covariance-parameter estimation, Gaussian posterior calculation, posterior sampling, pushforward reconstruction, and figure generation. Existing results for multiple noise levels are stored under `QPAT/figures/`.

For a cluster run, `run_matlab.slurm` provides an example SLURM job script.

## EIT

Two deterministic EIT solvers are used to demonstrate the pushforward posterior framework:

1. a continuum **D-bar** reconstruction; and
2. **OOEIT**, an object-oriented MATLAB EIT package.

In both cases, the Bayesian update is performed in measurement space and posterior measurement samples are passed through the corresponding deterministic EIT reconstruction map.

### D-bar workflow

The D-bar experiment is in `EIT/Dbar_continuum/`.

If the empirical NtD prior needs to be regenerated, run:

```matlab
generate_prior_NtD_using_inclusion_conductivity_fixed
```

Then run the main posterior/reconstruction experiment:

```matlab
run_eit_dbar
```

The workflow constructs/loads a low-rank Gaussian prior for vectorized Neumann-to-Dirichlet (NtD) data, generates noisy synthetic EIT observations, computes the posterior in reduced coordinates, draws posterior NtD samples, reconstructs each sample using the D-bar method, and summarizes the induced conductivity posterior.

`plots_EIT.m` contains plotting routines for saved D-bar results.

### OOEIT workflow

The OOEIT experiment is in `EIT/OOEIT/OOEIT-main/`.

Initialize the package in MATLAB with:

```matlab
InitializeOOEIT
```

If needed, generate the empirical measurement-space prior:

```matlab
generate_prior_using_gaussian_conductivity
```

Then run the main posterior/reconstruction experiment:

```matlab
run_eit_ooeit
```

The script generates/loads the measurement-space prior, simulates noisy electrode data, computes the reduced Gaussian posterior, draws posterior data samples, reconstructs conductivities with OOEIT, and calculates posterior summaries and credible intervals.

`plots_ooeit.m` contains plotting routines for saved OOEIT results.

## Main scripts

| Problem | Solver | Main experiment script | Prior-generation script |
|---|---|---|---|
| QPAT | QPAT inversion | `QPAT/run_qpat.m` | handled in main script |
| EIT | D-bar | `EIT/Dbar_continuum/run_eit_dbar.m` | `generate_prior_NtD_using_inclusion_conductivity_fixed.m` |
| EIT | OOEIT | `EIT/OOEIT/OOEIT-main/run_eit_ooeit.m` | `generate_prior_using_gaussian_conductivity.m` |

## Requirements

The experiments were developed in **MATLAB**. The included SLURM scripts reference MATLAB R2023a and can be adapted to the MATLAB installation on your system/cluster.

Some computations—especially EIT prior generation and reconstruction of many posterior samples—can be expensive. For exploratory tests, reduce the number of prior/posterior samples and related rank/resolution parameters in the corresponding scripts before launching a full experiment.

Precomputed `.mat` files are included for several experiments so that some expensive stages do not have to be repeated.

## Third-party EIT solvers

This repository includes third-party solver code used for the deterministic EIT reconstruction step. These solver implementations are **not original contributions of the accompanying paper**.

### OOEIT

OOEIT is an open-source MATLAB package by **Petri Kuusela and Marko Vauhkonen**. The copy in `EIT/OOEIT/OOEIT-main/` retains its original `README.md` and `LICENSE` and is distributed under **GPL-3.0**.

Please cite:

> P. Kuusela and M. Vauhkonen, “OOEIT: An open source object oriented electrical impedance tomography software package,” *Applied Mathematics for Modern Challenges*, 2(2), 243–261, 2024. DOI: 10.3934/ammc.2024010.

Original project: https://github.com/PetriKuusela/OOEIT

### D-bar code

The continuum D-bar routines in `EIT/Dbar_continuum/` are based on code by **Samuli Siltanen** and collaborators; individual source-file headers include the relevant attribution. The included solver README points to the FIPS tutorial:

https://fips.fi/blog/the-d-bar-method-for-electrical-impedance-tomography-simulated-data/

**Important:** the supplied D-bar folder does not contain a standalone license file specifying redistribution terms. The D-bar code is included in this repository with permission from the original authors. Please see `THIRD_PARTY_NOTICES.md` before publicly redistributing this part of the repository.

## Citation

If you use this repository or the methodology, please cite:

```bibtex
@article{abhishek2026efficient,
  title   = {An Efficient Bayesian Framework for Uncertainty Quantification
             in Nonlinear Imaging Inverse Problems},
  author  = {Abhishek, Anuj and Arya, Sakshi and Gupta, Madhu},
  year    = {2026},
  eprint  = {2607.10817},
  archivePrefix = {arXiv}
}
```

## License and redistribution

The repository contains code from multiple sources. The OOEIT subdirectory is governed by its included GPL-3.0 license. The redistribution terms for the included D-bar source should be verified separately before public release. Consequently, do not apply a new repository-wide license to all files without first resolving the third-party licensing situation.

See [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) for details.
