# Joint Modeling of Time-to-Event Data with Error-Prone Outcome and Disease-Dependent Visits

Jianchu Chen and Sharon X. Xie

Department of Biostatistics, Epidemiology and Informatics,
University of Pennsylvania

## Overview

This repository contains the R code for reproducing the simulation study reported in Table 1 of the manuscript "Joint Modeling of Time-to-Event Data with Error-Prone Outcome and Disease-Dependent Visits."

Three methods are considered:

- Proposed joint model
- Naive independent model
- Naive Cox model

## Repository Structure

```text
joint/
    simulation_joint.R
    func_rcpp.R
naive/
    simulation_naive.R
    func_rcpp_naive.R
cox/
    simulation_cox.R
```

Each method can be run independently.

## Software Requirements

The simulation code requires R and the following R packages:

```r
install.packages(c("optparse", "pracma", "nhppp", "survival", "Rcpp"))
```

The `parallel` package is included with R.

The joint and naive independent models use Rcpp to accelerate likelihood calculations. A working C++ compiler is required.

## Simulation Settings

The default simulation settings correspond to those in Table 1:

- Sample size: 1,000
- Number of simulation replications: 500
- Baseline disease onset hazard: 0.1
- Baseline visit rate: 1.5
- Disease onset regression coefficients: log(1.8), log(1.5)
- Visit process regression coefficients: log(1.4), log(1.2)
- Effect of disease onset on the visit rate: log(3)
- Follow-up duration: 5 years

Nine combinations of diagnostic test sensitivity and specificity are considered:

| Case | Sensitivity | Specificity |
|------|-------------|-------------|
| 1 | 0.7 | 0.7 |
| 2 | 0.7 | 0.8 |
| 3 | 0.7 | 0.9 |
| 4 | 0.8 | 0.7 |
| 5 | 0.8 | 0.8 |
| 6 | 0.8 | 0.9 |
| 7 | 0.9 | 0.7 |
| 8 | 0.9 | 0.8 |
| 9 | 0.9 | 0.9 |

## Running the Simulations

Download or clone this repository and open a terminal in the repository directory.

### Proposed Joint Model

```bash
cd joint
Rscript simulation_joint.R
```

### Naive Independent Model

```bash
cd naive
Rscript simulation_naive.R
```

### Naive Cox Model

```bash
cd cox
Rscript simulation_cox.R
```

Run each of the above commands from the repository root directory.

By default, each script runs 500 simulation replications for Case 1.

To specify a different combination of sensitivity and specificity, use the command-line options `-p` (sensitivity), `-P` (specificity), and `-c` (case number).

For example, to run the proposed joint model for Case 9:

```bash
Rscript simulation_joint.R -p 0.9 -P 0.9 -c 9
```

The same options apply to the other two simulation scripts.

### Quick Test

To test the code with five simulation replications before running the full simulation study:

```bash
Rscript simulation_joint.R -s 1 -e 5 --ncores 1
```

The same options apply to the other two simulation scripts.

### Parallel Computing

By default, the scripts use five cores on macOS and Linux and one core on Windows. The number of cores can be specified using `--ncores`.

On Windows, use `--ncores 1`.

## Simulation Output

Each script generates two output files in its working directory:

- `.rds`: parameter estimates and estimated standard errors from individual simulation replications.
- `.txt`: simulation results and summary statistics.

The summary statistics include:

- Relative bias (RBIAS)
- Empirical standard error (ESE)
- Average estimated standard error (ASE)
- Empirical coverage probability (ECP) of nominal 95% confidence intervals

Relative bias and coverage probability are reported as proportions.

For the joint model, the parameter labeled `beta2.time` corresponds to gamma in the manuscript.

## Contact

Jianchu Chen: jianchu.chen@pennmedicine.upenn.edu

Sharon X. Xie: sxie@pennmedicine.upenn.edu
