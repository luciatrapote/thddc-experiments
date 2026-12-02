Extending TCLUST to higher dimensions
=====================================

This repository contains the R implementations of tHDDC, the data, and the
scripts used in the paper Extending TCLUST to higher dimensions. Section 4
reports the synthetic simulation study. Section 5 analyses a modified USPS
digits dataset.

Repository structure
--------------------

tHDDC/
    The original and optimized implementations of the proposed method, a guide
    to its input arguments, and a short worked example.

scripts/
    Scripts for the synthetic simulations (Section 4), the real-data
    experiment (Section 5), and the figures in both sections. This folder also
    contains the parallel implementation of TCLUST used in the simulations.

data/
    The modified USPS digits dataset (data_ZZZ_df), three saved synthetic
    simulation workspaces (sim_scen_1.RData, sim_scen_2.RData, and
    sim_scen_3.RData), and the saved real-data tHDDC fit
    (tHDDC_results_uX.rds).

supplemental_material/
    Code and data for reproducing the simulations and figures in the
    supplementary material. Follow the README in that folder for instructions.

tHDDC implementations
---------------------

- tHDDC.R contains the main implementation.
- tHDDC_optimized.R evaluates the density without explicitly constructing
  projection matrices. It uses RSpectra to compute leading eigenpairs through
  implicit covariance matrix–vector products and obtains the residual variance
  from the covariance trace and the retained eigenvalues. It falls back to a
  full eigendecomposition when the partial computation is unavailable or
  unsuccessful.
- run_example.R illustrates how to run tHDDC on simulated data.
- arguments_tHDDC.txt describes the arguments and options of the main
  function.

Synthetic simulations (Section 4)
---------------------------------

The three scenarios compare tHDDC with TCLUST and RLG on contaminated,
high-dimensional data. Each scenario script generates the data, fits the
methods, and calculates one row of Table 1.

scripts/sim_scen_1.R
    Table 1, first row; panel (a) in Figures 3–7.
    Saved results: data/sim_scen_1.RData

scripts/sim_scen_2.R
    Table 1, second row; panel (b) in Figures 3–7.
    Saved results: data/sim_scen_2.RData

scripts/sim_scen_3.R
    Table 1, third row; panel (c) in Figures 3–7.
    Saved results: data/sim_scen_3.RData

Run a simulation. From the repository root, load one implementation of tHDDC
and the parallel implementation of TCLUST before running the desired scenario.
For example, for Scenario 1:

    source("tHDDC/tHDDC_optimized.R")  # Alternatively, source("tHDDC/tHDDC.R")
    source("scripts/tclust_paralelizado.R")
    source("scripts/sim_scen_1.R")

Display a single scenario panel. Plotting commands are commented out in each
scenario script. To display a panel during a simulation run, uncomment its
plotting block before running the script. To use saved results, load the
corresponding workspace and run only the section headed with the desired
figure number, including its data preparation and uncommented plotting block.
For example, from the repository root, run load("data/sim_scen_1.RData")
before executing the Figure 3(a) section in sim_scen_1.R.

Draw Figures 3–7 from saved results
-----------------------------------

Start R in the repository root, with the three saved workspaces
(sim_scen_1.RData, sim_scen_2.RData, and sim_scen_3.RData) in data/. If they
are stored together elsewhere, set carpeta in the plotting script to that
directory. With ggplot2 installed, run:

    source("scripts/graphics_simulation_study.R")

The script loads each workspace into a separate environment and displays five
figures. Each figure shows Scenarios 1, 2, and 3 side by side as panels (a),
(b), and (c). This workflow only requires the saved results and ggplot2. The
plots remain available in the R list figuras. For example, run
print(figuras$accuracy_metodos) to display Figure 3 again.

Figures by separation parameter

Figure 3 — Classification accuracy of TCLUST, RLG, and tHDDC
    figuras$accuracy_metodos

Figure 4 — Classification accuracy for different tHDDC initial dimensions
    figuras$accuracy_ini

Figure 5 — Computation time in seconds for those initial dimensions
    figuras$tiempo

Figure 6 — Larger estimated intrinsic dimension
    figuras$dimension_mayor

Figure 7 — Smaller estimated intrinsic dimension
    figuras$dimension_menor

Real-data experiment (Section 5)
--------------------------------

The modified USPS dataset compares tHDDC, HDDC, and TCLUST. The digits dataset
(data_ZZZ_df in data/) contains:

- 1,756 handwritten digits from classes 3, 5, and 8 (the USPS358 subset in the
  MBCbook R package).
- 195 observations sampled from USPS digits 0, 2, 4, and 9 in the Rdimtools R
  package and introduced as outliers.
- 45 artificial outliers generated according to the geometric patterns
  described in Section 5.

sim_digits_data.R
    Produces the confusion matrices and performance metrics reported in Table
    2. HDDC uses the HDclassif package, whose stochastic routines may give
    slightly different results across runs.

fig_digits_data.R
    Reproduces the figures in Section 5.

tHDDC_results_uX.rds
    Contains the final tHDDC classification and parameter estimates for
    inspection and figure generation.

Reproduce the analysis and figures
----------------------------------

To repeat the experiment, load the digits dataset from data/ as indicated in
scripts/sim_digits_data.R, load the tHDDC implementation used for the
analysis, and run that script. It fits the methods and computes the quantities
in Table 2. With the results available in the same R session, run
scripts/fig_digits_data.R to draw the figures in Section 5.

To reuse the stored tHDDC fit, read it from the repository root:

    uX <- readRDS("data/tHDDC_results_uX.rds")

This object supplies the tHDDC classifications and parameter estimates. Load
the digits dataset and any other results used by the desired figure before
running its plotting code.

Computational efficiency
------------------------

The implementations use two stages for the concentration steps. Each of the
nstart random initializations first undergoes a small number of preliminary
steps (cstep1, for example 2 or 4). The algorithm retains the nkeep most
promising candidates according to the objective function or BIC and refines
them until convergence or the cstep2 iteration limit. This allows more
initializations to be explored within the same computational budget.

R packages
----------

The combined plotting script uses ggplot2. Other parts of the repository use
tclust, HDclassif, foreach, doParallel, doRNG, clue, and patchwork. The
optimized tHDDC implementation uses RSpectra for partial eigendecompositions.
