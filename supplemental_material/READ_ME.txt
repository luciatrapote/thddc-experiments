Extending TCLUST to higher dimensions
Supplemental material

The eight experiments below correspond to Sections S1–S3 of the supplement.
Use the section and figure numbers to find the experiment for a given result.

Folder structure

    scripts/    R scripts for generating simulated data, fitting the methods,
                and producing the supplementary figures.
    data/       Saved simulation results used as inputs to the plotting code.

Experiment index

S1. Sensitivity analysis

    S1.1  Specification of the constraints c1 and c2
          Figures S1.1–S1.2: results with the true intrinsic dimensions supplied.
          Figures S1.3–S1.5: dimensions estimated using Cattell’s method.
          Figures S1.6–S1.7: activation of the two constraints.

    S1.2  Specification of the trimming level α
          Figures S1.8–S1.10: classification accuracy, errors in the estimated
          cluster locations, and the true positive rate.

S2. Additional simulation results

    S2.1  Uncontaminated case
          Figures S2.1–S2.2.

    S2.2  Lower sample sizes and degeneracy issues
          Figures S2.3–S2.5.

S3. Departures from ideal assumptions

    S3.1  Unequal small eigenvalues within clusters
          Figure S3.1.

    S3.2  Non-Gaussian component distributions
          Figure S3.2.

    S3.3  Absence of a clear eigenvalue gap
          Table S1 and Figures S3.3–S3.5.

    S3.4  Contamination close to a cluster-specific approximating subspace
          Figures S3.6–S3.7.

Section S4 (Computational Cost) discusses the computational properties of the
method and contains no additional simulation figures.

Reproducing Section S1.1

Start R in the repository root (the directory containing tHDDC/ and
supplemental_material/). The paths below are relative to that directory.

1. Draw the figures from the supplied results

   Each plotting script has a dimension_mode setting near the top. Set it
   to "Fijas" for dimensions fixed at their true values or to "Cattell" for
   dimensions estimated using the Cattell procedure. Source each script once
   per mode. It loads the three corresponding scenario files automatically.

   Sections S1.1.1 and S1.1.2 require ggplot2.
       source("supplemental_material/scripts/sensitivity_plots.R")

       Fijas     S1.1  Median accuracy over all observations
                 S1.2  Difference from the best observed objective value
       Cattell   S1.3  Median accuracy over all observations
                 S1.4  Difference from the best observed objective value
                 S1.5  Median estimated intrinsic dimensions

   Section S1.1.3 requires ggplot2 and patchwork.
       source("supplemental_material/scripts/constraint_activation_plots.R")

       Fijas     S1.6  Activation of c1 and c2 with fixed dimensions
       Cattell   S1.7  Activation of c1 and c2 with estimated dimensions

   Each figure combines Scenarios 1, 2 and 3. Figures appear in the R graphics
   device. The overall accuracy counts correctly assigned inliers and correctly
   trimmed contaminants. The first script also creates grafico_accuracy, a
   diagnostic for retained inliers that can be displayed with print().

2. Identify the saved inputs

   Files are in supplemental_material/data/. Each contains the fit summaries
   (resultados_sensibilidad), run settings (configuracion) and a diagnostic
   plotting function (generar_graficas). The simulated samples are generated
   within each replicate. Only the summaries are needed for the figures.

   Scenario 1    analisis_sensitivo_scen1_fijas.RData
                 analisis_sensitivo_scen1_cattell.RData
   Scenario 2    analisis_sensitivo_scen2_fijas.RData
                 analisis_sensitivo_scen2_cattell.RData
   Scenario 3    analisis_sensitivo_scen3_fijas.RData
                 analisis_sensitivo_scen3_cattell.RData

3. Repeat the simulation

   In sensitivity_analysis.R, set escenarios to 1, 2 or 3 and modos to
   "Fijas" or "Cattell". Set ruta_thddc to the implementation defining
   tHDDC_paralelizado_foreach. The default path is tHDDC/tHDDC.R. Install
   the dependencies for that implementation and the packages used here:
   clue, mclust, doParallel and doRNG. Then run:

       source("supplemental_material/scripts/sensitivity_analysis.R")

   Repeat for each of the six scenario–mode combinations. Each run uses ten
   independent replicates and a 15-by-15 grid of (c1, c2) values. Each fit
   uses 10,000 random starts. After each fit the script updates the matching
   workspace under supplemental_material/data/regenerated/. Running the same
   configuration again resumes from the last saved fit. Use a single writing
   process for each output file. Regenerated workspaces contain the fit
   summaries and configuration. To draw figures from your new runs, set
   results_dir in each plotting script to "supplemental_material/data/regenerated"
   and repeat step 1 after the three scenarios for that mode have finished.

Reproducing Section S1.2

1. Draw Figures S1.8–S1.10 from the saved simulation

   Start R at the repository root. With ggplot2 and patchwork installed, run:

       source("supplemental_material/scripts/trimming_level_plots.R")

   The script reads resultados_recorte and configuraciones from
   supplemental_material/data/trimming_level_results.RData. It displays the
   following figures in order. To display one again, use the matching command.

   S1.8   print(grafico_accuracy)
          Overall classification accuracy, including trimmed contaminants,
          for TCLUST, RLG and both tHDDC variants at alpha = 0, 0.05 and 0.10.

   S1.9   print(grafico_centros)
          Euclidean errors of the estimated centres for clusters 1 and 2,
          using tHDDC with fixed or Cattell-estimated dimensions.

   S1.10  print(grafico_tpr_tnr)
          Fraction of contaminants trimmed (TPR) and fraction of inliers
          retained (TNR) at alpha = 0.05 and 0.10.

2. Regenerate the simulation

   From the same directory, with mclust, tclust, doParallel, doRNG and the
   dependencies of the repository's fitting functions installed, run:

       source("supplemental_material/scripts/trimming_level_simulation.R")

   The simulation uses tHDDC/tHDDC.R and scripts/tclust_paralelizado.R.
   RLG is supplied by the tclust package. Scenario 1 has 570 and 380 Gaussian
   observations in the two clusters and 50 uniform contaminants in 200
   dimensions. Each of seven separation values has 30 replicates. The four
   method variants and three trimming levels give 12 fits per sample.

   The script prints its output path at startup and updates the workspace
   after every fit. Each new run has its own directory under
   supplemental_material/data/regenerated/. To plot a completed run, set
   results_file in trimming_level_plots.R to that run's trimming_level_results.RData
   and run the plotting script.

Reproducing Section S2.1 — Uncontaminated case

1. Reproduce the two published figures

   Start R at the repository root. With ggplot2 installed, run:

       source("supplemental_material/scripts/uncontaminated_case_plots.R")

   The script reads the table resultados from
   supplemental_material/data/uncontaminated_case_results.RData. It displays
   two separate figures using the published trimming level, alpha = 0.05,
   for TCLUST, RLG and the fixed-dimension and Cattell variants of tHDDC.
   HDDC is included as the untrimmed reference.

   S2.1   print(grafico_accuracy)
          Classification accuracy over all 950 uncontaminated observations.
          Every trimmed observation counts as an error.

   S2.2   print(grafico_centros)
          Euclidean distances between estimated and true centres, with one
          panel per cluster. The RLG estimate is the affine subspace centre.

   To view the fits with zero trimming, set alpha_grafico to 0 in the plotting
   script and source it again.

2. Regenerate the simulation

   Install mclust, tclust, HDclassif, doParallel and doRNG, together with the
   dependencies of the fitting functions. From the repository root, run:

       source("supplemental_material/scripts/uncontaminated_case_simulation.R")

   The script sources tHDDC/tHDDC.R and scripts/tclust_paralelizado.R. It
   generates 570 and 380 Gaussian observations in 200 dimensions, with true
   intrinsic dimensions 3 and 1. For each of seven separation values, 30
   samples are generated. The nine fits on each sample comprise HDDC and four
   method variants at alpha = 0 and 0.05.

   On completion, the script prints the path to uncontaminated_case_results.RData
   in a new run directory under supplemental_material/data/regenerated/. Set
   results_file in the plotting script to that path to plot the new results.

Reproducing Section S2.2 — Lower sample sizes and degeneracy issues

1. Reproduce the figures from the saved results

   Start R at the repository root with ggplot2 installed. Run:

       source("supplemental_material/scripts/lower_sample_size_scen1_3_plots.R")
       source("supplemental_material/scripts/lower_sample_size_scen0_plots.R")

   S2.3   The first script displays overall classification accuracy for
          Scenarios 1–3. Each sample has 57 and 38 Gaussian observations
          and five uniform outliers. The figure compares TCLUST, RLG and the
          fixed-dimension and Cattell variants of tHDDC at alpha = 0.05.

   S2.4   The second script displays classification accuracy for HDDC and
          tHDDC Cattell with zero trimming in uncontaminated Scenario 0.

   S2.5   The same script then displays the estimated intrinsic dimensions
          for the two clusters in Scenario 0. Their true dimensions are 3 and 1.

   The data/ folder within supplemental_material/ contains one results table
   per scenario. Each table includes all fitted configurations and the status
   of each fit. The plotting scripts select the comparisons used in the paper.

   Scenario   Results file                             R object
      0       lower_sample_size_scen0_results.RData    resultados_pn
      1       lower_sample_size_scen1_results.RData    resultados_pn_cont
      2       lower_sample_size_scen2_results.RData    resultados_pn_scen2
      3       lower_sample_size_scen3_results.RData    resultados_pn_scen3

2. Repeat a simulation

   Use the matching script from supplemental_material/scripts/:

       lower_sample_size_scen0_simulation.R
       lower_sample_size_scen1_simulation.R
       lower_sample_size_scen2_simulation.R
       lower_sample_size_scen3_simulation.R

   For example, from the repository root run:

       source("supplemental_material/scripts/lower_sample_size_scen0_simulation.R")

   Each script generates samples of size n = 100 in p = 200 dimensions
   and fits nine configurations at seven separation values over 30 replicates.
   Scenario 0 uses two uncontaminated groups of sizes 60 and 40. Scenarios
   1–3 use 5% contamination. Simulation dependencies include mclust, tclust,
   HDclassif, doParallel, doRNG and the dependencies of the repository
   implementations. The relative source paths are tHDDC/tHDDC.R and
   scripts/tclust_paralelizado.R. The active TCLUST fit calls tclust::tclust.

   On completion, the script prints the path to its saved results table under
   supplemental_material/data/regenerated/. Each run has its own directory.
   The exploratory plots at the end of the simulation scripts are commented
   out. To draw the published figures from regenerated results, set archivos
   in the Scenarios 1–3 plotting script to the three printed paths in scenario
   order, or set results_file in the Scenario 0 plotting script to its path.

Reproducing Section S3.1 — Unequal small eigenvalues within clusters

1. Reproduce Figure S3.1

   Start R at the repository root with ggplot2 installed and run:

       source("supplemental_material/scripts/unequal_small_eigenvalues_plots.R")

   The script reads the following files from supplemental_material/data/:

       unequal_small_eigenvalues_scen1_results.RData
       unequal_small_eigenvalues_scen2_results.RData
       unequal_small_eigenvalues_scen3_results.RData

   Each file contains delta_vals and four accuracy matrices. Rows correspond
   to seven separation values and columns to ten replicates. The three panels
   compare TCLUST, RLG and the fixed-dimension and Cattell variants of tHDDC
   at alpha = 0.05. To redisplay the figure, run print(grafico_accuracy).

2. Repeat a simulation

   Use the corresponding script in supplemental_material/scripts/:

       unequal_small_eigenvalues_scen1_simulation.R
       unequal_small_eigenvalues_scen2_simulation.R
       unequal_small_eigenvalues_scen3_simulation.R

   For example, from the repository root run:

       source("supplemental_material/scripts/unequal_small_eigenvalues_scen1_simulation.R")

   The scripts load the repository implementations from tHDDC/tHDDC.R and
   scripts/tclust_paralelizado.R. Required packages include HDclassif, clue,
   tclust, doParallel, doRNG and the dependencies of the fitting functions.

   Within each cluster the small eigenvalues are equally spaced between the
   endpoints below, in descending order.

   Scenario    True dimensions    Cluster 1 endpoints    Cluster 2 endpoints
       1           (3, 1)             0.75 to 0.15           0.25 to 0.05
       2          (10, 5)             0.25 to 0.05           0.35 to 0.15
       3          (10, 5)             1.00 to 0.40           0.70 to 0.10

   All scripts default to N = 10 to match the supplied figure data. Each run
   saves the four plotted accuracy matrices and the separation values in its
   own directory under supplemental_material/data/regenerated/. The complete
   path is printed on completion. To plot regenerated results, set archivos
   in the plotting script to the three new paths in scenario order. Optional
   exploratory plots are commented out at the end of each simulation script.

Reproducing Section S3.2 — Non-Gaussian component distributions

1. Reproduce Figure S3.2

   With ggplot2 installed, start R at the repository root and run:

       source("supplemental_material/scripts/non_gaussian_plots.R")

   The plot compares HDDC with tHDDC at alpha = 0 and 0.05. Both methods
   use Cattell dimension selection. The vertical axis is classification
   accuracy across all observations. A trimmed observation counts as an
   error. The Gaussian reference appears first on the horizontal axis,
   followed by increasingly heavy-tailed Student t distributions.

   Panel   Distance between centres    File in supplemental_material/data/
   Left             3                  non_gaussian_delta_3_results.RData
   Middle           1.5                non_gaussian_delta_1p5_results.RData
   Right            0                  non_gaussian_delta_0_results.RData

   Each file contains the fit-level table resultados_t_sin_cont. It includes
   accuracy, ARI and other summaries. Run print(grafico_accuracy) to redisplay
   the figure.

2. Regenerate the three results tables

   Set delta in non_gaussian_simulation.R to 3, 1.5 or 0 and run the following
   command once per value:

       source("supplemental_material/scripts/non_gaussian_simulation.R")

   Dependencies include mclust, HDclassif, doParallel, doRNG, DBI, RSQLite
   and the dependencies of tHDDC/tHDDC.R. Each replicate contains 580 and
   420 observations from two uncontaminated components in 200 dimensions.
   The Student t scaling preserves the population covariances as degrees of
   freedom vary. Each delta has 15 replicates, 13 degrees-of-freedom settings
   (including the Gaussian reference) and three fits per sample.

   The simulation writes a separate SQLite checkpoint for each delta under
   supplemental_material/data/regenerated/. An interrupted run resumes when
   sourced with the same settings. After all fits for a delta are available,
   the script writes its results table to the matching .RData file in that
   directory. Once all three runs are complete, point results_dir in the
   plotting script to that directory. The optional exploratory plots in the
   simulation script are commented out.

Reproducing Section S3.3 — Absence of a clear eigenvalue gap

1. Draw the two heatmaps for a scenario

   Start R at the repository root with ggplot2 installed. In
   eigenvalue_gap_plots.R, set escenario_grafico to 1, 2 or 3, then run:

       source("supplemental_material/scripts/eigenvalue_gap_plots.R")

   Repeat for each scenario. The script loads the corresponding file from
   supplemental_material/data/ and displays the two heatmaps separately.

   Scenario    Figure    Expected results file
      1        S3.3      eigenvalue_gap_scen1_results.RData
      2        S3.4      eigenvalue_gap_scen2_results.RData
      3        S3.5      eigenvalue_gap_scen3_results.RData

   To prepare a compact file from the original Scenario 2 workspace, run the
   following from the repository root in an R session. Select the original
   gap_threshol_scen2_30.RData file when prompted:

       local({
         e <- new.env(parent = baseenv())
         load(file.choose(), envir = e)
         cols <- c("escenario", "delta", "gap", "replica", "metodo", "alpha",
                   "dimension", "umbral", "correcto", "q_exactas", "accuracy")
         stopifnot(is.data.frame(e$resultados), all(cols %in% names(e$resultados)))
         resultados <- e$resultados[e$resultados$escenario %in% 2, cols, drop = FALSE]
         stopifnot(nrow(resultados) > 0)
         save(resultados, file = "supplemental_material/data/eigenvalue_gap_scen2_results.RData")
       })

   print(grafico_accuracy) displays the mean classification accuracy on
   uncontaminated observations. A trimmed inlier counts as an error.
   print(grafico_recuperacion) displays the fraction of evaluable replicates
   in which both cluster dimensions are correctly recovered after label
   alignment. Both maps compare HDDC and tHDDC (alpha = 0.05) using Cattell
   dimension selection. The horizontal axis is the smaller of the two
   population eigengaps, and the vertical axis is the Cattell threshold.

2. Regenerate the results

   In eigenvalue_gap_simulation.R, set escenarios to a single value (1, 2
   or 3) and run the following command separately for each desired scenario:

       source("supplemental_material/scripts/eigenvalue_gap_simulation.R")

   Dependencies include mclust, HDclassif, doParallel, doRNG and the
   dependencies of tHDDC/tHDDC.R. Each replicate contains 570 and 380
   Gaussian inliers and 50 uniform outliers in 200 dimensions.

   Each scenario uses 30 replicates, seven separation values and six spectrum
   contraction factors (1, 0.5, 0.25, 0.1, 0.05 and 0.01). Each sample is
   fitted at six Cattell thresholds with HDDC and tHDDC, plus a single
   fixed-dimension tHDDC reference fit. Table S1 gives the population
   eigengaps for Scenario 1. Its two cluster eigengaps are 6.85*t and 4.55*t
   at contraction factor t.

   Each run writes the results table for its scenario under
   supplemental_material/data/regenerated/. Set results_dir in the plotting
   script to that directory to use regenerated results.

Reproducing Section S3.4 — Contamination close to a cluster-specific
approximating subspace

1. Reproduce Figures S3.6 and S3.7

   Place subspace_contamination_results.RData in supplemental_material/data/.
   The plotting script reads the table resultados_contaminacion. It accepts
   either the original workspace renamed to this filename or a smaller
   workspace containing that table. With ggplot2 installed, run the following
   from the repository root:

       source("supplemental_material/scripts/subspace_contamination_plots.R")

   S3.6   print(grafico_accuracy_total)
          Overall classification accuracy (accuracy_total) across all 1,000
          observations. Correctly trimmed contaminants count as successes.

   S3.7   print(grafico_centro2)
          Euclidean distance (centro2) between the aligned fitted centre of
          cluster 2 and its true centre. RLG uses its affine-subspace centre.

   Both figures compare HDDC, TCLUST, RLG and the fixed-dimension and Cattell
   variants of tHDDC. The trimming level is 0.05 for the four trimming methods.
   The horizontal axis is the distance from the centre of the concentrated
   outliers to the centre of cluster 2.

2. Regenerate the simulation

   From the repository root, run:

       source("supplemental_material/scripts/subspace_contamination_simulation.R")

   The script uses tHDDC/tHDDC.R, scripts/tclust_paralelizado.R and the
   packages mclust, tclust, HDclassif, doParallel and doRNG, together with the
   dependencies of the fitting functions. It is configured for 30 replicates
   in 200 dimensions. Each sample has 570 and 380 Gaussian inliers, 15
   concentrated contaminants and 35 uniform contaminants. Within each
   replicate, the same concentrated cloud is shifted along the subspace of
   cluster 2 to distances 20, 25, 30, 40 and 50.

   The simulation saves the fit summaries to
   supplemental_material/data/regenerated/subspace_contamination_results.RData.
   Set results_file in the plotting script to that path to plot the new fits.
