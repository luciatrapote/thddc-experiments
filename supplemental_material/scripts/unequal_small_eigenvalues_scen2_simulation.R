# Section S3.1 | Unequal small eigenvalues within clusters | Scenario 2
# Source from the repository root to regenerate this panel of Figure S3.1.
# Use 10 replicates at each of seven separation values (delta), as in the
# supplied results. The two clusters have distinct residual eigenvalue sequences.
# At completion, the script prints the location of the saved accuracy matrices.
# The separate plotting script combines the three panels.

library(HDclassif)
library(clue)
library(tclust)
library(doParallel)
library(doRNG)

# Repository implementations.
# Load the implementations used in the simulation.
source("tHDDC/tHDDC.R")
source("scripts/tclust_paralelizado.R")

# --- Global Settings ---
set.seed(123)
N <- 10                # Simulation replicates per separation value.
D <- 7                 # Number of delta values (separation)
p <- 200               # Dimensionality
delta_vals <- seq(-0.3, 0.3, length.out = D)
alpha_trim <- 0.05     # Trimming level
nstart <- 250
niter1 <- 2
niter2 <- 25
nkeep <- 5
nstart_hddc <- 250     # Full HDDC EM runs.

# Accuracy function (Diagonal agreement)
accuracy_clustering <- function(x, y) {
  part_x <- as.cl_partition(x)
  part_y <- as.cl_partition(y)
  cl_agreement(part_x, part_y, method = "diag")
}

# --- Data Structures for Results ---

# Initialize matrices for each method
accuracy_catell <- matrix(0, nrow = D, ncol = N)
accuracy_catell1  <- matrix(0, nrow = D, ncol = N)
accuracy_catell2  <- matrix(0, nrow = D, ncol = N)
accuracy_catell3  <- matrix(0, nrow = D, ncol = N)
accuracy_catell4  <- matrix(0, nrow = D, ncol = N)
accuracy_tclust  <- matrix(0, nrow = D, ncol = N)
accuracy_tclust1  <- matrix(0, nrow = D, ncol = N)
accuracy_tclust2  <- matrix(0, nrow = D, ncol = N)
accuracy_rlg     <- matrix(0, nrow = D, ncol = N)


time_catell <- matrix(0, nrow = D, ncol = N)
time_catell1  <- matrix(0, nrow = D, ncol = N)
time_catell2  <- matrix(0, nrow = D, ncol = N)
time_catell3  <- matrix(0, nrow = D, ncol = N)
time_catell4  <- matrix(0, nrow = D, ncol = N)
time_tclust  <- matrix(0, nrow = D, ncol = N)
time_tclust1  <- matrix(0, nrow = D, ncol = N)
time_tclust2  <- matrix(0, nrow = D, ncol = N)
time_rlg     <- matrix(0, nrow = D, ncol = N)


q_catell <- array(0, dim = c(D, N, 2))
q_catell1  <- array(0, dim = c(D, N, 2))
q_catell2  <- array(0, dim = c(D, N, 2))
q_catell3  <- array(0, dim = c(D, N, 2))
q_catell4  <- array(0, dim = c(D, N, 2))

# HDDC results indexed by separation and replicate.
accuracy_hddc <- matrix(NA_real_, nrow=D, ncol=N)
time_hddc <- matrix(NA_real_, nrow=D, ncol=N)
q_hddc <- array(NA_real_, dim=c(D,N,2))

# Results for the two additional fits.
accuracy_thddc_fixed <- time_thddc_fixed <- matrix(NA_real_, D, N)
q_thddc_fixed <- array(NA_real_, c(D,N,2))
accuracy_hddc_mini <- time_hddc_mini <- matrix(NA_real_, D, N)
q_hddc_mini <- array(NA_real_, c(D,N,2))

# --- Simulation Parameters ---
n1 <- 570
n2 <- 380
n_cont <- 50

# First group
q1=10
mu1 <- rep(0, p)
Delta1 <- diag(c(seq(20,11,length=q1), seq(0.25,0.05,length=p-q1)))

# Second group
q2=5
Delta2 <- diag(c(seq(15,11,length=q2), seq(0.35,0.15,length=p-q2)))

# Vector of intrinsic true dimensions
qg <- c(q1, q2)


# Detection arrays indexed by separation, replicate and method. Contaminants are positive cases.
metodos_deteccion <- c("tHDDC ini (10,5)", "tHDDC ini (1,1)",
                       "tHDDC ini (5,5)", "tHDDC ini (10,10)",
                       "tHDDC ini (15,15)", "TCLUST c=12",
                       "TCLUST c=50", "TCLUST c=150", "RLG", "HDDC",
                       "tHDDC fixed (10,5)", "HDDC mini-EM")
TP <- TN <- FP <- FN <- array(NA_integer_, c(D, N, length(metodos_deteccion)),
                              dimnames = list(delta=as.character(delta_vals), replica=as.character(1:N),
                                              metodo=metodos_deteccion))
contar_deteccion <- function(z, verdad) {
  stopifnot(length(z)==length(verdad), !anyNA(z), !anyNA(verdad),
            all(z %in% 0:2), all(verdad %in% 1:3))
  real <- verdad == 3
  detectado <- z == 0
  c(TP=sum(real & detectado), TN=sum(!real & !detectado),
    FP=sum(!real & detectado), FN=sum(real & !detectado))
}

# --- MAIN SIMULATION LOOP ---

for (d in 1:D)
{
  delta <- delta_vals[d]
  
  for (i in 1:N)
  {
    # 1. Data Generation
    # Group 1
    A1 <- matrix(rnorm((p + 1) * p), ncol = p)
    B1 <- cov(A1)
    U1 <- eigen(B1)$vector
    X1 <- rep(1, n1) %*% t(mu1) +
      matrix(rnorm(n1 * p), nrow = n1) %*% diag(sqrt(diag(Delta1))) %*% U1
    
    # Group 2
    mu2 <- rep(delta, p)
    A2 <- matrix(rnorm((p + 1) * p), ncol = p)
    B2 <- cov(A2)
    U2 <- eigen(B2)$vector
    X2 <- rep(1, n2) %*% t(mu2) +
      matrix(rnorm(n2 * p), nrow = n2) %*% diag(sqrt(diag(Delta2))) %*% U2
    
    # Contamination
    X.cont <- matrix(runif(n_cont*p,-2,2),ncol=p)
    
    # Final data set
    X <- rbind(X1, X2, X.cont)
    true_labels <- c(rep(1,n1), rep(2,n2), rep(3,n_cont))
    
    # ---------------------------------------------------------
    # 1) tHDDC with Cattell, initial dimensions (10,5)
    # ---------------------------------------------------------
    # source(ruta_thddc)
    ini <- Sys.time()
    uX <- tHDDC_paralelizado_foreach(
      X, q=qg, alpha=0.05, nstart=nstart, cstep1=niter1, cstep2=niter2, nkeep=nkeep,
      equal.weights=TRUE, restr.fact=c(5,3), zero.tol=1e-16,
      trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
      catell_Y=TRUE, catell_threshold=0.3, dim_max=40
    )
    fin <- Sys.time()
    
    time_catell[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_catell[d,i] <- accuracy_clustering(uX$assig, true_labels)
    conteos <- contar_deteccion(uX$assig, true_labels)
    TP[d,i,1] <- conteos["TP"]
    TN[d,i,1] <- conteos["TN"]
    FP[d,i,1] <- conteos["FP"]
    FN[d,i,1] <- conteos["FN"]
    q_catell[d, i, ] <- uX$q
    
    # ---------------------------------------------------------
    # 2) tHDDC with Cattell, initial dimensions (1,1)
    # ---------------------------------------------------------
    ini <- Sys.time()
    uX <- tHDDC_paralelizado_foreach(
      X, q=c(1,1), alpha=0.05, nstart=nstart, cstep1=niter1, cstep2=niter2, nkeep=nkeep,
      equal.weights=TRUE, restr.fact=c(5,3), zero.tol=1e-16,
      trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
      catell_Y=TRUE, catell_threshold=0.3, dim_max=40
    )
    fin <- Sys.time()
    
    time_catell1[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_catell1[d,i] <- accuracy_clustering(uX$assig, true_labels)
    conteos <- contar_deteccion(uX$assig, true_labels)
    TP[d,i,2] <- conteos["TP"]
    TN[d,i,2] <- conteos["TN"]
    FP[d,i,2] <- conteos["FP"]
    FN[d,i,2] <- conteos["FN"]
    q_catell1[d, i, ] <- uX$q
    
    # ---------------------------------------------------------
    # 3) tHDDC with Cattell, initial dimensions (5,5)
    # ---------------------------------------------------------
    ini <- Sys.time()
    uX <- tHDDC_paralelizado_foreach(
      X, q=c(5,5), alpha=0.05, nstart=nstart, cstep1=niter1, cstep2=niter2, nkeep=nkeep,
      equal.weights=TRUE, restr.fact=c(5,3), zero.tol=1e-16,
      trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
      catell_Y=TRUE, catell_threshold=0.3, dim_max=40
    )
    fin <- Sys.time()
    
    time_catell2[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_catell2[d,i] <- accuracy_clustering(uX$assig, true_labels)
    conteos <- contar_deteccion(uX$assig, true_labels)
    TP[d,i,3] <- conteos["TP"]
    TN[d,i,3] <- conteos["TN"]
    FP[d,i,3] <- conteos["FP"]
    FN[d,i,3] <- conteos["FN"]
    q_catell2[d, i, ] <- uX$q
    
    # ---------------------------------------------------------
    # 4) tHDDC with Cattell, initial dimensions (10,10)
    # ---------------------------------------------------------
    ini <- Sys.time()
    uX <- tHDDC_paralelizado_foreach(
      X, q=c(10,10), alpha=0.05, nstart=nstart, cstep1=niter1, cstep2=niter2, nkeep=nkeep,
      equal.weights=TRUE, restr.fact=c(5,3), zero.tol=1e-16,
      trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
      catell_Y=TRUE, catell_threshold=0.3, dim_max=40
    )
    fin <- Sys.time()
    
    time_catell3[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_catell3[d,i] <- accuracy_clustering(uX$assig, true_labels)
    conteos <- contar_deteccion(uX$assig, true_labels)
    TP[d,i,4] <- conteos["TP"]
    TN[d,i,4] <- conteos["TN"]
    FP[d,i,4] <- conteos["FP"]
    FN[d,i,4] <- conteos["FN"]
    q_catell3[d, i, ] <- uX$q
    
    # ---------------------------------------------------------
    # 5) tHDDC with Cattell, initial dimensions (15,15)
    # ---------------------------------------------------------
    ini <- Sys.time()
    uX <- tHDDC_paralelizado_foreach(
      X, q=c(15,15), alpha=0.05, nstart=nstart, cstep1=niter1, cstep2=niter2, nkeep=nkeep,
      equal.weights=TRUE, restr.fact=c(5,3), zero.tol=1e-16,
      trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
      catell_Y=TRUE, catell_threshold=0.3, dim_max=40
    )
    fin <- Sys.time()
    
    time_catell4[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_catell4[d,i] <- accuracy_clustering(uX$assig, true_labels)
    conteos <- contar_deteccion(uX$assig, true_labels)
    TP[d,i,5] <- conteos["TP"]
    TN[d,i,5] <- conteos["TN"]
    FP[d,i,5] <- conteos["FP"]
    FN[d,i,5] <- conteos["FN"]
    q_catell4[d, i, ] <- uX$q
    
    # ---------------------------------------------------------
    # 6.1) TCLUST (2 clusters; accurate trimming percentage; c=12 (default) used to ensure flexibility)
    # ---------------------------------------------------------
    # source(ruta_tclust)
    ini <- Sys.time()
    tc <- tclust(X,K=2,alpha = 0.05, nstart=nstart, cstep1=niter1, cstep2=niter2, nkeep=nkeep,  equal.weights = FALSE, 
                 restr.fact=12,zero.tol = 1e-16,  trace = 0,   opt="HARD",
                 sol_ini_p = FALSE, sol_ini = NA ) 
    fin <- Sys.time()
    
    time_tclust[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_tclust[d,i] <- accuracy_clustering(tc$assig, true_labels)
    conteos <- contar_deteccion(tc$assig, true_labels)
    TP[d,i,6] <- conteos["TP"]
    TN[d,i,6] <- conteos["TN"]
    FP[d,i,6] <- conteos["FP"]
    FN[d,i,6] <- conteos["FN"]
    
    # ---------------------------------------------------------
    # 6.2) TCLUST (2 clusters; accurate trimming percentage; c=50 used to ensure flexibility)
    # ---------------------------------------------------------
    ini <- Sys.time()
    tc <- tclust(X,K=2,alpha = 0.05, nstart=nstart, cstep1=niter1, cstep2=niter2, nkeep=nkeep,  equal.weights = FALSE, 
                 restr.fact=50, zero.tol = 1e-16,  trace = 0,   opt="HARD",
                 sol_ini_p = FALSE, sol_ini = NA ) 
    fin <- Sys.time()
    
    time_tclust1[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_tclust1[d,i] <- accuracy_clustering(tc$assig, true_labels)
    conteos <- contar_deteccion(tc$assig, true_labels)
    TP[d,i,7] <- conteos["TP"]
    TN[d,i,7] <- conteos["TN"]
    FP[d,i,7] <- conteos["FP"]
    FN[d,i,7] <- conteos["FN"]
    
    # ---------------------------------------------------------
    # 6.3) TCLUST (2 clusters; accurate trimming percentage; c=150 used to ensure flexibility)
    # ---------------------------------------------------------
    ini <- Sys.time()
    tc <- tclust(X,K=2,alpha = 0.05, nstart=nstart, cstep1=niter1, cstep2=niter2, nkeep=nkeep,  equal.weights = FALSE, 
                 restr.fact=150, zero.tol = 1e-16,  trace = 0,   opt="HARD",
                 sol_ini_p = FALSE, sol_ini = NA ) 
    fin <- Sys.time()
    
    time_tclust2[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_tclust2[d,i] <- accuracy_clustering(tc$assig, true_labels)
    conteos <- contar_deteccion(tc$assig, true_labels)
    TP[d,i,8] <- conteos["TP"]
    TN[d,i,8] <- conteos["TN"]
    FP[d,i,8] <- conteos["FP"]
    FN[d,i,8] <- conteos["FN"]
    
    
    # ---------------------------------------------------------
    # 7) RLG (two clusters and true dimensions)
    # ---------------------------------------------------------
    Sys.setenv(OMP_NUM_THREADS="4")
    ini <- Sys.time()
    rg2 <- rlg(X, d=c(q1,q2), alpha=0.05, nstart=nstart, niter1=niter1, niter2=niter2, nkeep=nkeep, parallel = TRUE, n.cores=20)
    fin <- Sys.time()
    
    time_rlg[d,i]     <- as.numeric(fin-ini, units="secs")
    accuracy_rlg[d,i] <- accuracy_clustering(rg2$cluster, true_labels)
    conteos <- contar_deteccion(rg2$cluster, true_labels)
    TP[d,i,9] <- conteos["TP"]
    TN[d,i,9] <- conteos["TN"]
    FP[d,i,9] <- conteos["FP"]
    FN[d,i,9] <- conteos["FN"]
    
    # ---------------------------------------------------------
    # 8) HDDC: two clusters, dimensions estimated with Cattell
    # ---------------------------------------------------------
    # Preserve the RNG state for subsequent samples and fits.
    # Use the original random stream for the next replicate.
    semilla_antes_hddc <- .Random.seed
    ini <- Sys.time()
    hd <- HDclassif::hddc(
      X, K=2, model="AkjBkQkDk",
      algo="EM", init="random", nb.rep=nstart_hddc,
      itermax=200, eps=1e-3,
      d_select="Cattell", threshold=0.3, d_max=40,
      scaling=FALSE, mc.cores=1, keepAllRes=FALSE, show=FALSE
    )
    fin <- Sys.time()
    .Random.seed <- semilla_antes_hddc
    
    time_hddc[d,i] <- as.numeric(fin-ini, units="secs")
    accuracy_hddc[d,i] <- accuracy_clustering(hd$class, true_labels)
    conteos <- contar_deteccion(hd$class, true_labels)
    TP[d,i,10] <- conteos["TP"]
    TN[d,i,10] <- conteos["TN"]
    FP[d,i,10] <- conteos["FP"]
    FN[d,i,10] <- conteos["FN"]
    q_hddc[d,i,] <- hd$d
    # HDDC uses all observations.
    # Accuracy treats contamination as a class and allows label permutations.
    # Store the dimensions in the order returned by HDDC.
    
    # 9) tHDDC with the true dimensions held fixed.
    # Preserve the RNG state for subsequent samples and fits.
    semilla_antes_fixed <- .Random.seed
    ini <- Sys.time()
    ux_fixed <- tHDDC_paralelizado_foreach(
      X, q=qg, alpha=alpha_trim, nstart=nstart,
      cstep1=niter1, cstep2=niter2, nkeep=nkeep,
      equal.weights=TRUE, restr.fact=c(5,3), zero.tol=1e-16,
      trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
      catell_Y=FALSE, catell_threshold=0.3, dim_max=40
    )
    fin <- Sys.time()
    .Random.seed <- semilla_antes_fixed
    time_thddc_fixed[d,i] <- as.numeric(fin-ini, units="secs")
    accuracy_thddc_fixed[d,i] <- accuracy_clustering(ux_fixed$assig, true_labels)
    # Check the dimensions returned by the fit.
    stopifnot(length(ux_fixed$q)==2L, all(sort(ux_fixed$q)==sort(qg)))
    q_thddc_fixed[d,i,] <- ux_fixed$q
    conteos <- contar_deteccion(ux_fixed$assig, true_labels)
    TP[d,i,"tHDDC fixed (10,5)"] <- conteos["TP"]
    TN[d,i,"tHDDC fixed (10,5)"] <- conteos["TN"]
    FP[d,i,"tHDDC fixed (10,5)"] <- conteos["FP"]
    FN[d,i,"tHDDC fixed (10,5)"] <- conteos["FN"]
    
    # 10) HDDC mini-EM: nstart short initializations with up to niter1 iterations.
    # Refine the best start with nb.rep = 1.
    # This variant also estimates dimensions using Cattell.
    semilla_antes_mini <- .Random.seed
    ini <- Sys.time()
    hd_mini <- HDclassif::hddc(
      X, K=2, model="AkjBkQkDk", algo="EM", init="mini-em",
      mini.nb=c(nstart,niter1), nb.rep=1,
      itermax=niter2, eps=1e-3,
      d_select="Cattell", threshold=0.3, d_max=40,
      scaling=FALSE, mc.cores=1, keepAllRes=FALSE, show=FALSE
    )
    fin <- Sys.time()
    .Random.seed <- semilla_antes_mini
    time_hddc_mini[d,i] <- as.numeric(fin-ini, units="secs")
    accuracy_hddc_mini[d,i] <- accuracy_clustering(hd_mini$class, true_labels)
    q_hddc_mini[d,i,] <- hd_mini$d
    conteos <- contar_deteccion(hd_mini$class, true_labels)
    TP[d,i,"HDDC mini-EM"] <- conteos["TP"]
    TN[d,i,"HDDC mini-EM"] <- conteos["TN"]
    FP[d,i,"HDDC mini-EM"] <- conteos["FP"]
    FN[d,i,"HDDC mini-EM"] <- conteos["FN"]
    
    stopImplicitCluster()
  }
}
grDevices::graphics.off()

# Save the inputs for the corresponding panel of Figure S3.1.
output_dir <- file.path("supplemental_material", "data", "regenerated")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
run_dir <- tempfile("scen2_", tmpdir=output_dir)
if (!dir.create(run_dir)) stop("Could not create the run directory.")
results_file <- file.path(run_dir, "unequal_small_eigenvalues_scen2_results.RData")
save(delta_vals, accuracy_tclust, accuracy_rlg, accuracy_thddc_fixed,
     accuracy_catell, file=results_file)
message("Saved the fit results to ", results_file)

# Optional scenario-specific plots. Uncomment this block to explore the current run.
# library(ggplot2)
# library(patchwork)
# # Shared palette for the optional exploratory plots.
# # Border colours by method.
# # Fill colours by trimming level, initialization or constraint.
# # Use the same colour for equivalent labels across plots.
# colores_bordes <- c(
#   "tHDDC fixed (10,5)" = "#377DFF",
#   "HDDC mini-EM" = "#FF42C5",
#   "tHDDC" = "#377DFF",
#   "tclust" = "#FF4040",
#   "rlg" = "#00C83C",
#   "HDDC" = "#FF42C5",
#   "TCLUST" = "#FF4040",
#   "RLG" = "#00C83C",
#   "tHDDC alpha=0" = "#377DFF",
#   "tHDDC alpha=0.05" = "#377DFF",
#   "TCLUST alpha=0" = "#FF4040",
#   "TCLUST alpha=0.05" = "#FF4040",
#   "RLG alpha=0" = "#00C83C",
#   "RLG alpha=0.05" = "#00C83C",
#   "TCLUST c=12" = "#FF4040",
#   "TCLUST c=50" = "#FF4040",
#   "TCLUST c=150" = "#FF4040",
#   "tHDDC ini (3,1)" = "#377DFF",
#   "tHDDC ini (10,5)" = "#377DFF",
#   "tHDDC q_{ini}=1" = "#377DFF",
#   "tHDDC ini (1,1)" = "#377DFF",
#   "tHDDC q_{ini}=3" = "#377DFF",
#   "tHDDC ini (3,3)" = "#377DFF",
#   "tHDDC q_{ini}=5" = "#377DFF",
#   "tHDDC ini (5,5)" = "#377DFF",
#   "tHDDC q_{ini}=10" = "#377DFF",
#   "tHDDC ini (10,10)" = "#377DFF",
#   "tHDDC q_{ini}=15" = "#377DFF",
#   "tHDDC ini (15,15)" = "#377DFF"
# )
# colores_relleno <- c(
#   "tHDDC fixed (10,5)" = "#1049A9",
#   "HDDC mini-EM" = "#D84BB7",
#   "tHDDC" = "#377DFF",
#   "tclust" = "#FF7878",
#   "rlg" = "#50DF7A",
#   "HDDC" = "#FFAFE6",
#   "TCLUST" = "#FF7878",
#   "RLG" = "#50DF7A",
#   "tHDDC alpha=0" = "#70A5FF",
#   "tHDDC alpha=0.05" = "#377DFF",
#   "TCLUST alpha=0" = "#FFB8B8",
#   "TCLUST alpha=0.05" = "#FF7878",
#   "RLG alpha=0" = "#AAF0BC",
#   "RLG alpha=0.05" = "#50DF7A",
#   "TCLUST c=12" = "#FF7878",
#   "TCLUST c=50" = "#FFB8B8",
#   "TCLUST c=150" = "#FF4545",
#   "tHDDC ini (3,1)" = "#377DFF",
#   "tHDDC ini (10,5)" = "#377DFF",
#   "tHDDC q_{ini}=1" = "#D6E5FF",
#   "tHDDC ini (1,1)" = "#D6E5FF",
#   "tHDDC q_{ini}=3" = "#A3C5FF",
#   "tHDDC ini (3,3)" = "#A3C5FF",
#   "tHDDC q_{ini}=5" = "#70A5FF",
#   "tHDDC ini (5,5)" = "#70A5FF",
#   "tHDDC q_{ini}=10" = "#528FFF",
#   "tHDDC ini (10,10)" = "#528FFF",
#   "tHDDC q_{ini}=15" = "#1558CB",
#   "tHDDC ini (15,15)" = "#1558CB"
# )

# # Use a consistent order for boxes and legends.
# orden_metodos <- c("tHDDC", "tHDDC ini (10,5)",
#                    "tHDDC q_{ini}=1", "tHDDC ini (1,1)",
#                    "tHDDC q_{ini}=5", "tHDDC ini (5,5)",
#                    "tHDDC q_{ini}=10", "tHDDC ini (10,10)",
#                    "tHDDC q_{ini}=15", "tHDDC ini (15,15)", "tHDDC fixed (10,5)",
#                    "tclust", "TCLUST", "TCLUST c=12", "TCLUST c=50", "TCLUST c=150",
#                    "rlg", "RLG", "HDDC", "HDDC mini-EM")
# ordenar_metodos <- function(x) {
#   x <- unique(as.character(x))
#   c(orden_metodos[orden_metodos %in% x], x[!x %in% orden_metodos])
# }

# # English display labels; preserve internal names and existing results.
# etiquetas_metodos_en <- function(x) {
#   x <- as.character(x)
#   x[x == "tclust"] <- "TCLUST"
#   x[x == "rlg"] <- "RLG"
#   x <- sub("tHDDC ini ", "tHDDC initial dimensions ", x, fixed=TRUE)
#   x <- gsub("q_{ini}", "q_init", x, fixed=TRUE)
#   x <- sub("alpha=", "alpha = ", x, fixed=TRUE)
#   x
# }

# escalas_colores_metodos <- function(labels = etiquetas_metodos_en) {
#   list(
#     scale_colour_manual(values = colores_bordes, labels = labels, limits=ordenar_metodos),
#     scale_fill_manual(values = colores_relleno, labels = labels, limits=ordenar_metodos)
#   )
# }

# # --- VISUALIZATION HELPERS ---

# # Use the results from the current run.

# # -----------------------------------------------------------
# # FIGURE 3 (b)
# # -----------------------------------------------------------

# # Boxplot of the accuracy obtained by TCLUST, RLG, and tHDDC (RLG and tHDDC 
# # initialized with the true intrinsic dimensions) for different values of delta.

# metodos <- c("tHDDC", "tHDDC fixed (10,5)", "tclust", "rlg", "HDDC", "HDDC mini-EM")
# accuracy_list <- list(accuracy_catell, accuracy_thddc_fixed, accuracy_tclust, accuracy_rlg, accuracy_hddc, accuracy_hddc_mini)

# df_accuracy <- do.call(rbind,
#                        lapply(seq_along(metodos), function(m) {
#                          data.frame(
#                            delta = rep(delta_vals, each=N),
#                            metodo = metodos[m],
#                            accuracy = as.vector(t(accuracy_list[[m]]))
#                          )
#                        })
# )

# df_accuracy$metodo <- factor(
#   df_accuracy$metodo,
#   levels = ordenar_metodos(metodos)
# )

# library(ggplot2)
# library(patchwork)

# p1 <- ggplot(
#   df_accuracy,
#   aes(
#     x = factor(delta),
#     y = accuracy,
#     fill = metodo,
#     colour = metodo
#   )
# ) +
#   geom_boxplot(position = position_dodge(width = 0.8)) +
#   escalas_colores_metodos() +
#   labs(
#     title = "",
#     x = "Delta", 
#     y = "Accuracy",
#     fill = "Method",
#     colour = "Method"
#   ) +
#   theme_bw(base_size = 12) +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     plot.title = element_text(hjust = 0.5)
#   )

# p1 <- p1 +
#   coord_cartesian(ylim = c(0.47, 1))

# print(p1)
# # -----------------------------------------------------------
# # FIGURE 4 (b)
# # -----------------------------------------------------------

# # Boxplot of the classification accuracy obtained by the tHDDC method when 
# # using q1 and q2 equal to true values of the intrinsic dimensions, and also when
# # using different values  q_{ini} for the  automatized determination of intrinsic
# # dimensions based on the Cattell's approach, for each value of delta.

# metodos <- c("tHDDC", "tHDDC q_{ini}=1", "tHDDC q_{ini}=5", "tHDDC q_{ini}=15", "tHDDC fixed (10,5)")
# accuracy_list <- list(accuracy_catell, accuracy_catell1, accuracy_catell2, accuracy_catell4, accuracy_thddc_fixed)

# labels_metodos <- c(
#   expression(tHDDC~paste("(", 10, ",", 5, ")")),
#   expression(tHDDC~q[init]==1),
#   expression(tHDDC~q[init]==5),
#   expression(tHDDC~q[init]==15),
#   expression(tHDDC~"fixed (10,5)")
# )


# df_accuracy <- do.call(rbind,
#                        lapply(seq_along(metodos), function(m) {
#                          data.frame(
#                            delta = rep(delta_vals, each=N),
#                            metodo = metodos[m],
#                            accuracy = as.vector(t(accuracy_list[[m]]))
#                          )
#                        })
# )

# df_accuracy$metodo <- factor(
#   df_accuracy$metodo,
#   levels = ordenar_metodos(metodos)
# )

# library(ggplot2)
# library(patchwork)

# p1 <- ggplot(
#   df_accuracy,
#   aes(
#     x = factor(delta),
#     y = accuracy,
#     fill = metodo,
#     colour = metodo
#   )
# ) +
#   geom_boxplot(position = position_dodge(width = 0.8)) +
#   labs(
#     title = "",
#     x = "Delta", 
#     y = "Accuracy",
#     fill = "Method",
#     colour = "Method"
#   ) +
#   escalas_colores_metodos(labels = labels_metodos) +
#   theme_bw(base_size = 12) +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     plot.title = element_text(hjust = 0.5)
#   )

# p1 <- p1 +
#   coord_cartesian(ylim = c(0.5, 1))
# print(p1)
# # -----------------------------------------------------------
# # TABLE 1 (Second row)
# # -----------------------------------------------------------

# # Ratio between the computation times of TCLUST and tHDDC for each value of the 
# # separation parameter delta.

# ratio <- rowMeans(time_tclust)/rowMeans(time_catell)

# tabla_resumen <- data.frame(
#   delta = delta_vals,
#   ratio_time=ratio)
# print(tabla_resumen)
# # -----------------------------------------------------------
# # FIGURE 5 (b)
# # -----------------------------------------------------------

# # Boxplot of the computation time for tHDDC different initial q_{ini} values for
# # automated determination of the intrinsic dimensions, for each value of delta.

# metodos <- c("tHDDC", "tHDDC q_{ini}=1", "tHDDC q_{ini}=5", "tHDDC q_{ini}=15", "tHDDC fixed (10,5)")
# accuracy_list <- list(time_catell, time_catell1, time_catell2, time_catell4, time_thddc_fixed)

# labels_metodos <- c(
#   expression(tHDDC~paste("(", 10, ",", 5, ")")),
#   expression(tHDDC~q[init]==1),
#   expression(tHDDC~q[init]==5),
#   expression(tHDDC~q[init]==15),
#   expression(tHDDC~"fixed (10,5)")
# )

# df_time <- do.call(rbind,
#                    lapply(seq_along(metodos), function(m) {
#                      data.frame(
#                        delta = rep(delta_vals, each=N),
#                        metodo = metodos[m],
#                        accuracy = as.vector(t(accuracy_list[[m]]))
#                      )
#                    })
# )

# df_time$metodo <- factor(
#   df_time$metodo,
#   levels = ordenar_metodos(metodos)
# )

# library(ggplot2)
# library(patchwork)

# p1 <- ggplot(df_time, aes(x = factor(delta), y = accuracy, fill = metodo, colour=metodo)) +
#   geom_boxplot(position = position_dodge(width = 0.8)) +
#   labs(
#     title = "",
#     x = "Delta", 
#     y = "Elapsed time (seconds)",
#     fill = "Method",
#     colour = "Method"
#   ) +
#   escalas_colores_metodos(labels = labels_metodos) +
#   theme_bw(base_size = 12) +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     plot.title = element_text(hjust = 0.5)
#   )

# # Scale the time axis to the observed range.

# print(p1)

# # -----------------------------------------------------------
# # Estimated intrinsic dimensions for tHDDC and HDDC.
# # -----------------------------------------------------------
# # This block uses the dimension arrays in memory.
# # The last index follows the cluster order returned by HDDC.
# # Plot the larger and smaller dimension for each fit.
# # Ordering the dimensions removes dependence on cluster labels.

# q_lista <- list(
#   "tHDDC ini (10,5)" = q_catell,
#   "tHDDC ini (1,1)" = q_catell1,
#   "tHDDC ini (5,5)" = q_catell2,
#   "tHDDC ini (15,15)" = q_catell4,
#   "tHDDC fixed (10,5)" = q_thddc_fixed,
#   "HDDC" = q_hddc,
#   "HDDC mini-EM" = q_hddc_mini
# )
# # Optionally include the initialization q_ini = 10.
# # q_lista[["tHDDC ini (10,10)"]] <- q_catell3

# q_hddc_mayor <- apply(q_hddc, c(1,2), max)
# q_hddc_menor <- apply(q_hddc, c(1,2), min)

# dimensiones_estimadas <- data.frame()
# for (metodo in names(q_lista)) {
#   mayor <- apply(q_lista[[metodo]], c(1,2), max)
#   menor <- apply(q_lista[[metodo]], c(1,2), min)
#   dimensiones_estimadas <- rbind(dimensiones_estimadas, data.frame(
#     delta = rep(delta_vals, times=N), replica = rep(seq_len(N), each=D),
#     metodo = metodo, mayor = as.vector(mayor), menor = as.vector(menor)
#   ))
# }
# dimensiones_estimadas$metodo <- factor(
#   dimensiones_estimadas$metodo, levels=ordenar_metodos(names(q_lista))
# )

# # Plot the estimated dimensions directly.
# # Include both overestimates and underestimates on the axis.
# graficas_dimensiones <- list()
# for (dimension in c("mayor", "menor")) {
#   dimension_real <- if (dimension == "mayor") max(qg) else min(qg)
#   grafico <- ggplot(dimensiones_estimadas,
#                     aes(x=factor(delta), y=.data[[dimension]], fill=metodo, colour=metodo)) +
#     geom_hline(yintercept=dimension_real, linetype="dashed", colour="black")
#   if (N == 1) {
#     grafico <- grafico + geom_point(position=position_dodge(0.8), shape=21, stroke=0.7, size=2.5)
#   } else {
#     grafico <- grafico + geom_boxplot(position=position_dodge(0.8))
#   }
#   grafico <- grafico + escalas_colores_metodos() + theme_bw(base_size=12) +
#     theme(legend.position="bottom") +
#     labs(x="Delta", y=if (dimension == "mayor") "Larger estimated intrinsic dimension" else
#       "Smaller estimated intrinsic dimension",
#       fill="Method", colour="Method",
#       caption=paste("Dashed line: true intrinsic dimension =", dimension_real))
#   graficas_dimensiones[[dimension]] <- grafico
#   print(grafico)
# }


# # Detection summaries and diagnostic plots.
# # The indices vary first by separation, then replicate, then method.
# deteccion <- expand.grid(delta=delta_vals, replica=seq_len(N),
#                          metodo=metodos_deteccion, KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
# deteccion$TP <- as.vector(TP)
# deteccion$TN <- as.vector(TN)
# deteccion$FP <- as.vector(FP)
# deteccion$FN <- as.vector(FN)
# dividir <- function(x, total) ifelse(total > 0, x / total, NA_real_)
# deteccion$TPR <- with(deteccion, dividir(TP, TP+FN))
# deteccion$FNR <- with(deteccion, dividir(FN, TP+FN))
# deteccion$TNR <- with(deteccion, dividir(TN, TN+FP))
# deteccion$FPR <- with(deteccion, dividir(FP, TN+FP))
# stopifnot(all(deteccion$TP + deteccion$FN == n_cont),
#           all(deteccion$TN + deteccion$FP == n1+n2))

# # For HDDC, TP and FP are zero, FN equals n_cont, and TN equals n1 + n2.
# # Keep these counts for reference.
# deteccion$detecta_outliers <- !(deteccion$metodo %in% c("HDDC", "HDDC mini-EM"))
# print(subset(deteccion, metodo == "tHDDC ini (10,5)"))
# # TP[, , "TCLUST c=50"]  # Inspect one variant by separation and replicate.

# # Select the detector variants to display.
# metodos_grafico <- c("tHDDC ini (10,5)", "tHDDC fixed (10,5)", "TCLUST c=12", "RLG")
# # To include every detector variant:
# # metodos_grafico <- metodos_deteccion[!(metodos_deteccion %in% c("HDDC", "HDDC mini-EM"))]
# # HDDC provides an untrimmed reference.
# datos_det <- subset(deteccion, metodo %in% metodos_grafico)
# datos_det$metodo <- factor(datos_det$metodo, levels=ordenar_metodos(metodos_grafico))
# resumen_deteccion <- aggregate(datos_det[c("TPR","FNR","TNR","FPR")],
#                                by=datos_det[c("delta","metodo")], FUN=mean)

# # Mean rates for contaminants (left) and inliers (right).
# # Each side sums to one. Negative values position the bars on the left.
# barras <- do.call(rbind, lapply(c("TPR","FNR","TNR","FPR"), function(tasa) {
#   data.frame(delta=resumen_deteccion$delta, metodo=resumen_deteccion$metodo,
#              tipo=tasa, valor=resumen_deteccion[[tasa]])
# }))
# barras$valor[barras$tipo %in% c("TPR","FNR")] <-
#   -barras$valor[barras$tipo %in% c("TPR","FNR")]
# barras$tipo <- factor(barras$tipo, levels=c("TPR","FNR","TNR","FPR"))
# p_deteccion <- ggplot(barras, aes(x=metodo, y=valor, fill=tipo)) +
#   geom_col(width=0.7) + geom_hline(yintercept=0, colour="grey30") +
#   coord_flip() + facet_wrap(~delta, ncol=3, labeller=label_both) +
#   scale_x_discrete(labels=etiquetas_metodos_en) +
#   scale_y_continuous(breaks=seq(-1,1,0.5), labels=function(x) abs(x),
#                      limits=c(-1,1)) +
#   scale_fill_manual(values=c(TPR="#2166AC", FNR="#EF8A62",
#                              TNR="#67A9CF", FPR="#B2182B"),
#                     labels=c(TPR="TP: detected contaminants", FNR="FN: retained contaminants",
#                              TNR="TN: retained uncontaminated observations", FPR="FP: trimmed uncontaminated observations")) +
#   labs(x=NULL, y="Contaminants  <-  Mean rates  ->  Uncontaminated observations", fill=NULL,
#        caption="Each side is normalized separately. HDDC does not perform outlier detection.") +
#   theme_bw(base_size=11) + theme(legend.position="bottom") +
#   guides(fill=guide_legend(nrow=2))
# print(p_deteccion)

# # Between-replicate variability: FNR = 1 - TPR and TNR = 1 - FPR.
# for (tasa in c("TPR","FPR")) {
#   grafico <- ggplot(datos_det, aes(x=factor(delta), y=.data[[tasa]],
#                                    colour=metodo, fill=metodo))
#   if (N == 1) {
#     grafico <- grafico + geom_point(position=position_dodge(0.8), shape=21, stroke=0.7, size=2.5)
#   } else {
#     grafico <- grafico + geom_boxplot(position=position_dodge(0.8), alpha=1)
#   }
#   grafico <- grafico + escalas_colores_metodos() + theme_bw(base_size=12) + theme(legend.position="bottom") +
#     labs(x="Delta", y=if (tasa=="TPR") "True positive rate (TPR)" else
#       "False positive rate (FPR)", colour="Method", fill="Method")
#   print(grafico)
# }
# # Display the optional plots in the current graphics device.

# # Notes
# # - Accuracy uses clue::cl_agreement.
# # - All five tHDDC initializations are recorded.
# # The sensitivity plots display (10,5), (1,1), (5,5) and (15,15).
# # - HDDC and the parallel methods use different resources.

# # Compare computation times across the fitted variants.
# tiempos_comparacion <- list("tHDDC ini (10,5)"=time_catell,
#                             "tHDDC fixed (10,5)"=time_thddc_fixed, "TCLUST c=12"=time_tclust,
#                             "RLG"=time_rlg, "HDDC"=time_hddc, "HDDC mini-EM"=time_hddc_mini)
# df_tiempos_comparacion <- do.call(rbind, lapply(names(tiempos_comparacion), function(m) {
#   data.frame(delta=rep(delta_vals, times=N), replica=rep(seq_len(N), each=D),
#              metodo=m, seconds=as.vector(tiempos_comparacion[[m]]))
# }))
# df_tiempos_comparacion$metodo <- factor(df_tiempos_comparacion$metodo,
#                                         levels=ordenar_metodos(names(tiempos_comparacion)))
# p_tiempos_comparacion <- ggplot(df_tiempos_comparacion,
#                                 aes(x=factor(delta), y=seconds, fill=metodo, colour=metodo)) +
#   geom_boxplot(position=position_dodge(0.8)) + escalas_colores_metodos() +
#   theme_bw(base_size=12) + theme(legend.position="bottom") +
#   labs(x="Delta", y="Elapsed time (seconds)", fill="Method", colour="Method")
# print(p_tiempos_comparacion)
