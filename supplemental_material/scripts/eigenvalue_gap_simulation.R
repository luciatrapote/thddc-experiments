# Section S3.3 | Absence of a clear eigenvalue gap
# From the repository root, select one scenario below and source this file.
# Each contraction factor moves the leading eigenvalues toward the cluster's
# residual variance. Fit HDDC and tHDDC across the Cattell threshold grid.
# Save one row per fit for the two heatmaps in Figures S3.3 to S3.5.

library(mclust)
library(HDclassif)
library(doParallel)
library(doRNG)

# Simulation settings
source(file.path("tHDDC", "tHDDC.R"))

# Choose one scenario and source the script once for each of 1, 2 and 3.
escenarios <- 1
stopifnot(length(escenarios) == 1L, escenarios %in% 1:3)
N <- 30
nstart <- 250
nstart_hddc <- 1L
mini_nb_hddc <- c(250L, 2L)    # HDDC mini-EM: 250 short starts, up to two iterations per start.
# nb.rep controls repetitions of the complete initialization procedure.
delta_vals <- c(-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3)     
factores_gap <- c(1, 0.5, 0.25, 0.1, 0.05, 0.01)
p <- 200
n1 <- 570
n2 <- 380
n_cont_uniformes <- 50
# True dimensions: (3, 1) in Scenario 1 and (10, 5) in Scenarios 2 and 3.
# The lengths of the leading-eigenvalue vectors determine the dimensions.
# Population spectra before contraction.
espectros <- list(
  `1`=list(b=c(0.15,0.45),a=list(c(9,8,7),5)),
  `2`=list(b=c(0.15,0.25),a=list(seq(20,11,length.out=10),seq(15,11,length.out=5))),
  `3`=list(b=c(0.8,0.4),a=list(seq(20,15,length.out=10),seq(18,16,length.out=5)))
)
threshold_vals <- c(0.05, 0.15, 0.25, 0.35, 0.45, 0.55)
# Use the same threshold grid across replicates.
# True cluster labels are used only for evaluation and diagnostics.
q_max <- 20                  # Maximum estimated dimension in all three scenarios.
restricciones <- c(5, 3)
semilla <- 123

# a_gj(t) = b_g + t * (a_gj_original - b_g).
# At t = 1 the original spectrum is retained. At t = 0 each cluster is isotropic.
# Scenario 1: cluster eigengaps are 6.85*t and 4.55*t.
# Scenario 2: cluster eigengaps are 10.85*t and 10.75*t.
# Scenario 3: cluster eigengaps are 14.2*t and 15.6*t.
# The horizontal axis is the smaller of the two population eigengaps.
# Keep the residual variances, centres, sample sizes and uniform contamination fixed across t.
# Fit the data on their original scale to preserve the specified spectra.
stopifnot(N >= 1, all(escenarios %in% 1:3), !anyDuplicated(escenarios),
          all(factores_gap >= 0), all(factores_gap <= 1),
          p > max(vapply(espectros, function(e) max(lengths(e$a)), integer(1))),
          q_max < p, all(threshold_vals > 0 & threshold_vals < 1))

# Fit the fixed-dimension model once per sample because it is independent of the threshold.
configuraciones <- do.call(rbind, lapply(escenarios, function(esc) {
  alphas <- 0.05               # tHDDC trimming level.
  fijos <- data.frame(alpha=alphas, dimension="fija", threshold=NA_real_, metodo="tHDDC")
  estimados <- expand.grid(alpha=alphas, threshold=threshold_vals,
                           KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
  estimados$dimension <- "Cattell"
  estimados$metodo <- "tHDDC"
  hd <- data.frame(alpha=NA_real_, dimension="Cattell",
                   threshold=threshold_vals, metodo="HDDC")
  cc <- rbind(fijos, estimados[names(fijos)], hd[names(fijos)])
  cc$escenario <- esc
  cc$umbral <- ifelse(is.na(cc$threshold), "fija", as.character(cc$threshold))
  cc$ajuste <- ifelse(cc$metodo == "HDDC", "HDDC Cattell (mini-em)",
                      paste0("tHDDC alpha=", cc$alpha, " | ", cc$dimension))
  cc
}))
cat("Planned fits:", N*length(delta_vals)*length(factores_gap)*nrow(configuraciones), "\n")
# Count all requested configurations.
# Random starts give a nominal computational budget.
# EM and hard classification have different costs per start.

# Model fitting and evaluation
ajustar <- function(X, config, q) {
  if (config$metodo == "tHDDC") {
    fit <- tHDDC_paralelizado_foreach(
      X, q=q, alpha=config$alpha, nstart=nstart,
      cstep1=2, cstep2=25, nkeep=5,
      equal.weights=TRUE, restr.fact=restricciones,
      zero.tol=1e-16, trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
      catell_Y=(config$dimension == "Cattell"),
      catell_threshold=if (is.na(config$threshold)) 0.3 else config$threshold, dim_max=q_max)
    z <- as.integer(fit$assig)
    dimensiones <- as.numeric(fit$q)
    if (length(dimensiones) == 0 && config$dimension == "fija") dimensiones <- q
    # For a hard tHDDC fit, compute centres from the final untrimmed assignments.
    # Use the observations assigned to each cluster.
    # Record the source of the centres with the fit.
    centros <- t(vapply(1:2, function(g) {
      if (!any(z == g)) stop("Empty cluster in tHDDC")
      colMeans(X[z == g, , drop=FALSE])
    }, numeric(ncol(X))))
    origen <- "medias de asignaciones HARD retenidas"
  } else {
    fit <- HDclassif::hddc(
      X, K=2, model="AkjBkQkDk", algo="EM", init="mini-em", mini.nb=mini_nb_hddc,
      nb.rep=nstart_hddc, itermax=25, eps=1e-3,
      d_select="Cattell", threshold=config$threshold, d_max=q_max,
      scaling=FALSE, mc.cores=1, keepAllRes=FALSE, show=FALSE)
    z <- as.integer(fit$class)
    dimensiones <- as.numeric(fit$d)
    centros <- as.matrix(fit$mu)  # EM centre estimates.
    if (identical(dim(centros), c(ncol(X), 2L))) centros <- t(centros)
    origen <- "fit$mu de HDDC"
  }
  stopifnot(length(z) == nrow(X), !anyNA(z), all(z %in% 0:2),
            length(dimensiones) == 2, all(is.finite(dimensiones)),
            all(dimensiones >= 0), all(dimensiones < ncol(X)),
            all(dim(centros) == c(2, ncol(X))), all(is.finite(centros)))
  if (config$metodo == "HDDC" || isTRUE(config$alpha == 0)) stopifnot(all(z != 0))
  if (config$dimension == "fija") stopifnot(all(sort(dimensiones) == sort(q)))
  list(z=z, q=dimensiones, centros=centros, origen=origen)
}

dividir <- function(x, y) if (y > 0) x/y else NA_real_
ari <- function(a, z) {
  if (length(a) < 2) return(NA_real_)
  mclust::adjustedRandIndex(a, z)
}
evaluar <- function(salida, verdad, centros_reales, factor_gap, q) {
  z <- salida$z
  limpios <- verdad != 0L       # Zero denotes contamination in the truth and trimming in the fitted labels.
  # Align cluster labels using inliers and keep the trimming label fixed.
  perm <- c(1L, 2L)
  alternativo <- ifelse(z == 0L, 0L, 3L-z)
  if (sum(alternativo[limpios] == verdad[limpios]) >
      sum(z[limpios] == verdad[limpios])) {
    z <- alternativo
    perm <- c(2L, 1L)
  }
  dimensiones <- salida$q[perm]
  centros <- salida$centros[perm, , drop=FALSE]
  error_centro <- unname(sqrt(rowSums((centros-centros_reales)^2)))
  recortados <- z == 0L
  retenidos_buenos <- limpios & !recortados
  TP <- sum(!limpios & recortados)
  FN <- sum(!limpios & !recortados)
  FP <- sum(limpios & recortados)
  TN <- sum(limpios & !recortados)
  # The inlier ARI treats trimmed inliers as an additional class.
  # Inlier accuracy counts each trimmed inlier as a classification error.
  # At zero eigengap, the original subspace is unidentifiable.
  # Record the estimated dimensions and leave exact recovery undefined.
  list(z=z, valores=c(
    accuracy=mean(z[limpios] == verdad[limpios]),
    ARI=ari(verdad[limpios], z[limpios]),
    accuracy_total=mean(z == verdad), ARI_total=ari(verdad, z),
    accuracy_retenidos=dividir(sum(z[retenidos_buenos] == verdad[retenidos_buenos]),
                               sum(retenidos_buenos)),
    ARI_retenidos=ari(verdad[retenidos_buenos], z[retenidos_buenos]),
    q1=dimensiones[1], q2=dimensiones[2],
    q1_cero=as.numeric(dimensiones[1] == 0), q2_cero=as.numeric(dimensiones[2] == 0),
    alguna_q_cero=as.numeric(any(dimensiones == 0)),
    q1_uno=as.numeric(dimensiones[1] == 1), q2_uno=as.numeric(dimensiones[2] == 1),
    q1_infra=if (factor_gap > 0) as.numeric(dimensiones[1] < q[1]) else NA_real_,
    q2_infra=if (factor_gap > 0) as.numeric(dimensiones[2] < q[2]) else NA_real_,
    q1_sobre=if (factor_gap > 0) as.numeric(dimensiones[1] > q[1]) else NA_real_,
    q2_sobre=if (factor_gap > 0) as.numeric(dimensiones[2] > q[2]) else NA_real_,
    error_q1=if (factor_gap > 0) abs(dimensiones[1]-q[1]) else NA_real_,
    error_q2=if (factor_gap > 0) abs(dimensiones[2]-q[2]) else NA_real_,
    q_exactas=if (factor_gap > 0) as.numeric(all(dimensiones == q)) else NA_real_,
    error_centro1=error_centro[1], error_centro2=error_centro[2],
    error_centros=mean(error_centro), recorte_pct=100*mean(recortados),
    TP=TP, FN=FN, FP=FP, TN=TN,
    TPR_pct=100*dividir(TP, TP+FN), FNR_pct=100*dividir(FN, TP+FN),
    FPR_pct=100*dividir(FP, FP+TN), TNR_pct=100*dividir(TN, FP+TN),
    precision_outliers_pct=100*dividir(TP, TP+FP)))
}

# Generate samples and fit each configuration.
set.seed(semilla)
semillas_datos <- sample.int(10000000, N)
semillas_ajuste <- sample.int(10000000, N)
resultados <- data.frame()
asignaciones <- list()         # Aligned assignments indexed by the corresponding results row.
metricas <- c("accuracy", "ARI", "accuracy_total", "ARI_total",
              "accuracy_retenidos", "ARI_retenidos", "q1", "q2",
              "error_q1", "error_q2", "q_exactas", "error_centro1",
              "error_centro2", "error_centros", "recorte_pct", "TP", "FN",
              "FP", "TN", "TPR_pct", "FNR_pct", "FPR_pct", "TNR_pct",
              "precision_outliers_pct", "q1_cero", "q2_cero", "alguna_q_cero",
              "q1_uno", "q2_uno", "q1_infra", "q2_infra", "q1_sobre", "q2_sobre")

# Descriptive eigengap diagnostics using true inlier memberships.
# Fit the clustering models independently of these diagnostics.
# Select the last j with gap_j / max(gaps) > threshold and lambda[j+1] > 1e-8.
# Use the full spectrum for this descriptive rule.
# The fitting routines apply their own filters and dimension limits.
# For a flat population spectrum the normalized gap is undefined.
# Interpret the diagnostic separately from the internal tHDDC Cattell calculation.
perfil_espectral <- function(lambda, q_real, tau) {
  lambda <- sort(lambda, decreasing=TRUE)
  saltos <- pmax(0, -diff(lambda))
  maximo <- max(saltos)
  if (maximo <= .Machine$double.eps*max(1, max(abs(lambda)))) {
    return(c(salto_borde=lambda[q_real]-lambda[q_real+1],
             salto_normalizado=NA_real_, q_diagnostico=NA_real_))
  }
  razones <- saltos/maximo
  candidatos <- which(razones > tau & lambda[-1] > 1e-8)
  c(salto_borde=lambda[q_real]-lambda[q_real+1],
    salto_normalizado=razones[q_real],
    q_diagnostico=if (length(candidatos)) max(candidatos) else 0)
}
diagnostico_cattell <- data.frame()

for (i in seq_len(N)) {
  set.seed(semillas_datos[i])
  # Right-multiply the scaled scores by the orientation matrix U.
  U1 <- eigen(cov(matrix(rnorm((p+1)*p), ncol=p)), symmetric=TRUE)$vectors
  Z1 <- matrix(rnorm(n1*p), nrow=n1)
  U2_independiente <- eigen(cov(matrix(rnorm((p+1)*p), ncol=p)), symmetric=TRUE)$vectors
  Z2 <- matrix(rnorm(n2*p), nrow=n2)
  Xcont <- matrix(runif(n_cont_uniformes*p, -2, 2), ncol=p)
  
  for (esc in escenarios) {
    b <- espectros[[as.character(esc)]]$b
    a_original <- espectros[[as.character(esc)]]$a
    q <- as.integer(lengths(a_original))
    # Draw independent orientations in Scenarios 1 and 2, and share the orientation in Scenario 3.
    U2 <- if (esc==3) U1 else U2_independiente
    for (delta in delta_vals) for (t in factores_gap) {
      lambda1 <- c(b[1]+t*(a_original[[1]]-b[1]), rep(b[1], p-q[1]))
      lambda2 <- c(b[2]+t*(a_original[[2]]-b[2]), rep(b[2], p-q[2]))
      gap1 <- min(lambda1[seq_len(q[1])])-b[1]
      gap2 <- min(lambda2[seq_len(q[2])])-b[2]
      centros_reales <- rbind(rep(0, p), rep(delta, p))
      X1 <- sweep(Z1, 2, sqrt(lambda1), "*") %*% U1
      X2 <- sweep(Z2, 2, sqrt(lambda2), "*") %*% U2
      X2 <- sweep(X2, 2, centros_reales[2, ], "+")
      
      # Fit all thresholds to the same sample within each scenario setting.
      ev_muestra <- list(eigen(cov(X1), symmetric=TRUE, only.values=TRUE)$values,
                         eigen(cov(X2), symmetric=TRUE, only.values=TRUE)$values)
      for (g in 1:2) for (tau in threshold_vals) {
        poblacion <- perfil_espectral(if (g == 1) lambda1 else lambda2, q[g], tau)
        muestra <- perfil_espectral(ev_muestra[[g]], q[g], tau)
        diagnostico_cattell <- rbind(diagnostico_cattell, data.frame(
          escenario=esc, replica=i, delta=delta, factor_gap=t, gap=min(gap1, gap2), grupo=g,
          threshold=tau, gap_poblacional=unname(poblacion[1]),
          salto_normalizado_poblacional=unname(poblacion[2]),
          q_diagnostico_poblacional=unname(poblacion[3]),
          gap_muestral=unname(muestra[1]), salto_normalizado_muestral=unname(muestra[2]),
          q_diagnostico_muestral=unname(muestra[3])))
      }
      
      n_cont <- n_cont_uniformes
      X <- rbind(X1, X2, Xcont)
      verdad <- c(rep(1L, n1), rep(2L, n2), rep(0L, n_cont))
      configs <- configuraciones[configuraciones$escenario == esc, ]
      for (j in seq_len(nrow(configs))) {
        config <- configs[j, ]
        cat("\nScenario", esc, "| replica", i, "/", N, "| delta", delta,
            "| factor", t, "| gap", min(gap1, gap2), "| threshold", config$umbral, "|", config$ajuste, "\n")
        set.seed(semillas_ajuste[i])
        inicio <- Sys.time()
        avisos <- character()
        salida <- tryCatch(withCallingHandlers({
          fit <- ajustar(X, config, q)
          ev <- evaluar(fit, verdad, centros_reales, t, q)
          list(evaluacion=ev, origen=fit$origen)
        }, warning=function(w) {
          avisos <<- c(avisos, conditionMessage(w))
          invokeRestart("muffleWarning")
        }), error=function(e) e)
        tiempo <- as.numeric(difftime(Sys.time(), inicio, units="secs"))
        doParallel::stopImplicitCluster()
        fila <- data.frame(escenario=esc, delta=delta, factor_gap=t,
                           gap1=gap1, gap2=gap2, gap=min(gap1, gap2),
                           gap_relativo=min(gap1/b[1], gap2/b[2]),
                           replica=i, metodo=config$metodo, alpha=config$alpha,
                           q1_real=q[1], q2_real=q[2],
                           inicializacion=if (config$metodo=="HDDC") "mini-em" else "tHDDC original",
                           dimension=config$dimension, ajuste=config$ajuste,
                           threshold=config$threshold, umbral=config$umbral,
                           tiempo=tiempo, correcto=FALSE, error="",
                           avisos=paste(unique(avisos), collapse=" | "),
                           origen_centros="", stringsAsFactors=FALSE)
        for (m in metricas) fila[[m]] <- NA_real_
        z <- rep(NA_integer_, nrow(X))
        if (inherits(salida, "error")) {
          fila$error <- conditionMessage(salida)
          message("Fit failed: ", fila$error)
        } else {
          fila$correcto <- TRUE  # Valid fit returned.
          fila$origen_centros <- salida$origen
          for (m in metricas) fila[[m]] <- unname(salida$evaluacion$valores[m])
          z <- salida$evaluacion$z
          cat("ARI:", round(fila$ARI, 3), "| accuracy:", round(fila$accuracy, 3),
              "| q:", fila$q1, fila$q2, "\n")
        }
        if (length(avisos)) message("Warnings: ", fila$avisos)
        resultados <- rbind(resultados, fila)
        asignaciones[[nrow(resultados)]] <- z
      }
    }
  }
}

# Summarize simulation outcomes.
# Compute pointwise Monte Carlo intervals across independent replicates.
# Eigengap levels are paired within a replicate.
# Interpret the intervals as pointwise summaries for each setting.
claves <- c("escenario", "delta", "factor_gap", "gap", "ajuste", "umbral")
exitos <- aggregate(resultados["correcto"], resultados[claves], sum)
names(exitos)[names(exitos) == "correcto"] <- "replicas_correctas"
exitos$replicas_previstas <- N
exitos$fallos <- N-exitos$replicas_correctas
exitos$fallos_pct <- 100*exitos$fallos/N
print(exitos)
print(subset(resultados, !correcto, select=c(escenario, delta, gap, umbral, ajuste, error)))

validos <- resultados[resultados$correcto, ]
resumen <- data.frame()
if (nrow(validos)) {
  grupos <- split(validos, interaction(validos[claves], drop=TRUE))
  resumen <- do.call(rbind, lapply(grupos, function(dd) {
    do.call(rbind, lapply(c(metricas, "tiempo"), function(m) {
      x <- dd[[m]][is.finite(dd[[m]])]
      nn <- length(x)
      media <- if (nn) mean(x) else NA_real_
      se <- if (nn > 1) sd(x)/sqrt(nn) else NA_real_
      margen <- if (nn > 1) qt(0.975, df=nn-1)*se else NA_real_
      cbind(dd[1, claves, drop=FALSE], data.frame(metrica=m, n_validos=nn,
                                                  media=media, se=se, inferior=media-margen, superior=media+margen))
    }))
  }))
  rownames(resumen) <- NULL
}

# Paired differences between Cattell and fixed-dimension tHDDC at the same alpha.
# Match each estimated-dimension fit to its fixed-dimension fit on the same sample.
# A negative accuracy or ARI difference favours the fixed-dimension fit.
base <- subset(resultados, metodo == "tHDDC" & dimension == "fija")
catell <- subset(resultados, metodo == "tHDDC" & dimension == "Cattell")
claves_par <- c("escenario", "delta", "factor_gap", "gap", "replica", "alpha")
pares <- merge(catell, base[c(claves_par, "correcto", "ARI", "accuracy", "error_centros")],
               by=claves_par, suffixes=c("", "_fija"), all.x=TRUE, sort=FALSE)
pares$par_valido <- pares$correcto & !is.na(pares$correcto_fija) & pares$correcto_fija
for (m in c("ARI", "accuracy", "error_centros")) {
  pares[[paste0("diferencia_", m)]] <- ifelse(pares$par_valido,
                                              pares[[m]]-pares[[paste0(m, "_fija")]], NA_real_)
}
diferencias_pareadas <- pares[c(claves_par, "threshold", "ajuste", "par_valido",
                                "diferencia_ARI", "diferencia_accuracy", "diferencia_error_centros")]

# Export the columns used by the companion plotting script.
run_dir <- file.path("supplemental_material", "data", "regenerated")
dir.create(run_dir, recursive=TRUE, showWarnings=FALSE)
results_file <- file.path(run_dir, sprintf("eigenvalue_gap_scen%d_results.RData", escenarios))
local({
  results_columns <- c("escenario", "delta", "gap", "replica", "metodo", "alpha",
                       "dimension", "umbral", "correcto", "q_exactas", "accuracy")
  resultados <- resultados[, results_columns, drop=FALSE]
  save(resultados, file=results_file)
})
message("Saved the fit results to ", results_file)
