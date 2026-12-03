# Section S2.1 | Uncontaminated case (Scenario 0)
# Run from the repository root to regenerate the inputs for Figures S2.1 and S2.2.
# For each separation value and replicate, fit nine method and trimming
# configurations to the same uncontaminated sample in 200 dimensions.
# The results table includes aligned classification accuracy and centre errors.
# At completion, the script prints the path to the regenerated workspace.
library(mclust)
library(tclust)
library(HDclassif)
library(doParallel)
library(doRNG)

# Source the repository implementations immediately before the corresponding fit.
ruta_thddc <- file.path("tHDDC", "tHDDC.R")
ruta_tclust <- file.path("scripts", "tclust_paralelizado.R")
stopifnot(file.exists(ruta_thddc), file.exists(ruta_tclust))

# Scenario 0 settings
N <- 30                       
p <- 200
n1 <- 570
n2 <- 380                     # 950 observations in total, all uncontaminated.
delta_vals <- seq(-0.3, 0.3, length.out=7)
D <- length(delta_vals)
q <- c(3, 1)
mu1 <- rep(0, p)
lambda1 <- c(9, 8, 7, rep(0.15, p-q[1]))
lambda2 <- c(5, rep(0.45, p-q[2]))
grupo <- c(rep(1L, n1), rep(2L, n2))

nstart <- 250                  
nstart_hddc <- 250             
threshold <- 0.3
q_max <- 20
restricciones <- c(5, 3)
restr_tclust <- 12             # Eigenvalue-ratio constraint used for TCLUST in Scenario 1.

equal_weights_thddc <- TRUE    # Use equal weights for tHDDC, as in Scenario 1.
equal_weights_tclust <- FALSE  # Estimate TCLUST weights, as in Scenario 1.
nucleos_rlg <- 20              # Number of cores for RLG.

# Both tHDDC variants start at (3, 1). The Cattell variant updates the dimensions.
# RLG uses the true dimensions. HDDC estimates them using Cattell’s method.
configuraciones <- data.frame(
  metodo=c("tHDDC", "tHDDC", "tHDDC fixed", "tHDDC fixed",
           "TCLUST", "TCLUST", "RLG", "RLG", "HDDC"),
  alpha=c(0, 0.05, 0, 0.05, 0, 0.05, 0, 0.05, NA_real_),
  ajuste=c("tHDDC Cattell alpha=0", "tHDDC Cattell alpha=0.05",
           "tHDDC fixed alpha=0", "tHDDC fixed alpha=0.05",
           "TCLUST alpha=0", "TCLUST alpha=0.05",
           "RLG alpha=0", "RLG alpha=0.05", "HDDC")
)

# Generate data and fitting seeds separately so every method sees the same samples.
set.seed(123)
semillas_datos <- matrix(sample.int(10000000, D*N), D, N)
semillas_ajuste <- matrix(sample.int(10000000, D*N), D, N)
resultados <- data.frame()
asignaciones <- list()         # Entry j contains the assignments for results row j.
centros_estimados <- list()    # Each 2-by-p matrix contains the fitted centres aligned with the true groups.
centros_reales <- lapply(delta_vals, function(delta) rbind(mu1, rep(delta,p)))
names(centros_reales) <- as.character(delta_vals)
# Centre field names in the repository implementations.
# Record a warning if fitted centres are unavailable.
campo_media_thddc <- "center"
campo_media_tclust <- "center"


# Simulation loop
for (d in seq_len(D)) {
  delta <- delta_vals[d]
  for (i in seq_len(N)) {
    set.seed(semillas_datos[d,i])
    
    # Generate the two Gaussian clusters as in Scenario 1.
    # Right-multiply by U using the same orientation convention.
    A1 <- matrix(rnorm((p+1)*p), ncol=p)
    U1 <- eigen(cov(A1), symmetric=TRUE)$vectors
    X1 <- matrix(rnorm(n1*p), nrow=n1) %*% diag(sqrt(lambda1)) %*% U1
    X1 <- sweep(X1, 2, mu1, "+")
    
    mu2 <- rep(delta, p)        # The distance between the centres is abs(delta) * sqrt(p).
    A2 <- matrix(rnorm((p+1)*p), ncol=p)
    U2 <- eigen(cov(A2), symmetric=TRUE)$vectors
    X2 <- matrix(rnorm(n2*p), nrow=n2) %*% diag(sqrt(lambda2)) %*% U2
    X2 <- sweep(X2, 2, mu2, "+")
    X <- rbind(X1, X2)
    
    for (j in seq_len(nrow(configuraciones))) {
      metodo <- configuraciones$metodo[j]
      alpha <- configuraciones$alpha[j]
      nombre <- configuraciones$ajuste[j]
      cat("\nDelta:", delta, "| Replica:", i, "/", N, "|", nombre, "\n")
      # Use the same fitting seed across conditions for this sample.
      # Parallel reproducibility also depends on each implementation’s RNG handling.
      # Source each implementation before fitting because helper names can overlap.
      # Set the fitting seed after sourcing the implementation.
      # Time only the fit and extraction of its results.
      if (metodo %in% c("tHDDC", "tHDDC fixed")) source(ruta_thddc)
      if (metodo == "TCLUST") source(ruta_tclust)
      
      set.seed(semillas_ajuste[d,i])
      inicio <- Sys.time()
      
      # Record fit errors and continue with the remaining conditions.
      salida <- tryCatch({
        media <- NULL
        origen_centros <- ""
        if (metodo %in% c("tHDDC", "tHDDC fixed")) {
          fit <- tHDDC_paralelizado_foreach(
            X, q=q, alpha=alpha, nstart=nstart,
            cstep1=2, cstep2=25, nkeep=5,
            equal.weights=equal_weights_thddc, restr.fact=restricciones,
            zero.tol=1e-16, trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
            catell_Y=(metodo == "tHDDC"), catell_threshold=threshold, dim_max=q_max)
          z <- fit$assig
          dimensiones <- fit$q
          if (metodo == "tHDDC fixed") stopifnot(
            length(dimensiones)==2, all(sort(dimensiones)==sort(q)))
          media <- fit[[campo_media_thddc]]
          origen_centros <- paste0("fit$", campo_media_thddc)
        }
        if (metodo == "TCLUST") {
          fit <- tclust(
            X, K=2, alpha=alpha, nstart=nstart,
            cstep1=2, cstep2=25, nkeep=5,
            equal.weights=equal_weights_tclust, restr.fact=restr_tclust,
            zero.tol=1e-16, trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA)
          z <- fit$assig
          dimensiones <- c(NA_real_, NA_real_)
          media <- fit[[campo_media_tclust]]
          origen_centros <- paste0("fit$", campo_media_tclust)
        }
        if (metodo == "RLG") {
          fit <- tclust::rlg(
            X, d=q, alpha=alpha, nstart=nstart,
            niter1=2, niter2=25, nkeep=5, scale=FALSE,
            parallel=nucleos_rlg > 1, n.cores=nucleos_rlg)
          z <- fit$cluster
          dimensiones <- q   # Subspace dimensions supplied to RLG.
          media <- fit$centers
          origen_centros <- "fit$centers (affine subspace centre)"
        }
        if (metodo == "HDDC") {
          fit <- HDclassif::hddc(
            X, K=2, model="AkjBkQkDk", algo="EM",init="mini-em",
            mini.nb=c(nstart,2), nb.rep=1,itermax=25, eps=1e-3,
            d_select="Cattell", threshold=threshold, d_max=q_max,
            scaling=FALSE, mc.cores=1, keepAllRes=FALSE, show=FALSE)
          z <- fit$class
          dimensiones <- fit$d
          media <- fit$mu
          origen_centros <- "fit$mu (EM centres)"
        }
        stopifnot(length(z)==length(grupo), !anyNA(z), all(z %in% 0:2),
                  length(dimensiones)==2)
        # Without trimming, all observations must receive a cluster label.
        if (metodo == "HDDC" || isTRUE(alpha == 0)) stopifnot(all(z != 0))
        # Store centres with clusters in rows and variables in columns.
        centros <- matrix(NA_real_, nrow=2, ncol=p)
        aviso_centros <- ""
        if (is.data.frame(media)) media <- as.matrix(media)
        if (is.matrix(media) && is.numeric(media)) {
          if (all(dim(media)==c(p,2))) media <- t(media)
          if (all(dim(media)==c(2,p)) && all(is.finite(media))) centros <- media
        }
        if (anyNA(centros)) aviso_centros <- paste(
          "Fitted centres unavailable. Check", origen_centros, "for", metodo)
        list(z=z, q=dimensiones, centros=centros,
             origen_centros=origen_centros, aviso_centros=aviso_centros)
      }, error=function(e) e)
      tiempo <- as.numeric(difftime(Sys.time(), inicio, units="secs"))
      doParallel::stopImplicitCluster()
      
      fila <- data.frame(delta=delta, replica=i, metodo=metodo, alpha=alpha,
                         ajuste=nombre, accuracy=NA_real_, ARI=NA_real_,
                         accuracy_retenidos=NA_real_, ARI_retenidos=NA_real_,
                         misclassified=NA_real_, misclassification_rate=NA_real_,
                         misclassified_pct=NA_real_,
                         centro1=NA_real_, centro2=NA_real_,
                         centros_disponibles=FALSE, origen_centros="", aviso_centros="",
                         recorte=NA_real_, q1=NA_real_, q2=NA_real_, tiempo=tiempo,
                         correcto=FALSE, error="")
      z <- rep(NA_integer_, length(grupo))
      centros <- matrix(NA_real_, nrow=2, ncol=p)
      if (inherits(salida, "error")) {
        fila$error <- conditionMessage(salida)
        message("Fit failed: ", fila$error)
      } else {
        z <- salida$z
        dimensiones <- salida$q
        centros <- salida$centros
        # Align cluster labels 1 and 2, keeping 0 as the trimming indicator.
        alternativa <- z
        alternativa[z != 0] <- 3-z[z != 0]
        if (sum(alternativa == grupo) > sum(z == grupo)) {
          z <- alternativa
          dimensiones <- rev(dimensiones)
          centros <- centros[c(2,1),,drop=FALSE]
        }
        retenidos <- z != 0
        fila$accuracy <- mean(z == grupo) # A trimmed observation counts as a classification error.
        fila$ARI <- mclust::adjustedRandIndex(grupo, z)
        fila$recorte <- mean(!retenidos)
        if (any(retenidos)) fila$accuracy_retenidos <- mean(z[retenidos] == grupo[retenidos])
        if (sum(retenidos) > 1) fila$ARI_retenidos <-
          mclust::adjustedRandIndex(grupo[retenidos], z[retenidos])
        fila$misclassified <- sum(z != grupo)
        fila$misclassification_rate <- 1-fila$accuracy
        fila$misclassified_pct <- 100*fila$misclassification_rate
        fila$centros_disponibles <- all(is.finite(centros))
        fila$origen_centros <- salida$origen_centros
        fila$aviso_centros <- salida$aviso_centros
        if (nzchar(fila$aviso_centros)) message(fila$aviso_centros)
        if (fila$centros_disponibles) {
          fila$centro1 <- sqrt(sum((centros[1,]-mu1)^2))
          fila$centro2 <- sqrt(sum((centros[2,]-mu2)^2))
        }
        fila$q1 <- dimensiones[1]
        fila$q2 <- dimensiones[2]
        fila$correcto <- TRUE
        print(table(truth=grupo, estimate=factor(z, levels=0:2)))
      }
      resultados <- rbind(resultados, fila)
      asignaciones[[nrow(resultados)]] <- z
      centros_estimados[[nrow(resultados)]] <- centros
    }
  }
}

# Summarize fits and report failed replicates separately.
# Order methods and sort trimming levels within each method.
orden_metodos_grafico <- c("HDDC", "TCLUST", "RLG", "tHDDC fixed", "tHDDC Cattell")
metodos_grafico <- as.character(configuraciones$metodo)
# The stored method name tHDDC denotes the Cattell variant.
metodos_grafico[metodos_grafico == "tHDDC"] <- "tHDDC Cattell"
stopifnot(all(metodos_grafico %in% orden_metodos_grafico))
alpha_orden <- configuraciones$alpha
alpha_orden[metodos_grafico == "HDDC" & is.na(alpha_orden)] <- 0
indices_orden <- order(match(metodos_grafico, orden_metodos_grafico), alpha_orden)
orden_ajustes <- as.character(configuraciones$ajuste[indices_orden])
stopifnot(!anyDuplicated(orden_ajustes),
          all(as.character(resultados$ajuste) %in% orden_ajustes))
resultados$ajuste <- factor(resultados$ajuste, levels=orden_ajustes)
print(resultados)
exitos <- aggregate(correcto ~ delta + ajuste, data=resultados, FUN=sum)
names(exitos)[3] <- "replicas_correctas"
exitos$replicas_previstas <- N
print(exitos)

validos <- resultados[resultados$correcto, ]
metricas <- c("accuracy", "ARI", "accuracy_retenidos", "ARI_retenidos",
              "recorte", "tiempo", "q1", "q2", "misclassified",
              "misclassification_rate", "misclassified_pct", "centro1", "centro2")
media_valida <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm=TRUE)
if (nrow(validos)) {
  resumen <- aggregate(validos[metricas], by=validos[c("delta","ajuste")],
                       FUN=media_valida)
  print(resumen)
}

# Save a new run separately from the supplied results.
output_dir <- file.path("supplemental_material", "data", "regenerated")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
run_dir <- tempfile("uncontaminated_case_", tmpdir=output_dir)
if (!dir.create(run_dir)) stop("Could not create the run directory.")
results_file <- file.path(run_dir, "uncontaminated_case_results.RData")
save(resultados, configuraciones, asignaciones, centros_estimados, centros_reales,
     semillas_datos, semillas_ajuste, file=results_file)
message("Saved simulation results to ", results_file)
