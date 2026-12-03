# Section S3.4 | Contamination close to a cluster-specific approximating subspace
# Run from the repository root to regenerate the inputs for Figures S3.6 and S3.7.
# In this modification of Scenario 1, 15 outliers are concentrated near the
# subspace of cluster 2 and 35 are uniform. Vary the distance from the centre
# of the concentrated outliers to the true centre of cluster 2.
# The separate plotting script reads the fit summaries saved at the end.

library(mclust)
library(tclust)
library(HDclassif)
library(doParallel)
library(doRNG)
# Repository implementations are sourced before fitting each method.
ruta_thddc <- file.path("tHDDC", "tHDDC.R")
ruta_tclust <- file.path("scripts", "tclust_paralelizado.R")
# Scenario 1 settings
N <- 30
p <- 200
n1 <- 570
n2 <- 380                    # 570 + 380 + 15 + 35 = 1000
n_concentrados <- 15
n_uniformes <- 35
n_cont <- n_concentrados + n_uniformes
q <- c(3, 1)
delta <- 0.5
distancias <- c(20, 25, 30, 40, 50)  # Distance from the concentrated contamination centre to the cluster 2 centre.
alpha_real <- n_cont / (n1 + n2 + n_cont)
stopifnot(is.finite(alpha_real), alpha_real > 0, alpha_real < 1)
nstart <- 250
nstart_hddc <- 250             # Short starts for HDDC mini-EM.
threshold <- 0.3
q_max <- 20
restricciones <- c(5, 3)
restr_tclust <- 12            # The global population eigenvalue ratio is 60.
metodos <- c("tHDDC fijo", "tHDDC Cattell", "TCLUST", "RLG", "HDDC")
# The trimming methods use the true contamination fraction. HDDC uses all observations.
configuraciones <- data.frame(
  metodo = metodos,
  alpha = c(rep(alpha_real, 4), NA_real_)
)
configuraciones$nombre <- ifelse(
  configuraciones$metodo == "HDDC",
  "HDDC",
  paste(configuraciones$metodo,
        paste0("alpha real (", round(100 * alpha_real, 3), "%)"))
)
print(configuraciones)

sd_paralela <- sqrt(1.5)
sd_perpendicular <- sqrt(0.45)

mu1 <- rep(0, p)
mu2 <- rep(delta, p)
lambda1 <- c(9, 8, 7, rep(0.15, p - q[1]))
lambda2 <- c(5, rep(0.45, p - q[2]))
grupo <- c(rep(1, n1), rep(2, n2), rep(0, n_cont))
limpios <- grupo != 0
concentrados <- seq_along(grupo) > n1+n2 & seq_along(grupo) <= n1+n2+n_concentrados
uniformes <- seq_along(grupo) > n1+n2+n_concentrados
medias_reales <- rbind(mu1, mu2) # Rows correspond to clusters and columns to coordinates.
stopifnot(all(distancias > 2*max(lambda1)))
# Each distance exceeds twice the largest cluster 1 eigenvalue.

# Fields containing the centres returned by the repository implementations.
campo_media_thddc <- "center"
campo_media_tclust <- "center"
medias_estimadas <- list()      # Entry j contains the aligned centres for results row j.
comparacion_medias <- data.frame()

# Normalize fitted centre matrices to two rows and p columns.
matriz_medias <- function(x) {
  if (is.null(x) || !is.matrix(x)) return(NULL)
  if (all(dim(x) == c(p, 2))) x <- t(x)
  if (!all(dim(x) == c(2, p)) || any(!is.finite(x))) return(NULL)
  x
}

set.seed(123)
semillas_datos <- sample.int(10000000, N)
semillas_ajuste <- sample.int(10000000, N)
resultados_contaminacion <- data.frame()
# List entries use the row order of resultados_contaminacion.
ajustes_contaminacion <- list()
tablas_contaminacion <- list()

# Generate samples for each replicate.
for (i in seq_len(N)) {
  set.seed(semillas_datos[i])
  U2 <-diag(p)
  U1 <- qr.Q(qr(matrix(rnorm(p * p), p, p)))
  Z1 <- matrix(rnorm(n1 * p), n1, p)
  Z2 <- matrix(rnorm(n2 * p), n2, p)
  Zcont <- matrix(rnorm(n_concentrados * p), n_concentrados, p)
  Xuniforme <- matrix(runif(n_uniformes*p, -2, 2), nrow=n_uniformes)
  
  X1 <- sweep(Z1, 2, sqrt(lambda1), "*") %*% t(U1)
  X2 <- sweep(Z2, 2, sqrt(lambda2), "*") %*% diag(p)
  X1 <- sweep(X1, 2, mu1, "+")
  X2 <- sweep(X2, 2, mu2, "+")
  
  # Move the same cloud of concentrated contaminants across the five distances.
  sd_cont <- c(rep(sd_paralela, q[2]), rep(sd_perpendicular, p - q[2]))
  ruido <- sweep(Zcont, 2, sd_cont, "*") %*% diag(p)
  
  # Unit direction in the approximating subspace of cluster 2.
  direccion_cont <- rowSums(U2[, seq_len(q[2]), drop=FALSE]) / sqrt(q[2])
  for (distancia in distancias) {
    centro_cont <- mu2+ distancia * direccion_cont
    Xcont <- sweep(ruido, 2, centro_cont, "+")
    X <- rbind(X1, X2, Xcont, Xuniforme)
    distancia_real <- sqrt(sum((centro_cont-mu2)^2))
    cat("\nReplicate:", i, "| Outlier-centre distance:", distancia_real, "\n")
    
    
    # Fit each method to the same sample.
    for (j in seq_len(nrow(configuraciones))) {
      metodo <- configuraciones$metodo[j]
      alpha <- configuraciones$alpha[j]
      nombre <- configuraciones$nombre[j]
      cat("Fit:", nombre, "\n")
      if (metodo %in% c("tHDDC fijo", "tHDDC Cattell")) source(ruta_thddc)
      if (metodo == "TCLUST") source(ruta_tclust)
      set.seed(semillas_ajuste[i])
      inicio <- Sys.time()
      
      if (metodo %in% c("tHDDC fijo", "tHDDC Cattell")) {
        ajuste <- tHDDC_paralelizado_foreach(
          X, q=q, alpha=alpha, nstart=nstart,
          cstep1=10, cstep2=75, nkeep=5,
          equal.weights=FALSE, restr.fact=restricciones,
          zero.tol=1e-16, trace=0, opt="HARD",
          sol_ini_p=FALSE, sol_ini=NA,
          catell_Y=metodo=="tHDDC Cattell",
          catell_threshold=threshold, dim_max=q_max)
        z <- ajuste$assig
        print(ajuste$center)
        q_estimado <- ajuste$q
        objetivo <- ajuste$obj
      }
      
      if (metodo == "TCLUST") {
        ajuste <- tclust(
          X, K=2, alpha=alpha, nstart=nstart,
          cstep1=10, cstep2=75, nkeep=5,
          equal.weights=FALSE, restr.fact=restr_tclust,
          zero.tol=1e-16, trace=0, opt="HARD",
          sol_ini_p=FALSE, sol_ini=NA)
        z <- ajuste$assig
        q_estimado <- c(NA_real_, NA_real_)
        objetivo <- ajuste$obj
      }
      
      if (metodo == "RLG") {
        ajuste <- tclust::rlg(
          X, d=q, alpha=alpha, nstart=nstart,
          niter1=10, niter2=75, nkeep=5, scale=FALSE, parallel=FALSE)
        z <- ajuste$cluster
        q_estimado <- ajuste$dimensions
        objetivo <- ajuste$obj
      }
      
      if (metodo == "HDDC") {
        ajuste <- HDclassif::hddc(
          X, K=2, model="AkjBkQkDk", algo="EM", init="mini-em",
          mini.nb=c(nstart_hddc,10), nb.rep=1, itermax=75, eps=1e-3,
          d_select="Cattell", threshold=threshold, d_max=q_max,
          scaling=FALSE, mc.cores=1, keepAllRes=FALSE, show=FALSE)
        z <- ajuste$class
        q_estimado <- ajuste$d
        objetivo <- ajuste$loglik
      }
      tiempo <- as.numeric(difftime(Sys.time(), inicio, units="secs"))
      
      # Extract the centres returned by the fit before aligning cluster labels.
      media_interna <- NULL
      if (metodo %in% c("tHDDC fijo", "tHDDC Cattell"))
        media_interna <- ajuste[[campo_media_thddc]]
      if (metodo == "TCLUST") media_interna <- ajuste[[campo_media_tclust]]
      if (metodo == "HDDC") media_interna <- ajuste$mu
      if (metodo == "RLG") media_interna <- ajuste$centers
      media_interna <- matriz_medias(media_interna)
      aviso_medias <- ""
      if (is.null(media_interna)) {
        aviso_medias <- paste("Could not extract the centre matrix for",metodo,
                              "- check names(ajuste) and the configured centre fields")
        warning(aviso_medias)
      }
      orden_grupos <- 1:2
      
      # Choose the label permutation that maximizes agreement on the inliers.
      stopifnot(length(z)==length(grupo), !anyNA(z), all(z %in% 0:2),
                length(q_estimado)==2)
      z_alternativa <- z
      z_alternativa[z != 0] <- 3 - z[z != 0]
      if (sum(z_alternativa[limpios] == grupo[limpios]) >
          sum(z[limpios] == grupo[limpios])) {
        z <- z_alternativa
        q_estimado <- rev(q_estimado)
        orden_grupos <- c(2,1)
      }
      medias_alineadas <- matrix(NA_real_, 2, p)
      error_media <- c(NA_real_, NA_real_)
      if (!is.null(media_interna)) {
        medias_alineadas <- media_interna[orden_grupos, , drop=FALSE]
        error_media <- sqrt(rowSums((medias_alineadas-medias_reales)^2))
      }
      tabla <- table(real = factor(grupo, levels = 0:2),
                     estimado = factor(z, levels = 0:2))
      print(tabla)
      
      # Compute partition diagnostics from assigned observations using their means and PCA.
      # These diagnostics include retained contaminants and are reported separately from model parameters.
      error_centro <- error_subespacio <- c(NA_real_, NA_real_)
      orientaciones <- list(U1, U2)
      centros <- list(mu1, mu2)
      for (k in 1:2) {
        Xk <- X[z == k, , drop = FALSE]
        if (nrow(Xk) <= q[k]) next
        error_centro[k] <- sqrt(sum((colMeans(Xk) - centros[[k]])^2))
        V <- eigen(cov(Xk), symmetric = TRUE)$vectors[, seq_len(q[k]), drop = FALSE]
        Q <- orientaciones[[k]][, seq_len(q[k]), drop = FALSE]
        error_subespacio[k] <- sqrt(max(0, 1 - sum(crossprod(Q, V)^2) / q[k]))
      }
      
      resultados_contaminacion <- rbind(resultados_contaminacion, data.frame(
        replica = i, distancia = distancia_real, metodo = metodo,
        alpha = alpha, nombre = nombre, n_recortados = sum(z == 0),
        TP = sum(!limpios & z == 0), TN = sum(limpios & z != 0),
        FP = sum(limpios & z == 0), FN = sum(!limpios & z != 0),
        # Accuracy on all inliers, with trimmed inliers counted as errors.
        accuracy = mean(z[limpios] == grupo[limpios]),
        accuracy_total = mean(z == grupo),
        accuracy_retenidos = if (any(z != 0))
          mean(z[z != 0] == grupo[z != 0]) else NA_real_,
        accuracy_retenidos_no_contaminantes = if (any(limpios & z != 0))
          mean(z[limpios & z != 0] == grupo[limpios & z != 0]) else NA_real_,
        ARI = adjustedRandIndex(grupo[limpios], z[limpios]),
        # A true positive is a contaminant identified by trimming.
        # For untrimmed HDDC, TPR is zero and TNR is one.
        TPR = mean(z[!limpios] == 0),
        TNR = mean(z[limpios] != 0),
        FPR = mean(z[limpios] == 0),
        TPR_concentrados = if (metodo == "HDDC") NA_real_ else mean(z[concentrados]==0),
        TPR_uniformes = if (metodo == "HDDC") NA_real_ else mean(z[uniformes]==0),
        recorte = mean(z == 0), q1 = q_estimado[1], q2 = q_estimado[2],
        centro1 = error_media[1], centro2 = error_media[2],
        centro_recon1 = error_centro[1], centro_recon2 = error_centro[2],
        grupo_original_1 = orden_grupos[1], grupo_original_2 = orden_grupos[2],
        medias_disponibles = !is.null(media_interna), aviso_medias = aviso_medias,
        tipo_centro = if (metodo == "RLG") "Affine-subspace centre" else "Model mean",
        subespacio1 = error_subespacio[1], subespacio2 = error_subespacio[2],
        objetivo = objetivo, tiempo = tiempo
      ))
      id <- nrow(resultados_contaminacion)
      medias_estimadas[[id]] <- medias_alineadas
      if (metodo != "RLG") {
        comparacion_medias <- rbind(comparacion_medias, data.frame(
          id=id, replica=i, distancia=distancia_real, metodo=metodo, alpha=alpha,
          nombre=nombre, grupo=rep(1:2, each=p), coordenada=rep(seq_len(p),2),
          real=as.vector(t(medias_reales)), estimada=as.vector(t(medias_alineadas))
        ))
      }
      ajustes_contaminacion[[nrow(resultados_contaminacion)]] <- ajuste
      tablas_contaminacion[[nrow(resultados_contaminacion)]] <- tabla
    } # End of the method loop.
  }
}

# Save the results table separately from the supplied data.
output_dir <- file.path("supplemental_material", "data", "regenerated")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
results_file <- file.path(output_dir, "subspace_contamination_results.RData")
save(resultados_contaminacion, file=results_file)
message("Saved the fit summaries to ", results_file)
