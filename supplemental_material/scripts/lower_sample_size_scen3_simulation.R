# Section S2.2 | Lower sample sizes and degeneracy issues | Scenario 3
# Run from the repository root. Each sample has 100 observations in 200 dimensions.
# The sample contains 57 and 38 Gaussian observations and five uniform outliers.
# Fit nine method settings to each of 30 replicates at seven separation values.
# Each run saves its table in data/regenerated/ under supplemental_material/.
# Use the companion plotting script for Figure S2.3.
library(mclust)
library(tclust)
library(HDclassif)
library(doParallel)
library(doRNG)

# Simulation parameters
ruta_thddc <- file.path("tHDDC", "tHDDC.R")
ruta_tclust <- file.path("scripts", "tclust_paralelizado.R")
N <- 30        # Replicates per separation value.
p <- 200
n1 <- 57
n2 <- 38
n_cont <- 5
n <- n1 + n2 + n_cont
delta_vals <- c(-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3)
q <- c(10, 5)
lambda1 <- c(seq(20, 15, length.out=q[1]), rep(0.8, p - q[1]))
lambda2 <- c(seq(18, 16, length.out=q[2]), rep(0.4, p - q[2]))
alpha_vals <- c(0.05, 0.10)  # Trimming levels for the contaminated scenarios.
nstart <- 500                   # Random starts per fit.
nstart_hddc <- 500              # HDDC initialization setting.
cstep1 <- 5
cstep2 <- 75
nkeep <- 5
threshold <- 0.3
q_max <- 40
restricciones <- c(5, 3)
#restricciones <- c(3, 2)
restr_tclust <- 12              # TCLUST eigenvalue-ratio constraint.
equal_weights_thddc <- TRUE     # Use equal tHDDC weights for the 60:40 inlier mixture.
equal_weights_tclust <- FALSE
nucleos_rlg <- 1                # Number of cores for RLG.
campo_media_thddc <- "center"   # Name of the centre field returned by tHDDC.
campo_media_tclust <- "center"
metodos <- c("tHDDC fijo", "tHDDC Cattell", "TCLUST", "RLG", "HDDC")
configuraciones <- data.frame(
  metodo = c(rep(metodos[1:4], each=2), "HDDC"),
  alpha = c(rep(alpha_vals, 4), NA_real_))
configuraciones$nombre <- c(
  paste(configuraciones$metodo[1:8], "alpha =", configuraciones$alpha[1:8]), "HDDC")


# Allocate result tables and per-fit diagnostics.
resultados_pn_scen3 <- data.frame()
ajustes_pn_scen3 <- list()   # Entry j corresponds to row j in the results table.
grupo <- c(rep(1L,n1), rep(2L,n2), rep(0L,n_cont))
limpios <- grupo != 0
stopifnot(file.exists(path.expand(ruta_thddc)),
          file.exists(path.expand(ruta_tclust)))

# Store fitted centres with one row per cluster and one column per variable.
pn_centros <- function(x) {
  if (!is.matrix(x)) return(NULL)
  if (all(dim(x) == c(p, 2))) x <- t(x)
  if (!all(dim(x) == c(2,p)) || any(!is.finite(x))) return(NULL)
  x
}
# Generate the samples and fit the methods.
for (i in seq_len(N)) {
  # The replicate seed is independent of the number of replicates and the grid size.
  semilla_datos <- 123L + 100000L * i + n
  semilla_ajuste <- 50000000L + 100000L * i + n
  set.seed(semilla_datos)
  mu1 <- rep(0,p)
  # Right-multiply by U to obtain the population orientation.
  # The columns of t(U) are the population eigenvectors.
  A1 <- matrix(rnorm((p+1)*p), ncol=p)
  U1 <- eigen(cov(A1), symmetric=TRUE)$vectors
  X1 <- sweep(matrix(rnorm(n1*p), n1,p), 2,sqrt(lambda1),"*") %*% U1
  # Both clusters share the same orientation in Scenario 3.
  U2 <- U1
  X2_centrado <- sweep(matrix(rnorm(n2*p), n2,p), 2,sqrt(lambda2),"*") %*% U2
  # Reuse the uniform contaminants across separation values within a replicate.
  X_cont <- matrix(runif(n_cont*p, -2, 2), nrow=n_cont, ncol=p)
  for (delta in delta_vals) {
    mu2 <- rep(delta,p)
    X2 <- sweep(X2_centrado, 2,mu2,"+")
    X <- rbind(X1,X2,X_cont)
    centros_reales <- rbind(mu1,mu2)
    for (j in seq_len(nrow(configuraciones))) {
      metodo <- configuraciones$metodo[j]
      alpha <- configuraciones$alpha[j]
      nombre <- configuraciones$nombre[j]
      cat("\nn =",n,"| replica",i,"/",N,"| delta =",delta,"|",nombre,"\n")
      avisos <- character()
      inicio <- Sys.time()
      salida <- tryCatch(withCallingHandlers({
        # Source the method implementation before fitting.
        if (metodo %in% c("tHDDC fijo","tHDDC Cattell")) source(ruta_thddc)
        if (metodo == "TCLUST") source(ruta_tclust)
        set.seed(semilla_ajuste)
        media <- NULL
        if (metodo %in% c("tHDDC fijo","tHDDC Cattell")) {
          fit <- tHDDC_paralelizado_foreach(X,q=q,alpha=alpha,nstart=nstart,
                                            cstep1=cstep1,cstep2=cstep2,nkeep=nkeep,equal.weights=equal_weights_thddc,
                                            restr.fact=restricciones,zero.tol=1e-16,trace=0,opt="HARD",
                                            sol_ini_p=FALSE,sol_ini=NA,catell_Y=metodo=="tHDDC Cattell",
                                            catell_threshold=threshold,dim_max=q_max)
          z <- fit$assig; dimensiones <- fit$q; objetivo <- fit$obj
          media <- fit[[campo_media_thddc]]
        }
        # if (metodo == "TCLUST") {
        #   fit <- tclust(X,K=2,alpha=alpha,nstart=nstart,cstep1=cstep1,cstep2=cstep2,
        #                 nkeep=nkeep,equal.weights=equal_weights_tclust,restr.fact=restr_tclust,
        #                 zero.tol=1e-16,trace=0,opt="HARD",sol_ini_p=FALSE,sol_ini=NA)
        #   z <- fit$assig; dimensiones <- c(NA_real_,NA_real_); objetivo <- fit$obj
        #   media <- fit[[campo_media_tclust]]
        # }
        if (metodo == "TCLUST") {fit <- tclust::tclust(X, k = 2, alpha = alpha, nstart = nstart,
                                                       niter1 = cstep1, niter2 = cstep2, nkeep = nkeep, equal.weights = equal_weights_tclust,
                                                       restr = "eigen", restr.fact = restr_tclust, opt = "HARD", center = FALSE, scale = FALSE,
                                                       parallel = FALSE, drop.empty.clust = FALSE, zero_tol = 1e-16, trace = 0 )
        z <- fit$cluster; dimensiones <- c(NA_real_, NA_real_); objetivo <- fit$obj; media <- fit$centers
        }
        if (metodo == "RLG") {
          fit <- tclust::rlg(X,d=q,alpha=alpha,nstart=nstart,niter1=cstep1,
                             niter2=cstep2,nkeep=nkeep,scale=FALSE,parallel=nucleos_rlg>1,n.cores=nucleos_rlg)
          z <- fit$cluster; dimensiones <- fit$dimensions; objetivo <- fit$obj
          media <- fit$centers
        }
        if (metodo == "HDDC") {
          fit <- HDclassif::hddc(X,K=2,model="AkjBkQkDk",algo="EM",init="mini-em",
                                 mini.nb=c(nstart,cstep1), nb.rep=1,itermax=cstep2,
                                 eps=1e-3,d_select="Cattell", threshold=threshold,
                                 d_max=q_max,scaling=FALSE,mc.cores=1,
                                 keepAllRes=FALSE,show=FALSE)
          z <- fit$class; dimensiones <- fit$d; objetivo <- fit$loglik
          media <- fit$mu
        }
        stopifnot(length(z)==n,!anyNA(z),all(z %in% 0:2),length(dimensiones)==2,
                  length(objetivo)==1,is.finite(objetivo))
        if (metodo != "TCLUST") stopifnot(all(is.finite(dimensiones)),
                                          all(dimensiones >= 1),all(dimensiones < p),all(dimensiones == floor(dimensiones)))
        if (metodo=="HDDC" || isTRUE(alpha==0)) stopifnot(all(z != 0))
        if (!all(1:2 %in% z)) stop("The fit did not return two nonempty groups")
        centros <- pn_centros(media)
        list(fit=fit,z=z,q=dimensiones,objetivo=objetivo,centros=centros)
      },warning=function(w) {
        avisos <<- c(avisos,conditionMessage(w)); invokeRestart("muffleWarning")
      }),error=function(e)e)
      tiempo <- as.numeric(difftime(Sys.time(),inicio,units="secs"))
      # Explicit worker clusters are managed by the fitting functions.
      # A fitting function that starts workers must also release them.
      doParallel::stopImplicitCluster()
      fila <- data.frame(escenario=3,n=n,p=p,n1=n1,n2=n2,n_cont=n_cont,
                         replica=i,delta=delta,metodo=metodo,alpha=alpha,nombre=nombre,
                         accuracy=NA_real_,ARI=NA_real_,accuracy_retenidos=NA_real_,ARI_retenidos=NA_real_,
                         accuracy_total=NA_real_,ARI_total=NA_real_,
                         misclassified=NA_real_,misclassified_total=NA_real_,
                         misclassification_rate=NA_real_,misclassification_rate_total=NA_real_,
                         misclassification_rate_retenidos=NA_real_,
                         TP=NA_real_,TN=NA_real_,FP=NA_real_,FN=NA_real_,
                         TPR=NA_real_,FPR=NA_real_,TNR=NA_real_,FNR=NA_real_,
                         recorte=NA_real_,q1=NA_real_,q2=NA_real_,
                         dimensiones_exactas=NA,centro1=NA_real_,centro2=NA_real_,
                         centros_disponibles=FALSE,objetivo=NA_real_,tiempo=tiempo,correcto=FALSE,
                         error="",aviso="",semilla_datos=semilla_datos,semilla_ajuste=semilla_ajuste)
      objeto <- list(centros_reales=centros_reales)
      if (inherits(salida,"error")) {
        fila$error <- conditionMessage(salida)
        message("Fit failed: ",fila$error)
      } else {
        z <- salida$z
        alternativa <- z; alternativa[z!=0] <- 3-z[z!=0]
        orden <- if (sum(alternativa[limpios]==grupo[limpios]) >
                     sum(z[limpios]==grupo[limpios])) c(2,1) else c(1,2)
        if (orden[1]==2) z <- alternativa
        dimensiones <- salida$q[orden]
        retenidos <- z!=0
        # Compute inlier accuracy and ARI.
        # A trimmed inlier counts as a classification error.
        fila$accuracy <- mean(z[limpios]==grupo[limpios])
        fila$ARI <- adjustedRandIndex(grupo[limpios],z[limpios])
        fila$accuracy_total <- mean(z==grupo)
        fila$ARI_total <- adjustedRandIndex(grupo,z)
        retenidos_limpios <- retenidos & limpios
        if (any(retenidos_limpios))
          fila$accuracy_retenidos <- mean(z[retenidos_limpios]==grupo[retenidos_limpios])
        if (sum(retenidos_limpios)>1)
          fila$ARI_retenidos <- adjustedRandIndex(grupo[retenidos_limpios],z[retenidos_limpios])
        fila$misclassified <- sum(z[limpios]!=grupo[limpios])
        fila$misclassified_total <- sum(z!=grupo)
        fila$misclassification_rate <- 1-fila$accuracy
        fila$misclassification_rate_total <- 1-fila$accuracy_total
        fila$misclassification_rate_retenidos <- 1-fila$accuracy_retenidos
        # A positive case is a contaminant. A predicted positive is a trimmed observation.
        fila$TP <- sum(!limpios & !retenidos)
        fila$FN <- sum(!limpios & retenidos)
        fila$FP <- sum(limpios & !retenidos)
        fila$TN <- sum(limpios & retenidos)
        fila$TPR <- fila$TP/n_cont
        fila$FNR <- fila$FN/n_cont
        fila$FPR <- fila$FP/(n1+n2)
        fila$TNR <- fila$TN/(n1+n2)
        fila$recorte <- mean(z==0)
        fila$q1 <- dimensiones[1]; fila$q2 <- dimensiones[2]
        if (metodo %in% c("tHDDC Cattell","HDDC"))
          fila$dimensiones_exactas <- all(dimensiones==q)
        if (!is.null(salida$centros)) {
          objeto$centros_estimados <- salida$centros[orden,,drop=FALSE]
          errores <- sqrt(rowSums((objeto$centros_estimados-centros_reales)^2))
          fila$centro1 <- errores[1]; fila$centro2 <- errores[2]
          fila$centros_disponibles <- TRUE
        } else avisos <- c(avisos,"No se pudo extraer el campo de centros internos")
        fila$objetivo <- salida$objetivo; fila$correcto <- TRUE
        objeto$ajuste_original <- salida$fit
        objeto$orden_grupos <- orden
        objeto$asignacion <- z; objeto$verdad <- grupo
        objeto$tabla <- table(real=factor(grupo,levels=0:2),estimado=factor(z,levels=0:2))
        print(objeto$tabla)
      }
      fila$aviso <- paste(unique(avisos),collapse=" | ")
      objeto$fila <- fila
      resultados_pn_scen3 <- rbind(resultados_pn_scen3, fila)
      ajustes_pn_scen3[[nrow(resultados_pn_scen3)]] <- objeto
    }
  }
}

# Save the results table used by the supplementary plotting scripts.
output_dir <- file.path("supplemental_material", "data", "regenerated")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
run_dir <- tempfile("scen3_", tmpdir=output_dir)
if (!dir.create(run_dir)) stop("Could not create the run directory.")
results_file <- file.path(run_dir, "lower_sample_size_scen3_results.RData")
save(resultados_pn_scen3, file=results_file)
message("Saved the fit results to ", results_file)

# Optional scenario diagnostics. Uncomment the block below to run it.
# library(ggplot2)
# # Optional exploratory plots and summaries
# # Run this optional block to redraw the diagnostics for the current scenario.
# # Use the configurations present in the current results table.
# resultados_pn_scen3$nombre <- ifelse(
#   resultados_pn_scen3$metodo == "HDDC",
#   "HDDC",
#   paste(
#     resultados_pn_scen3$metodo,
#     "alpha =",
#     resultados_pn_scen3$alpha
#   )
# )

# configuraciones_grafico <- unique(
#   resultados_pn_scen3[c("metodo", "alpha", "nombre")]
# )

# configuraciones_grafico <- configuraciones_grafico[
#   order(
#     match(
#       configuraciones_grafico$metodo,
#       c("tHDDC fijo", "tHDDC Cattell", "TCLUST", "RLG", "HDDC")
#     ),
#     configuraciones_grafico$alpha
#   ),
# ]

# # English legend labels without changing internal names or colour mappings.
# etiquetas_ingles <- function(x) {
#   gsub("tHDDC fijo", "tHDDC fixed", x, fixed = TRUE)
# }

# # Border colours
# colores_base <- c(
#   "tHDDC" = "#377DFF",
#   "TCLUST" = "#FF4040",
#   "RLG" = "#00C83C",
#   "HDDC" = "#FF42C5"
# )

# # Fill colours
# rellenos_por_metodo <- list(
#   "tHDDC fijo" = c(
#     "0" = "#D6E5FF", "0.05" = "#A3C5FF", "0.1" = "#70A5FF"
#   ),
#   "tHDDC Cattell" = c(
#     "0" = "#70A5FF", "0.05" = "#377DFF", "0.1" = "#1558CB"
#   ),
#   "TCLUST" = c(
#     "0" = "#FFB8B8", "0.05" = "#FF7878", "0.1" = "#FF4545"
#   ),
#   "RLG" = c(
#     "0" = "#AAF0BC", "0.05" = "#50DF7A", "0.1" = "#1AC951"
#   )
# )

# relleno_hddc <- "#FFAFE6"

# metodo_base <- ifelse(
#   configuraciones_grafico$metodo %in% c("tHDDC fijo", "tHDDC Cattell"),
#   "tHDDC",
#   as.character(configuraciones_grafico$metodo)
# )

# colores_bordes <- setNames(
#   unname(colores_base[metodo_base]),
#   configuraciones_grafico$nombre
# )

# colores_relleno <- setNames(
#   vapply(seq_len(nrow(configuraciones_grafico)), function(j) {
#     metodo <- as.character(configuraciones_grafico$metodo[j])
    
#     if (metodo == "HDDC") return(relleno_hddc)
    
#     clave_alpha <- as.character(configuraciones_grafico$alpha[j])
#     tono <- unname(rellenos_por_metodo[[metodo]][clave_alpha])
    
#     if (is.na(tono)) {
#       stop("Missing fill colour for ", metodo, " with alpha = ", clave_alpha)
#     }
    
#     tono
#   }, character(1)),
#   configuraciones_grafico$nombre
# )

# resultados_pn_scen3$nombre <- factor(
#   resultados_pn_scen3$nombre,
#   levels = configuraciones_grafico$nombre
# )

# print(resultados_pn_scen3)

# print(subset(
#   resultados_pn_scen3,
#   !correcto,
#   select = c(n, delta, replica, nombre, error)
# ))

# # A valid fit does not necessarily imply convergence or global optimality.
# estabilidad <- aggregate(
#   correcto ~ n + delta + nombre,
#   resultados_pn_scen3,
#   mean
# )

# print(estabilidad)

# print(
#   ggplot(
#     estabilidad,
#     aes(
#       factor(delta), correcto,
#       colour = nombre, fill = nombre, group = nombre
#     )
#   ) +
#     geom_point(
#       position = position_dodge(0.6),
#       shape = 21, size = 2.5, stroke = 0.7
#     ) +
#     facet_wrap(~n, labeller = label_both) +
#     scale_colour_manual(
#       values = colores_bordes,
#       labels = etiquetas_ingles
#     ) +
#     scale_fill_manual(
#       values = colores_relleno,
#       labels = etiquetas_ingles
#     ) +
#     ylim(0, 1) +
#     theme_bw() +
#     theme(legend.position = "bottom") +
#     labs(
#       x = "Delta",
#       y = "Proportion of valid fits",
#       colour = "Method and trimming level",
#       fill = "Method and trimming level"
#     )
# )

# validos <- subset(resultados_pn_scen3, correcto)

# rotulos <- c(
#   TPR = "True positive rate",
#   FPR = "False positive rate",
#   accuracy = "Accuracy on uncontaminated observations",
#   ARI = "Adjusted Rand index on uncontaminated observations",
#   accuracy_retenidos = "Accuracy on retained observations",
#   ARI_retenidos = "ARI on retained observations",
#   recorte = "Proportion of trimmed observations",
#   centro1 = "Centre estimation error: cluster 1",
#   centro2 = "Centre estimation error: cluster 2"
# )

# for (variable in names(rotulos)) {
#   datos <- validos[is.finite(validos[[variable]]), ]
  
#   # RLG estimates an affine subspace centre, not a Gaussian mixture mean.
#   if (variable %in% c("centro1", "centro2")) {
#     datos <- subset(datos, metodo != "RLG")
#   }
  
#   if (!nrow(datos)) next
  
#   grafico <- ggplot(
#     datos,
#     aes(
#       factor(delta), .data[[variable]],
#       colour = nombre, fill = nombre
#     )
#   )
  
#   if (length(unique(datos$replica)) == 1) {
#     grafico <- grafico + geom_point(
#       position = position_dodge(0.8),
#       shape = 21, size = 2.5, stroke = 0.7
#     )
#   } else {
#     grafico <- grafico + geom_boxplot(
#       position = position_dodge(0.8),
#       alpha = 1
#     )
#   }
  
#   grafico <- grafico +
#     facet_wrap(~n, labeller = label_both) +
#     scale_colour_manual(
#       values = colores_bordes,
#       labels = etiquetas_ingles
#     ) +
#     scale_fill_manual(
#       values = colores_relleno,
#       labels = etiquetas_ingles
#     ) +
#     theme_bw(base_size = 12) +
#     theme(legend.position = "bottom") +
#     guides(
#       colour = guide_legend(ncol = 2),
#       fill = guide_legend(ncol = 2)
#     ) +
#     labs(
#       x = "Delta",
#       y = rotulos[[variable]],
#       colour = "Method and trimming level",
#       fill = "Method and trimming level"
#     )
  
#   print(grafico)
# }

# # ESTIMATED INTRINSIC DIMENSIONS
# # Only include methods that estimate the intrinsic dimensions.
# dq <- subset(validos, metodo %in% c("tHDDC Cattell", "HDDC"))

# if (nrow(dq)) {
#   dimensiones_pn_scen3 <- rbind(
#     data.frame(dq, grupo = "Cluster 1", dimension = dq$q1),
#     data.frame(dq, grupo = "Cluster 2", dimension = dq$q2)
#   )
  
#   verdad_q <- data.frame(
#     grupo = c("Cluster 1", "Cluster 2"),
#     dimension = q
#   )
  
#   g <- ggplot(
#     dimensiones_pn_scen3,
#     aes(
#       x = factor(delta),
#       y = dimension,
#       colour = nombre,
#       fill = nombre
#     )
#   ) +
#     geom_hline(
#       data = verdad_q,
#       aes(yintercept = dimension),
#       linetype = 2,
#       colour = "grey40"
#     )
  
#   if (length(unique(dq$replica)) == 1) {
#     g <- g + geom_point(
#       position = position_dodge(0.8),
#       shape = 21,
#       size = 2.5,
#       stroke = 0.7
#     )
#   } else {
#     g <- g + geom_boxplot(
#       position = position_dodge(0.8),
#       alpha = 1
#     )
#   }
  
#   print(
#     g +
#       facet_grid(
#         grupo ~ n,
#         labeller = labeller(
#           grupo = label_value,
#           n = label_both
#         )
#       ) +
#       theme_bw() +
#       scale_colour_manual(values = colores_bordes) +
#       scale_fill_manual(values = colores_relleno) +
#       theme(legend.position = "bottom") +
#       labs(
#         x = "Delta",
#         y = "Estimated intrinsic dimension",
#         colour = "Method and trimming level",
#         fill = "Method and trimming level"
#       )
#   )
  
#   print(
#     aggregate(
#       dimensiones_exactas ~ n + delta + nombre,
#       dq,
#       mean
#     )
#   )
# }

# # Misclassified observations

# library(ggplot2)

# # English legend labels; preserve the existing colour mappings.
# etiquetas_ingles <- function(x) {
#   gsub("tHDDC fijo", "tHDDC fixed", x, fixed = TRUE)
# }

# # NUMBER OF MISCLASSIFIED OBSERVATIONS
# # Use existing Scenario 3 results without refitting any method.
# datos_errores <- subset(resultados_pn_scen3, correcto)

# datos_errores$errores_legitimos <- with(
#   datos_errores,
#   round((1 - accuracy) * (n1 + n2))
# )

# datos_errores$errores_totales <- with(
#   datos_errores,
#   round((1 - accuracy_total) * n)
# )

# datos_grafico <- rbind(
#   transform(
#     datos_errores,
#     evaluacion = "All observations",
#     errores = errores_totales
#   ),
#   transform(
#     datos_errores,
#     evaluacion = "Uncontaminated observations",
#     errores = errores_legitimos
#   )
# )

# datos_grafico$evaluacion <- factor(
#   datos_grafico$evaluacion,
#   levels = c("All observations", "Uncontaminated observations")
# )

# grafico_mal_clasificados <- ggplot(
#   datos_grafico,
#   aes(
#     x = factor(delta),
#     y = errores,
#     colour = nombre,
#     fill = nombre
#   )
# ) +
#   geom_boxplot(position = position_dodge(0.8)) +
#   facet_wrap(~evaluacion, ncol = 1) +
#   scale_colour_manual(
#     values = colores_bordes,
#     labels = etiquetas_ingles
#   ) +
#   scale_fill_manual(
#     values = colores_relleno,
#     labels = etiquetas_ingles
#   ) +
#   theme_bw(base_size = 12) +
#   theme(legend.position = "bottom") +
#   guides(
#     colour = guide_legend(ncol = 2),
#     fill = guide_legend(ncol = 2)
#   ) +
#   labs(
#     x = "Delta",
#     y = "Number of misclassified observations",
#     colour = "Method and trimming level",
#     fill = "Method and trimming level"
#   )

# print(grafico_mal_clasificados)


# # MISCLASSIFICATION RATE
# # Calculate directly from accuracy, without rounding.
# datos_grafico$misclassification_rate <- ifelse(
#   datos_grafico$evaluacion == "All observations",
#   1 - datos_grafico$accuracy_total,
#   1 - datos_grafico$accuracy
# )

# grafico_tasa_mal_clasificados <- ggplot(
#   datos_grafico,
#   aes(
#     x = factor(delta),
#     y = misclassification_rate,
#     colour = nombre,
#     fill = nombre
#   )
# ) +
#   geom_boxplot(position = position_dodge(0.8)) +
#   facet_wrap(~evaluacion, ncol = 1) +
#   scale_colour_manual(
#     values = colores_bordes,
#     labels = etiquetas_ingles
#   ) +
#   scale_fill_manual(
#     values = colores_relleno,
#     labels = etiquetas_ingles
#   ) +
#   scale_y_continuous(
#     labels = function(x) paste0(round(100 * x, 1), "%")
#   ) +
#   theme_bw(base_size = 12) +
#   theme(legend.position = "bottom") +
#   guides(
#     colour = guide_legend(ncol = 2),
#     fill = guide_legend(ncol = 2)
#   ) +
#   labs(
#     x = "Delta",
#     y = "Misclassification rate",
#     colour = "Method and trimming level",
#     fill = "Method and trimming level"
#   )

# print(grafico_tasa_mal_clasificados)

# # CENTRE ESTIMATION ERRORS
# # RLG estimates an affine subspace centre, not a Gaussian mixture mean.
# datos_centros <- subset(validos, metodo != "RLG")

# etiquetas_ingles <- function(x) {
#   gsub("tHDDC fijo", "tHDDC fixed", x, fixed = TRUE)
# }

# if (nrow(datos_centros)) {
#   errores_centros <- rbind(
#     data.frame(
#       datos_centros,
#       grupo = "Cluster 1",
#       error_centro = datos_centros$centro1
#     ),
#     data.frame(
#       datos_centros,
#       grupo = "Cluster 2",
#       error_centro = datos_centros$centro2
#     )
#   )
  
#   errores_centros <- subset(errores_centros, is.finite(error_centro))
  
#   if (nrow(errores_centros)) {
#     grafico_centros <- ggplot(
#       errores_centros,
#       aes(
#         x = factor(delta),
#         y = error_centro,
#         colour = nombre,
#         fill = nombre
#       )
#     )
    
#     if (length(unique(errores_centros$replica)) == 1) {
#       grafico_centros <- grafico_centros +
#         geom_point(
#           position = position_dodge(0.8),
#           shape = 21, size = 2.5, stroke = 0.7
#         )
#     } else {
#       grafico_centros <- grafico_centros +
#         geom_boxplot(position = position_dodge(0.8))
#     }
    
#     grafico_centros <- grafico_centros +
#       facet_grid(
#         grupo ~ n,
#         labeller = labeller(grupo = label_value, n = label_both)
#       ) +
#       scale_colour_manual(
#         values = colores_bordes,
#         labels = etiquetas_ingles
#       ) +
#       scale_fill_manual(
#         values = colores_relleno,
#         labels = etiquetas_ingles
#       ) +
#       theme_bw(base_size = 12) +
#       theme(legend.position = "bottom") +
#       guides(
#         colour = guide_legend(ncol = 2),
#         fill = guide_legend(ncol = 2)
#       ) +
#       labs(
#         x = "Delta",
#         y = "Euclidean error of the estimated centre",
#         colour = "Method and trimming level",
#         fill = "Method and trimming level"
#       )
    
#     print(grafico_centros)
#   }
# }
