# Section S2.2 | Lower sample sizes and degeneracy issues | Scenario 0
# Run from the repository root. Each sample has 100 observations in 200 dimensions.
# The two groups contain 60 and 40 Gaussian observations.
# Fit nine method settings to each of 30 replicates at seven separation values.
# Each run saves its table in data/regenerated/ under supplemental_material/.
# Use the companion plotting script for Figures S2.4 and S2.5.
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
n1 <- 60
n2 <- 40
n <- n1 + n2
delta_vals <- c(-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3)
q <- c(3, 1)
lambda1 <- c(9, 8, 7, rep(0.15, p - q[1]))
lambda2 <- c(5, rep(0.45, p - q[2]))
alpha_vals <- c(0, 0.05)
nstart <- 500                   # Random starts per fit.
nstart_hddc <- 500              # HDDC initialization setting.
cstep1 <- 5
cstep2 <- 75
nkeep <- 5
threshold <- 0.3
q_max <- 20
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
resultados_pn <- data.frame()
ajustes_pn <- list()   # Entry j corresponds to row j in the results table.
grupo <- c(rep(1L,n1), rep(2L,n2))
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
  A2 <- matrix(rnorm((p+1)*p), ncol=p)
  U2 <- eigen(cov(A2), symmetric=TRUE)$vectors
  X2_centrado <- sweep(matrix(rnorm(n2*p), n2,p), 2,sqrt(lambda2),"*") %*% U2
  for (delta in delta_vals) {
    mu2 <- rep(delta,p)
    X2 <- sweep(X2_centrado, 2,mu2,"+")
    X <- rbind(X1,X2)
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
      fila <- data.frame(n=n,p=p,n1=n1,n2=n2,
                         replica=i,delta=delta,metodo=metodo,alpha=alpha,nombre=nombre,
                         accuracy=NA_real_,ARI=NA_real_,accuracy_retenidos=NA_real_,ARI_retenidos=NA_real_,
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
        orden <- if (sum(alternativa==grupo) >
                     sum(z==grupo)) c(2,1) else c(1,2)
        if (orden[1]==2) z <- alternativa
        dimensiones <- salida$q[orden]
        retenidos <- z!=0
        fila$accuracy <- mean(z==grupo)
        fila$ARI <- adjustedRandIndex(grupo,z)
        if (any(retenidos)) fila$accuracy_retenidos <- mean(z[retenidos]==grupo[retenidos])
        if (sum(retenidos)>1) fila$ARI_retenidos <- adjustedRandIndex(grupo[retenidos],z[retenidos])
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
      resultados_pn <- rbind(resultados_pn, fila)
      ajustes_pn[[nrow(resultados_pn)]] <- objeto
    }
  }
}

# Save the results table used by the supplementary plotting scripts.
output_dir <- file.path("supplemental_material", "data", "regenerated")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
run_dir <- tempfile("scen0_", tmpdir=output_dir)
if (!dir.create(run_dir)) stop("Could not create the run directory.")
results_file <- file.path(run_dir, "lower_sample_size_scen0_results.RData")
save(resultados_pn, file=results_file)
message("Saved the fit results to ", results_file)

# Optional scenario diagnostics. Uncomment the block below to run it.
# library(ggplot2)
# # Optional exploratory plots and summaries
# # Run this optional block to redraw the diagnostics for the current scenario.
# # Use a common border colour for variants of the same method.
# # English legend labels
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
#     "0" = "#D6E5FF", "0.05" = "#A3C5FF", "0.075" = "#70A5FF"
#   ),
#   "tHDDC Cattell" = c(
#     "0" = "#70A5FF", "0.05" = "#377DFF", "0.075" = "#1558CB"
#   ),
#   "TCLUST" = c(
#     "0" = "#FFB8B8", "0.05" = "#FF7878", "0.075" = "#FF4545"
#   ),
#   "RLG" = c(
#     "0" = "#AAF0BC", "0.05" = "#50DF7A", "0.075" = "#1AC951"
#   )
# )

# relleno_hddc <- "#FFAFE6"

# metodo_base <- ifelse(
#   configuraciones$metodo %in% c("tHDDC fijo", "tHDDC Cattell"),
#   "tHDDC",
#   as.character(configuraciones$metodo)
# )

# colores_bordes <- setNames(
#   unname(colores_base[metodo_base]),
#   configuraciones$nombre
# )

# colores_relleno <- setNames(
#   vapply(seq_len(nrow(configuraciones)), function(j) {
#     metodo <- as.character(configuraciones$metodo[j])
    
#     if (metodo == "HDDC") return(relleno_hddc)
    
#     clave_alpha <- as.character(configuraciones$alpha[j])
#     tono <- unname(rellenos_por_metodo[[metodo]][clave_alpha])
    
#     if (is.na(tono)) {
#       stop("Missing fill colour for ", metodo, " with alpha = ", clave_alpha)
#     }
    
#     tono
#   }, character(1)),
#   configuraciones$nombre
# )

# resultados_pn$nombre <- factor(
#   resultados_pn$nombre,
#   levels = configuraciones$nombre
# )

# print(resultados_pn)

# print(subset(
#   resultados_pn,
#   !correcto,
#   select = c(n, delta, replica, nombre, error)
# ))

# # A valid fit does not necessarily imply convergence or global optimality.
# estabilidad <- aggregate(
#   correcto ~ n + delta + nombre,
#   resultados_pn,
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

# validos <- subset(resultados_pn, correcto)

# rotulos <- c(
#   accuracy = "Accuracy (trimmed observations counted as errors)",
#   ARI = "Adjusted Rand index (trimming treated as an additional cluster)",
#   accuracy_retenidos = "Accuracy on retained observations",
#   ARI_retenidos = "ARI on retained observations",
#   recorte = "Proportion of trimmed observations",
#   centro1 = "Euclidean error of the cluster 1 centre",
#   centro2 = "Euclidean error of the cluster 2 centre"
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

# # Estimated dimensions: only methods that estimate them.
# dq <- subset(validos, metodo %in% c("tHDDC Cattell", "HDDC"))

# if (nrow(dq)) {
#   dimensiones_pn <- rbind(
#     data.frame(dq, grupo = "Cluster 1", dimension = dq$q1),
#     data.frame(dq, grupo = "Cluster 2", dimension = dq$q2)
#   )
  
#   verdad_q <- data.frame(
#     grupo = c("Cluster 1", "Cluster 2"),
#     dimension = q
#   )
  
#   g <- ggplot(
#     dimensiones_pn,
#     aes(factor(delta), dimension, colour = nombre, fill = nombre)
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
#       shape = 21, size = 2.5, stroke = 0.7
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
#         labeller = labeller(grupo = label_value, n = label_both)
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
  
#   print(aggregate(dimensiones_exactas ~ n + delta + nombre, dq, mean))
# }

# # Misclassified observations
# # Use the results already in memory.
# library(ggplot2)
# datos_grafico <- subset(resultados_pn, correcto & is.finite(accuracy))

# # Rebuild the labels if a previous factor conversion produced missing values.
# datos_grafico$nombre <- ifelse(datos_grafico$metodo == "HDDC", "HDDC",
#                                paste(datos_grafico$metodo, "alpha =", datos_grafico$alpha))
# datos_grafico$porcentaje_error <- 100 * (1 - datos_grafico$accuracy)

# # Use the palette for HDDC and trimming levels 0 and 0.05.
# bordes_error <- c(
#   "tHDDC fijo alpha = 0"="#377DFF", "tHDDC fijo alpha = 0.05"="#377DFF",
#   "tHDDC Cattell alpha = 0"="#377DFF", "tHDDC Cattell alpha = 0.05"="#377DFF",
#   "TCLUST alpha = 0"="#FF4040", "TCLUST alpha = 0.05"="#FF4040",
#   "RLG alpha = 0"="#00C83C", "RLG alpha = 0.05"="#00C83C", "HDDC"="#FF42C5")
# rellenos_error <- c(
#   "tHDDC fijo alpha = 0"="#D6E5FF", "tHDDC fijo alpha = 0.05"="#A3C5FF",
#   "tHDDC Cattell alpha = 0"="#70A5FF", "tHDDC Cattell alpha = 0.05"="#377DFF",
#   "TCLUST alpha = 0"="#FFB8B8", "TCLUST alpha = 0.05"="#FF7878",
#   "RLG alpha = 0"="#AAF0BC", "RLG alpha = 0.05"="#50DF7A", "HDDC"="#FFAFE6")
# stopifnot(all(datos_grafico$nombre %in% names(rellenos_error)))
# datos_grafico$nombre <- factor(datos_grafico$nombre, levels=names(rellenos_error))

# # Every observation in Scenario 0 is an inlier.
# # A trimmed inlier counts as an error when computing accuracy.
# grafico_mal_clasificados <- ggplot(
#   datos_grafico,
#   aes(x=factor(delta), y=porcentaje_error, colour=nombre, fill=nombre)
# ) +
#   geom_boxplot(position=position_dodge(0.8)) +
#   scale_colour_manual(values=bordes_error) +
#   scale_fill_manual(values=rellenos_error) +
#   scale_y_continuous(labels=function(x) paste0(x, "%")) +
#   theme_bw(base_size=12) + theme(legend.position="bottom") +
#   guides(colour=guide_legend(ncol=2), fill=guide_legend(ncol=2)) +
#   labs(x="Delta", y="Misclassification rate (%)",
#        colour="Method and trimming level", fill="Method and trimming level")
# print(grafico_mal_clasificados)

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
