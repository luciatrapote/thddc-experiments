# Section S3.2 | Non-Gaussian component distributions
# Run from the repository root once for each distance delta (3, 1.5 and 0).
# Each run compares HDDC and tHDDC with Cattell dimension selection on
# uncontaminated samples drawn from two multivariate Student t components.
# SQLite records progress after each fit. Restart with the same settings to
# resume. The completed run exports the results table for Figure S3.2.

library(mclust)
library(HDclassif)
library(doParallel)
library(doRNG)

# Simulation settings
ruta_thddc <- file.path("tHDDC", "tHDDC.R")
source(ruta_thddc)


N <- 15                         # Replicates per degrees-of-freedom setting.
nu_vals <- c(Inf, 70, 40, 20, 18, 16, 14, 12, 10, 8, 5, 4, 3)
# For a single degrees-of-freedom setting, use, for example, nu_vals <- 10.
# Inf is the Gaussian reference. Finite degrees of freedom must exceed two.

p <- 200
n1 <- 580
n2 <- 420                      # Second cluster size. All observations belong to one of the two clusters.
q <- c(3, 1)
delta <- 3                     # Euclidean distance between the population centres. Choose 3, 1.5 or 0.
stopifnot(length(delta) == 1L, is.finite(delta))
stopifnot(delta %in% c(0, 1.5, 3))
run_dir <- file.path("supplemental_material", "data", "regenerated")
dir.create(run_dir, recursive=TRUE, showWarnings=FALSE)
delta_tag <- c("0", "1p5", "3")[match(delta, c(0, 1.5, 3))]
run_name <- paste0("non_gaussian_delta_", delta_tag)
archivo_progreso <- file.path(run_dir, paste0(run_name, ".sqlite"))
results_file <- file.path(run_dir, paste0(run_name, "_results.RData"))
alpha_vals <- c(0, 0.05)
c1 <- 5
c2 <- 3
threshold <- 0.3
q_max <- 20
nstart <- 250
pesos_iguales <- TRUE           # Use equal tHDDC weights.
# The population cluster sizes are 580 and 420.
# Set FALSE to estimate the weights in a separate experiment.

# Field containing the fitted centres in the repository implementation.
campo_centro_thddc <- "center"

lambda1 <- c(9, 8, 7, rep(0.45, p - q[1]))
lambda2 <- c(5, rep(0.15, p - q[2]))
grupo <- c(rep(1, n1), rep(2, n2))
stopifnot(n1 + n2 == 1000, all(nu_vals > 2), !anyDuplicated(nu_vals))

configuraciones <- data.frame(
  metodo = c(rep("tHDDC Cattell", length(alpha_vals)), "HDDC"),
  alpha = c(alpha_vals, NA_real_)
)
configuraciones$nombre <- ifelse(
  configuraciones$metodo == "HDDC", "HDDC",
  paste0(configuraciones$metodo, " | alpha = ", configuraciones$alpha)
)
print(configuraciones)
message("Total fits: ", N * length(nu_vals) * nrow(configuraciones))

# Return a 2-by-p matrix with one fitted centre per row.
# Missing centres are recorded as unavailable.
como_matriz_centros <- function(x) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x)) return(NULL)
  if (all(dim(x) == c(p, 2))) x <- t(x)
  if (!all(dim(x) == c(2, p)) || any(!is.finite(x))) return(NULL)
  x
}

simular_o_reanudar <- function() {
  if (!requireNamespace("DBI", quietly=TRUE) || !requireNamespace("RSQLite", quietly=TRUE))
    stop('Install DBI and RSQLite: install.packages(c("DBI", "RSQLite"))')
  con <- DBI::dbConnect(RSQLite::SQLite(), archivo_progreso)
  on.exit(DBI::dbDisconnect(con), add=TRUE)
  DBI::dbExecute(con, "PRAGMA synchronous=FULL")
  guardar <- function(tabla, clave, objeto) {
    # Commit each record in one atomic insert.
    DBI::dbExecute(con, paste0("INSERT INTO ", tabla, " (clave, valor) VALUES (?, ?)"),
                   params=list(as.character(clave), list(serialize(objeto, NULL))))
  }
  leer <- function(tabla, clave) {
    r <- DBI::dbGetQuery(con, paste0("SELECT valor FROM ", tabla, " WHERE clave=?"),
                         params=list(as.character(clave)))
    stopifnot(nrow(r)==1L)
    unserialize(r$valor[[1L]])
  }
  firma <- list(N=N, nu=nu_vals, p=p, n=c(n1,n2), q=q, delta=delta,
                espectros=list(lambda1,lambda2), configuraciones=configuraciones,
                restricciones=c(c1,c2), threshold=threshold, q_max=q_max,
                nstart=nstart, pesos_iguales=pesos_iguales, campo=campo_centro_thddc,
                thddc=unname(tools::md5sum(path.expand(ruta_thddc))),
                codigo=deparse(body(simular_o_reanudar)), centros=deparse(body(como_matriz_centros)),
                R=R.version.string, paquetes=vapply(c("mclust","HDclassif","doParallel","doRNG"),
                                                    function(x) as.character(getNamespaceVersion(x)), character(1)))
  if (!DBI::dbExistsTable(con,"configuracion")) {
    DBI::dbWithTransaction(con, {
      for (tabla in c("configuracion","muestras","ajustes"))
        DBI::dbExecute(con,paste0("CREATE TABLE ",tabla," (clave TEXT PRIMARY KEY, valor BLOB NOT NULL)"))
      guardar("configuracion", "original", list(firma=firma, rng=RNGkind()))
    })
  }
  cfg <- leer("configuracion","original")
  if (!identical(firma,cfg$firma)) {
    cambios <- names(firma)[!vapply(names(firma), function(n) identical(firma[[n]],cfg$firma[[n]]), logical(1))]
    stop("Checkpoint settings differ: ",paste(cambios,collapse=", "),
         ". Use a separate checkpoint for a different experiment.")
  }
  hechos <- DBI::dbGetQuery(con,"SELECT clave FROM ajustes")$clave
  muestras <- DBI::dbGetQuery(con,"SELECT clave FROM muestras")$clave
  message("Progress: ",archivo_progreso," | ",length(hechos)," / ",
          N*length(nu_vals)*nrow(configuraciones)," recorded fits.")
  
  resultados_t_sin_cont <- data.frame()
  centros_estimados_t <- list()    # Aligned 2-by-p centre matrix for each fit.
  centros_reales_t <- list()       # Population centres for each replicate.
  ajustes_t <- list()             # Complete fit with its original cluster labels.
  asignaciones_t <- list()        # Aligned assignments, with zero denoting a trimmed observation.
  tablas_t <- list()              # Contingency table after aligning labels.
  datos_t <- list()               # Sample shared by all configurations for the same replicate and nu.
  comparacion_centros_t <- data.frame()
  
  # Generate paired samples and fit each configuration.
  for (i in seq_len(N)) {
    do.call(RNGkind,as.list(cfg$rng))
    set.seed(123 + i)
    U <- qr.Q(qr(matrix(rnorm(p * p), nrow = p)))
    mu1 <- rep(0, p)
    mu2 <- delta * U[, p]
    centros_reales <- rbind(mu1, mu2)
    centros_reales_t[[i]] <- centros_reales
    
    Z1 <- sweep(matrix(rnorm(n1 * p), n1, p), 2, sqrt(lambda1), "*") %*% t(U)
    Z2 <- sweep(matrix(rnorm(n2 * p), n2, p), 2, sqrt(lambda2), "*") %*% t(U)
    u1 <- runif(n1)
    u2 <- runif(n2)
    
    for (nu in nu_vals) {
      clave_datos <- paste0("rep", i, "_nu", nu)
      if (clave_datos %in% muestras) {
        muestra <- leer("muestras", clave_datos)
        X <- muestra$X
        centros_reales <- muestra$centros
        centros_reales_t[[i]] <- centros_reales
      } else {
        # Apply one common scale factor to all coordinates of each observation.
        # The nu - 2 adjustment keeps the population covariance constant as nu varies.
        T1 <- Z1
        T2 <- Z2
        if (is.finite(nu)) {
          T1 <- sweep(Z1, 1, sqrt((nu - 2) / qchisq(u1, df = nu)), "*")
          T2 <- sweep(Z2, 1, sqrt((nu - 2) / qchisq(u2, df = nu)), "*")
        }
        X1 <- sweep(T1, 2, mu1, "+")
        X2 <- sweep(T2, 2, mu2, "+")
        X <- rbind(X1, X2)
        guardar("muestras", clave_datos, list(X=X, centros=centros_reales))
      }
      datos_t[[clave_datos]] <- X
      
      for (j in seq_len(nrow(configuraciones))) {
        metodo <- configuraciones$metodo[j]
        alpha <- configuraciones$alpha[j]
        nombre <- configuraciones$nombre[j]
        id <- ((i-1L)*length(nu_vals) + match(nu,nu_vals)-1L)*nrow(configuraciones) + j
        if (as.character(id) %in% hechos) {
          registro <- leer("ajustes", id)
          fila <- registro$fila
          ajuste <- registro$ajuste
          evaluacion <- registro$evaluacion
          fallo <- fila$estado == "error"
        } else {
          message("Replicate ", i, "/", N, " | nu = ", nu, " | ", nombre)
          do.call(RNGkind,as.list(cfg$rng))
          set.seed(100000 + i)
          inicio <- Sys.time()
          ajuste <- NULL
          aviso_centros <- ""
          
          evaluacion <- tryCatch({
            if (metodo == "tHDDC Cattell") {
              ajuste <- tHDDC_paralelizado_foreach(
                X, q = q, alpha = alpha, nstart = nstart,
                cstep1 = 10, cstep2 = 75, nkeep = 5,
                equal.weights = pesos_iguales, restr.fact = c(c1, c2),
                zero.tol = 1e-16, trace = 0, opt = "HARD",
                sol_ini_p = FALSE, sol_ini = NA,
                catell_Y = TRUE,
                catell_threshold = threshold, dim_max = q_max
              )
              z <- ajuste$assig
              dimensiones <- ajuste$q
              centros <- ajuste[[campo_centro_thddc]]
              objetivo <- ajuste$obj
            }
            if (metodo == "HDDC") {
              # Fit untrimmed HDDC once per sample.
              ajuste <- HDclassif::hddc(
                X, K = 2, model = "AkjBkQkDk", algo = "EM", init="mini-em",
                mini.nb=c(nstart,10), nb.rep=1,itermax=75, eps = 1e-3,
                d_select = "Cattell", threshold = threshold, d_max = q_max,
                scaling = FALSE, mc.cores = 1, keepAllRes = FALSE, show = FALSE
              )
              z <- ajuste$class
              dimensiones <- ajuste$d
              centros <- ajuste$mu
              objetivo <- ajuste$loglik
            }
            
            stopifnot(length(z) == length(grupo), !anyNA(z), all(z %in% 0:2),
                      length(dimensiones) == 2)
            if (metodo == "HDDC") stopifnot(all(z %in% 1:2))
            
            # Use the same permutation for labels, centres and dimensions.
            # Choose the alignment using all observations. Keep trimmed labels at zero.
            orden <- 1:2
            alternativa <- z
            alternativa[z != 0] <- 3 - z[z != 0]
            if (sum(alternativa == grupo) > sum(z == grupo)) {
              z <- alternativa
              orden <- c(2, 1)
            }
            dimensiones <- unname(dimensiones[orden])
            centros <- como_matriz_centros(centros)
            centros_disponibles <- !is.null(centros)
            if (centros_disponibles) {
              centros <- centros[orden, , drop = FALSE]
            } else {
              centros <- matrix(NA_real_, 2, p)
              aviso_centros <- paste("Centres unavailable for", metodo,
                                     "- check the centre field returned by the fit.")
              warning(aviso_centros)
            }
            error_centros <- unname(sqrt(rowSums((centros - centros_reales)^2)))
            retenidos <- z != 0
            ari_retenidos <- if (sum(retenidos) >= 2) {
              adjustedRandIndex(grupo[retenidos], z[retenidos])
            } else NA_real_
            accuracy_retenidos <- if (any(retenidos)) {
              mean(z[retenidos] == grupo[retenidos])
            } else NA_real_
            
            list(
              z = z, centros = centros, orden = orden,
              centros_disponibles = centros_disponibles,
              metricas = c(
                accuracy = mean(z == grupo),
                accuracy_retenidos = accuracy_retenidos,
                ARI = adjustedRandIndex(grupo, z), ARI_retenidos = ari_retenidos,
                recorte = mean(!retenidos), n_recortados = sum(!retenidos),
                recorte_grupo1 = mean(z[grupo == 1] == 0),
                recorte_grupo2 = mean(z[grupo == 2] == 0),
                q1 = dimensiones[1], q2 = dimensiones[2],
                error_centro1 = error_centros[1], error_centro2 = error_centros[2],
                objetivo = if (length(objetivo) == 1) as.numeric(objetivo) else NA_real_
              )
            )
          }, error = function(e) e)
          
          fallo <- inherits(evaluacion, "error")
          tipo_dimension <- "Estimada"
          fila <- data.frame(
            id = id, replica = i, nu = nu, delta = delta, clave_datos = clave_datos,
            metodo = metodo, alpha = alpha, nombre = nombre, tipo_dimension = tipo_dimension,
            estado = if (fallo) "error" else "ok",
            mensaje = if (fallo) conditionMessage(evaluacion) else "",
            aviso_centros = aviso_centros,
            centros_disponibles = if (fallo) FALSE else evaluacion$centros_disponibles,
            grupo_original_1 = if (fallo) NA_integer_ else evaluacion$orden[1],
            grupo_original_2 = if (fallo) NA_integer_ else evaluacion$orden[2],
            tiempo = as.numeric(difftime(Sys.time(), inicio, units = "secs"))
          )
          nombres_metricas <- c("accuracy", "accuracy_retenidos", "ARI", "ARI_retenidos",
                                "recorte", "n_recortados", "recorte_grupo1", "recorte_grupo2",
                                "q1", "q2", "error_centro1", "error_centro2", "objetivo")
          for (variable in nombres_metricas) {
            fila[[variable]] <- if (fallo) NA_real_ else evaluacion$metricas[[variable]]
          }
          guardar("ajustes", id, list(fila=fila, ajuste=ajuste, evaluacion=evaluacion))
        }
        resultados_t_sin_cont <- rbind(resultados_t_sin_cont, fila)
        # List assignment preserves the index even when the element is NULL.
        ajustes_t[id] <- list(ajuste)
        centros_estimados_t[id] <- list(if (fallo) matrix(NA_real_, 2, p) else evaluacion$centros)
        asignaciones_t[id] <- list(if (fallo) NULL else evaluacion$z)
        tablas_t[id] <- list(if (fallo) NULL else table(
          real = factor(grupo, levels = 1:2),
          estimado = factor(evaluacion$z, levels = 0:2)))
        if (fallo) {
          if (!(as.character(id) %in% hechos)) warning(nombre, ": ", fila$mensaje)
        } else {
          comparacion_centros_t <- rbind(comparacion_centros_t, data.frame(
            id = id, replica = i, nu = nu, nombre = nombre,
            grupo = rep(1:2, each = p), coordenada = rep(seq_len(p), 2),
            real = as.vector(t(centros_reales)),
            estimada = as.vector(t(evaluacion$centros))
          ))
        }
      }
    }
  }
  
  list(resultados_t_sin_cont=resultados_t_sin_cont, centros_estimados_t=centros_estimados_t,
       centros_reales_t=centros_reales_t, ajustes_t=ajustes_t, asignaciones_t=asignaciones_t,
       tablas_t=tablas_t, datos_t=datos_t, comparacion_centros_t=comparacion_centros_t)
}
invisible(list2env(simular_o_reanudar(), envir=environment()))
save(resultados_t_sin_cont, file=results_file)
message("Saved the fit summaries to ", results_file)

# Fit summaries and error diagnostics
print(resultados_t_sin_cont)
print(with(resultados_t_sin_cont, table(nombre, estado)))
if (any(resultados_t_sin_cont$estado == "error")) {
  print(subset(resultados_t_sin_cont, estado == "error",
               select = c(id, replica, nu, nombre, mensaje)))
}

rotulos <- c(
  accuracy = "Accuracy on all observations (trimmed = incorrect)",
  accuracy_retenidos = "Accuracy on retained observations",
  ARI = "ARI on all observations (trimmed = separate class)",
  ARI_retenidos = "ARI on retained observations",
  recorte = "Proportion of uncontaminated observations trimmed",
  recorte_grupo1 = "Proportion trimmed from cluster 1",
  recorte_grupo2 = "Proportion trimmed from cluster 2",
  error_centro1 = "Euclidean error of the cluster 1 center",
  error_centro2 = "Euclidean error of the cluster 2 center",
  q1 = "Estimated dimension of cluster 1",
  q2 = "Estimated dimension of cluster 2"
)

# Uncomment the following block for exploratory plots of this run.
# library(ggplot2)
# # Optional exploratory plots for this run
# # Use a common border colour within each method.
# colores_base <- c(
#   "tHDDC" = "#377DFF",  # Blue.
#   "HDDC" = "#FF42C5"    # Pink.
# )

# # Keep the fill shade for each configuration consistent across plots.
# # Darker shades represent higher trimming levels within a variant.
# # Extend the palette if additional trimming levels are included.
# rellenos_por_metodo <- list(
#   "tHDDC Cattell" = c("0" = "#70A5FF", "0.05" = "#377DFF")
# )
# relleno_hddc <- "#FFAFE6"

# # Use the same legend variable for colour and fill
# # so each configuration has one legend entry.
# metodo_base <- ifelse(configuraciones$metodo == "tHDDC Cattell",
#                       "tHDDC", configuraciones$metodo)
# colores_bordes <- setNames(unname(colores_base[metodo_base]), configuraciones$nombre)
# colores_relleno <- setNames(vapply(seq_len(nrow(configuraciones)), function(j) {
#   metodo <- configuraciones$metodo[j]
#   if (metodo == "HDDC") return(relleno_hddc)
#   clave_alpha <- as.character(configuraciones$alpha[j])
#   tono <- unname(rellenos_por_metodo[[metodo]][clave_alpha])
#   if (is.na(tono)) {
#     stop("Falta definir un relleno para ", metodo, " con alpha = ", clave_alpha)
#   }
#   tono
# }, character(1)), configuraciones$nombre)

# # English display labels; keep internal names to reuse existing results.
# etiquetas_ajustes <- setNames(ifelse(configuraciones$metodo == "HDDC", "HDDC (mini-em)",
#                                      sub("tHDDC Cattell", "tHDDC (Cattell)", configuraciones$nombre, fixed=TRUE)), configuraciones$nombre)

# etiquetas_nu <- ifelse(is.infinite(nu_vals), "Gaussian", as.character(nu_vals))
# para_graficas <- subset(resultados_t_sin_cont, estado == "ok")
# para_graficas$nu_f <- factor(para_graficas$nu, levels = nu_vals, labels = etiquetas_nu)
# para_graficas$nombre <- factor(para_graficas$nombre, levels = configuraciones$nombre)
# graficas_t <- list()
# for (variable in names(rotulos)) {
#   datos <- para_graficas[is.finite(para_graficas[[variable]]), ]
#   if (variable %in% c("q1", "q2")) {
#     datos <- datos[datos$metodo %in% c("tHDDC Cattell", "HDDC"), ]
#     datos$nombre <- droplevels(datos$nombre)
#   }
#   if (variable %in% c("recorte", "recorte_grupo1", "recorte_grupo2")) {
#     # Only configurations with positive trimming contribute to these plots.
#     datos <- datos[!is.na(datos$alpha) & datos$alpha > 0, ]
#     datos$nombre <- droplevels(datos$nombre)
#   }
#   if (nrow(datos) == 0) next
#   grafico <- ggplot(datos, aes(nu_f, .data[[variable]], colour = nombre, fill = nombre))
#   if (N == 1) {
#     grafico <- grafico + geom_point(position = position_dodge(0.8), shape = 21, size = 2.5, stroke = 0.7)
#   } else {
#     grafico <- grafico + geom_boxplot(position = position_dodge(0.8), alpha = 1)
#   }
#   nota <- "Successful fits only; see the error summary for failed fits."
#   if (variable %in% c("accuracy_retenidos", "ARI_retenidos")) {
#     nota <- "Conditional measure: the retained observations may differ between fits."
#   }
#   if (variable %in% c("q1", "q2")) {
#     verdadero <- if (variable == "q1") q[1] else q[2]
#     grafico <- grafico + geom_hline(yintercept = verdadero, linetype = 2)
#     nota <- "Only tHDDC (Cattell) and HDDC are shown. The dashed line indicates the true dimension."
#   }
#   if (variable %in% c("error_centro1", "error_centro2")) {
#     # Use zero as the lower reference and retain padding on all four sides.
#     grafico <- grafico + coord_cartesian(ylim = c(0, NA), expand = TRUE)
#     nota <- "Cluster labels aligned before computing center errors."
#   }
#   grafico <- grafico +
#     scale_colour_manual(values = colores_bordes, labels = etiquetas_ajustes) +
#     scale_fill_manual(values = colores_relleno, labels = etiquetas_ajustes) +
#     theme_bw(base_size = 12) +
#     theme(legend.position = "bottom") +
#     guides(colour = guide_legend(ncol = 3), fill = guide_legend(ncol = 3)) +
#     labs(x = "Degrees of freedom (decreasing)", y = rotulos[[variable]],
#          colour = "Method and trimming level", fill = "Method and trimming level", caption = nota)
#   graficas_t[[variable]] <- grafico
#   print(grafico)
  
#   if (variable == "error_centro2") {
#     limites_y_centro2 <- c(0, 5)
#     n_fuera <- sum(datos$error_centro2 < limites_y_centro2[1] |
#                      datos$error_centro2 > limites_y_centro2[2])
#     # Coordinate zoom keeps all observations in the boxplot calculations.
#     grafico_centro2_zoom <- grafico +
#       scale_y_continuous(breaks = 0:5) +
#       coord_cartesian(ylim = limites_y_centro2, expand = TRUE) +
#       labs(subtitle = "Center estimation error: zoom from 0 to 5",
#            caption = paste0(nota, "\n", n_fuera,
#                             " observations outside the 0-5 reference range; all retained in boxplot calculations."))
#     graficas_t[["error_centro2_zoom_0_5"]] <- grafico_centro2_zoom
#     print(grafico_centro2_zoom)
#   }
# }

# Summarize replicate means, dispersion and failures.
resumen_t_sin_cont <- data.frame()
for (nu in nu_vals) {
  for (nombre in configuraciones$nombre) {
    parte <- resultados_t_sin_cont[
      resultados_t_sin_cont$nu == nu & resultados_t_sin_cont$nombre == nombre, ]
    for (variable in names(rotulos)) {
      valores <- parte[[variable]]
      valores <- valores[is.finite(valores)]
      nv <- length(valores)
      resumen_t_sin_cont <- rbind(resumen_t_sin_cont, data.frame(
        nu = nu, nombre = nombre, metrica = variable,
        n_intentos = nrow(parte), n_errores = sum(parte$estado == "error"),
        n_validos = nv, media = if (nv) mean(valores) else NA_real_,
        sd = if (nv > 1) sd(valores) else NA_real_,
        MCSE = if (nv > 1) sd(valores) / sqrt(nv) else NA_real_
      ))
    }
  }
}
print(resumen_t_sin_cont)

# Inspect saved objects in the current session:
# id <- 1
# resultados_t_sin_cont[id, ]
# centros_estimados_t[[id]]  # Rows are true clusters and columns are coordinates.
# centros_reales_t[[resultados_t_sin_cont$replica[id]]]
# tablas_t[[id]]
# ajustes_t[[id]]  # Fit parameters in the original order.
# datos_t[[resultados_t_sin_cont$clave_datos[id]]]
# subset(comparacion_centros_t, id == 1 & grupo == 1)
#
# Every trimmed observation is an inlier in this uncontaminated experiment.
# Multiply accuracy by 100 to express it as a percentage.
# ARI treats trimming as an additional class.
# Interpret objectives and timings in light of differences between methods and computing resources.
# Parallel reproducibility also depends on the fitting implementation.
