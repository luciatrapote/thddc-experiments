# Section S1.1 | Sensitivity to the constraints c1 and c2
# Run from the repository root. Choose one scenario and one dimension mode below.
# Each fit uses tHDDC on two Gaussian clusters and 50 uniform contaminants.
# The same sample and fitting seed are used across the grid for each replicate.
# Each workspace stores the fit summaries and run configuration required by
# sensitivity_plots.R and constraint_activation_plots.R (Figures S1.1–S1.7).
# Resume a run using the same settings, software and output file. Use only one
# writing process per file. New fits go in data/regenerated/ under the supplement.
ruta_thddc <- file.path("tHDDC", "tHDDC.R")  # Select the implementation used for the fits.
reintentar_no_evaluables <- FALSE
N <- 10
p <- 200
delta <- 0
n1 <- 570
n2 <- 380
n_cont <- 50                 # Uniform contamination throughout.
alpha <- 0.05


c1_vals <- c2_vals <- c(10^seq(0,1,length=8),100^seq(1,7,length=7))

nstart <- 10000                # Random starts per fit.
cstep1 <- 2
cstep2 <- 25
nkeep <- 5
q_max <- 20                    # Upper limit for intrinsic dimension in all three scenarios.
threshold <- 0.3
zero_tol <- 1e-16
tol <- 1e-6

escenarios <- 1
modos <- "Fijas"  # Choose "Fijas" or "Cattell".
stopifnot(length(escenarios) == 1L, length(modos) == 1L, modos %in% c("Fijas", "Cattell"))
archivo_rdata <- file.path("supplemental_material", "data", "regenerated",
                           sprintf("analisis_sensitivo_scen%d_%s.RData", escenarios, tolower(modos)))

# This threshold is used only in the diagnostics.
umbral_residual <- 1e-8        # Relative to the smallest population residual variance.
stopifnot(all(escenarios %in% 1:3), N >= 1, nstart >= nkeep,
          all(is.finite(c1_vals)), all(c1_vals >= 1),
          all(is.finite(c2_vals)), all(c2_vals >= 1), q_max < p,
          n_cont == 50L, n1+n2+n_cont == 1000L)
cat("Numero de ajustes:", length(escenarios)*N*length(c1_vals)*length(c2_vals)*length(modos),
    "| Inicios por ajuste:", nstart, "\n")


clave_ajuste <- function(escenario,replica,modo,c1,c2) {
  paste(escenario,replica,modo,sprintf("%.17g",c1),sprintf("%.17g",c2),sep="|")
}
validar_resultados <- function(d,cfg) {
  if (!is.data.frame(d)) stop("La tabla de resultados no es valida.")
  if (!nrow(d)) return(invisible(TRUE))
  necesarias <- c("escenario","replica","modo","c1","c2","clave","evaluable",
                  "accuracy_retenidos","ARI_retenidos","n11","n21","n12","n22")
  if (!all(necesarias %in% names(d)) || anyNA(d$evaluable))
    stop("Archivo incompleto o de otra version del script.")
  claves <- with(d,clave_ajuste(escenario,replica,modo,c1,c2))
  if (anyNA(d$clave) || anyDuplicated(d$clave) || !identical(d$clave,claves))
    stop("Claves de resultados invalidas o duplicadas.")
  if (!all(d$escenario %in% cfg$escenarios & d$replica %in% seq_len(cfg$N) &
           d$modo %in% cfg$modos & d$c1 %in% cfg$c1_vals & d$c2 %in% cfg$c2_vals))
    stop("Hay resultados ajenos a la configuracion guardada.")
  invisible(TRUE)
}
leer_progreso <- function(archivo) {
  leer <- function(ruta) {
    e <- new.env(parent=baseenv())
    load(ruta,envir=e)
    if (!all(c("resultados_sensibilidad","configuracion") %in% ls(e)))
      stop("Faltan objetos en el RData.")
    validar_resultados(e$resultados_sensibilidad,e$configuracion)
    e
  }
  respaldo <- paste0(archivo,".bak")
  if (!file.exists(archivo) && !file.exists(respaldo)) return(NULL)
  e <- tryCatch(leer(archivo),error=function(err) err)
  if (inherits(e,"error")) {
    message("No se pudo leer el archivo principal: ",conditionMessage(e))
    e <- tryCatch(leer(respaldo),error=function(err) err)
    if (inherits(e,"error")) stop("No se pudo recuperar el RData ni su respaldo. No se sobrescriben.")
    # Keep the damaged file and restore the validated backup.
    if (file.exists(archivo) &&
        !file.copy(archivo,paste0(archivo,".danado"),overwrite=TRUE))
      stop("No se pudo conservar el archivo danado.")
    if (!file.copy(respaldo,archivo,overwrite=TRUE)) stop("No se pudo restaurar el respaldo.")
    message("Recuperado el respaldo: se repetiran los ajustes no incluidos en el.")
  }
  e
}
guardar_resultados <- function(resultados_sensibilidad, configuracion, archivo_rdata) {
  validar_resultados(resultados_sensibilidad,configuracion)
  dir.create(dirname(archivo_rdata), recursive=TRUE, showWarnings=FALSE)
  temporal <- paste0(archivo_rdata,".tmp")
  save(resultados_sensibilidad, configuracion,
       file=temporal, compress=TRUE)
  if (file.exists(archivo_rdata) &&
      !file.copy(archivo_rdata,paste0(archivo_rdata,".bak"),overwrite=TRUE))
    stop("No se pudo respaldar el RData anterior.")
  if (!suppressWarnings(file.rename(temporal,archivo_rdata))) {
    # On Windows, renaming may fail if the destination already exists.
    # A backup is retained during replacement.
    if (file.exists(archivo_rdata) && !file.remove(archivo_rdata))
      stop("No se pudo sustituir el RData; se conserva el temporal.")
    if (!file.rename(temporal,archivo_rdata)) stop("No se pudo guardar; se conserva el respaldo.")
  }
}

ejecutar_experimento <- function(configuracion,archivo_rdata,resultados_sensibilidad,
                                 reintentar_no_evaluables=FALSE) {
  list2env(configuracion,envir=environment())
  set.seed(123)
  semillas_datos <- matrix(sample.int(10000000, 3*N), 3, N)
  semillas_ajuste <- matrix(sample.int(10000000, 3*N), 3, N)
  
  accuracy_original <- function(z, verdad) {
    as.numeric(cl_agreement(as.cl_partition(z), as.cl_partition(verdad), method="diag"))
  }
  
  # Simulation loop
  for (escenario in escenarios) {
    # Population spectra for the three scenarios.
    if (escenario == 1) {
      qg <- c(3, 1)
      lambda1 <- c(9, 8, 7, rep(0.15, p-qg[1]))
      lambda2 <- c(5, rep(0.45, p-qg[2]))
    }
    if (escenario == 2) {
      qg <- c(10, 5)
      lambda1 <- c(seq(20,11,length.out=10), rep(0.15, p-qg[1]))
      lambda2 <- c(seq(15,11,length.out=5), rep(0.25, p-qg[2]))
    }
    if (escenario == 3) {
      qg <- c(10, 5)
      lambda1 <- c(seq(20,15,length.out=10), rep(0.8, p-qg[1]))
      lambda2 <- c(seq(18,16,length.out=5), rep(0.4, p-qg[2]))
    }
    b_real <- c(lambda1[qg[1]+1], lambda2[qg[2]+1])
    grandes_reales <- c(lambda1[seq_len(qg[1])], lambda2[seq_len(qg[2])])
    cat("\nEscenario", escenario, "| Cocientes poblacionales:",
        max(grandes_reales)/min(grandes_reales), max(b_real)/min(b_real), "\n")
    mu1 <- rep(0, p)
    mu2 <- rep(delta, p)
    
    for (i in seq_len(N)) {
      set.seed(semillas_datos[escenario,i])
      A1 <- matrix(rnorm((p+1)*p), ncol=p)
      U1 <- eigen(cov(A1), symmetric=TRUE)$vectors
      X1 <- matrix(rnorm(n1*p), nrow=n1) %*% diag(sqrt(lambda1)) %*% U1
      X1 <- sweep(X1, 2, mu1, "+")
      # Scenarios 1 and 2 have independent orientations. Scenario 3 shares one.
      if (escenario == 3) {
        U2 <- U1
      } else {
        A2 <- matrix(rnorm((p+1)*p), ncol=p)
        U2 <- eigen(cov(A2), symmetric=TRUE)$vectors
      }
      X2 <- matrix(rnorm(n2*p), nrow=n2) %*% diag(sqrt(lambda2)) %*% U2
      X2 <- sweep(X2, 2, mu2, "+")
      # Generate 50 independent uniform observations on [-2, 2]^p.
      Xuniforme <- matrix(runif(n_cont*p, min=-2, max=2), nrow=n_cont, ncol=p)
      stopifnot(nrow(Xuniforme)==50L, ncol(Xuniforme)==p)
      X <- rbind(X1, X2, Xuniforme)
      verdad <- c(rep(1, n1), rep(2, n2), rep(3, n_cont))
      reales <- verdad == 3
      clave_datos <- paste(escenario, i, sep="_")
      
      # Reuse the sample and the fitting seed across the grid.
      for (modo in modos) {
        for (c1 in c1_vals) {
          for (c2 in c2_vals) {
            clave <- clave_ajuste(escenario,i,modo,c1,c2)
            previa <- match(clave,resultados_sensibilidad$clave)
            if (!is.na(previa) &&
                (!reintentar_no_evaluables || isTRUE(resultados_sensibilidad$evaluable[previa]))) next
            cat("Escenario", escenario, "| Replica", i, "|", modo,
                "| c1=", c1, "| c2=", c2, "\n")
            set.seed(semillas_ajuste[escenario,i])
            inicio <- Sys.time()
            avisos <- character()
            ajuste <- tryCatch(withCallingHandlers(
              tHDDC_paralelizado_foreach(
                X, q=qg, alpha=alpha, nstart=nstart,
                cstep1=cstep1, cstep2=cstep2, nkeep=nkeep,
                equal.weights=TRUE, restr.fact=c(c1,c2), zero.tol=zero_tol,
                trace=0, opt="HARD", sol_ini_p=FALSE, sol_ini=NA,
                catell_Y=modo == "Cattell", catell_threshold=threshold, dim_max=q_max
              ), warning=function(w) {
                avisos <<- c(avisos, conditionMessage(w))
                invokeRestart("muffleWarning")
              }), error=function(e) e)
            tiempo <- as.numeric(difftime(Sys.time(), inicio, units="secs"))
            
            # NA denotes an unevaluable fit, a separate outcome from neither constraint active.
            fila <- data.frame(escenario=escenario, replica=i, modo=modo, c1=c1, c2=c2,
                               nstart=nstart, clave_datos=clave_datos, tiempo=tiempo,
                               accuracy=NA_real_, accuracy_limpios=NA_real_, ARI=NA_real_,
                               ARI_limpios=NA_real_, accuracy_retenidos=NA_real_, ARI_retenidos=NA_real_,
                               misclassification_rate=NA_real_, misclassification_rate_retenidos=NA_real_,
                               n_misclassified=NA_real_, n_misclassified_retenidos=NA_real_,
                               precision_contaminacion=NA_real_, F1_contaminacion=NA_real_,
                               n11=NA_real_, n21=NA_real_, n12=NA_real_, n22=NA_real_,
                               TP=NA_real_, TN=NA_real_, FP=NA_real_, FN=NA_real_, TPR=NA_real_, FPR=NA_real_,
                               objetivo=NA_real_, q1=NA_real_, q2=NA_real_, q_mayor=NA_real_, q_menor=NA_real_,
                               n_grupo1=NA_real_, n_grupo2=NA_real_, b1=NA_real_, b2=NA_real_,
                               b_min=NA_real_, b_relativo=NA_real_, ratio_c1=NA_real_, ratio_c2=NA_real_,
                               log10_ratio_c1=NA_real_, log10_ratio_c2=NA_real_, estado=NA_integer_,
                               residual_pequeno=NA, grupo_sin_rango_residual=NA, q_en_maximo=NA,
                               cumple=NA, evaluable=FALSE, error="", avisos=paste(unique(avisos),collapse=" | "))
            if (inherits(ajuste, "error")) {
              fila$error <- conditionMessage(ajuste)
            } else {
              # Keep the available fit information if a diagnostic fails.
              diagnostico <- tryCatch({
                z <- ajuste$assig
                qhat <- ajuste$q
                ev <- ajuste$evalues
                stopifnot(length(z)==length(verdad), !anyNA(z), all(z %in% 0:2),
                          length(qhat)==2, all(is.finite(qhat)), all(qhat==floor(qhat)),
                          all(qhat>=0), all(qhat<p), is.matrix(ev), ncol(ev)==2,
                          nrow(ev)>=max(qhat)+1, length(ajuste$obj)==1)
                fila$objetivo <- ajuste$obj
                fila$q1 <- qhat[1]; fila$q2 <- qhat[2]
                fila$q_mayor <- max(qhat); fila$q_menor <- min(qhat)
                tamanos <- tabulate(z[z>0], nbins=2)
                fila$n_grupo1 <- tamanos[1]; fila$n_grupo2 <- tamanos[2]
                fila$q_en_maximo <- modo == "Cattell" && any(qhat>=q_max)
                fila$grupo_sin_rango_residual <- any(tamanos<=qhat+1)
                fila$accuracy <- accuracy_original(z, verdad)
                alternativa <- z; alternativa[z>0] <- 3-z[z>0]
                fila$accuracy_limpios <- max(mean(z[!reales]==verdad[!reales]),
                                             mean(alternativa[!reales]==verdad[!reales]))
                # Align labels using uncontaminated observations. Trimming an inlier counts as an error.
                za <- z
                if (sum(alternativa[!reales]==verdad[!reales]) >
                    sum(z[!reales]==verdad[!reales])) za <- alternativa
                fila$n11 <- sum(verdad==1 & za==1)
                fila$n21 <- sum(verdad==2 & za==1)
                fila$n12 <- sum(verdad==1 & za==2)
                fila$n22 <- sum(verdad==2 & za==2)
                retenidos <- !reales & z>0
                if (any(retenidos)) {
                  fila$accuracy_retenidos <- mean(za[retenidos]==verdad[retenidos])
                  fila$misclassification_rate_retenidos <- 1-fila$accuracy_retenidos
                }
                if (sum(retenidos)>=2)
                  fila$ARI_retenidos <- adjustedRandIndex(verdad[retenidos],z[retenidos])
                fila$ARI_limpios <- adjustedRandIndex(verdad[!reales],z[!reales])
                fila$misclassification_rate <- 1-fila$accuracy_limpios
                fila$n_misclassified <- sum(za[!reales]!=verdad[!reales])
                fila$n_misclassified_retenidos <- sum(za[retenidos]!=verdad[retenidos])
                fila$ARI <- adjustedRandIndex(verdad, z)
                detectados <- z==0
                fila$TP <- sum(reales & detectados); fila$FN <- sum(reales & !detectados)
                fila$FP <- sum(!reales & detectados); fila$TN <- sum(!reales & !detectados)
                fila$TPR <- fila$TP/n_cont; fila$FPR <- fila$FP/(n1+n2)
                if (fila$TP+fila$FP>0)
                  fila$precision_contaminacion <- fila$TP/(fila$TP+fila$FP)
                fila$F1_contaminacion <- 2*fila$TP/(2*fila$TP+fila$FP+fila$FN)
                grandes <- c(ev[seq_len(qhat[1]),1], ev[seq_len(qhat[2]),2])
                pequenos <- c(ev[qhat[1]+1,1], ev[qhat[2]+1,2])
                fila$b1 <- pequenos[1]; fila$b2 <- pequenos[2]
                fila$b_min <- min(pequenos)
                fila$b_relativo <- fila$b_min/min(b_real)
                fila$residual_pequeno <- is.finite(fila$b_relativo) &&
                  fila$b_relativo <= umbral_residual
                stopifnot(is.finite(fila$objetivo),
                          all(is.finite(c(grandes,pequenos))), all(c(grandes,pequenos)>0))
                # Compare ratios on the log scale to avoid overflow.
                log_r1 <- if (length(grandes)) diff(range(log(grandes))) else 0
                log_r2 <- diff(range(log(pequenos)))
                fila$log10_ratio_c1 <- log_r1/log(10)
                fila$log10_ratio_c2 <- log_r2/log(10)
                fila$ratio_c1 <- exp(log_r1); fila$ratio_c2 <- exp(log_r2)
                fila$cumple <- log_r1<=log(c1)+log1p(tol) && log_r2<=log(c2)+log1p(tol)
                if (!fila$cumple) stop("Incumplimiento de las restricciones finales")
                if (modo=="Fijas" && !all(sort(qhat)==sort(qg)))
                  stop("Las dimensiones devueltas no coinciden con las fijadas")
                activa1 <- length(grandes)>1 && abs(log_r1-log(c1))<=log1p(tol)
                activa2 <- abs(log_r2-log(c2))<=log1p(tol)
                fila$estado <- as.integer(activa1)+2L*as.integer(activa2)
                fila$evaluable <- TRUE
                NULL
              }, error=function(e) e)
              if (inherits(diagnostico,"error")) fila$error <- conditionMessage(diagnostico)
            }
            fila$clave <- clave
            if (is.na(previa)) {
              resultados_sensibilidad <- rbind(resultados_sensibilidad,fila)
            } else {
              resultados_sensibilidad[previa,] <- fila[,names(resultados_sensibilidad)]
            }
            guardar_resultados(resultados_sensibilidad, configuracion, archivo_rdata)
            cat("Guardados:",nrow(resultados_sensibilidad),"/",
                length(escenarios)*N*length(modos)*length(c1_vals)*length(c2_vals),
                "|",archivo_rdata,"\n")
            flush.console()
            rm(ajuste)
            # Retain X only for the current replicate.
            if (nzchar(fila$error)) message("REVISAR: ", fila$error)
            if (nzchar(fila$avisos)) message("AVISOS: ", fila$avisos)
          }
        }
      }
    }
  }
  
  
  resultados_sensibilidad
}

library(clue)
library(mclust)
library(doParallel)
library(doRNG)
source(ruta_thddc)
configuracion <- list(escenarios=escenarios,N=N,p=p,delta=delta,n1=n1,n2=n2,
                      n_cont=n_cont,alpha=alpha,c1_vals=c1_vals,c2_vals=c2_vals,modos=modos,
                      nstart=nstart,cstep1=cstep1,cstep2=cstep2,nkeep=nkeep,q_max=q_max,
                      threshold=threshold,zero_tol=zero_tol,tol=tol,umbral_residual=umbral_residual,
                      contaminacion="50 uniformes independientes en [-2,2]^p",semilla=123,
                      pesos_iguales=TRUE,version_datos="uniforme_original_orientaciones_v1",
                      version_metricas="compactas_reanudables_v1",
                      funcion_md5=unname(tools::md5sum(path.expand(ruta_thddc))),
                      version_R=R.version.string, RNG=RNGkind(),
                      paquetes=vapply(c("clue","mclust","doParallel","doRNG"),
                                      function(x) as.character(packageVersion(x)),character(1)))
cargado <- leer_progreso(archivo_rdata)
resultados_sensibilidad <- data.frame()
if (!is.null(cargado)) {
  if (!identical(cargado$configuracion,configuracion))
    stop("La configuracion, R, paquetes o funcion tHDDC cambiaron. Restaurarlos o elegir otra carpeta; no se mezclan resultados.")
  resultados_sensibilidad <- cargado$resultados_sensibilidad
  message("Reanudando: ",nrow(resultados_sensibilidad)," ajustes registrados.")
}
rm(cargado)
guardar_resultados(resultados_sensibilidad,configuracion,archivo_rdata)
resultados_sensibilidad <- ejecutar_experimento(configuracion,archivo_rdata,
                                                resultados_sensibilidad,reintentar_no_evaluables)
