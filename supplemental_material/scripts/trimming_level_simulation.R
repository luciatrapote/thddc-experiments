# Section S1.2 | Specification of the trimming level
# Run from the repository root to regenerate the Scenario 1 results.
# For each delta and replicate, fit TCLUST, RLG and the two tHDDC variants
# to the same sample at alpha = 0, 0.05 and 0.10. Each sample has 5% outliers.
# The path printed at startup identifies this run's results workspace.
# Use trimming_level_plots.R to draw Figures S1.8–S1.10 from its output.
library(mclust)
library(tclust)
library(doParallel)
library(doRNG)

# Simulation settings
ruta_thddc <- file.path("tHDDC", "tHDDC.R")
ruta_tclust <- file.path("scripts", "tclust_paralelizado.R")
stopifnot(file.exists(path.expand(ruta_thddc)),
          file.exists(path.expand(ruta_tclust)))

N <- 30
p <- 200
n1 <- 570
n2 <- 380
n_cont <- 50
n <- n1+n2+n_cont
delta_vals <- seq(-0.3,0.3,length.out=7)
D <- length(delta_vals)
alpha_vals <- c(0,0.05,0.10)
q <- c(3,1)
K <- 2
mu1 <- rep(0,p)
lambda1 <- c(9,8,7,rep(0.15,p-q[1]))
lambda2 <- c(5,rep(0.45,p-q[2]))

nstart <- 250
cstep1 <- 2                  # Preliminary concentration steps per start.
nkeep <- 5                  # Candidates retained for refinement.
cstep2 <- 25                 # Maximum refinement steps.
threshold <- 0.3
q_max <- 20
actualizar_dimensiones <- TRUE  
restricciones <- c(5,3)
restr_tclust <- 12           
equal_weights_thddc <- TRUE
equal_weights_tclust <- FALSE
nucleos_rlg <- 20
campo_media_thddc <- "center"
campo_media_tclust <- "center"

metodos <- c("tHDDC Cattell","tHDDC fixed","TCLUST","RLG")
configuraciones <- data.frame(
  metodo=rep(metodos,each=length(alpha_vals)),
  alpha=rep(alpha_vals,times=length(metodos)),stringsAsFactors=FALSE)
configuraciones$ajuste <- paste(configuraciones$metodo,"alpha =",configuraciones$alpha)

# Use separate seeds for data generation and model fitting.
set.seed(123)
semillas_datos <- matrix(sample.int(10000000,D*N),D,N)
semillas_ajuste <- matrix(sample.int(10000000,D*N),D,N)
grupo <- c(rep(1L,n1),rep(2L,n2),rep(0L,n_cont))
limpios <- grupo!=0L

resultados_recorte <- data.frame()
centros_estimados <- list()  # Entry j contains the estimated centres for row j of resultados_recorte.
centros_reales <- lapply(delta_vals,function(delta) rbind(mu1,rep(delta,p)))
names(centros_reales) <- as.character(delta_vals)
parametros <- list(escenario=1,N=N,p=p,n1=n1,n2=n2,n_cont=n_cont,
                   delta_vals=delta_vals,alpha_vals=alpha_vals,q=q,K=K,
                   lambda1=lambda1,lambda2=lambda2,nstart=nstart,cstep1=cstep1,
                   nkeep=nkeep,cstep2=cstep2,threshold=threshold,q_max=q_max,
                   actualizar_dimensiones=actualizar_dimensiones,restricciones=restricciones,
                   restr_tclust=restr_tclust,equal_weights_thddc=equal_weights_thddc,
                   equal_weights_tclust=equal_weights_tclust,nucleos_rlg=nucleos_rlg)

# Create a separate output directory for each run and save after each fit.
# An interrupted run leaves a partial workspace. A new run starts from the beginning.
output_dir <- file.path("supplemental_material", "data", "regenerated")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
carpeta_resultados <- tempfile("trimming_level_", tmpdir=output_dir)
dir.create(carpeta_resultados)
archivo_resultados <- file.path(carpeta_resultados,"trimming_level_results.RData")
message("Results file: ",archivo_resultados)

# Run the simulation
for (d in seq_len(D)) {
  delta <- delta_vals[d]
  for (i in seq_len(N)) {
    set.seed(semillas_datos[d,i])
    A1 <- matrix(rnorm((p+1)*p),ncol=p)
    U1 <- eigen(cov(A1),symmetric=TRUE)$vectors
    X1 <- matrix(rnorm(n1*p),nrow=n1) %*% diag(sqrt(lambda1)) %*% U1
    X1 <- sweep(X1,2,mu1,"+")
    
    mu2 <- rep(delta,p)
    A2 <- matrix(rnorm((p+1)*p),ncol=p)
    U2 <- eigen(cov(A2),symmetric=TRUE)$vectors
    X2 <- matrix(rnorm(n2*p),nrow=n2) %*% diag(sqrt(lambda2)) %*% U2
    X2 <- sweep(X2,2,mu2,"+")
    X_cont <- matrix(runif(n_cont*p,-2,2),nrow=n_cont)
    X <- rbind(X1,X2,X_cont)
    
    for (j in seq_len(nrow(configuraciones))) {
      metodo <- configuraciones$metodo[j]
      alpha <- configuraciones$alpha[j]
      nombre <- configuraciones$ajuste[j]
      cat("\nDelta:",delta,"| Replicate:",i,"/",N,"|",nombre,"\n")
      avisos <- character()
      inicio <- Sys.time()
      
      salida <- tryCatch(withCallingHandlers({
        if (metodo %in% c("tHDDC Cattell","tHDDC fixed")) source(ruta_thddc)
        if (metodo=="TCLUST") {
          source(ruta_tclust)
          tclust_propio <- get("tclust",envir=.GlobalEnv,inherits=FALSE)
          if (!all(c("K","cstep1","cstep2","nkeep") %in% names(formals(tclust_propio))))
            stop("The TCLUST script must define tclust with arguments K, cstep1, cstep2 and nkeep.")
        }
        set.seed(semillas_ajuste[d,i])
        inicio <- Sys.time()  # Timing starts after loading the implementation.
        media <- NULL
        dimensiones <- c(NA_real_,NA_real_)
        origen_centros <- ""
        
        # Both tHDDC fits start at (3, 1). Only the Cattell fit updates the dimensions.
        if (metodo %in% c("tHDDC Cattell","tHDDC fixed")) {
          fit <- tHDDC_paralelizado_foreach(
            X,q=q,alpha=alpha,nstart=nstart,
            cstep1=cstep1,cstep2=cstep2,nkeep=nkeep,
            equal.weights=equal_weights_thddc,restr.fact=restricciones,
            zero.tol=1e-16,trace=0,opt="HARD",sol_ini_p=FALSE,sol_ini=NA,
            catell_Y=(metodo=="tHDDC Cattell" && actualizar_dimensiones),
            catell_threshold=threshold,dim_max=q_max)
          z <- fit$assig
          dimensiones <- fit$q
          if (metodo=="tHDDC fixed") stopifnot(
            length(dimensiones)==2, all(sort(dimensiones)==sort(q)))
          media <- fit[[campo_media_thddc]]
          origen_centros <- paste0("fit$",campo_media_thddc)
        }
        
        # Fit the parallel two-stage TCLUST implementation.
        # Screen all starts and refine the best candidates.
        if (metodo=="TCLUST") {
          fit <- tclust_propio(
            X,K=K,alpha=alpha,nstart=nstart,
            cstep1=cstep1,cstep2=cstep2,nkeep=nkeep,
            equal.weights=equal_weights_tclust,restr.fact=restr_tclust,
            zero.tol=1e-16,trace=0,opt="HARD",sol_ini_p=FALSE,sol_ini=NA)
          z <- fit$assig
          media <- fit[[campo_media_tclust]]
          origen_centros <- paste0("fit$",campo_media_tclust)
        }
        
        # Fit RLG with the true subspace dimensions.
        if (metodo=="RLG") {
          fit <- tclust::rlg(
            X,d=q,alpha=alpha,nstart=nstart,niter1=cstep1,niter2=cstep2,
            nkeep=nkeep,scale=FALSE,parallel=nucleos_rlg>1,n.cores=nucleos_rlg)
          z <- fit$cluster
          dimensiones <- fit$dimensions
          media <- fit$centers
          origen_centros <- "fit$centers (affine subspace centre)"
        }
        stopifnot(length(z)==n,!anyNA(z),all(z %in% 0:2),
                  all(1:2 %in% z),length(dimensiones)==2)
        if (alpha==0) stopifnot(all(z!=0))
        
        # Extract the fitted centres as a 2-by-p matrix.
        centros <- matrix(NA_real_,nrow=2,ncol=p)
        if (is.data.frame(media)) media <- as.matrix(media)
        if (is.matrix(media) && is.numeric(media)) {
          if (all(dim(media)==c(p,2))) media <- t(media)
          if (all(dim(media)==c(2,p)) && all(is.finite(media))) centros <- media
        }
        if (anyNA(centros)) avisos <- c(avisos,paste(
          "Missing centres: check",origen_centros,"in",metodo))
        list(z=z,q=dimensiones,centros=centros,origen_centros=origen_centros)
      },warning=function(w) {
        avisos <<- c(avisos,conditionMessage(w))
        invokeRestart("muffleWarning")
      }),error=function(e)e)
      tiempo <- as.numeric(difftime(Sys.time(),inicio,units="secs"))
      doParallel::stopImplicitCluster()
      
      fila <- data.frame(id=nrow(resultados_recorte)+1L,escenario=1,
                         delta=delta,replica=i,metodo=metodo,alpha=alpha,ajuste=nombre,
                         accuracy=NA_real_,accuracy_retenidos=NA_real_,accuracy_total=NA_real_,
                         ARI=NA_real_,misclassification_rate=NA_real_,misclassified_pct=NA_real_,
                         centro1=NA_real_,centro2=NA_real_,centros_disponibles=FALSE,
                         origen_centros="",q1=NA_real_,q2=NA_real_,
                         grupo_estimado_para_real1=NA_integer_,grupo_estimado_para_real2=NA_integer_,
                         TP=NA_real_,TN=NA_real_,FP=NA_real_,FN=NA_real_,TPR=NA_real_,FPR=NA_real_,
                         recorte=NA_real_,tiempo=tiempo,correcto=FALSE,error="",aviso="",
                         semilla_datos=semillas_datos[d,i],semilla_ajuste=semillas_ajuste[d,i],
                         stringsAsFactors=FALSE)
      centros <- matrix(NA_real_,2,p)
      if (inherits(salida,"error")) {
        fila$error <- conditionMessage(salida)
        message("Fit failed: ",fila$error)
      } else {
        z <- salida$z
        alternativa <- z
        alternativa[z!=0] <- 3-z[z!=0]
        orden <- c(1,2)
        if (sum(alternativa[limpios]==grupo[limpios]) > sum(z[limpios]==grupo[limpios])) {
          z <- alternativa
          orden <- c(2,1)
        }
        fila$grupo_estimado_para_real1 <- orden[1]
        fila$grupo_estimado_para_real2 <- orden[2]
        fila$q1 <- salida$q[orden[1]]
        fila$q2 <- salida$q[orden[2]]
        retenidos <- z!=0
        retenidos_limpios <- retenidos & limpios
        
        # Accuracy among the 950 uncontaminated observations.
        # Each trimmed inlier counts as an error for this metric.
        fila$accuracy <- mean(z[limpios]==grupo[limpios])
        if (any(retenidos_limpios)) fila$accuracy_retenidos <-
          mean(z[retenidos_limpios]==grupo[retenidos_limpios])
        fila$accuracy_total <- mean(z==grupo)
        fila$ARI <- mclust::adjustedRandIndex(grupo[limpios],z[limpios])
        fila$misclassification_rate <- 1-fila$accuracy
        fila$misclassified_pct <- 100*fila$misclassification_rate
        fila$recorte <- mean(!retenidos)
        fila$TP <- sum(!limpios & !retenidos)
        fila$FN <- sum(!limpios & retenidos)
        fila$FP <- sum(limpios & !retenidos)
        fila$TN <- sum(limpios & retenidos)
        fila$TPR <- fila$TP/n_cont
        fila$FPR <- fila$FP/(n1+n2)
        
        centros <- salida$centros[orden,,drop=FALSE]
        fila$centros_disponibles <- all(is.finite(centros))
        fila$origen_centros <- salida$origen_centros
        if (fila$centros_disponibles) {
          fila$centro1 <- sqrt(sum((centros[1,]-mu1)^2))
          fila$centro2 <- sqrt(sum((centros[2,]-mu2)^2))
        }
        fila$correcto <- TRUE
      }
      fila$aviso <- paste(unique(avisos),collapse=" | ")
      if (nzchar(fila$aviso)) message(fila$aviso)
      resultados_recorte <- rbind(resultados_recorte,fila)
      centros_estimados[[nrow(resultados_recorte)]] <- centros
      
      save(resultados_recorte,centros_estimados,centros_reales,parametros,
           configuraciones,semillas_datos,semillas_ajuste,file=archivo_resultados)
    }
  }
}
