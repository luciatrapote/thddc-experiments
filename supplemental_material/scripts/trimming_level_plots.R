# Section S1.2 | Figures S1.8–S1.10
# From the repository root, source this file to plot the published results.
# To plot a new run, set results_file to its saved trimming_level_results.RData.
# Each print() displays a figure in the current R graphics device.
results_file <- file.path("supplemental_material", "data", "trimming_level_results.RData")
saved <- new.env(parent=baseenv())
load(results_file, envir=saved)
stopifnot(all(c("resultados_recorte", "configuraciones") %in% ls(saved)))
resultados_recorte <- saved$resultados_recorte
configuraciones <- saved$configuraciones
rm(saved)

library(ggplot2)
library(patchwork)

# Use matching opaque colours for fills, borders, medians and whiskers.
colores_base <- c(
  "HDDC" = "orange",
  "TCLUST" = "red3",
  "RLG" = "green4",
  "tHDDC fixed" = "purple3",
  "tHDDC Cattell" = "deepskyblue3"
)
recortes_paleta <- c(0, 0.05, 0.10)
opacidades <- c(0.35, 0.6, 1)

colores_ajustes <- setNames(
  vapply(seq_len(nrow(configuraciones)), function(j) {
    metodo <- as.character(configuraciones$metodo[j])
    recorte <- configuraciones$alpha[j]
    if (!metodo %in% names(colores_base))
      stop("Missing colour for: ", metodo)
    if (metodo == "HDDC" && is.na(recorte)) recorte <- 0
    indice <- which(abs(recortes_paleta - recorte) < 1e-10)
    if (length(indice) != 1L)
      stop("Missing opacity for alpha = ", recorte)
    # Blend each base colour with white to obtain an opaque shade.
    # This keeps overlapping plot elements at the same intensity.
    rgb_base <- grDevices::col2rgb(colores_base[[metodo]])[, 1] / 255
    intensidad <- opacidades[indice]
    rgb_final <- intensidad * rgb_base + (1 - intensidad)
    grDevices::rgb(rgb_final[1], rgb_final[2], rgb_final[3])
  }, character(1)),
  as.character(configuraciones$ajuste)
)
colores_bordes <- colores_ajustes
colores_relleno <- colores_ajustes
# These colours already include the intended shading.

stopifnot(
  all(configuraciones$ajuste %in% names(colores_bordes)),
  all(configuraciones$ajuste %in% names(colores_relleno)),
  !anyNA(colores_bordes),
  !anyNA(colores_relleno)
)

# Order by method, then by trimming level.
orden_metodos_grafico <- c(
  "TCLUST",
  "RLG",
  "tHDDC fixed",
  "tHDDC Cattell",
  "HDDC"
)

metodos <- as.character(configuraciones$metodo)

if (!all(metodos %in% orden_metodos_grafico)) {
  stop(
    "Unordered methods: ",
    paste(
      setdiff(metodos, orden_metodos_grafico),
      collapse = ", "
    )
  )
}

# Treat a missing HDDC trimming level as zero when ordering.
alpha_orden <- configuraciones$alpha
alpha_orden[metodos == "HDDC" & is.na(alpha_orden)] <- 0

indices_orden <- order(
  match(metodos, orden_metodos_grafico),
  alpha_orden
)

orden_ajustes <- as.character(
  configuraciones$ajuste[indices_orden]
)


stopifnot(
  !anyDuplicated(orden_ajustes),
  all(as.character(resultados_recorte$ajuste) %in% orden_ajustes)
)

resultados_recorte$ajuste <- factor(
  resultados_recorte$ajuste,
  levels = orden_ajustes
)

validos <- subset(resultados_recorte, correcto)

# Keep the separation values in the same order across figures.
niveles_delta <- sort(unique(resultados_recorte$delta))
validos$delta_f <- factor(validos$delta, levels = niveles_delta)

print(subset(resultados_recorte, !correcto, select = c(delta, replica, ajuste, error)))
print(aggregate(correcto ~ delta + ajuste, resultados_recorte, sum))

# Shared scales, theme and legend order.
escalas_colores <- function() {
  list(
    scale_colour_manual(name="Method and trimming level",
                        values=colores_bordes, breaks=orden_ajustes),
    scale_fill_manual(name="Method and trimming level",
                      values=colores_relleno, breaks=orden_ajustes),
    scale_x_discrete(drop=FALSE)
  )
}
tema_graficas <- function() {
  theme_bw(base_size=12) +
    theme(legend.position="bottom", panel.grid.major.x=element_blank(),
          panel.grid.minor.x=element_blank())
}
leyenda_comun <- function() {
  guides(colour=guide_legend(ncol=3, byrow=TRUE),
         fill=guide_legend(ncol=3, byrow=TRUE))
}
anadir_separadores <- function(g) {
  if (length(niveles_delta)>1L) g <- g + geom_vline(
    xintercept=seq_len(length(niveles_delta)-1L)+0.5,
    colour="grey75", linewidth=0.7)
  g
}

# Figure S1.8. Classification accuracy across all 1,000 observations.
datos_accuracy <- validos[is.finite(validos$accuracy_total), , drop=FALSE]
grafico_accuracy <- ggplot(datos_accuracy,
                           aes(delta_f, accuracy_total, colour=ajuste, fill=ajuste))
grafico_accuracy <- anadir_separadores(grafico_accuracy) +
  geom_hline(yintercept=0.95, linetype="dashed", colour="black", linewidth=0.5) +
  geom_boxplot(position=position_dodge(0.85), linewidth=0.8) +
  escalas_colores() + coord_cartesian(ylim=c(0.5,1)) +
  tema_graficas() + leyenda_comun() + labs(x="Delta", y="Accuracy")

print(grafico_accuracy)

# Figure S1.9. Euclidean errors of the two estimated cluster centres.
# Show the fixed-dimension and Cattell versions of tHDDC.
datos_centros <- subset(
  validos, centros_disponibles &
    metodo %in% c("tHDDC fixed", "tHDDC Cattell")
)
if (nrow(validos)) print(aggregate(
  centros_disponibles ~ delta + ajuste, validos, sum))
grafico_centros <- NULL
if (nrow(datos_centros)) {
  datos_centros_largos <- rbind(
    data.frame(datos_centros, cluster=rep("Cluster 1",nrow(datos_centros)),
               error_centro=datos_centros$centro1),
    data.frame(datos_centros, cluster=rep("Cluster 2",nrow(datos_centros)),
               error_centro=datos_centros$centro2)
  )
  datos_centros_largos <- datos_centros_largos[
    is.finite(datos_centros_largos$error_centro), , drop=FALSE]
  datos_centros_largos$cluster <- factor(datos_centros_largos$cluster,
                                         levels=c("Cluster 1","Cluster 2"))
  if (nrow(datos_centros_largos)) {
    grafico_centros <- ggplot(datos_centros_largos,
                              aes(delta_f,error_centro,colour=ajuste,fill=ajuste))
    grafico_centros <- anadir_separadores(grafico_centros) +
      geom_boxplot(position=position_dodge(0.85),linewidth=0.8) +
      facet_grid(. ~ cluster, scales="fixed", drop=FALSE) +
      escalas_colores() +
      scale_y_continuous(expand=expansion(mult=c(0.02,0.02))) +
      coord_cartesian(ylim=c(0,1.2)) +
      tema_graficas() + leyenda_comun() +
      labs(x="Delta",y="Euclidean error of the estimated centre")
    print(grafico_centros)
  }
}
if (is.null(grafico_centros)) message(
  "No centres available. See resultados_recorte$aviso.")

# Figure S1.10. True positive and true negative rates.
# Include only positive trimming levels. The vertical axis spans 0.75 to 1.
datos_recorte <- subset(validos, !is.na(alpha) & alpha>0)
datos_tasas <- rbind(
  data.frame(datos_recorte,tasa=rep("TPR",nrow(datos_recorte)),valor=datos_recorte$TPR),
  data.frame(datos_recorte,tasa=rep("TNR",nrow(datos_recorte)),valor=1-datos_recorte$FPR)
)
datos_tasas <- datos_tasas[is.finite(datos_tasas$valor), , drop=FALSE]
datos_tasas$ajuste <- factor(datos_tasas$ajuste,levels=orden_ajustes)
ajustes_tasas <- orden_ajustes[orden_ajustes %in% as.character(datos_tasas$ajuste)]
crear_grafico_tasa <- function(nombre_tasa,titulo) {
  g <- ggplot(subset(datos_tasas,tasa==nombre_tasa),
              aes(delta_f,valor,colour=ajuste,fill=ajuste))
  anadir_separadores(g) +
    geom_boxplot(position=position_dodge(0.85),linewidth=0.8) +
    scale_colour_manual(name="Method and trimming level",values=colores_bordes,
                        limits=ajustes_tasas,drop=FALSE) +
    scale_fill_manual(name="Method and trimming level",values=colores_relleno,
                      limits=ajustes_tasas,drop=FALSE) +
    scale_x_discrete(drop=FALSE) +
    scale_y_continuous(breaks=seq(0.5,1,0.1)) +
    coord_cartesian(ylim=c(0.75,1)) +
    tema_graficas() + leyenda_comun() +
    labs(x="Delta",y="Proportion",title=titulo)
}
grafico_tpr <- crear_grafico_tasa("TPR","True positive rate (TPR)")
grafico_tnr <- crear_grafico_tasa("TNR","True negative rate (1 - FPR)")
grafico_tpr_tnr <- ((grafico_tpr | grafico_tnr) +
                      plot_layout(guides="collect")) & theme(legend.position="bottom")
print(grafico_tpr_tnr)

# Redisplay an individual figure in the same R session.
# print(grafico_accuracy)
# print(grafico_centros)
# print(grafico_tpr_tnr)
