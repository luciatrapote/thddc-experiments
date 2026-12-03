# Section S3.4 | Figures S3.6 and S3.7
# From the repository root, source this file to display two separate figures.
# Use the original workspace or a compact workspace containing the same table.
# For regenerated results, point results_file to the simulation output.
library(ggplot2)

results_file <- file.path("supplemental_material", "data", "subspace_contamination_results.RData")
saved <- new.env(parent=baseenv())
load(results_file, envir=saved)
resultados_contaminacion <- saved$resultados_contaminacion
rm(saved)
required <- c("metodo", "alpha", "distancia", "replica", "accuracy_total", "centro2")
if (!is.data.frame(resultados_contaminacion) ||
    !all(required %in% names(resultados_contaminacion))) {
  stop("Expected a resultados_contaminacion table with method, trimming, distance, replicate, accuracy_total and centro2.")
}
orden_metodos <- c("HDDC", "TCLUST", "RLG", "tHDDC fixed", "tHDDC Cattell")
datos_grafico <- resultados_contaminacion
datos_grafico$metodo <- as.character(datos_grafico$metodo)
datos_grafico$metodo[datos_grafico$metodo=="tHDDC fijo"] <- "tHDDC fixed"
datos_grafico <- datos_grafico[
  datos_grafico$metodo %in% "HDDC" |
    (datos_grafico$metodo %in% orden_metodos[-1] &
       !is.na(datos_grafico$alpha) & abs(datos_grafico$alpha-0.05)<1e-10),
  , drop=FALSE]
if (!nrow(datos_grafico)) stop("No HDDC or 5% trimming results found.")
stopifnot(!anyDuplicated(datos_grafico[c("replica","distancia","metodo")]))
datos_grafico$metodo <- factor(datos_grafico$metodo, levels=orden_metodos)
niveles_distancia <- sort(unique(datos_grafico$distancia))
datos_grafico$distancia_f <- factor(datos_grafico$distancia, levels=niveles_distancia)

# Use matching opaque colours for all boxplot elements.
color_opaco <- function(base, intensidad) {
  rgb <- grDevices::col2rgb(base)[, 1] / 255
  rgb <- intensidad * rgb + (1 - intensidad)
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}
colores_base <- c(
  "HDDC"="orange", "TCLUST"="red3", "RLG"="green3",
  "tHDDC fixed"="purple3", "tHDDC Cattell"="deepskyblue2"
)
# Use intensity 0.6 for trimmed methods and 0.9 for HDDC.
colores_bordes <- setNames(vapply(names(colores_base), function(m) {
  color_opaco(colores_base[[m]], if (m == "HDDC") 0.9 else 0.6)
}, character(1)), names(colores_base))
colores_relleno <- colores_bordes
etiquetas_metodos <- c(
  "HDDC"="HDDC Cattell",
  "TCLUST"="TCLUST | alpha = 0.05",
  "RLG"="RLG | alpha = 0.05",
  "tHDDC fixed"="tHDDC fixed | alpha = 0.05",
  "tHDDC Cattell"="tHDDC Cattell | alpha = 0.05"
)
rotulo_x <- "Distance from the contamination centre to the cluster 2 centre"

crear_boxplot <- function(d, rotulo_y) {
  g <- ggplot(d, aes(distancia_f, valor, colour=metodo, fill=metodo))
  if (length(niveles_distancia)>1L) g <- g + geom_vline(
    xintercept=seq_len(length(niveles_distancia)-1L)+0.5,
    colour="grey75", linewidth=0.7)
  g + geom_boxplot(position=position_dodge(0.8), linewidth=0.8) +
    scale_colour_manual(values=colores_bordes, limits=orden_metodos, labels=etiquetas_metodos, drop=FALSE) +
    scale_fill_manual(values=colores_relleno, limits=orden_metodos, labels=etiquetas_metodos, drop=FALSE) +
    scale_x_discrete(drop=FALSE, labels=function(x)
      format(as.numeric(x), trim=TRUE, scientific=FALSE)) +
    theme_bw(base_size=12) +
    theme(legend.position="bottom", panel.grid.major.x=element_blank(),
          panel.grid.minor.x=element_blank(), strip.text=element_text(size=12)) +
    guides(colour=guide_legend(ncol=3, byrow=TRUE), fill=guide_legend(ncol=3, byrow=TRUE)) +
    labs(x=rotulo_x, y=rotulo_y, colour="Method and trimming level", fill="Method and trimming level")
}

# Figure S3.6. Accuracy over all observations after aligning the inlier labels.
# A trimmed contaminant counts as a correct classification.
accuracy_data <- subset(datos_grafico, is.finite(accuracy_total))
if (!nrow(accuracy_data)) stop("No finite overall accuracy values.")
accuracy_data$valor <- accuracy_data$accuracy_total
grafico_accuracy_total <- crear_boxplot(accuracy_data, "Accuracy on all observations") +
  geom_hline(yintercept=0.95, linetype="dashed", colour="black", linewidth=0.5) +
  scale_y_continuous(breaks=seq(0, 1, 0.2), expand=expansion(mult=c(0.02, 0.02))) +
  coord_cartesian(ylim=c(0, 1))
print(grafico_accuracy_total)

# Figure S3.7. Euclidean error of the aligned fitted centre for cluster 2.
# RLG contributes its fitted affine-subspace centre.
centre_data <- subset(datos_grafico, is.finite(centro2))
if (!nrow(centre_data)) stop("No finite fitted-centre errors for cluster 2.")
if (nrow(centre_data) < nrow(datos_grafico)) warning("Some cluster 2 centres are unavailable.")
centre_data$valor <- centre_data$centro2
grafico_centro2 <- crear_boxplot(centre_data, "Euclidean error of the estimated centre (cluster 2)") +
  scale_y_continuous(expand=expansion(mult=c(0.02, 0.05))) +
  expand_limits(y=0)
print(grafico_centro2)
