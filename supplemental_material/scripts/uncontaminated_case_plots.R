# Section S2.1 | Uncontaminated case (Scenario 0)
# From the repository root, source this script to display two separate figures.
# Figure S2.1 shows classification accuracy. Figure S2.2 shows the Euclidean
# centre-estimation errors for the two clusters in adjacent panels.
# Both published figures use alpha = 0.05 for the trimming methods.
# To plot a regenerated run, set results_file to its saved workspace.
library(ggplot2)

results_file <- file.path("supplemental_material", "data", "uncontaminated_case_results.RData")
saved <- new.env(parent=baseenv())
load(results_file, envir=saved)
stopifnot(is.data.frame(saved$resultados))
resultados <- saved$resultados
rm(saved)

# Same comparison as the supplied figures: HDDC and alpha = 0.05.
# Change to 0 to display the comparison without trimming.
alpha_grafico <- 0.05
stopifnot(alpha_grafico %in% c(0, 0.05))
columnas <- c("metodo", "alpha", "delta", "replica", "correcto",
              "accuracy", "centro1", "centro2")
stopifnot(all(columnas %in% names(resultados)))

# Local copy: preserve saved results and their original method names.
datos <- resultados
datos$metodo <- as.character(datos$metodo)
datos$metodo[datos$metodo == "tHDDC"] <- "tHDDC Cattell"
datos$metodo[datos$metodo == "tHDDC fijo"] <- "tHDDC fixed"
orden_metodos <- c("HDDC", "TCLUST", "RLG", "tHDDC fixed", "tHDDC Cattell")
datos <- datos[datos$metodo %in% orden_metodos &
                 (datos$metodo %in% "HDDC" |
                    (!is.na(datos$alpha) & abs(datos$alpha-alpha_grafico)<1e-8)), ]
if (!nrow(datos)) stop("No results for the selected methods and trimming level.")
if (anyDuplicated(datos[c("delta", "replica", "metodo")]))
  stop("Duplicate fits: select a single simulation condition before plotting.")
niveles_delta <- sort(unique(datos$delta))
stopifnot(all(is.finite(niveles_delta)))
datos$delta_f <- factor(datos$delta, levels=niveles_delta)
datos$metodo <- factor(datos$metodo, levels=orden_metodos)
datos <- datos[datos$correcto %in% TRUE, ]

# Exact colour convention used in the supplied reference scripts.
# Opaque colours: identical fill, outline, median and whisker colours.
color_opaco <- function(base, intensidad) {
  rgb <- grDevices::col2rgb(base)[, 1] / 255
  rgb <- intensidad * rgb + (1 - intensidad)
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}
intensidad <- c("0"=0.35, "0.05"=0.6, "0.1"=1)[as.character(alpha_grafico)]
bases <- c("TCLUST"="red3", "RLG"="green3",
           "tHDDC fixed"="purple3", "tHDDC Cattell"="deepskyblue2")
colores <- c("HDDC"=color_opaco("orange", 0.9),
             vapply(bases, function(x) color_opaco(x, intensidad), character(1)))
etiquetas <- setNames(paste0(orden_metodos, " | alpha = ", alpha_grafico), orden_metodos)
etiquetas["HDDC"] <- "HDDC"

escalas_comunes <- function() list(
  scale_x_discrete(drop=FALSE),
  scale_colour_manual(values=colores, limits=orden_metodos,
                      labels=etiquetas, drop=FALSE),
  scale_fill_manual(values=colores, limits=orden_metodos,
                    labels=etiquetas, drop=FALSE)
)
tema_comun <- function() theme_bw(base_size=12) +
  theme(legend.position="bottom", panel.grid.major.x=element_blank(),
        panel.grid.minor.x=element_blank())
separadores <- function() geom_vline(
  xintercept=if (length(niveles_delta)>1) seq_len(length(niveles_delta)-1)+0.5 else numeric(0),
  colour="grey75", linewidth=0.7)
leyenda <- function() guides(colour=guide_legend(nrow=2, byrow=TRUE),
                             fill=guide_legend(nrow=2, byrow=TRUE))

datos_accuracy <- datos[is.finite(datos$accuracy), ]
if (!nrow(datos_accuracy)) stop("No valid accuracy values.")
stopifnot(all(datos_accuracy$accuracy >= 0 & datos_accuracy$accuracy <= 1))
grafico_accuracy <- ggplot(datos_accuracy,
                           aes(delta_f, accuracy, colour=metodo, fill=metodo)) +
  separadores() +
  geom_hline(yintercept=0.95, linetype="dashed", colour="black", linewidth=0.6) +
  geom_boxplot(position=position_dodge(0.8), linewidth=0.8) +
  escalas_comunes() + coord_cartesian(ylim=c(0.5, 1)) +
  tema_comun() + leyenda() +
  labs(x="Delta", y="Accuracy", colour="Method", fill="Method")

# Retain the original centre errors, including the affine centre returned by RLG.
datos_centros <- rbind(
  transform(datos, cluster="Cluster 1", error_centro=centro1),
  transform(datos, cluster="Cluster 2", error_centro=centro2)
)
datos_centros <- datos_centros[is.finite(datos_centros$error_centro), ]
if (!nrow(datos_centros)) stop("No valid centre-estimation errors.")
datos_centros$cluster <- factor(datos_centros$cluster, levels=c("Cluster 1", "Cluster 2"))
grafico_centros <- ggplot(datos_centros,
                          aes(delta_f, error_centro, colour=metodo, fill=metodo)) +
  separadores() +
  geom_boxplot(position=position_dodge(0.8), linewidth=0.8) +
  facet_grid(. ~ cluster, drop=FALSE) +
  escalas_comunes() + expand_limits(y=0) + tema_comun() + leyenda() +
  labs(x="Delta", y="Euclidean error of the estimated centre",
       colour="Method", fill="Method")

# Figure S2.1: accuracy.
print(grafico_accuracy)

# Figure S2.2: centre-estimation errors, with both clusters side by side.
print(grafico_centros)
