# Section S2.2 | Figures S2.4 and S2.5 | Uncontaminated Scenario 0
# From the repository root, source this file to compare HDDC and untrimmed
# tHDDC Cattell. Set results_file to a regenerated workspace to plot a new run.

library(ggplot2)

results_file <- file.path("supplemental_material", "data", "lower_sample_size_scen0_results.RData")
saved <- new.env(parent=baseenv())
load(results_file, envir=saved)
stopifnot(is.data.frame(saved$resultados_pn))
resultados_pn <- saved$resultados_pn
rm(saved)

# True intrinsic dimensions in Scenario 0.
q_verdaderas <- c(3, 1)

# Use NULL for a file containing a single sample size.
n_seleccionado <- NULL

# Select HDDC and untrimmed tHDDC Cattell.

columnas <- c(
  "n", "p", "replica", "delta", "metodo", "alpha",
  "correcto", "accuracy", "q1", "q2"
)

stopifnot(
  exists("resultados_pn"),
  all(columnas %in% names(resultados_pn))
)

datos <- resultados_pn[
  resultados_pn$metodo %in% "HDDC" |
    (
      resultados_pn$metodo %in% "tHDDC Cattell" &
        !is.na(resultados_pn$alpha) &
        abs(resultados_pn$alpha) < 1e-10
    ),
  , drop = FALSE
]

if (!is.null(n_seleccionado)) {
  datos <- datos[datos$n %in% n_seleccionado, , drop = FALSE]
}

if (!nrow(datos)) {
  stop("No untrimmed HDDC or tHDDC Cattell results found.")
}

if (length(unique(datos$n)) != 1L ||
    length(unique(datos$p)) != 1L) {
  stop("Select a single sample size and ambient dimension.")
}

orden_metodos <- c("HDDC", "tHDDC Cattell")

if (!all(orden_metodos %in% as.character(datos$metodo))) {
  stop("A required method configuration is missing.")
}

if (anyDuplicated(datos[c("replica", "delta", "metodo")])) {
  stop("Duplicate replicate, delta and method combination.")
}

datos$metodo <- factor(datos$metodo, levels = orden_metodos)

niveles_delta <- sort(unique(datos$delta))
datos$delta_f <- factor(datos$delta, levels = niveles_delta)

# Count available fits for each metric.
datos$accuracy_disponible <- datos$correcto %in% TRUE &
  is.finite(datos$accuracy)
datos$q1_disponible <- datos$correcto %in% TRUE & is.finite(datos$q1)
datos$q2_disponible <- datos$correcto %in% TRUE & is.finite(datos$q2)

conteos <- aggregate(
  cbind(accuracy_disponible, q1_disponible, q2_disponible) ~
    delta + metodo,
  data = datos,
  FUN = sum
)
print(conteos)

validos_comparacion <- datos[
  datos$correcto %in% TRUE,
  , drop = FALSE
]

if (!nrow(validos_comparacion)) {
  stop("No valid fits available to plot.")
}

# Use the study colours for zero trimming.

# Use matching opaque colours for all boxplot elements.
color_opaco <- function(base, intensidad) {
  rgb <- grDevices::col2rgb(base)[, 1] / 255
  rgb <- intensidad * rgb + (1 - intensidad)
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}
# Colour intensities for trimming levels 0, 0.05 and 0.10.
colores_bordes <- c(
  "HDDC"=color_opaco("orange", 0.9),
  "tHDDC Cattell"=color_opaco("deepskyblue2", 0.35)
)
colores_relleno <- colores_bordes
etiquetas_metodos <- c(
  "HDDC" = "HDDC Cattell",
  "tHDDC Cattell" = "tHDDC Cattell | alpha = 0"
)

escalas_comunes <- function() {
  list(
    scale_colour_manual(
      values = colores_bordes,
      limits = orden_metodos,
      labels = etiquetas_metodos,
      drop = FALSE
    ),
    scale_fill_manual(
      values = colores_relleno,
      limits = orden_metodos,
      labels = etiquetas_metodos,
      drop = FALSE
    ),
    scale_x_discrete(drop = FALSE)
  )
}

tema_comun <- function() {
  theme_bw(base_size = 12) +
    theme(
      legend.position = "bottom",
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      strip.text = element_text(size = 12)
    )
}

# Draw the separation lines behind the boxes.
anadir_separadores <- function(grafico) {
  if (length(niveles_delta) > 1L) {
    grafico <- grafico +
      geom_vline(
        xintercept = seq_len(length(niveles_delta) - 1L) + 0.5,
        colour = "grey75",
        linewidth = 0.7
      )
  }
  grafico
}

# Figure S2.4. Classification accuracy.

datos_accuracy <- validos_comparacion[
  is.finite(validos_comparacion$accuracy),
  , drop = FALSE
]

if (!nrow(datos_accuracy)) {
  stop("No accuracy values available.")
}

grafico_accuracy <- ggplot(
  datos_accuracy,
  aes(
    x = delta_f,
    y = accuracy,
    colour = metodo,
    fill = metodo
  )
)

grafico_accuracy <- anadir_separadores(grafico_accuracy) +
  geom_boxplot(
    position = position_dodge(0.8),
    linewidth = 0.8
  ) +
  escalas_comunes() +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  coord_cartesian(ylim = c(0.5, 1)) +
  tema_comun() +
  guides(
    colour = guide_legend(nrow = 1),
    fill = guide_legend(nrow = 1)
  ) +
  labs(
    x = "Delta",
    y = "Accuracy",
    colour = "Method",
    fill = "Method"
  )

print(grafico_accuracy)

# Figure S2.5. Estimated intrinsic dimensions for both clusters.

datos_dimensiones <- rbind(
  data.frame(
    validos_comparacion,
    cluster = rep("Cluster 1", nrow(validos_comparacion)),
    dimension = validos_comparacion$q1
  ),
  data.frame(
    validos_comparacion,
    cluster = rep("Cluster 2", nrow(validos_comparacion)),
    dimension = validos_comparacion$q2
  )
)

datos_dimensiones <- datos_dimensiones[
  is.finite(datos_dimensiones$dimension),
  , drop = FALSE
]

if (!nrow(datos_dimensiones)) {
  stop("No estimated dimensions available.")
}

datos_dimensiones$cluster <- factor(
  datos_dimensiones$cluster,
  levels = c("Cluster 1", "Cluster 2")
)

referencias <- data.frame(
  cluster = factor(
    c("Cluster 1", "Cluster 2"),
    levels = c("Cluster 1", "Cluster 2")
  ),
  dimension_real = q_verdaderas
)

# Use a common scale covering all estimates and true dimensions.
max_dimension <- ceiling(max(
  datos_dimensiones$dimension,
  q_verdaderas
))

marcas_dimension <- sort(unique(c(
  0,
  q_verdaderas,
  pretty(c(0, max_dimension), n = 6)
)))
marcas_dimension <- marcas_dimension[
  marcas_dimension >= 0 &
    marcas_dimension <= max_dimension &
    marcas_dimension == floor(marcas_dimension)
]

grafico_dimensiones <- ggplot(
  datos_dimensiones,
  aes(
    x = delta_f,
    y = dimension,
    colour = metodo,
    fill = metodo
  )
)

grafico_dimensiones <- anadir_separadores(grafico_dimensiones) +
  geom_hline(
    data = referencias,
    aes(yintercept = dimension_real),
    linetype = "dashed",
    colour = "black",
    linewidth = 0.6,
    show.legend = FALSE
  ) +
  geom_boxplot(
    position = position_dodge(0.8),
    linewidth = 0.8
  ) +
  facet_grid(
    . ~ cluster,
    scales = "fixed",
    drop = FALSE,
    labeller = labeller(
      cluster = c(
        "Cluster 1" = "Cluster 1 (true dimension: 3)",
        "Cluster 2" = "Cluster 2 (true dimension: 1)"
      )
    )
  ) +
  escalas_comunes() +
  scale_y_continuous(
    breaks = marcas_dimension,
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  coord_cartesian(ylim = c(0, max_dimension)) +
  tema_comun() +
  guides(
    colour = guide_legend(nrow = 1),
    fill = guide_legend(nrow = 1)
  ) +
  labs(
    x = "Delta",
    y = "Estimated intrinsic dimension",
    colour = "Method",
    fill = "Method"
  )

print(grafico_dimensiones)

# Redisplay either figure:
# print(grafico_accuracy)
# print(grafico_dimensiones)
