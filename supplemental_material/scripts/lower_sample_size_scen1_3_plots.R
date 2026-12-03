# Section S2.2 | Figure S2.3 | Accuracy in contaminated Scenarios 1–3
# Source from the repository root. Each panel uses alpha = 0.05.
# To use regenerated tables, set archivos to their three paths in scenario order.
library(ggplot2)

archivos <- file.path("supplemental_material", "data",
                      sprintf("lower_sample_size_scen%d_results.RData", 1:3))

# Results table in each scenario workspace.
objetos <- c(
  "resultados_pn_cont",
  "resultados_pn_scen2",
  "resultados_pn_scen3"
)

titulos <- c("Scenario 1", "Scenario 2", "Scenario 3")

# Available metrics: accuracy, accuracy_retenidos and accuracy_total.
variable_accuracy <- "accuracy_total"

# Set n_seleccionado to select a sample size from a combined results table.
# NULL uses the single sample size in each file.
n_seleccionado <- NULL

orden_metodos <- c(
  "TCLUST", "RLG", "tHDDC fixed", "tHDDC Cattell"
)

rotulos_accuracy <- c(
  accuracy = "Accuracy on uncontaminated observations",
  accuracy_retenidos = "Accuracy on retained inliers",
  accuracy_total = "Accuracy"
)

stopifnot(
  length(archivos) == 3L,
  variable_accuracy %in% names(rotulos_accuracy)
)

# Load and select the fits for each scenario.

leer_escenario <- function(i) {
  
  archivo <- path.expand(archivos[i])
  if (!file.exists(archivo)) {
    stop("File not found: ", archivo)
  }
  
  entorno <- new.env(parent = baseenv())
  load(archivo, envir = entorno)
  
  if (!exists(objetos[i], envir = entorno, inherits = FALSE)) {
    stop("Missing object ", objetos[i], " in ", archivo)
  }
  
  d <- get(objetos[i], envir = entorno, inherits = FALSE)
  
  necesarias <- c(
    "n", "p", "n_cont", "replica", "delta", "metodo",
    "alpha", "correcto", variable_accuracy
  )
  
  stopifnot(
    is.data.frame(d),
    all(necesarias %in% names(d))
  )
  
  if (!is.null(n_seleccionado)) {
    d <- d[d$n %in% n_seleccionado, , drop = FALSE]
  }
  
  if (!nrow(d)) {
    stop("No matching results in ", titulos[i])
  }
  
  if (length(unique(d$n)) != 1L || length(unique(d$p)) != 1L) {
    stop(
      titulos[i],
      ": select a single combination of n and p before plotting."
    )
  }
  
  # Check the contamination fraction recorded in the results.
  proporcion_contaminacion <- unique(d$n_cont / d$n)
  
  if (length(proporcion_contaminacion) != 1L ||
      !is.finite(proporcion_contaminacion) ||
      abs(proporcion_contaminacion - 0.05) > 1e-8) {
    stop("Expected 5% contamination in ", titulos[i])
  }
  
  d$metodo <- as.character(d$metodo)
  d$metodo[d$metodo == "tHDDC fijo"] <- "tHDDC fixed"
  
  # Select the four published method variants at alpha = 0.05.
  d <- d[
    d$metodo %in% orden_metodos &
      !is.na(d$alpha) &
      abs(d$alpha - 0.05) < 1e-8,
    , drop = FALSE
  ]
  
  if (!nrow(d)) {
    stop("No fits with alpha = 0.05 in ", titulos[i])
  }
  
  if (anyDuplicated(d[c("replica", "delta", "metodo")])) {
    stop("Duplicate fits in ", titulos[i])
  }
  
  faltan <- setdiff(orden_metodos, unique(d$metodo))
  if (length(faltan)) {
    warning(titulos[i], ": missing methods: ", paste(faltan, collapse = ", "))
  }
  
  # Retain failed fits when reporting the number contributing to each box.
  data.frame(
    escenario = titulos[i],
    n = d$n,
    p = d$p,
    replica = d$replica,
    delta = d$delta,
    metodo = d$metodo,
    valor = d[[variable_accuracy]],
    utilizable = d$correcto %in% TRUE & is.finite(d[[variable_accuracy]])
  )
}

datos_completos <- do.call(
  rbind,
  lapply(seq_along(archivos), leer_escenario)
)

# Check that the panels use the same sample size and dimension.
stopifnot(
  length(unique(datos_completos$n)) == 1L,
  length(unique(datos_completos$p)) == 1L
)

# Count the valid fits contributing to each box.
conteos <- aggregate(
  utilizable ~ escenario + delta + metodo,
  data = datos_completos,
  FUN = sum
)
names(conteos)[4] <- "n_validos"
print(conteos)

datos_grafico <- datos_completos[
  datos_completos$utilizable,
  , drop = FALSE
]

if (!nrow(datos_grafico)) {
  stop("No valid results available to plot.")
}

stopifnot(all(datos_grafico$valor >= 0 & datos_grafico$valor <= 1))

datos_grafico$escenario <- factor(
  datos_grafico$escenario,
  levels = titulos
)

datos_grafico$metodo <- factor(
  datos_grafico$metodo,
  levels = orden_metodos
)

niveles_delta <- sort(unique(datos_completos$delta))
datos_grafico$delta_f <- factor(
  datos_grafico$delta,
  levels = niveles_delta
)

# Use the intermediate shade for alpha = 0.05.

# Use matching opaque colours for all boxplot elements.
color_opaco <- function(base, intensidad) {
  rgb <- grDevices::col2rgb(base)[, 1] / 255
  rgb <- intensidad * rgb + (1 - intensidad)
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}
# Colour intensities for trimming levels 0, 0.05 and 0.10.
bases <- c("TCLUST"="red3", "RLG"="green3",
           "tHDDC fixed"="purple3", "tHDDC Cattell"="deepskyblue2")
colores_bordes <- vapply(bases, function(x) color_opaco(x, 0.6), character(1))
colores_relleno <- colores_bordes
etiquetas_metodos <- setNames(paste0(orden_metodos, " | alpha = 0.05"), orden_metodos)

# Figure S2.3. Overall classification accuracy.

grafico_accuracy <- ggplot(
  datos_grafico,
  aes(x = delta_f, y = valor, colour = metodo, fill = metodo)
)

# Draw the separation lines behind the boxplots.
if (length(niveles_delta) > 1L) {
  grafico_accuracy <- grafico_accuracy +
    geom_vline(
      xintercept = seq_len(length(niveles_delta) - 1L) + 0.5,
      colour = "grey75",
      linewidth = 0.7
    )
}

grafico_accuracy <- grafico_accuracy +
  geom_boxplot(
    position = position_dodge(0.8),
    linewidth = 0.8
  ) +
  facet_grid(. ~ escenario, scales = "fixed", drop = FALSE) +
  scale_x_discrete(drop = FALSE) +
  scale_colour_manual(
    values = colores_bordes,
    limits = orden_metodos,
    labels = etiquetas_metodos,
    drop = FALSE
  ) +
  scale_fill_manual(
    values = colores_relleno,
    limits = orden_metodos,
    labels = etiquetas_metodos,
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  coord_cartesian(ylim = c(0.45, 1)) +
  labs(
    x = "Delta",
    y = unname(rotulos_accuracy[variable_accuracy]),
    colour = "Method",
    fill = "Method"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 12),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  ) +
  guides(
    colour = guide_legend(nrow = 1),
    fill = guide_legend(nrow = 1)
  )

print(grafico_accuracy)

# Redisplay with print(grafico_accuracy).
# The plot remains available in the R session.
