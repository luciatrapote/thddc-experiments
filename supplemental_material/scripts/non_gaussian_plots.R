# Section S3.2 | Figure S3.2 | Non-Gaussian component distributions
# From the repository root, source this file to display classification
# accuracy against degrees of freedom. Panels are ordered by delta = 3, 1.5, 0.
# Use the saved results with ggplot2 or set results_dir to a regenerated run directory.
library(ggplot2)
results_dir <- file.path("supplemental_material", "data")
archivos <- file.path(results_dir, paste0("non_gaussian_delta_", c("3", "1p5", "0"),
                                         "_results.RData"))
deltas_panel <- c(3, 1.5, 0)
titulos_panel <- c("delta == 3", "delta == 1.5", "delta == 0")

recortes <- c(0, 0.05)

# Optional method selection for workspaces containing additional variants.
# variantes_thddc <- c("tHDDC fixed", "tHDDC Cattell")
variantes_thddc <- "tHDDC Cattell"

# Overall accuracy counts a trimmed observation as a classification error.
# accuracy_retenidos restricts the comparison to retained observations.
variable_accuracy <- "accuracy"

rotulos_accuracy <- c(
  accuracy = "Accuracy on all observations",
  accuracy_retenidos = "Accuracy on retained observations"
)

stopifnot(
  length(archivos) == 3L,
  variable_accuracy %in% names(rotulos_accuracy),
  length(variantes_thddc) > 0L,
  all(variantes_thddc %in% c("tHDDC fixed", "tHDDC Cattell"))
)

# Use a consistent order when multiple variants are present.
variantes_thddc <- c("tHDDC fixed", "tHDDC Cattell")[
  c("tHDDC fixed", "tHDDC Cattell") %in% variantes_thddc
]

etiquetas_alpha <- formatC(recortes, format = "f", digits = 2)

orden_ajustes <- c(
  "HDDC",
  unlist(lapply(variantes_thddc, function(m) {
    paste0(m, " | alpha = ", etiquetas_alpha)
  }), use.names = FALSE)
)

# Load each workspace in a separate environment.

leer_panel <- function(i) {
  
  archivo <- path.expand(archivos[i])
  if (!file.exists(archivo)) {
    stop("File not found: ", archivo)
  }
  
  entorno <- new.env(parent = baseenv())
  load(archivo, envir = entorno)
  
  if (!exists(
    "resultados_t_sin_cont",
    envir = entorno,
    inherits = FALSE
  )) {
    stop("Missing resultados_t_sin_cont in: ", archivo)
  }
  
  d <- get(
    "resultados_t_sin_cont",
    envir = entorno,
    inherits = FALSE
  )
  
  necesarias <- c(
    "replica", "nu", "delta", "metodo", "alpha",
    "estado", variable_accuracy
  )
  stopifnot(all(necesarias %in% names(d)))
  
  # Verify the actual separation value in the saved table.
  d <- d[
    is.finite(d$delta) &
      abs(d$delta - deltas_panel[i]) < 1e-8,
    , drop = FALSE
  ]
  
  if (!nrow(d)) {
    stop(
      "The file has no results for delta = ",
      deltas_panel[i], ": ", archivo
    )
  }
  
  d$metodo <- as.character(d$metodo)
  d$metodo[d$metodo == "tHDDC fijo"] <- "tHDDC fixed"
  
  d$clave_alpha <- NA_character_
  
  for (j in seq_along(recortes)) {
    seleccion <- !is.na(d$alpha) &
      abs(d$alpha - recortes[j]) < 1e-10
    d$clave_alpha[seleccion] <- etiquetas_alpha[j]
  }
  
  d <- d[
    d$metodo %in% "HDDC" |
      (
        d$metodo %in% variantes_thddc &
          !is.na(d$clave_alpha)
      ),
    , drop = FALSE
  ]
  
  if (!nrow(d)) {
    stop(
      "No selected configurations for delta = ",
      deltas_panel[i]
    )
  }
  
  d$ajuste <- ifelse(
    d$metodo == "HDDC",
    "HDDC",
    paste0(d$metodo, " | alpha = ", d$clave_alpha)
  )
  
  faltan <- setdiff(orden_ajustes, unique(d$ajuste))
  if (length(faltan)) {
    stop(
      "Missing configurations for delta = ", deltas_panel[i],
      ": ", paste(faltan, collapse = ", ")
    )
  }
  
  stopifnot(
    !anyDuplicated(d[c("replica", "nu", "ajuste")]),
    all(!is.na(d$nu) & d$nu > 2)
  )
  
  data.frame(
    panel = titulos_panel[i],
    delta = d$delta,
    nu = d$nu,
    replica = d$replica,
    ajuste = d$ajuste,
    valor = d[[variable_accuracy]],
    disponible = d$estado %in% "ok" &
      is.finite(d[[variable_accuracy]])
  )
}

datos_completos <- do.call(
  rbind,
  lapply(seq_along(archivos), leer_panel)
)

# Number of valid fits per box.
conteos <- aggregate(
  disponible ~ delta + nu + ajuste,
  data = datos_completos,
  FUN = sum
)
names(conteos)[4] <- "n_validos"
print(conteos)

if (any(!datos_completos$disponible)) {
  warning("Failed fits or non-finite values omitted. See conteos.")
}

datos_grafico <- datos_completos[
  datos_completos$disponible,
  , drop = FALSE
]

if (!nrow(datos_grafico)) {
  stop("No valid values available to plot.")
}

stopifnot(all(datos_grafico$valor >= 0 & datos_grafico$valor <= 1))

# Show the Gaussian reference first, followed by decreasing degrees of freedom.
niveles_nu <- sort(unique(datos_completos$nu), decreasing = TRUE)
etiquetas_nu <- ifelse(
  is.infinite(niveles_nu),
  "Gaussian",
  as.character(niveles_nu)
)

datos_grafico$nu_f <- factor(
  datos_grafico$nu,
  levels = niveles_nu,
  labels = etiquetas_nu
)

datos_grafico$panel <- factor(
  datos_grafico$panel,
  levels = titulos_panel
)

datos_grafico$ajuste <- factor(
  datos_grafico$ajuste,
  levels = orden_ajustes
)

# Use matching opaque colours for fills and borders.

color_opaco <- function(base, intensidad) {
  rgb <- grDevices::col2rgb(base)[, 1] / 255
  rgb <- intensidad * rgb + (1 - intensidad)
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}

crear_colores <- function(metodo, base) {
  intensidades <- c("0.00" = 0.3, "0.05" = 0.6, "0.10" = 1)
  seleccion <- unname(intensidades[etiquetas_alpha])
  
  if (anyNA(seleccion)) {
    stop("Missing colour intensity for a trimming level.")
  }
  
  setNames(
    vapply(
      seleccion,
      function(a) color_opaco(base, a),
      character(1)
    ),
    paste0(metodo, " | alpha = ", etiquetas_alpha)
  )
}

colores_bordes <- c(
  HDDC = color_opaco("orange", 0.9),
  crear_colores("tHDDC fixed", "purple3"),
  crear_colores("tHDDC Cattell", "deepskyblue2")
)

colores_relleno <- colores_bordes

# Allocate a fixed horizontal position to each configuration,
# including configurations with no valid observations in a box.
ancho_grupo <- 0.8
n_ajustes <- length(orden_ajustes)

desplazamientos <- ancho_grupo * (
  (seq_len(n_ajustes) - 0.5) / n_ajustes - 0.5
)

datos_grafico$x_caja <- as.integer(datos_grafico$nu_f) +
  desplazamientos[as.integer(datos_grafico$ajuste)]

etiquetas_leyenda <- setNames(orden_ajustes, orden_ajustes)
etiquetas_leyenda["HDDC"] <- "HDDC Cattell"

# Figure S3.2. Compare the three separation values.

grafico_accuracy <- ggplot(
  datos_grafico,
  aes(
    x = x_caja,
    y = valor,
    colour = ajuste,
    fill = ajuste,
    group = interaction(nu_f, ajuste)
  )
)

# Draw separators between degrees-of-freedom settings.
if (length(niveles_nu) > 1L) {
  grafico_accuracy <- grafico_accuracy +
    geom_vline(
      xintercept = seq_len(length(niveles_nu) - 1L) + 0.5,
      colour = "grey75",
      linewidth = 0.5
    )
}

grafico_accuracy <- grafico_accuracy +
  geom_boxplot(
    position = "identity",
    width = 0.7 * ancho_grupo / n_ajustes,
    linewidth = 0.8
  ) +
  facet_grid(
    . ~ panel,
    scales = "fixed",
    drop = FALSE,
    labeller = labeller(panel = label_parsed)
  ) +
  scale_x_continuous(
    breaks = seq_along(niveles_nu),
    labels = etiquetas_nu,
    limits = c(0.5, length(niveles_nu) + 0.5),
    expand = expansion(mult = 0)
  ) +
  scale_colour_manual(
    values = colores_bordes,
    limits = orden_ajustes,
    labels = etiquetas_leyenda,
    drop = FALSE
  ) +
  scale_fill_manual(
    values = colores_relleno,
    limits = orden_ajustes,
    labels = etiquetas_leyenda,
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.2),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  coord_cartesian(ylim = c(0.45, 1)) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    strip.text = element_text(size = 12)
  ) +
  guides(
    colour = guide_legend(ncol = 3, byrow = TRUE),
    fill = guide_legend(ncol = 3, byrow = TRUE)
  ) +
  labs(
    x = "Degrees of freedom (decreasing)",
    y = "Accuracy",
    colour = "Method and trimming level",
    fill = "Method and trimming level"
  )

print(grafico_accuracy)
