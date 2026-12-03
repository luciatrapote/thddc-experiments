# Section S3.1 | Figure S3.1 | Unequal small eigenvalues within clusters
# From the repository root, source this file to plot classification accuracy
# for TCLUST, RLG and the fixed-dimension and Cattell variants of tHDDC.
# Each panel uses alpha = 0.05. To plot a new run, set archivos to the three
# regenerated workspace paths in scenario order.
library(ggplot2)

archivos <- file.path("supplemental_material", "data",
                      sprintf("unequal_small_eigenvalues_scen%d_results.RData", 1:3))

titulos <- c("Scenario 1", "Scenario 2", "Scenario 3")

orden_metodos <- c(
  "TCLUST",
  "RLG",
  "tHDDC fixed",
  "tHDDC Cattell"
)

# Fixed-dimension tHDDC matrix name in each workspace.
objetos_fijos <- c(
  "accuracy_fijo",
  "accuracy_thddc_fixed",
  "accuracy_thddc_fixed"
)

# Load the accuracy matrices and reshape them for plotting. ----------------------

leer_escenario <- function(i) {
  
  archivo <- path.expand(archivos[i])
  
  if (!file.exists(archivo)) {
    stop("File not found: ", archivo)
  }
  
  entorno <- new.env(parent = baseenv())
  load(archivo, envir = entorno)
  
  objetos <- c(
    "TCLUST" = "accuracy_tclust",
    "RLG" = "accuracy_rlg",
    "tHDDC fixed" = objetos_fijos[i],
    "tHDDC Cattell" = "accuracy_catell"
  )
  
  necesarios <- c("delta_vals", unname(objetos))
  faltan <- setdiff(necesarios, ls(entorno))
  
  if (length(faltan)) {
    stop(
      titulos[i], ": missing objects: ",
      paste(faltan, collapse = ", ")
    )
  }
  
  deltas <- get("delta_vals", envir = entorno, inherits = FALSE)
  
  stopifnot(
    is.numeric(deltas),
    length(deltas) > 0L,
    all(is.finite(deltas)),
    !anyDuplicated(deltas)
  )
  
  matrices <- lapply(objetos, function(nombre) {
    get(nombre, envir = entorno, inherits = FALSE)
  })
  
  for (metodo in names(matrices)) {
    m <- matrices[[metodo]]
    
    if (!is.matrix(m) || !is.numeric(m) ||
        nrow(m) != length(deltas) || ncol(m) < 1L) {
      stop("Incompatible matrix dimensions: ", titulos[i], " / ", metodo)
    }
    
    valores <- m[is.finite(m)]
    if (any(valores < 0 | valores > 1)) {
      stop("Accuracy outside [0,1]: ", titulos[i], " / ", metodo)
    }
  }
  
  replicas_por_metodo <- vapply(matrices, ncol, integer(1))
  if (length(unique(replicas_por_metodo)) != 1L) {
    stop("Replicate counts differ across methods in ", titulos[i])
  }
  
  do.call(rbind, lapply(names(matrices), function(metodo) {
    
    m <- matrices[[metodo]]
    
    # Each row is a separation value and each column a replicate.
    data.frame(
      escenario = titulos[i],
      delta = rep(deltas, times = ncol(m)),
      replica = rep(seq_len(ncol(m)), each = nrow(m)),
      metodo = metodo,
      accuracy = as.vector(m)
    )
  }))
}

stopifnot(length(archivos) == 3L)

datos_accuracy <- do.call(
  rbind,
  lapply(seq_along(archivos), leer_escenario)
)

# Report the number of finite observations per box.
datos_accuracy$disponible <- is.finite(datos_accuracy$accuracy)

conteos <- aggregate(
  disponible ~ escenario + delta + metodo,
  data = datos_accuracy,
  FUN = sum
)
names(conteos)[4] <- "n_validos"
print(conteos)

if (any(!datos_accuracy$disponible)) {
  warning("Non-finite accuracy values omitted. See conteos.")
}

datos_accuracy <- datos_accuracy[
  datos_accuracy$disponible,
  , drop = FALSE
]

if (!nrow(datos_accuracy)) {
  stop("No accuracy values available.")
}

datos_accuracy$escenario <- factor(
  datos_accuracy$escenario,
  levels = titulos
)

datos_accuracy$metodo <- factor(
  datos_accuracy$metodo,
  levels = orden_metodos
)

# Retain all separation values on the horizontal axis.
niveles_delta <- sort(unique(conteos$delta))

datos_accuracy$delta_f <- factor(
  datos_accuracy$delta,
  levels = niveles_delta
)

# Study palette for alpha = 0.05 -------------------------------------

# Use matching opaque colours for all boxplot elements.
# Use intensity 0.6 for this trimming level.
color_opaco <- function(base, intensidad=0.6) {
  rgb <- grDevices::col2rgb(base)[, 1] / 255
  rgb <- intensidad * rgb + (1 - intensidad)
  grDevices::rgb(rgb[1], rgb[2], rgb[3])
}
colores_base <- c(
  "TCLUST"="red3", "RLG"="green3",
  "tHDDC fixed"="purple3", "tHDDC Cattell"="deepskyblue2"
)
colores_bordes <- vapply(colores_base, color_opaco, character(1))
colores_relleno <- colores_bordes
# Label each method with its trimming level.
etiquetas_metodos <- setNames(
  paste0(orden_metodos, " | alpha = 0.05"), orden_metodos
)

# Figure S3.1. Combine the three panels. --------------------------------------------------------

grafico_accuracy <- ggplot(
  datos_accuracy,
  aes(
    x = delta_f,
    y = accuracy,
    colour = metodo,
    fill = metodo
  )
)

# Draw the separation lines behind the boxes.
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
  facet_grid(
    . ~ escenario,
    scales = "fixed",
    drop = FALSE
  ) +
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
  coord_cartesian(ylim = c(0.5, 1)) +
  labs(
    x = "Delta",
    y = "Accuracy",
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

# Redisplay the figure:
# print(grafico_accuracy)
