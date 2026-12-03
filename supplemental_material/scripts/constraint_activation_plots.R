# Section S1.1.3 | Activation of the constraints
# Run from the repository root with dimension_mode set to "Fijas" for Figure
# S1.6 and "Cattell" for Figure S1.7. Each run reads three saved workspaces
# and displays one figure. Hatch density reflects the activation frequency.
library(ggplot2)
library(patchwork)

# Choose "Fijas" (true dimensions) or "Cattell" (estimated dimensions).
dimension_mode <- "Fijas"
stopifnot(dimension_mode %in% c("Fijas", "Cattell"))
results_dir <- file.path("supplemental_material", "data")
archivos <- file.path(results_dir, sprintf("analisis_sensitivo_scen%d_%s.RData",
                                         1:3, tolower(dimension_mode)))
titulos <- c(
  "Setting 1",
  "Setting 2",
  "Setting 3"
)

# Scenario index within each workspace.
escenarios <- c(1, 2, 3)

modos <- rep(dimension_mode, 3)

# Cross coordinates in each panel. Use NULL to omit a cross.
coordenadas_cruz <- list(
  c(1.8, 3),
  c(1.81, 1.6),
  c(1.3, 2)
)

stopifnot(
  length(archivos) == 3L,
  length(titulos) == 3L,
  length(escenarios) == 3L,
  length(modos) == 3L,
  length(coordenadas_cruz) == 3L
)

# Format small values to one decimal place and retain powers of 100.
etiquetas_restriccion <- function(valores) {
  textos <- vapply(valores, function(v) {
    k <- round(log(v, base=100))
    if (is.finite(k) && k >= 1 && abs(log(v, base=100)-k) < 1e-10) {
      if (k == 1) return("100")
      return(paste0("100^", as.integer(k)))
    }
    paste0("'", formatC(v, format="f", digits=1, decimal.mark="."), "'")
  }, character(1))
  parse(text=textos)
}

# Construct the diagonal hatch segments in each grid cell.
max_lineas <- 6L
crear_lineas <- function(x, y, frecuencia, sentido) {
  n_lineas <- if (frecuencia <= 0) 0L else
    min(max_lineas, max(1L, ceiling(frecuencia*max_lineas-1e-10)))
  if (n_lineas == 0) return(data.frame(x=numeric(), xend=numeric(),
                                       y=numeric(), yend=numeric(), restriccion=character()))
  cortes <- if (n_lineas == 1) 0 else
    seq(-0.90, 0.90, length.out=n_lineas+2)[-c(1,n_lineas+2)]
  izquierda <- pmax(-0.48, -0.48-cortes)
  derecha <- pmin(0.48, 0.48-cortes)
  data.frame(x=x+izquierda, xend=x+derecha,
             y=y+sentido*(izquierda+cortes), yend=y+sentido*(derecha+cortes),
             restriccion=if (sentido == 1) "c1" else "c2")
}

crear_panel <- function(archivo, escenario, titulo,
                        modo = NULL, cruz = NULL) {
  
  archivo <- path.expand(archivo)
  if (!file.exists(archivo)) {
    stop("No existe el archivo: ", archivo)
  }
  
  entorno <- new.env(parent = baseenv())
  load(archivo, envir = entorno)
  
  if (!all(c("resultados_sensibilidad", "configuracion") %in%
           ls(entorno))) {
    stop("Faltan resultados_sensibilidad o configuracion: ", archivo)
  }
  
  resultados <- entorno$resultados_sensibilidad
  cfg <- entorno$configuracion
  
  columnas <- c(
    "escenario", "modo", "replica", "c1", "c2", "estado", "evaluable"
  )
  stopifnot(all(columnas %in% names(resultados)))
  
  N_panel <- cfg$N
  stopifnot(
    length(N_panel) == 1L,
    is.finite(N_panel),
    N_panel >= 1,
    N_panel == floor(N_panel)
  )
  
  if (!escenario %in% cfg$escenarios) {
    stop("El escenario solicitado no está en: ", archivo)
  }
  
  if (is.null(modo)) {
    if (length(cfg$modos) != 1L) {
      stop("Indica un único modo para el archivo: ", archivo)
    }
    modo <- as.character(cfg$modos)
  }
  
  stopifnot(length(modo) == 1L, modo %in% cfg$modos)
  
  original <- resultados[
    resultados$escenario %in% escenario &
      resultados$modo %in% modo,
  ]
  
  if (anyDuplicated(original[c("c1", "c2", "replica")])) {
    stop("Hay réplicas duplicadas en: ", archivo)
  }
  stopifnot(all(original$replica %in% seq_len(N_panel)))
  
  eje_c1 <- sort(unique(cfg$c1_vals))
  eje_c2 <- sort(unique(cfg$c2_vals))
  
  stopifnot(
    length(eje_c1) > 0L,
    length(eje_c2) > 0L,
    all(original$c1 %in% eje_c1),
    all(original$c2 %in% eje_c2)
  )
  
  celdas <- expand.grid(
    c1 = eje_c1,
    c2 = eje_c2,
    KEEP.OUT.ATTRS = FALSE
  )
  
  celdas$x <- match(celdas$c1, eje_c1)
  celdas$y <- match(celdas$c2, eje_c2)
  celdas$completa <- FALSE
  celdas$p1 <- celdas$p2 <- NA_real_
  
  lineas <- data.frame(
    x = numeric(), xend = numeric(),
    y = numeric(), yend = numeric(),
    restriccion = character()
  )
  
  for (j in seq_len(nrow(celdas))) {
    r <- original[
      original$c1 == celdas$c1[j] &
        original$c2 == celdas$c2[j],
    ]
    
    valido <- r$evaluable %in% TRUE & r$estado %in% 0:3
    completa <- nrow(r) == N_panel && all(valido)
    celdas$completa[j] <- completa
    
    if (!completa) next
    
    frecuencias <- c(
      sum(r$estado %in% c(1, 3)),
      sum(r$estado %in% c(2, 3))
    ) / N_panel
    
    celdas$p1[j] <- frecuencias[1]
    celdas$p2[j] <- frecuencias[2]
    
    for (k in 1:2) {
      lineas <- rbind(
        lineas,
        crear_lineas(
          celdas$x[j],
          celdas$y[j],
          frecuencias[k],
          c(1, -1)[k]
        )
      )
    }
  }
  
  grafico <- ggplot(celdas, aes(x, y)) +
    geom_tile(
      fill = "grey97",
      colour = "grey75",
      linewidth = 0.3,
      width = 1,
      height = 1
    ) +
    geom_segment(
      data = lineas,
      aes(
        x = x, y = y,
        xend = xend, yend = yend,
        colour = restriccion
      ),
      inherit.aes = FALSE,
      linewidth = 0.5,
      show.legend = TRUE
    ) +
    geom_text(
      data = subset(celdas, !completa),
      label = "X",
      size = 3
    ) +
    scale_colour_manual(
      name = "Activated constraints",
      limits = c("c1", "c2"),
      breaks = c("c1", "c2"),
      labels = expression(c[1], c[2]),
      values = c(c1 = "#0072B2", c2 = "#D73027"),
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = seq_along(eje_c1) - 0.5,
      labels = etiquetas_restriccion(eje_c1),
      limits = c(0.5, length(eje_c1) + 0.5),
      expand = expansion(mult = 0, add = 0)
    ) +
    scale_y_continuous(
      breaks = seq_along(eje_c2) - 0.5,
      labels = etiquetas_restriccion(eje_c2),
      limits = c(0.5, length(eje_c2) + 0.5),
      expand = expansion(mult = 0, add = 0)
    ) +
    coord_fixed() +
    labs(
      #title = titulo,
      x = expression(c[1]),
      y = expression(c[2])
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(hjust = 0.5),
      legend.position = "top"
    )
  
  if (!is.null(cruz)) {
    stopifnot(
      length(cruz) == 2L,
      all(is.finite(cruz)),
      length(eje_c1) >= 2L,
      length(eje_c2) >= 2L
    )
    
    x_cruz <- approx(
      eje_c1, seq_along(eje_c1) - 0.5,
      xout = cruz[1], rule = 1
    )$y
    
    y_cruz <- approx(
      eje_c2, seq_along(eje_c2) - 0.5,
      xout = cruz[2], rule = 1
    )$y
    
    if (is.finite(x_cruz) && is.finite(y_cruz)) {
      grafico <- grafico +
        annotate(
          "point",
          x = x_cruz, y = y_cruz,
          shape = 4, colour = "black",
          size = 2, stroke = 1.3
        )
    } else {
      warning("La cruz queda fuera de la rejilla en: ", titulo)
    }
  }
  
  # Add a circle at (c1, c2) = (5, 3).
  # Interpolate using the original grid values.
  stopifnot(length(eje_c1) >= 2L, length(eje_c2) >= 2L)
  x_circulo <- approx(eje_c1, seq_along(eje_c1)-0.5, xout=5, rule=1)$y
  y_circulo <- approx(eje_c2, seq_along(eje_c2)-0.5, xout=3, rule=1)$y
  if (is.finite(x_circulo) && is.finite(y_circulo)) {
    grafico <- grafico + annotate(
      "point", x=x_circulo, y=y_circulo,
      shape=21, fill=NA, colour="black", size=2.5, stroke=1
    )
  } else warning("La coordenada (5,3) queda fuera de la rejilla en: ", titulo)
  
  list(
    grafico = grafico,
    frecuencias = celdas,
    eje_c1 = eje_c1,
    eje_c2 = eje_c2
  )
}

# Load the three workspaces and build the panels.
paneles <- lapply(seq_along(archivos), function(i) {
  crear_panel(
    archivo = archivos[i],
    escenario = escenarios[i],
    titulo = titulos[i],
    modo = modos[[i]],
    cruz = coordenadas_cruz[[i]]
  )
})

# All panels must share the same grid so that
# equal positions represent equal constraint values.
misma_rejilla <- vapply(paneles, function(panel) {
  identical(panel$eje_c1, paneles[[1]]$eje_c1) &&
    identical(panel$eje_c2, paneles[[1]]$eje_c2)
}, logical(1))

if (!all(misma_rejilla)) {
  stop("Las rejillas difieren entre archivos; hay que unificarlas para comparar los paneles.")
}

graficas <- lapply(paneles, function(panel) panel$grafico)

# Arrange the three panels in one row with a shared legend.
grafico_final <- (
  wrap_plots(graficas, nrow = 1, guides = "collect")
) & theme(legend.position = "top")

print(grafico_final)

# Keep the cell frequencies available in the R session.
frecuencias_paneles <- lapply(paneles, function(panel) panel$frecuencias)

# The plot is displayed in the current graphics device.
