# Sections S1.1.1 and S1.1.2 | Accuracy, objective values and intrinsic dimensions
# From the repository root, run once for each dimension_mode below.
# Fijas: Figures S1.1 and S1.2. Cattell: Figures S1.3, S1.4 and S1.5.
# The three scenario files are loaded separately. The plots appear in the R
# graphics device. grafico_accuracy is an additional retained-inlier diagnostic.
library(ggplot2)

# Choose "Fijas" (true dimensions) or "Cattell" (estimated dimensions).
dimension_mode <- "Fijas"
stopifnot(dimension_mode %in% c("Fijas", "Cattell"))
results_dir <- file.path("supplemental_material", "data")
archivos <- file.path(results_dir, sprintf("analisis_sensitivo_scen%d_%s.RData",
                                         1:3, tolower(dimension_mode)))

titulos <- c("Scenario 1", "Scenario 2", "Scenario 3")
escenarios <- 1:3
modos <- rep(dimension_mode, 3)

# The fitted objective is maximized.
# log_gap is log10(1 + median replicate shortfall) and allows negative objectives.
# log_ratio is the median log10 ratio and requires positive objectives.
# Each replicate uses the best evaluable objective observed on its own grid
# for the selected scenario and mode.
medida_objetivo <- "log_gap"

# By default each cell requires N evaluable, finite results.
# Use the same replicates for all summaries.
# The reference maximum also requires a complete grid.
# Set FALSE to use available objectives from incomplete grids.
# See diagnostico_referencias for replicate coverage.
exigir_rejilla_completa_objetivo <- TRUE
mostrar_numeros <- TRUE
etiquetas_en_bordes <- TRUE  # Place labels on cell boundaries as in the supplement.

stopifnot(length(archivos) == 3L, length(titulos) == 3L,
          !anyDuplicated(titulos), length(escenarios) == 3L,
          length(modos) == 3L,
          medida_objetivo %in% c("log_gap", "log_ratio"))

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

leer_panel <- function(i) {
  archivo <- path.expand(archivos[i])
  if (!file.exists(archivo)) stop("No existe: ", archivo)
  e <- new.env(parent=baseenv())
  load(archivo, envir=e)  # Load objects into the panel environment.
  if (!all(c("resultados_sensibilidad", "configuracion") %in% ls(e)))
    stop("Faltan resultados/configuracion: ", archivo)
  cfg <- e$configuracion
  d <- e$resultados_sensibilidad
  necesarias <- c("escenario", "modo", "replica", "c1", "c2", "evaluable",
                  "accuracy_retenidos", "objetivo", "n11", "n22", "TP")
  stopifnot(is.data.frame(d), all(necesarias %in% names(d)),
            escenarios[i] %in% cfg$escenarios, modos[i] %in% cfg$modos)
  N <- cfg$N
  stopifnot(length(N)==1L, is.finite(N), N>=1, N==floor(N))
  d <- d[d$escenario %in% escenarios[i] & d$modo %in% modos[i], , drop=FALSE]
  # Overall accuracy counts correctly assigned inliers and trimmed contaminants.
  tamanos <- unlist(cfg[c("n1", "n2", "n_cont")], use.names=FALSE)
  if (length(tamanos) != 3L || any(!is.finite(tamanos)) ||
      any(tamanos < 0) || sum(tamanos) <= 0)
    stop("Faltan tamanos poblacionales validos en configuracion: ", archivo)
  n_total <- sum(tamanos)
  d$accuracy_total <- (d$n11 + d$n22 + d$TP) / n_total
  d$accuracy_total[!d$evaluable %in% TRUE] <- NA_real_
  finitos_total <- is.finite(d$accuracy_total)
  if (any(d$accuracy_total[finitos_total] < 0 |
          d$accuracy_total[finitos_total] > 1))
    stop("Accuracy total fuera de [0,1]: ", archivo)
  eje1 <- sort(unique(cfg$c1_vals))
  eje2 <- sort(unique(cfg$c2_vals))
  stopifnot(length(eje1)>0, length(eje2)>0,
            all(is.finite(eje1)), all(is.finite(eje2)),
            all(eje1>=1), all(eje2>=1),
            all(d$c1 %in% eje1), all(d$c2 %in% eje2),
            all(d$replica %in% seq_len(N)),
            !anyDuplicated(d[c("replica", "c1", "c2")]))
  # Verify that each replicate uses one sample.
  if ("clave_datos" %in% names(d)) {
    claves <- split(as.character(d$clave_datos), d$replica)
    if (any(vapply(claves, function(x) anyNA(x) || length(unique(x))!=1L,
                   logical(1)))) stop("Muestras incompatibles dentro de una replica: ", archivo)
  }
  d$gap <- d$log_ratio <- NA_real_
  referencias <- data.frame(panel=titulos[i], replica=seq_len(N),
                            n_objetivos=0L, completa=FALSE, maximo=NA_real_)
  n_celdas <- length(eje1)*length(eje2)
  for (r in seq_len(N)) {
    idx <- which(d$replica == r)
    ok <- idx[d$evaluable[idx] %in% TRUE & is.finite(d$objetivo[idx])]
    referencias$n_objetivos[r] <- length(ok)
    completa <- length(ok)==n_celdas
    referencias$completa[r] <- completa
    if (!length(ok) || (exigir_rejilla_completa_objetivo && !completa)) next
    M <- max(d$objetivo[ok])
    referencias$maximo[r] <- M
    d$gap[ok] <- M-d$objetivo[ok]
    if (medida_objetivo=="log_ratio") {
      if (any(d$objetivo[ok]<=0)) stop(
        "log_ratio requiere objetivos positivos. Usa log_gap en: ", archivo)
      # Subtract logarithms to avoid overflow.
      d$log_ratio[ok] <- log10(M)-log10(d$objetivo[ok])
    }
  }
  g <- expand.grid(c1=eje1, c2=eje2, KEEP.OUT.ATTRS=FALSE)
  g$panel <- titulos[i]
  g$N <- N
  g$n_accuracy <- g$n_accuracy_total <- g$n_objetivo <- 0L
  g$accuracy_mediana <- g$accuracy_total_mediana <- g$gap_mediano <- g$objetivo_mapa <- NA_real_
  for (j in seq_len(nrow(g))) {
    x <- d[d$c1==g$c1[j] & d$c2==g$c2[j], , drop=FALSE]
    ok_a <- x$evaluable %in% TRUE & is.finite(x$accuracy_retenidos)
    if (any(x$accuracy_retenidos[ok_a]<0 | x$accuracy_retenidos[ok_a]>1))
      stop("Accuracy fuera de [0,1]: ", archivo)
    g$n_accuracy[j] <- sum(ok_a)
    if (sum(ok_a)==N) g$accuracy_mediana[j] <- median(x$accuracy_retenidos)
    # Require all N replicates for overall accuracy.
    ok_total <- x$evaluable %in% TRUE & is.finite(x$accuracy_total)
    g$n_accuracy_total[j] <- sum(ok_total)
    if (sum(ok_total) == N)
      g$accuracy_total_mediana[j] <- median(x$accuracy_total[ok_total])
    v <- if (medida_objetivo=="log_gap") x$gap else x$log_ratio
    ok_o <- x$evaluable %in% TRUE & is.finite(v)
    g$n_objetivo[j] <- sum(ok_o)
    if (sum(ok_o)==N) {
      g$gap_mediano[j] <- median(x$gap)
      g$objetivo_mapa[j] <- if (medida_objetivo=="log_gap")
        log1p(g$gap_mediano[j])/log(10) else median(x$log_ratio)
    }
  }
  if (any(!referencias$completa)) warning(
    titulos[i], ": hay replicas con rejilla incompleta/no evaluable; consultar diagnostico_referencias.")
  list(resumen=g, referencias=referencias, eje1=eje1, eje2=eje2,
       detalle=d)
}

paneles <- lapply(seq_along(archivos), leer_panel)
eje_c1 <- paneles[[1]]$eje1
eje_c2 <- paneles[[1]]$eje2
if (!all(vapply(paneles, function(p) {
  identical(p$eje1,eje_c1) && identical(p$eje2,eje_c2)
}, logical(1)))) stop("Las tres rejillas deben coincidir para compartir los ejes.")

resumen_paneles <- do.call(rbind, lapply(paneles, function(p) p$resumen))
diagnostico_referencias <- do.call(rbind, lapply(paneles, function(p) p$referencias))
resumen_paneles$panel <- factor(resumen_paneles$panel, levels=titulos)
resumen_paneles$x <- match(resumen_paneles$c1,eje_c1)
resumen_paneles$y <- match(resumen_paneles$c2,eje_c2)
print(diagnostico_referencias)

crear_mapa <- function(variable, titulo, leyenda, limites, alto,
                       numeros = mostrar_numeros) {
  d <- resumen_paneles
  d$valor <- d[[variable]]
  decimales <- if (variable == "objetivo_mapa") 1 else 2
  d$etiqueta <- ifelse(
    is.finite(d$valor),
    formatC(d$valor, digits=decimales, format="f", decimal.mark="."),
    "X"
  )
  desplazamiento <- if (etiquetas_en_bordes) 0.5 else 0
  grafico <- ggplot(d, aes(x,y,fill=valor)) +
    geom_tile(colour="grey80", linewidth=0.25, width=1, height=1) +
    facet_wrap(~panel, nrow=1) +
    scale_x_continuous(breaks=seq_along(eje_c1)-desplazamiento,
                       labels=etiquetas_restriccion(eje_c1),
                       limits=c(0.5,length(eje_c1)+0.5), expand=expansion(mult=0)) +
    scale_y_continuous(breaks=seq_along(eje_c2)-desplazamiento,
                       labels=etiquetas_restriccion(eje_c2),
                       limits=c(0.5,length(eje_c2)+0.5), expand=expansion(mult=0)) +
    scale_fill_viridis_c(
      option = "D",
      direction = 1,
      limits = limites,
      na.value = "grey85",
      name = leyenda
    )+
    coord_fixed() +
    labs(x=expression(c[1]), y=expression(c[2]), title=NULL)+
    #caption="X: incomplete or non-evaluable summary. Each tile represents a tested parameter pair.") +
    theme_bw(base_size=11) +
    theme(panel.grid=element_blank(),
          axis.text.x=element_text(angle=45,hjust=1),
          legend.position="bottom", plot.title=element_text(hjust=0.5))
  if (numeros) {
    grafico <- grafico + geom_text(aes(label=etiqueta),size=2.3)
  } else {
    grafico <- grafico + geom_text(data=d[!is.finite(d$valor),],label="X",size=2.5)
  }
  grafico
}

grafico_accuracy <- crear_mapa(
  "accuracy_mediana", "Median accuracy",
  "Median accuracy", c(0,1), "#2166AC")

grafico_accuracy_total <- crear_mapa(
  "accuracy_total_mediana", "Median accuracy on all observations",
  "Median accuracy on all observations", c(0,1), "#2166AC")

finitos <- resumen_paneles$objetivo_mapa[is.finite(resumen_paneles$objetivo_mapa)]
if (!length(finitos)) warning("No hay resumenes de objetivo disponibles; revisar diagnostico_referencias.")
max_escala <- if (length(finitos) && max(finitos)>0) max(finitos) else 1
# Keep the log transformation used in the objective plot.
leyenda_obj <- if (medida_objetivo == "log_gap")
  "Difference from the best observed objective value (log scale)" else
    "Log-ratio to the best observed objective value"
grafico_objetivo <- crear_mapa(
  "objetivo_mapa", "Objective shortfall from the best observed fit (lower is better)",
  leyenda_obj, c(0,max_escala), "#B35806", numeros=TRUE)

# Summarize ordered intrinsic dimensions across the three scenarios.

resumir_dimensiones <- function(i) {
  d <- paneles[[i]]$detalle
  
  if (!all(c("q_mayor", "q_menor") %in% names(d))) {
    stop("Faltan q_mayor y q_menor en el archivo: ", archivos[i])
  }
  
  g <- paneles[[i]]$resumen
  salida <- list()
  
  for (variable in c("q_mayor", "q_menor")) {
    tabla <- g[c("c1", "c2", "panel", "N")]
    tabla$dimension <- variable
    tabla$valor <- NA_real_
    
    for (j in seq_len(nrow(tabla))) {
      x <- d[
        d$c1 == tabla$c1[j] & d$c2 == tabla$c2[j],
        , drop = FALSE
      ]
      
      ok <- x$evaluable %in% TRUE & is.finite(x[[variable]])
      
      if (sum(ok) == tabla$N[j]) {
        tabla$valor[j] <- median(x[[variable]][ok])
      }
    }
    
    salida[[variable]] <- tabla
  }
  
  do.call(rbind, salida)
}

# Combine median dimensions across panels.
datos_dimensiones <- do.call(
  rbind,
  lapply(seq_along(paneles), resumir_dimensiones)
)

# Ordered true dimensions by scenario.
dimensiones_reales <- data.frame(
  escenario = c(1, 2, 3),
  q_mayor_real = c(3, 10, 10),
  q_menor_real = c(1, 5, 5)
)

# Match the panel titles to the selected scenarios.
indice_panel <- match(as.character(datos_dimensiones$panel), titulos)
indice_real <- match(
  escenarios[indice_panel],
  dimensiones_reales$escenario
)

if (anyNA(indice_real)) {
  stop("Faltan dimensiones verdaderas para algún panel.")
}

datos_dimensiones$dimension_real <- ifelse(
  datos_dimensiones$dimension == "q_mayor",
  dimensiones_reales$q_mayor_real[indice_real],
  dimensiones_reales$q_menor_real[indice_real]
)

# Retain the original median and calculate the signed error.
datos_dimensiones$mediana_estimada <- datos_dimensiones$valor
datos_dimensiones$valor <- (
  datos_dimensiones$mediana_estimada -
    datos_dimensiones$dimension_real
)

datos_dimensiones$panel <- factor(
  datos_dimensiones$panel,
  levels = titulos
)

datos_dimensiones$dimension <- factor(
  datos_dimensiones$dimension,
  levels = c("q_mayor", "q_menor"),
  labels = c("Larger dimension", "Smaller dimension")
)

datos_dimensiones$x <- match(datos_dimensiones$c1, eje_c1)
datos_dimensiones$y <- match(datos_dimensiones$c2, eje_c2)

# Labels show median estimates. Fill shows the signed error.
datos_dimensiones$etiqueta <- ifelse(
  is.finite(datos_dimensiones$valor),
  formatC(
    datos_dimensiones$mediana_estimada,
    format = "f",
    digits =0,
    decimal.mark = "."
  ),
  "X"
)

valores_dim <- datos_dimensiones$valor[
  is.finite(datos_dimensiones$valor)
]

# Symmetric colour limits give equal weight to errors of the same magnitude.
limite_error <- if (length(valores_dim)) {
  max(1, max(abs(valores_dim)))
} else {
  warning("No hay errores de estimación de dimensiones disponibles.")
  1
}

desplazamiento <- if (etiquetas_en_bordes) 0.5 else 0

grafico_dimensiones <- ggplot(
  datos_dimensiones,
  aes(x = x, y = y, fill = valor)
) +
  geom_tile(
    colour = "grey80",
    linewidth = 0.25,
    width = 1,
    height = 1
  ) +
  facet_grid(
    dimension ~ panel,
    labeller = labeller(
      panel = as_labeller(
        c(
          "Scenario 1" =
            "'Scenario 1 — True'~(list(q[1],q[2])) == (list(3,1))",
          "Scenario 2" =
            "'Scenario 2 — True'~(list(q[1],q[2])) == (list(10,5))",
          "Scenario 3" =
            "'Scenario 3 — True'~(list(q[1],q[2])) == (list(10,5))"
        ),
        default = label_parsed
      )
    )
  ) +
  scale_x_continuous(
    breaks = seq_along(eje_c1) - desplazamiento,
    labels = etiquetas_restriccion(eje_c1),
    limits = c(0.5, length(eje_c1) + 0.5),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    breaks = seq_along(eje_c2) - desplazamiento,
    labels = etiquetas_restriccion(eje_c2),
    limits = c(0.5, length(eje_c2) + 0.5),
    expand = expansion(mult = 0)
  ) +
  scale_fill_gradient2(
    low = "#2166AC",       # Underestimation.
    mid = "#FFFFFF",       # Correct dimension.
    high = "#B2182B",      # Overestimation.
    midpoint = 0,
    limits = c(-limite_error, limite_error),
    na.value = "grey85",
    name = "Median estimated dimension minus true dimension"
  ) +
  coord_fixed() +
  labs(
    x = expression(c[1]),
    y = expression(c[2])
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

if (mostrar_numeros) {
  grafico_dimensiones <- grafico_dimensiones +
    geom_text(aes(label = etiqueta), size = 2.3)
} else {
  grafico_dimensiones <- grafico_dimensiones +
    geom_text(
      data = subset(datos_dimensiones, !is.finite(valor)),
      label = "X",
      size = 2.5
    )
}

# Add reference markers before printing.

# Population eigenvalue ratios

referencias_reales <- data.frame(
  escenario = c(1, 2, 3),
  c1_real = c(9 / 5, 20 / 11, 20 / 15),
  c2_real = c(0.45 / 0.15, 0.25 / 0.15, 0.8 / 0.4)
)

# Match reference ratios to the scenario in each panel.
indices <- match(escenarios, referencias_reales$escenario)

if (anyNA(indices)) {
  stop("Faltan referencias poblacionales para algún escenario.")
}

cruces <- data.frame(
  panel = factor(titulos, levels = titulos),
  c1_real = referencias_reales$c1_real[indices],
  c2_real = referencias_reales$c2_real[indices]
)

# Apply the same position mapping as the axes.
desplazamiento_cruz <- if (etiquetas_en_bordes) 0.5 else 0

stopifnot(length(eje_c1) >= 2L, length(eje_c2) >= 2L)

cruces$x <- approx(
  x = eje_c1,
  y = seq_along(eje_c1) - desplazamiento_cruz,
  xout = cruces$c1_real,
  rule = 1
)$y

cruces$y <- approx(
  x = eje_c2,
  y = seq_along(eje_c2) - desplazamiento_cruz,
  xout = cruces$c2_real,
  rule = 1
)$y

if (any(!is.finite(cruces$x) | !is.finite(cruces$y))) {
  stop("Alguna referencia poblacional queda fuera de la rejilla.")
}

anadir_cruces <- function(grafico) {
  grafico +
    geom_point(
      data = cruces,
      aes(x = x, y = y),
      inherit.aes = FALSE,
      shape = 4,
      colour = "red",
      size = 3,
      stroke = 0.9,
      show.legend = FALSE
    )
}

grafico_accuracy <- anadir_cruces(grafico_accuracy)
grafico_accuracy_total <- anadir_cruces(grafico_accuracy_total)
grafico_objetivo <- anadir_cruces(grafico_objetivo)

# Omit the dimension variable from the marker data
# to repeat the reference in both dimension rows.
grafico_dimensiones <- anadir_cruces(grafico_dimensiones)

# Draw an open red circle at (5, 3) in each panel.
# Interpolate on the original grid before rounding labels.
coordenada_circulo <- c(5, 3)
circulos <- data.frame(
  panel=factor(titulos, levels=titulos),
  x=approx(eje_c1, seq_along(eje_c1)-desplazamiento_cruz,
           xout=coordenada_circulo[1], rule=1)$y,
  y=approx(eje_c2, seq_along(eje_c2)-desplazamiento_cruz,
           xout=coordenada_circulo[2], rule=1)$y
)
if (any(!is.finite(circulos$x) | !is.finite(circulos$y)))
  stop("La coordenada (5,3) queda fuera de la rejilla.")
anadir_circulos <- function(grafico) {
  grafico + geom_point(
    data=circulos, aes(x=x, y=y), inherit.aes=FALSE,
    shape=21, fill=NA, colour="red", size=2.5, stroke=1,
    show.legend=FALSE
  )
}
grafico_accuracy <- anadir_circulos(grafico_accuracy)
grafico_accuracy_total <- anadir_circulos(grafico_accuracy_total)
grafico_objetivo <- anadir_circulos(grafico_objetivo)
grafico_dimensiones <- anadir_circulos(grafico_dimensiones)

print(grafico_accuracy_total)
print(grafico_objetivo)
if (dimension_mode == "Cattell") print(grafico_dimensiones)
