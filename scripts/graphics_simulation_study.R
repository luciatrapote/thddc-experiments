################################################################################
# Combined plots for the simulation study
#
# Displays results from Scenarios 1, 2, and 3 side by side.
# Method colours match those used in the supplementary material.
# This script only reads saved results: it does not fit any models or save figures.
#
# HOW TO RUN
# 1. Install ggplot2 if needed: install.packages("ggplot2")
# 2. Obtain the saved result files from the three simulation scripts:
#       sim_scen_1.RData, sim_scen_2.RData, sim_scen_3.RData
#    These must contain the fitted results and metadata, not just generated data.
# 3. Set the working directory to the repository root. By default, the result
#    files are expected in scripts/. Change carpeta below if stored elsewhere.
# 4. Run: source("scripts/graficos_simulation_study.R")
#    Each file is loaded automatically into a separate environment; there is no
#    need to call load() beforehand or rerun simulations when results are available.
#
# REQUIRED OBJECTS IN THE RESULT FILES
# All scenarios: N (replicates), D (number of delta values), qg (true dimensions).
# Scenarios 1 and 2: delta_vals; accuracy_tclust; accuracy_rlg;
#   accuracy_catell*, time_catell*, q_catell*.
#   Scenario 1 suffixes: "", "1", "2", "3".
#   Scenario 2 suffixes: "", "1", "2", "4".
# Scenario 3: delta (length D), or delta_vals as a fallback;
#   acc1:acc4, time1:time4, q_catell1:q_catell4, acc5 (TCLUST), acc8 (RLG).
# Accuracy/time matrices: D x N in Scenarios 1 and 2; N x D in Scenario 3.
# Dimension arrays: D x N x 2 in every scenario. Delta grids must match.
#
# OUTPUT
# Five combined figures are displayed and stored in the list figuras:
# method accuracy, initialization accuracy, computation time, and the larger
# and smaller estimated dimensions. For example, to display a figure again:
#   print(figuras$accuracy_metodos)
################################################################################

library(ggplot2)
carpeta <- "scripts"  # Folder containing the three saved result files.
archivos <- file.path(carpeta, sprintf("sim_scen_%d.RData", 1:3))
titulos <- c("(a) Scenario 1", "(b) Scenario 2", "(c) Scenario 3")
metodos <- c("TCLUST", "RLG", "tHDDC Cattell")
# Opaque colours equivalent to 50% opacity over a white background.
tono <- function(base) {
  v <- (255 + grDevices::col2rgb(base)[, 1]) / 2
  grDevices::rgb(v[1], v[2], v[3], maxColorValue = 255)
}
pal_met <- setNames(vapply(c("red", "green3", "deepskyblue2"), tono, ""), metodos)
# Each key identifies the initial dimension, not its position within a scenario.
pal_ini <- c("True dimensions" = "#F8766D", "q_ini = 1" = "#7CAE00",
             "q_ini = 3" = "#B58900", "q_ini = 5" = "#00BFC4",
             "q_ini = 15" = "#C77CFF")

leer <- function(i) {
  e <- new.env(parent = emptyenv())
  archivo <- path.expand(archivos[i])
  if (!file.exists(archivo)) stop("File not found: ", archivo)
  load(archivo, envir = e)
  obj <- function(nombre) {
    if (!exists(nombre, e, inherits = FALSE)) stop(archivo, ": missing object ", nombre)
    get(nombre, e, inherits = FALSE)
  }
  N <- obj("N")
  D <- obj("D")
  # Scenario 3 uses delta[d]; Scenarios 1 and 2 use delta_vals[d].
  delta <- if (i == 3 && length(e$delta) == D) e$delta else obj("delta_vals")
  stopifnot(length(delta) == D, all(is.finite(delta)), !anyDuplicated(delta))
  if (i == 3) {
    ac <- paste0("acc", 1:4); ti <- paste0("time", 1:4)
    qs <- paste0("q_catell", 1:4); otros <- c("acc5", "acc8")
  } else {
    # In Scenario 2, suffix 3 starts at dimension 10; suffix 4 starts at 15.
    suf <- c("", "1", "2", if (i == 1) "3" else "4")
    ac <- paste0("accuracy_catell", suf); ti <- paste0("time_catell", suf)
    qs <- paste0("q_catell", suf); otros <- c("accuracy_tclust", "accuracy_rlg")
  }
  ini <- c("True dimensions", paste("q_ini =", if (i == 1) c(1,3,5) else c(1,5,15)))
  matriz <- function(nombre) {
    m <- obj(nombre)
    if (i == 3) m <- t(m)
    if (!is.matrix(m) || !all(dim(m) == c(D,N))) stop("Unexpected matrix dimensions: ", nombre)
    m
  }
  largo <- function(m, clave, figura) {
    data.frame(panel = titulos[i], delta = rep(delta, times = N),
               replica = rep(seq_len(N), each = D), grupo = clave,
               figura = figura, valor = as.vector(m))
  }
  out <- lapply(seq_along(metodos), function(j)
    largo(matriz(c(otros, ac[1])[j]), metodos[j], "accuracy_metodos"))
  for (j in seq_along(ini)) {
    q <- obj(qs[j])
    stopifnot(identical(as.integer(dim(q)), as.integer(c(D,N,2))))
    if (any(q <= 0, na.rm = TRUE))
      stop(archivo, ": non-positive dimensions in ", qs[j], "; check for incomplete replicates.")
    out <- c(out, list(largo(matriz(ac[j]), ini[j], "accuracy_ini"),
                       largo(matriz(ti[j]), ini[j], "tiempo"),
                       largo(apply(q, 1:2, max), ini[j], "mayor"),
                       largo(apply(q, 1:2, min), ini[j], "menor")))
  }
  list(datos = do.call(rbind, out), delta = delta, qg = obj("qg"))
}

paneles <- lapply(1:3, leer)
for (p in paneles) stopifnot(isTRUE(all.equal(sort(p$delta), sort(paneles[[1]]$delta))))
datos <- do.call(rbind, lapply(paneles, function(p) p$datos))
datos$panel <- factor(datos$panel, levels = titulos)
niveles <- sort(unique(round(datos$delta, 10)))
datos$x <- factor(round(datos$delta, 10), levels = niveles)
if (any(!is.finite(datos$valor))) warning("Non-finite values are omitted.")
datos <- datos[is.finite(datos$valor), ]
referencias <- data.frame(panel = factor(titulos, levels = titulos),
                          mayor = vapply(paneles, function(p) max(p$qg), numeric(1)),
                          menor = vapply(paneles, function(p) min(p$qg), numeric(1)))

dibujar <- function(id, eje_y) {
  d <- datos[datos$figura == id, ]
  es_met <- id == "accuracy_metodos"
  pal <- if (es_met) pal_met else pal_ini
  leyenda <- if (es_met) "Method and trimming level" else "tHDDC initialization"
  etiquetas <- if (es_met) paste0(names(pal), " | alpha = 0.05") else names(pal)
  d$grupo <- factor(d$grupo, levels = names(pal))
  g <- ggplot(d, aes(x, valor, colour = grupo, fill = grupo))
  if (length(niveles) > 1) g <- g + geom_vline(
    xintercept = seq_len(length(niveles)-1) + 0.5, colour = "grey80", linewidth = 0.4)
  if (id %in% c("mayor","menor")) {
    ref <- referencias
    ref$real <- ref[[id]]
    g <- g + geom_hline(data = ref, aes(yintercept = real), linetype = "dashed")
  }
  if (startsWith(id, "accuracy")) g <- g +
    #geom_hline(yintercept = 0.95, linetype = "dashed", linewidth = 0.4) +
    coord_cartesian(ylim = c(0.5,1))
  g + geom_boxplot(position = position_dodge(0.8), linewidth = 0.65) +
    facet_grid(. ~ panel, scales = "fixed") +
    scale_x_discrete(drop = FALSE) +
    scale_colour_manual(aesthetics = c("colour","fill"), values = pal,
                        breaks = names(pal), labels = etiquetas, name = leyenda) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.major.x = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text.x = element_text(face = "bold")) +
    labs(x = "Delta", y = eje_y)
}
figuras <- list(
  accuracy_metodos = dibujar("accuracy_metodos", "Classification accuracy"),
  accuracy_ini = dibujar("accuracy_ini", "Classification accuracy"),
  tiempo = dibujar("tiempo", "Computation time (seconds)"),
  dimension_mayor = dibujar("mayor", "Larger estimated intrinsic dimension"),
  dimension_menor = dibujar("menor", "Smaller estimated intrinsic dimension")
)
for (g in figuras) print(g)

