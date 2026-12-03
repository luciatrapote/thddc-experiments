# Section S3.3 | Figures S3.3, S3.4 and S3.5
# Run from the repository root once for each scenario. The two heatmaps show
# mean inlier accuracy (left in the supplement) and joint recovery of the two
# true intrinsic dimensions (right). Rows show delta, columns show method.
library(ggplot2)

escenario_grafico <- 1  # Select 1, 2 or 3.
stopifnot(length(escenario_grafico) == 1L, escenario_grafico %in% 1:3)
results_dir <- file.path("supplemental_material", "data")
results_file <- file.path(results_dir, sprintf("eigenvalue_gap_scen%d_results.RData", escenario_grafico))
saved <- new.env(parent=baseenv())
load(results_file, envir=saved)
stopifnot(is.data.frame(saved$resultados))
resultados <- saved$resultados
rm(saved)
alpha_grafico <- 0.05
requeridas <- c("escenario", "delta", "gap", "replica", "metodo",
                "alpha", "dimension", "umbral", "correcto", "q_exactas")
stopifnot(all(requeridas %in% names(resultados)))

# Keep Cattell fits from HDDC and tHDDC with 5% trimming.
datos <- resultados[
  resultados$escenario %in% escenario_grafico &
    resultados$dimension %in% "Cattell" &
    (resultados$metodo %in% "HDDC" |
       (resultados$metodo %in% "tHDDC" &
          !is.na(resultados$alpha) &
          abs(resultados$alpha-alpha_grafico) < 1e-8)),
  , drop=FALSE
]
if (!nrow(datos)) stop("No results for the selected fits.")

datos$panel <- ifelse(datos$metodo == "HDDC", "HDDC Cattell",
                      "tHDDC Cattell | alpha=0.05")
orden_paneles <- c("HDDC Cattell", "tHDDC Cattell | alpha=0.05")
datos$threshold <- suppressWarnings(as.numeric(as.character(datos$umbral)))
stopifnot(all(is.finite(datos$threshold)), all(is.finite(datos$gap)),
          all(is.finite(datos$delta)))
claves <- c("delta", "gap", "panel", "threshold")
if (anyDuplicated(datos[c(claves, "replica")]))
  stop("Duplicate replicates in a heatmap cell.")

# Average the joint success indicator among evaluable fits in each cell.
# Grey cells have no evaluable recovery values.
# The original dimensions are unidentifiable at a zero eigengap.
grupos <- split(datos, interaction(datos[claves], drop=TRUE))
resumen_recuperacion <- do.call(rbind, lapply(grupos, function(d) {
  ok <- d$correcto %in% TRUE & is.finite(d$q_exactas) & d$gap > 0
  if (any(!d$q_exactas[ok] %in% c(0, 1)))
    stop("q_exactas must be a binary indicator.")
  cbind(d[1, claves, drop=FALSE], data.frame(
    n_registrados=nrow(d), n_evaluables=sum(ok),
    recuperacion=if (any(ok)) mean(d$q_exactas[ok]) else NA_real_
  ))
}))
rownames(resumen_recuperacion) <- NULL

# Include missing combinations in the grid and display them in grey.
rejilla <- expand.grid(
  delta=sort(unique(datos$delta)), gap=sort(unique(datos$gap)),
  panel=orden_paneles, threshold=sort(unique(datos$threshold)),
  stringsAsFactors=FALSE
)
mapa <- merge(rejilla, resumen_recuperacion, by=claves, all.x=TRUE, sort=FALSE)
mapa$panel <- factor(mapa$panel, levels=orden_paneles)
mapa$delta <- factor(mapa$delta, levels=sort(unique(datos$delta)))
gaps <- sort(unique(datos$gap))
mapa$gap_eje <- factor(mapa$gap, levels=gaps, labels=as.character(signif(gaps, 5)))
mapa$threshold_eje <- factor(mapa$threshold, levels=sort(unique(datos$threshold)))

grafico_recuperacion <- ggplot(mapa, aes(gap_eje, threshold_eje, fill=recuperacion)) +
  geom_tile(colour="white") +
  facet_grid(delta ~ panel,
             labeller=labeller(delta=label_both, panel=label_value), drop=FALSE) +
  scale_fill_viridis_c(option="D", direction=1, limits=c(0,1),
                       breaks=c(0,0.25,0.5,0.75,1), na.value="grey85") +
  theme_bw(base_size=10) +
  theme(axis.text.x=element_text(angle=45, hjust=1),
        legend.position="bottom") +
  labs(x="Eigengap", y="Threshold", fill="Joint dimension recovery rate",
       caption=NULL)


# Use print(grafico_recuperacion) to redisplay the recovery map.
# Cell counts are stored in resumen_recuperacion.


# Calculate mean accuracy on inliers using the same grid and method order.
stopifnot("accuracy" %in% names(datos), is.numeric(datos$accuracy))

resumen_accuracy <- do.call(rbind, lapply(grupos, function(d) {
  ok <- d$correcto %in% TRUE & is.finite(d$accuracy)
  if (any(d$accuracy[ok] < 0 | d$accuracy[ok] > 1))
    stop("Accuracy must be between zero and one.")
  
  cbind(d[1, claves, drop=FALSE], data.frame(
    n_registrados = nrow(d),
    n_evaluables = sum(ok),
    accuracy_media = if (any(ok)) mean(d$accuracy[ok]) else NA_real_
  ))
}))
rownames(resumen_accuracy) <- NULL

# Keep the axis and panel order identical across both heatmaps.
mapa_accuracy <- merge(
  mapa[c(claves, "gap_eje", "threshold_eje")],
  transform(resumen_accuracy,
            delta = factor(delta, levels=levels(mapa$delta)),
            panel = factor(panel, levels=orden_paneles)),
  by=claves, all.x=TRUE, sort=FALSE
)

grafico_accuracy <- ggplot(mapa_accuracy,
                           aes(gap_eje, threshold_eje, fill=accuracy_media)) +
  geom_tile(colour="white") +
  facet_grid(delta ~ panel,
             labeller=labeller(delta=label_both, panel=label_value),
             drop=FALSE) +
  scale_fill_viridis_c(option="D", direction=1, limits=c(0, 1),
                       breaks=c(0, 0.25, 0.5, 0.75, 1), na.value="grey85") +
  theme_bw(base_size=10) +
  theme(axis.text.x=element_text(angle=45, hjust=1),
        legend.position="bottom") +
  labs(x="Eigengap", y="Threshold",
       fill="Mean accuracy on uncontaminated observations")

print(grafico_accuracy)
print(grafico_recuperacion)
