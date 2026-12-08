# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("MOFA2")

library(MOFA2)
library(dplyr)
library(ggplot2)

# 1.  Cargar datos preparados en 01_datos.R
res <- readRDS("data/datos_ccrcc.rds")
datos <- res$datos
clinica <- res$clinica

# 2.  Preparar matrices y limpiar nombres de vistas y filas
names(datos) <- c("ARN", "Proteinas", "Fosforilacion")

preprocesar_vista <- function(mat, max_na = 0.5) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  
  rn <- rownames(mat)
  validas <- !is.na(rn) & nzchar(trimws(rn))
  mat <- mat[validas, , drop = FALSE]
  rn <- rn[validas]
  
  rn_ascii <- iconv(rn, from = "", to = "ASCII//TRANSLIT", sub = "_")
  rn_ascii[is.na(rn_ascii) | !nzchar(rn_ascii)] <- "gen"
  rownames(mat) <- make.unique(rn_ascii)
  
  mat[rowMeans(is.na(mat)) <= max_na, , drop = FALSE]
}

muestras <- unique(unlist(lapply(datos, colnames)))

matrices_mofa <- lapply(datos, function(m) {
  out <- matrix(NA_real_, nrow = nrow(m), ncol = length(muestras),
                dimnames = list(rownames(m), muestras))
  cols_ok <- intersect(colnames(m), muestras)
  out[, cols_ok] <- as.matrix(m[, cols_ok, drop = FALSE])
  storage.mode(out) <- "numeric"
  out
})
names(matrices_mofa) <- names(datos)
matrices_mofa <- lapply(matrices_mofa, preprocesar_vista, max_na = 0.5)

# 3. Metadata de muestras
meta_muestras <- data.frame(
  sample = muestras,
  Case_ID = sub("_(T|N)$", "", muestras),
  condicion = ifelse(grepl("_T$", muestras), "Tumor", "Normal"),
  stringsAsFactors = FALSE
)

if (!is.null(clinica) && "Case_ID" %in% colnames(clinica)) {
  meta_muestras <- left_join(meta_muestras, clinica, by = "Case_ID")
}

# 4. Crear, preparar y entrenar MOFA
MOFAobject <- create_mofa(matrices_mofa)

png("figures/mofa_data_overview.png", width = 1000, height = 600)
print(plot_data_overview(MOFAobject))
dev.off()

data_opts <- get_default_data_options(MOFAobject)
model_opts <- get_default_model_options(MOFAobject)
model_opts$num_factors <- 10
model_opts$likelihoods[names(matrices_mofa)] <- "gaussian"

train_opts <- get_default_training_options(MOFAobject)
train_opts$seed <- 123

MOFAobject <- prepare_mofa(
  MOFAobject,
  data_options = data_opts,
  model_options = model_opts,
  training_options = train_opts
)

MOFAobject <- run_mofa(MOFAobject, outfile = "data/mofa_ccrcc_model.hdf5", use_basilisk = TRUE)
saveRDS(MOFAobject, "data/mofa_ccrcc.rds")

# 5. Anadir metadata y generar figuras de interpretacion
orden_muestras <- samples_metadata(MOFAobject)$sample
meta_ordenada <- meta_muestras[match(orden_muestras, meta_muestras$sample), , drop = FALSE]
samples_metadata(MOFAobject) <- meta_ordenada

png("figures/mofa_variance_explained.png", width = 900, height = 550)
print(plot_variance_explained(MOFAobject, x = "view", y = "factor"))
dev.off()

png("figures/mofa_factors_condicion.png", width = 1000, height = 650)
print(plot_factor(MOFAobject, factors = 1:4, color_by = "condicion", add_violin = TRUE, dodge = TRUE))
dev.off()

if ("Histologic_Grade" %in% colnames(meta_ordenada)) {
  png("figures/mofa_factors_grado.png", width = 1000, height = 650)
  print(plot_factor(MOFAobject, factors = 1:4, color_by = "Histologic_Grade", add_violin = TRUE, dodge = TRUE))
  dev.off()
}

for (fac in c(1, 2)) {
  for (v in names(matrices_mofa)) {
    png(paste0("figures/mofa_top_weights_F", fac, "_", v, ".png"),
        width = 800, height = 550)
    print(plot_top_weights(MOFAobject, view = v, factor = fac, nfeatures = 15))
    dev.off()
  }
}

message("Listo. Modelo en data/mofa_ccrcc.rds y figuras en figures/")
