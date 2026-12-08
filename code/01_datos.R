dir.create("data", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)



url_base <- "https://www.linkedomics.org/data_download/CPTAC-CCRCC/"

ficheros <- c(
  clinica       = "HS_CPTAC_CCRCC_CLI.tsi",
  arn_tumor     = "HS_CPTAC_CCRCC_RNAseq_fpkm_log2_Tumor.cct",
  arn_normal    = "HS_CPTAC_CCRCC_RNAseq_fpkm_log2_Normal.cct",
  prot_tumor    = "HS_CPTAC_CCRCC_proteome_Tumor.cct",
  prot_normal   = "HS_CPTAC_CCRCC_proteome_Normal.cct",
  fosfo_tumor   = "HS_CPTAC_CCRCC_phosphoproteome_gene_Tumor.cct",
  fosfo_normal  = "HS_CPTAC_CCRCC_phosphoproteome_gene_Normal.cct"
)

options(timeout = 600)  # los ficheros grandes pueden tardar
for (f in ficheros) {
  destino <- file.path("data", f)
  if (!file.exists(destino)) {
    message("Descargando ", f, " ...")
    download.file(paste0(url_base, f), destino, mode = "wb")
  }
}


# 2. Leer las matrices
#    Formato .cct: primera columna = nombre del gen, resto = una columna por
#    paciente. Lo convertimos en matriz: filas = genes, columnas = muestras.

leer_matriz <- function(fichero) {
  df <- read.delim(file.path("data", fichero), check.names = FALSE,
                   na.strings = c("NA", ""))
  m <- as.matrix(df[, -1])
  rownames(m) <- df[[1]]
  m
}

arn_t   <- leer_matriz(ficheros["arn_tumor"])
arn_n   <- leer_matriz(ficheros["arn_normal"])
prot_t  <- leer_matriz(ficheros["prot_tumor"])
prot_n  <- leer_matriz(ficheros["prot_normal"])
fosfo_t <- leer_matriz(ficheros["fosfo_tumor"])
fosfo_n <- leer_matriz(ficheros["fosfo_normal"])

# Vistazo rápido: filas = genes, columnas = pacientes
arn_t[1:5, 1:5]


# 3. Juntar tumor y normal
#    El tumor y el normal de un paciente tienen el MISMO identificador
#    (p. ej. C3L-00004), así que añadimos "_T" o "_N" para distinguirlos.
juntar <- function(tumor, normal) {
  colnames(tumor)  <- paste0(colnames(tumor),  "_T")
  colnames(normal) <- paste0(colnames(normal), "_N")
  genes <- union(rownames(tumor), rownames(normal))
  cbind(tumor[match(genes, rownames(tumor)), , drop = FALSE],
        normal[match(genes, rownames(normal)), , drop = FALSE]) |>
    `rownames<-`(genes)
}

datos <- list(
  ARN           = juntar(arn_t, arn_n),
  "Proteínas"     = juntar(prot_t, prot_n),
  "Fosforilación" = juntar(fosfo_t, fosfo_n)
)


# 4. Tabla resumen: tamaño de cada matriz

resumen <- data.frame(
  tipo      = names(datos),
  filas     = sapply(datos, nrow),
  tumores   = sapply(datos, function(m) sum(grepl("_T$", colnames(m)))),
  normales  = sapply(datos, function(m) sum(grepl("_N$", colnames(m)))),
  pct_NA    = sapply(datos, function(m) round(100 * mean(is.na(m)), 1)),
  filas_sin_NA = sapply(datos, function(m) sum(rowSums(is.na(m)) == 0))
)
print(resumen, row.names = FALSE)
write.csv(resumen, "figures/tabla_resumen_datos.csv", row.names = FALSE)


# 5. ¿Qué muestras tienen los tres tipos de datos?

todas <- unique(unlist(lapply(datos, colnames)))
presencia <- sapply(datos, function(m) todas %in% colnames(m))
rownames(presencia) <- todas

combinacion <- apply(presencia, 1, function(x) paste(names(datos)[x], collapse = " + "))
tipo_muestra <- ifelse(grepl("_T$", todas), "Tumor", "Normal")
tabla_muestras <- table(combinacion, tipo_muestra)
print(tabla_muestras)
write.csv(as.data.frame.matrix(tabla_muestras), "figures/tabla_muestras_por_tipo_de_dato.csv")

# Lista muestra a muestra (TRUE/FALSE por tipo de dato)
presencia_df <- data.frame(muestra = todas, tipo = tipo_muestra, presencia,
                           row.names = NULL)
write.csv(presencia_df, "figures/tabla_presencia_por_muestra.csv", row.names = FALSE)

png("figures/muestras_por_tipo_de_dato.png", width = 900, height = 500)
par(mar = c(5, 20, 3, 2))
barplot(t(tabla_muestras), horiz = TRUE, las = 1, beside = FALSE,
        col = c("grey70", "firebrick"), legend.text = TRUE,
        args.legend = list(x = "bottomright"),
        xlab = "Número de muestras",
        main = "Qué tipos de datos tiene cada muestra")
dev.off()


# 6. Valores ausentes por fila (gen)
png("figures/valores_ausentes.png", width = 1200, height = 400)
par(mfrow = c(1, 3))
for (n in names(datos)) {
  hist(100 * rowMeans(is.na(datos[[n]])), breaks = seq(0, 100, by = 2),
       col = "steelblue", main = n, xlab = "% de muestras sin valor",
       ylab = "Nº de genes")
}
dev.off()


# 7. Distribución de los valores (¿están en log2? ¿misma escala?)

png("figures/distribucion_valores.png", width = 1200, height = 400)
par(mfrow = c(1, 3))
for (n in names(datos)) {
  m <- datos[[n]][, c(1:10, (ncol(datos[[n]]) - 9):ncol(datos[[n]]))]  # 10 tumores y 10 normales
  boxplot(m, outline = FALSE, las = 2, cex.axis = 0.6, main = n,
          col = ifelse(grepl("_T$", colnames(m)), "firebrick", "grey70"),
          ylab = "valor (log2)")
}
dev.off()


 
# 8. Datos clínicos
#    Formato .tsi: la segunda fila indica el tipo de cada variable
#    (NUM, BIN, CAT...), así que la saltamos.

cab <- readLines(file.path("data", ficheros["clinica"]), n = 1)
clinica <- read.delim(file.path("data", ficheros["clinica"]), skip = 2,
                      header = FALSE, na.strings = c("NA", ""))
colnames(clinica) <- strsplit(cab, "\t")[[1]]


pacientes <- sub("_T$", "", grep("_T$", colnames(datos$ARN), value = TRUE))
clinica <- clinica[clinica$Case_ID %in% pacientes, ]
rownames(clinica) <- clinica$Case_ID
cat("Pacientes en la tabla clínica:", nrow(clinica), "\n")

str(clinica)
summary(clinica$Age)
table(clinica$Gender, useNA = "ifany")
table(clinica$Histologic_Grade, useNA = "ifany")
table(clinica$Tumor_Stage_Pathological, useNA = "ifany")

# Tabla resumen de la clínica 
resumen_clinica <- rbind(
  data.frame(variable = "Edad (mediana [mín-máx])",
             categoria = "",
             n = sprintf("%g [%g-%g]", median(clinica$Age, na.rm = TRUE),
                         min(clinica$Age, na.rm = TRUE), max(clinica$Age, na.rm = TRUE))),
  data.frame(variable = "Sexo", as.data.frame(table(categoria = clinica$Gender)) |>
               setNames(c("categoria", "n"))),
  data.frame(variable = "Grado", as.data.frame(table(categoria = clinica$Histologic_Grade)) |>
               setNames(c("categoria", "n"))),
  data.frame(variable = "Estadio", as.data.frame(table(categoria = clinica$Tumor_Stage_Pathological)) |>
               setNames(c("categoria", "n")))
)
print(resumen_clinica, row.names = FALSE)
write.csv(resumen_clinica, "figures/tabla_clinica.csv", row.names = FALSE)


# 9. Guardar los datos leídos

saveRDS(list(datos = datos, clinica = clinica), "data/datos_ccrcc.rds")
message("Hecho. Datos guardados en data/datos_ccrcc.rds y figuras en figures/")
