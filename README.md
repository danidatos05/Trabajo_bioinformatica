# Multiomics en ccRCC — Reproducción e integración con MOFA2

Este repositorio contiene el código reproducible, los resultados gráficos y el informe del trabajo sobre datos multiómicos de carcinoma renal de células claras (**ccRCC**) a partir de la cohorte **CPTAC-CCRCC**[cite: 3, 4, 11, 17, 18].

## Procedencia de los datos

Los datos proceden del repositorio público **LinkedOmics** (**CPTAC-CCRCC Discovery Cohort**, asociado al estudio de Clark et al., 2019)[cite: 4, 11]:
- URL base: `https://www.linkedomics.org/data_download/CPTAC-CCRCC/`[cite: 11, 21]
- Modalidades utilizadas: expresión de **ARN** (`log2 FPKM`), abundancia de **proteínas** (`log2 ratio`) y **fosforilación** (`log2 ratio`), junto con la tabla clínica (`HS_CPTAC_CCRCC_CLI.tsi`)[cite: 4, 21].

Los ficheros se descargan automáticamente en `data/` al ejecutar el primer script (o se descargan dentro del contenedor Docker al correr el análisis).

## Software y paquetes necesarios

- **R** (versión $\ge$ 4.2 recomendada)[cite: 17, 21]
- Paquetes de R: `MOFA2`, `dplyr`, `ggplot2`[cite: 17, 21]
- Entorno de Python compatible con `MOFA2` (`mofapy2`, gestionado por ejemplo mediante `basilisk` o entorno conda/venv)
- *(Opcional)* **Docker** para ejecutar el análisis en un entorno encapsulado[cite: 17]

## Cómo ejecutar el análisis

Desde la raíz del proyecto, ejecuta los scripts en orden[cite: 17, 21]:

```bash
Rscript code/01_datos.R
Rscript code/02_mofa.R