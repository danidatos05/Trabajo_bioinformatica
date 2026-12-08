---

### 2. `image/Dockerfile`

Este `Dockerfile` instala R, `ggplot2`, `dplyr` y `MOFA2` (junto con `basilisk` para que `MOFA2` pueda configurar su entorno de Python sin pelearse con el sistema) y copia tu proyecto[cite: 17, 21].

```dockerfile
FROM rocker/r-ver:4.4.2

# Dependencias de sistema necesarias para paquetes R / compilar / SSL / XML / Python
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    python3 \
    python3-pip \
    python3-dev \
    && rm -rf /var/lib/apt/lists/*

# Instalar paquetes de R necesarios (dplyr, ggplot2, BiocManager, MOFA2, basilisk)
RUN R -e "install.packages(c('dplyr', 'ggplot2', 'BiocManager', 'basilisk'), repos='https://cloud.r-project.org')" && \
    R -e "BiocManager::install('MOFA2', ask=FALSE, update=FALSE)"

# Crear directorio de trabajo y copiar el proyecto
WORKDIR /project
COPY . /project

# Descargar datos y ejecutar el pipeline al construir o al arrancar el contenedor
# Si prefieres no descargar durante 'docker build', comenta las dos líneas siguientes y usa CMD
RUN Rscript code/01_datos.R && Rscript code/02_mofa.R

CMD ["bash"]