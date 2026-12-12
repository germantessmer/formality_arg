# =============================================================================
# [EN] 00_prepara_capa2.R -- Build the capa2-shaped EPH inputs the pipeline reads, from the public capa1 files
# INPUTS:  insumos/capa1/EPH{YYYY}_T{Q}.RData (public capa1, Dataverse UNR) or the folder in EPH_CAPA1
# OUTPUTS: insumos/capa2/EPH{YYYY}_T{Q}.RData, one per panel quarter (object `datos`)
# =============================================================================
# 🌟 00_prepara_capa2.R 🌟 ####
#
# OBJETIVO:
#   El pipeline lee la EPH en forma de capa 2 desde insumos/capa2/ (RUTA_BASES de
#   config/parametros.R). La capa 2 no se publica; la capa 1 sí (eph_full, Dataverse
#   UNR). Este script lleva cada trimestre del panel de capa 1 a la forma de capa 2
#   con lib/derivar_capa2.R y lo guarda en insumos/capa2/. Se corre una vez, antes
#   de 00_correr_todo.R. El resto del pipeline queda igual al de la corrida D-124.
#
#   Verificado el 2026-12-12 contra la capa 2 que leyó la corrida D-124 (vintage
#   D-098): en los 37 trimestres, mismas filas y, en todas las columnas que ambas
#   comparten, mismos valores, clases y niveles. Las columnas que solo trae la capa 2
#   no las usa ninguna etapa que alimente el paper (ver REPRODUCIBILITY.md).
#
# INPUTS:   EPH_CAPA1 (variable de entorno; por defecto insumos/capa1/)
# OUTPUTS:  insumos/capa2/EPH{YYYY}_T{Q}.RData (TRIMESTRES_PANEL)
# TIEMPO ESTIMADO: ~2 minutos
# =============================================================================

t_inicio <- proc.time()

suppressPackageStartupMessages({ library(dplyr); library(haven) })
source(here::here("config", "parametros.R"))
source(here::here("lib", "derivar_capa2.R"))

dir_capa1 <- Sys.getenv("EPH_CAPA1", here::here("insumos", "capa1"))
dir_capa2 <- sub("/+$", "", RUTA_BASES_DEFAULT)

archivos <- paste0("EPH", TRIMESTRES_PANEL, ".RData")
faltan   <- archivos[!file.exists(file.path(dir_capa1, archivos))]
if (length(faltan) > 0) stop("Faltan archivos de capa 1 en ", dir_capa1, ": ",
                             paste(faltan, collapse = ", "), call. = FALSE)
ya_hay <- archivos[file.exists(file.path(dir_capa2, archivos))]
if (length(ya_hay) > 0) stop("insumos/capa2/ ya tiene ", length(ya_hay),
                             " trimestres; borrarlos antes de prepararlos de nuevo.", call. = FALSE)

# 🪫 1. Capa 1 -> forma capa 2, un trimestre por vez ---------------------------
for (f in archivos) {
  e <- new.env(parent = emptyenv())
  load(file.path(dir_capa1, f), envir = e)
  if (!exists("datos", envir = e)) stop("El archivo no contiene `datos`: ", f, call. = FALSE)
  datos <- get("datos", envir = e)
  names(datos) <- tolower(names(datos))
  datos <- derivar_vars_capa2(as.data.frame(datos))
  save(datos, file = file.path(dir_capa2, f))
  cat("  ", f, ":", nrow(datos), "filas,", ncol(datos), "columnas\n")
  rm(e, datos); gc(verbose = FALSE)
}

# 🪫 2. Checklist ---------------------------------------------------------------
ok <- file.exists(file.path(dir_capa2, archivos))
cat("\nTrimestres preparados:", sum(ok), "de", length(archivos), "\n")
if (!all(ok)) stop("Faltan salidas: ", paste(archivos[!ok], collapse = ", "), call. = FALSE)

cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
