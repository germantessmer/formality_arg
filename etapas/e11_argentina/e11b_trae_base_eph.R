# ==============================================================================
# e11b_trae_base_eph.R — formality_doc, etapa e11 (descriptivo cap. 11)
# Trae a la etapa una copia (redundante, solo para la descriptiva) de la base
# de eph_full con las variables relevantes para cruzar la serie estimada de
# formalidad contra las variables efectivamente medidas.
#
# Lee los RData por trimestre de capa2 (objeto `datos`, ~1928 vars) desde el
# vintage congelado del repro (RUTA_BASES), selecciona las variables relevantes
# y las apila en un único panel a nivel individuo.
#
# OUTPUT:
#   rdos/datos/02_base_eph_relevante.rds  (microdato: conserva nombre, D-022)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
source(here::here("config", "parametros.R"))

archivos <- list.files(RUTA_BASES, pattern = "^EPH\\d{4}_T\\d\\.RData$",
                       full.names = TRUE)
stopifnot("No se encontraron RData de capa2" = length(archivos) > 0)
cat("── capa2: ", length(archivos), "trimestres encontrados en", RUTA_BASES, "\n")

leer_capa2 <- function(ruta) {
  e <- new.env()
  load(ruta, envir = e)               # crea objeto `datos`
  d <- e$datos
  # Selección robusta (tolera diferencias legacy/new)
  d <- d %>% dplyr::select(dplyr::any_of(VARS_CAPA2_RELEVANTES))
  # Normaliza tipos para poder apilar trimestres legacy + new sin conflicto
  d %>% dplyr::mutate(dplyr::across(dplyr::everything(), as.character))
}

cat("── Leyendo y apilando trimestres...\n")
base_eph <- purrr::map_dfr(archivos, function(f) {
  cat("   ", basename(f), "\n")
  leer_capa2(f)
})

# Reconvierte tipos numéricos clave
base_eph <- base_eph %>%
  mutate(
    anio      = as.integer(anio),
    trimestre = as.integer(trimestre),
    edad      = suppressWarnings(as.numeric(edad)),
    pondera   = suppressWarnings(as.numeric(pondera)),
    periodo_id = paste0(anio, "_T", trimestre)
  )

cat("── Base eph relevante:",
    format(nrow(base_eph), big.mark = ","), "obs ×", ncol(base_eph), "vars\n")
cat("   Períodos:", min(base_eph$periodo_id), "→", max(base_eph$periodo_id), "\n")
cat("   Vars traídas:", paste(names(base_eph), collapse = ", "), "\n")

saveRDS(base_eph, PATH_BASE_EPH)
cat("── Guardado:\n   →", PATH_BASE_EPH, "\n")
cat("[e11b] Traída de base eph completada.\n")
