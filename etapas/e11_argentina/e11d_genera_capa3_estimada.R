# ==============================================================================
# e11d_genera_capa3_estimada.R — formality_doc, etapa e11 (descriptivo cap. 11)
# Da a la serie estimada el tratamiento de capa3 (patrón b05.tasas_laborales_
# cruzadas.R): tasas de formalidad ponderadas a nivel país ("Argentina") y por
# aglomerado, por trimestre, total y cruzadas por variables demográficas.
#
# Calcula en paralelo cuatro series para poder comparar estimado vs medido:
#   estimada_pura     formalidad_estimada      (clase calibrada, todos los ocupados, con el τ de todos
#                                               los ocupados en las dos reglas: columna _ocup, D-100 DD-17)
#   estimada_hibrida  formalidad_estimada_hib  (la híbrida del panel: con la regla A, la clasificación
#                                               oficial con la regla dual desde el rediseño, y antes la
#                                               medida vieja donde existe y el modelo con el τ del bloque;
#                                               con la regla B, la híbrida de hasta D-099)
#   oficial_empleo    formalidad_empleo        (oficial INDEC, ocupados, desde el rediseño: PRIMER_TRIMESTRE_REDISENO)
#   oficial_condform  condicion_formalidad     (oficial histórica, asalariados)
# D-100: sin cambio de código. estimada_pura conserva su sentido, así que ULT_SERIE de e11i
# (último trimestre con estimada_pura) sigue valiendo (DD-14).
#
# OUTPUT (tidy long, lista para reporte y reshape b05-wide):
#   rdos/datos/e11d_capa3_formalidad_estimada.rds
#   columnas: periodo_id, anio, trimestre, aglomerado, serie, dimension,
#             categoria, sufijo, tasa_formalidad, n_pond, n_obs
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
source(here::here("config", "parametros.R"))

stopifnot("Falta 03_capa2_estimada (correr e11c)" = file.exists(PATH_CAPA2_EST))
capa2 <- readRDS(PATH_CAPA2_EST)

# Dimensiones de cruce con sufijos estilo b05 ---------------------------------
# (cada categoría hereda el sufijo de b05; "total" no lleva sufijo)
# Dimensiones de cruce: compartidas con e11c (parametros.R §14) + rama (seccion_ocupado)
dimensiones <- c(DIMENSIONES_CRUCE, dim_rama(capa2))

# Series y la columna de clase binaria que las define ------------------------
series <- list(
  estimada_pura    = "clase_est_pura",
  estimada_hibrida = "clase_est_hib",
  oficial_empleo   = "clase_off_empleo",
  oficial_condform = "clase_off_condform"
)

# Preparación: clases binarias normalizadas a "Formal"/"Informal" -------------
# (las columnas de la capa 2 de e11c; con la regla A la híbrida del rediseño ya llega observada)
df <- capa2 %>%
  mutate(
    clase_est_pura    = as.character(formalidad_estimada),
    clase_est_hib     = as.character(formalidad_estimada_hib),
    clase_off_empleo  = formalidad_empleo_bin,
    clase_off_condform = condicion_formalidad_bin   # NA en no asalariados
  )

# Núcleo: tasa ponderada por (periodo, aglomerado) y por país -----------------
# Para una serie y una dimensión (o total), devuelve filas tidy.
calc_dim <- function(data, clase_col, serie_label, dim_label, var, cats) {
  d <- data %>%
    transmute(periodo_id, anio, trimestre, aglomerado,
              clase = .data[[clase_col]], w = pondera,
              grupo = if (is.null(var)) "Total" else as.character(.data[[var]])) %>%
    filter(!is.na(clase), !is.na(w))

  # categorías a reportar (Total -> una sola; dimensión -> las definidas)
  if (is.null(var)) {
    cat_map <- c(Total = "")
  } else {
    cat_map <- cats
    d <- d %>% filter(grupo %in% names(cat_map))
  }

  resumen <- function(datos, agg_lab) {
    datos %>%
      group_by(periodo_id, anio, trimestre, categoria = grupo) %>%
      summarise(
        tasa_formalidad = sum(w[clase == "Formal"]) / sum(w),
        n_pond = sum(w),
        n_obs  = dplyr::n(),
        .groups = "drop"
      ) %>%
      mutate(aglomerado = agg_lab)
  }

  pais <- resumen(d, "Argentina")
  aglo <- d %>%
    group_split(aglomerado) %>%
    purrr::map_dfr(~ resumen(.x, .x$aglomerado[1]))

  bind_rows(pais, aglo) %>%
    mutate(
      serie     = serie_label,
      dimension = dim_label,
      sufijo    = unname(cat_map[categoria]),
      # Redondeo a cuatro decimales de la capa 3: es el motivo de TOL_13D_SERIE (D-100, DD-12),
      # la tolerancia con que e13d compara su serie A sin redondear con serie_nacional de e11i
      tasa_formalidad = round(tasa_formalidad, 4)
    ) %>%
    select(periodo_id, anio, trimestre, aglomerado, serie, dimension,
           categoria, sufijo, tasa_formalidad, n_pond, n_obs)
}

cat("── Calculando tasas (país + aglomerados) para 4 series × dimensiones...\n")
resultados <- list()
for (s in names(series)) {
  clase_col <- series[[s]]
  cat("   serie:", s, "\n")
  # total
  resultados[[length(resultados) + 1]] <-
    calc_dim(df, clase_col, s, "total", var = NULL, cats = NULL)
  # cruces
  for (dn in names(dimensiones)) {
    dd <- dimensiones[[dn]]
    resultados[[length(resultados) + 1]] <-
      calc_dim(df, clase_col, s, dn, var = dd$var, cats = dd$cats)
  }
}

capa3 <- bind_rows(resultados) %>%
  mutate(tasa_formalidad = ifelse(is.infinite(tasa_formalidad), NA, tasa_formalidad)) %>%
  arrange(serie, dimension, aglomerado, anio, trimestre, categoria)

cat("── capa3 (tidy):", format(nrow(capa3), big.mark = ","), "filas\n")
cat("── Tasa nacional estimada_pura (total) por año (head):\n")
print(capa3 %>%
        filter(serie == "estimada_pura", dimension == "total",
               aglomerado == "Argentina") %>%
        select(periodo_id, tasa_formalidad, n_obs) %>% head(8))

saveRDS(capa3, PATH_CAPA3_EST)
cat("── Guardado:\n   →", PATH_CAPA3_EST, "\n")
cat("[e11d] capa3 estimada generada.\n")
