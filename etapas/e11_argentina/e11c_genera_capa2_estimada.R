# ==============================================================================
# e11c_genera_capa2_estimada.R — formality_doc, etapa e11 (descriptivo cap. 11)
# Da a la serie estimada el mismo tratamiento de capa2 que eph_full da a
# `condicion_formalidad` / `formalidad_empleo` (script 29 -> cruza_var):
#   - une la serie estimada con la base de eph_full por id_individuo,
#   - restringe al universo de OCUPADOS (PEA filtrada a ocupados, D-010),
#   - crea la variable categórica de formalidad estimada (pura e híbrida),
#   - genera las dummies ponderadas (patrón cruza_var, ponderador = pondera).
#
# Variables creadas (espejando la convención de eph_full):
#   formalidad_estimada        Formal/Informal  (clase calibrada; definición principal: formalidad_clase_cal
#                                                de e11a, τ de todos los ocupados con las dos reglas, D-100 DD-17)
#   formalidad_estimada_youden Formal/Informal  (umbral Youden; intermedia)
#   formalidad_estimada_hib    Formal/Informal  (la híbrida del panel, tal cual la extrae e11a: con la regla A,
#                                                la clasificación oficial con la regla dual desde el rediseño;
#                                                si no, la medida vieja donde existe y el modelo en el resto)
#   fuente_estimacion          procedencia de cada valor híbrido; el nivel de la regla dual existe solo con
#                              la regla A (D-100, DD-7)
#   formal_est / informal_est            dummies ponderadas (serie pura)
#   formal_est_hib / informal_est_hib    dummies ponderadas (serie híbrida)
#
# OUTPUT: rdos/datos/03_capa2_estimada.rds  (nivel individuo, universo ocupados;
#         microdato: conserva nombre, D-022)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
source(here::here("config", "parametros.R"))
source(here::here("lib", "validaciones.R"))   # hard_stop()
source(here::here("lib", "estilo_informe.R")) # per_es() (notación de trimestres D-012), lib de la etapa e11

stopifnot(
  "Falta e11a_serie_estimada (correr e11a)" = file.exists(PATH_SERIE_ESTIMADA),
  "Falta 02_base_eph (correr e11b)"         = file.exists(PATH_BASE_EPH)
)

serie <- readRDS(PATH_SERIE_ESTIMADA)
base  <- readRDS(PATH_BASE_EPH)

# ── 1. Columna vertebral = la serie estimada ─────────────────────────────────
# REQUISITO: el tratamiento debe cubrir TODOS los trimestres del panel del
# pipeline. Por eso la serie estimada (no la base de eph_full) es el spine del
# join: se garantiza por construcción que la cobertura = universo estimado por
# el modelo, independientemente de qué trimestres tenga el snapshot de capa2.
# La base de eph_full aporta únicamente las covariables ricas (educación,
# categoría ocupacional, geografía, mediciones oficiales).

# Identificadores/estimación/ponderador vienen de la serie (siempre presentes).
# OJO: la selección de abajo es con any_of(), que descarta EN SILENCIO toda columna de la
# serie que no esté en esta lista. Una columna nueva de e11a que haga falta más abajo se
# agrega acá. D-100: formalidad_clase_cal_bloque (solo con la regla A, DD-17) no pasa a la
# capa 2 a propósito; la capa 2 conserva sus columnas de hasta D-099.
serie_cols <- c("id_individuo", "id_individuo_hist", "periodo_id", "anio",
                "trimestre", "condicion_actividad", "tipo_estimacion_pea",
                "pondera", "prob_formal_raw", "prob_formal",
                "formalidad_clase_youden", "formalidad_clase_cal",
                "prob_formal_edad", "formalidad_clase_cal_edad", "sufijo_modelo",
                # serie híbrida canónica extraída del panel (08c) en e11a
                "formalidad_hibrida", "fuente_hibrida")

# Covariables a tomar de eph_full (todo salvo lo que ya aporta la serie).
cov_cols <- setdiff(names(base), c(serie_cols, "periodo_id"))
cov_cols <- union("id_individuo", cov_cols)

capa2 <- serie %>%
  select(any_of(serie_cols)) %>%
  left_join(base %>% select(any_of(cov_cols)), by = "id_individuo")

# Cobertura: la serie completa (todos los trimestres del panel del pipeline)
n_per_serie <- dplyr::n_distinct(serie$periodo_id)
n_per_capa2 <- dplyr::n_distinct(capa2$periodo_id)
cat("── Spine = serie estimada. Trimestres en serie:", n_per_serie,
    "| en capa2:", n_per_capa2, "\n")
stopifnot("capa2 no cubre todos los trimestres del panel del pipeline" =
            n_per_capa2 == n_per_serie)

# Diagnóstico de cobertura de covariables (debería ser ~100%)
sin_cov <- sum(is.na(capa2$aglomerado))
if (sin_cov > 0)
  cat("── ⚠️ ", format(sin_cov, big.mark = ","),
      "filas estimadas sin covariables en eph_full (revisar snapshot capa2)\n")

# ── 2. Universo: ocupados (según la propia serie, no la base) ─────────────────
capa2 <- capa2 %>% filter(condicion_actividad == "Ocupado")
cat("── Ocupados (universo estimado):", format(nrow(capa2), big.mark = ","),
    "| trimestres:", dplyr::n_distinct(capa2$periodo_id), "\n")

# ── 3. Variables de formalidad estimada ──────────────────────────────────────
# Niveles de fuente_estimacion (D-100, DD-7): los de hasta D-099 y, solo con la regla A, el de
# la clasificación observada con la regla dual (fuente_hibrida «Observado dual» de e11a). Con la
# regla B los niveles son exactamente los de hoy y la capa 2 sale igual. La etiqueta es la del
# diccionario publicado (DD-7), con el trimestre del rediseño armado desde el dato (notación D-012).
e11c_fuente_dual    <- paste0("Observado (regla dual, desde ", per_es(PRIMER_TRIMESTRE_REDISENO), ")")
e11c_niveles_fuente <- c("Observado (proxy legacy)", "Estimado (backcast)",
                         if (SERIE_OBSERVADA_REDISENO) e11c_fuente_dual)
capa2 <- capa2 %>%
  mutate(
    # formalidad_clase_cal de e11a: τ de todos los ocupados (columna _ocup del panel, D-100 DD-17)
    formalidad_estimada        = factor(formalidad_clase_cal,    levels = c("Formal", "Informal")),
    formalidad_estimada_youden = factor(formalidad_clase_youden, levels = c("Formal", "Informal")),
    # Clasificaciones OBSERVADAS, binarizadas (para las series de comparación en e11d):
    formalidad_empleo_bin    = oficial_a_binario(formalidad_empleo),     # regla oficial nueva (desde el rediseño, todo ocupado)
    condicion_formalidad_bin = condform_a_binario(condicion_formalidad), # proxy legacy de eph_full (asalariados)
    # Serie HÍBRIDA = serie puenteada CANÓNICA del paper, extraída tal cual del
    # panel del pipeline (script 08c) en el paso e11a. No se reconstruye acá.
    formalidad_estimada_hib = factor(formalidad_hibrida, levels = c("Formal", "Informal")),
    # Procedencia de cada valor híbrido (fuente_hibrida del paper, en español):
    fuente_estimacion = factor(
      case_when(
        SERIE_OBSERVADA_REDISENO & fuente_hibrida == "Observado dual" ~ e11c_fuente_dual,
        fuente_hibrida == "Ground truth" ~ "Observado (proxy legacy)",
        fuente_hibrida == "Backcasting"  ~ "Estimado (backcast)",
        TRUE                             ~ NA_character_
      ),
      levels = e11c_niveles_fuente)
  )
# Ninguna fuente_hibrida conocida queda sin nivel (una etiqueta nueva de e11a sin su nivel acá
# quedaría NA en silencio)
e11c_sin_nivel <- sum(!is.na(capa2$fuente_hibrida) & is.na(capa2$fuente_estimacion))
hard_stop(e11c_sin_nivel == 0,
          paste0("e11c: ", e11c_sin_nivel, " filas con fuente_hibrida sin nivel en fuente_estimacion (",
                 paste(unique(capa2$fuente_hibrida[!is.na(capa2$fuente_hibrida) & is.na(capa2$fuente_estimacion)]),
                       collapse = ", "), "; regla ", REGLA_NIVEL, ")"))
rm(e11c_sin_nivel)

# ── 4. Dummies ponderadas PURAS (patrón cruza_var con ponderador `pondera`) ───
# Replica la lógica de eph_full: dummy * pondera, NA fuera de la categoría.
dummy_pond <- function(clase, categoria, w) ifelse(!is.na(clase) & clase == categoria, w, NA_real_)

capa2 <- capa2 %>%
  mutate(
    formal_est       = dummy_pond(formalidad_estimada,        "Formal",   pondera),
    informal_est     = dummy_pond(formalidad_estimada,        "Informal", pondera),
    formal_est_hib   = dummy_pond(formalidad_estimada_hib,    "Formal",   pondera),
    informal_est_hib = dummy_pond(formalidad_estimada_hib,    "Informal", pondera),
    # base poblacional ponderada (ocupado)
    poblacion_ocupada = pondera
  )

# ── 4b. Dummies CRUZADAS a nivel individuo (estilo eph_full script 29) ─────────
# Para cada serie (pura/híbrida), cruza la clase de formalidad con cada categoría
# de las dimensiones demográficas, generando dummies ponderadas:
#   <prefijo_formalidad><sufijo_dimension>  (p. ej. formal_est_M, informal_est_hib_EdUC)
cruza_dummies <- function(data, clase_col, prefijos, dimensiones) {
  cl <- as.character(data[[clase_col]])
  w  <- data$pondera
  cols <- list()
  for (dn in names(dimensiones)) {
    dd  <- dimensiones[[dn]]
    val <- as.character(data[[dd$var]])
    for (categoria in names(dd$cats)) {
      sufijo <- dd$cats[[categoria]]
      en_cat <- !is.na(val) & val == categoria
      for (clase in names(prefijos)) {       # "Formal" / "Informal"
        nombre <- paste0(prefijos[[clase]], sufijo)
        cols[[nombre]] <- ifelse(en_cat & !is.na(cl) & cl == clase, w, NA_real_)
      }
    }
  }
  as_tibble(cols)
}

cruces_pura <- cruza_dummies(capa2, "formalidad_estimada",     PREFIJOS_EST,     DIMENSIONES_CRUCE)
cruces_hib  <- cruza_dummies(capa2, "formalidad_estimada_hib", PREFIJOS_EST_HIB, DIMENSIONES_CRUCE)
capa2 <- bind_cols(capa2, cruces_pura, cruces_hib)
cat("── Dummies cruzadas creadas:", ncol(cruces_pura) + ncol(cruces_hib),
    "(", ncol(cruces_pura), "puras +", ncol(cruces_hib), "híbridas )\n")

# ── 5. Diagnóstico rápido ─────────────────────────────────────────────────────
cat("── Distribución formalidad_estimada (sin ponderar):\n")
print(table(capa2$formalidad_estimada, useNA = "ifany"))
cat("── Tasa formalidad estimada (ponderada, total):",
    round(tasa_formal(as.character(capa2$formalidad_estimada), capa2$pondera) * 100, 2), "%\n")

saveRDS(capa2, PATH_CAPA2_EST)
cat("── Guardado:\n   →", PATH_CAPA2_EST, "\n")
cat("[e11c] capa2 estimada generada.\n")
