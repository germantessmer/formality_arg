# ==============================================================================
# e11a_extrae_formalidad_rev.R — formality_doc, etapa e11 (descriptivo cap. 11)
# Extrae del panel del modelo elegido (GLM4T, producido por e08b en ESTE repro)
# la serie estimada de formalidad junto con id_individuo y TODA la información
# intermedia procesada (clases por umbral Youden y calibración, probabilidades
# raw y calibradas, ambos universos), para poder matchearla por id_individuo
# contra cualquier otra base que use el mismo identificador
# (CODUSU-NRO_HOGAR-COMPONENTE-ANO-TRIMESTRE).
#
# Regla del nivel (D-093, implementación D-100, DD-7 y DD-17). La serie híbrida y su
# origen NO se rearman acá: se leen del panel (COL_HIBRIDA, COL_ORIGEN_HIBRIDA), donde
# e08b las escribe para todas las filas con lib/regla_hibrida.R y la regla vigente
# (REGLA_NIVEL). Con la regla A ("regla del bloque") el τ vigente se calibra sobre el
# bloque no asalariado y, desde PRIMER_TRIMESTRE_REDISENO, la híbrida de los ocupados
# Observado es la clasificación oficial con la regla dual (fuente «Observado dual»).
# Clases publicadas (DD-17): formalidad_clase_cal conserva su sentido (τ de todos los
# ocupados, columna _ocup), formalidad_clase_cal_edad sale de la columna de edad (el
# mismo τ) y la variable nueva formalidad_clase_cal_bloque lleva la columna vigente en los
# ocupados del bloque no asalariado y NA en el resto (con las dos reglas: con la A es el τ
# del bloque; con la B la columna vigente es la de todos los ocupados). Con la regla B la
# salida es la de hasta D-099 más esa columna nueva (PLAN_regla_A.md, criterio de V5).
#
# INPUTS:  rdos/datos/08_panel_formalidad_GLM4T.rds (PATH_08_PANEL_GLM, e08b)
#          rdos/contratos/e08b_contrato_backcasting_GLM4T.rds (PATH_08_CONTRATO_GLM): regla_nivel
#          rdos/datos/02_panel_con_taxonomia.rds    (PATH_02_PANEL_TAX,  e05c)
#          insumos/capa2/ (RUTA_BASES) — extensión con dato oficial
# OUTPUT:  rdos/datos/e11a_serie_estimada_formalidad.rds  (+ .csv)
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
source(here::here("config", "parametros.R"))
source(here::here("lib", "validaciones.R"))    # hard_stop()
source(here::here("lib", "regla_hibrida.R"))   # D-100: bloque_predicho(), HIBRIDA_ORIGENES

stopifnot("Panel del modelo elegido no encontrado (correr e08b)" = file.exists(PATH_08_PANEL_GLM))

# D-100: el panel 08 tiene que venir de la regla vigente. Se coteja contra el contrato de e08b,
# su productor, en los dos sentidos (un panel de la regla B leído con la A no trae filas
# observado_dual y pasaría el control de orígenes de abajo), como e08g/h/i y e08k.
hard_stop(file.exists(PATH_08_CONTRATO_GLM),
          paste0("e11a: falta el contrato de e08b (", basename(PATH_08_CONTRATO_GLM), ")"))
e11a_regla_c08 <- campo_contrato(readRDS(PATH_08_CONTRATO_GLM), "regla_nivel", "e08b")
hard_stop(identical(e11a_regla_c08, REGLA_NIVEL),
          paste0("e11a: el contrato de e08b trae regla_nivel = '", e11a_regla_c08,
                 "' y la regla vigente es '", REGLA_NIVEL, "'"))
rm(e11a_regla_c08)

cat("── Cargando panel:", basename(PATH_08_PANEL_GLM), "...\n")
panel <- readRDS(PATH_08_PANEL_GLM)
cat("   ", format(nrow(panel), big.mark = ","), "obs ×", ncol(panel), "vars\n")

# Columnas estimadas + intermedias requeridas
cols_estimadas <- c(COL_PROB_RAW, COL_PROB, COL_CLASE_YOU, COL_CLASE_CAL,
                    COL_PROB_EDAD, COL_CLASE_EDAD,
                    # D-100 (DD-3, DD-7): gemela con τ de todos los ocupados, híbrida y su origen (e08b)
                    COL_CLASE_CAL_OCUP, COL_HIBRIDA, COL_ORIGEN_HIBRIDA)
faltan <- setdiff(cols_estimadas, names(panel))
if (length(faltan) > 0) {
  stop("Faltan columnas estimadas en el panel: ", paste(faltan, collapse = ", "))
}

# Origen de la híbrida: solo los niveles de lib/regla_hibrida.R, y «observado_dual» solo con la regla A
e11a_origenes <- unique(as.character(panel[[COL_ORIGEN_HIBRIDA]]))
hard_stop(all(e11a_origenes %in% c(HIBRIDA_ORIGENES, NA_character_)),
          paste0("e11a: ", COL_ORIGEN_HIBRIDA, " trae niveles fuera de HIBRIDA_ORIGENES: ",
                 paste(setdiff(e11a_origenes, c(HIBRIDA_ORIGENES, NA_character_)), collapse = ", ")))
hard_stop(SERIE_OBSERVADA_REDISENO || !("observado_dual" %in% e11a_origenes),
          paste0("e11a: con la regla ", REGLA_NIVEL, " el panel trae filas con origen observado_dual ",
                 "(¿panel 08 producido con otra regla?)"))
rm(e11a_origenes)

# Medida vieja: traer condicion_formalidad (proxy legacy) desde la taxonomía del
# pipeline. D-100 (DD-7): la híbrida ya no se arma acá (viene del panel), pero la
# unión se conserva porque condicion_formalidad_rev se publica y la etiqueta de
# fuente («Ground truth») y el bloque de formalidad_clase_cal_bloque salen de ella.
stopifnot("Falta 02_panel_con_taxonomia.rds (correr e05c)" = file.exists(PATH_02_PANEL_TAX))
cat("── Trayendo condicion_formalidad (proxy legacy) desde la taxonomía...\n")
tax <- readRDS(PATH_02_PANEL_TAX) %>%
  select(id_individuo, periodo_id, condicion_formalidad) %>%
  filter(!is.na(condicion_formalidad))
panel <- panel %>% left_join(tax, by = c("id_individuo", "periodo_id"))
rm(tax)

# Identificadores + contexto mínimo + serie estimada + insumos de validación
serie <- panel %>%
  transmute(
    # claves de match
    id_individuo,
    id_individuo_hist,
    periodo_id,
    anio      = periodo_a_anio(periodo_id),
    trimestre = periodo_a_trim(periodo_id),
    # contexto (universo/tipo de dato)
    condicion_actividad,
    tipo_estimacion_pea,
    tipo_estimacion_edad,
    pondera,
    # serie estimada PEA: probabilidades e información intermedia
    prob_formal_raw   = .data[[COL_PROB_RAW]],
    prob_formal       = .data[[COL_PROB]],
    formalidad_clase_youden = .data[[COL_CLASE_YOU]],   # umbral Youden
    # umbral calibración (definición principal). D-100 (DD-17): la columna _ocup, τ de todos
    # los ocupados, el sentido publicado de siempre (con la regla B es idéntica a COL_CLASE_CAL)
    formalidad_clase_cal    = .data[[COL_CLASE_CAL_OCUP]],
    # universo etario (información intermedia adicional; siempre τ de todos los ocupados, DD-3)
    prob_formal_edad        = .data[[COL_PROB_EDAD]],
    formalidad_clase_cal_edad = .data[[COL_CLASE_EDAD]],
    # verdad de campo oficial (para validar; solo períodos new)
    formalidad_empleo,
    formalidad_valida,
    # proxy legacy (taxonomía del pipeline, unión con el panel 02) — se publica (DD-7)
    condicion_formalidad_rev = condicion_formalidad,
    # SERIE HÍBRIDA CANÓNICA, leída del panel (e08b, lib/regla_hibrida.R, D-100 DD-7): con la
    # regla A, la clasificación dual en los Observado del rediseño; si no, la medida vieja donde
    # existe y la clase del modelo en el resto. Con la regla B, la regla de composición de hasta D-099.
    formalidad_hibrida = .data[[COL_HIBRIDA]],
    # Etiqueta de la fuente: el case_when de hasta D-099 con la rama observado_dual antepuesta,
    # que solo existe con la regla A (DD-7: con B ninguna salida gana categoría)
    fuente_hibrida = case_when(
      SERIE_OBSERVADA_REDISENO & .data[[COL_ORIGEN_HIBRIDA]] %in% "observado_dual" ~ "Observado dual",
      condicion_formalidad %in% NIVELES_CF_OBSERVADA                                ~ "Ground truth",
      tipo_estimacion_pea %in% c("Observado", "Backcasting", "Potencial_desocupado") ~ "Backcasting",
      TRUE                                                                           ~ NA_character_
    )
  ) %>%
  mutate(sufijo_modelo = SUFIJO_MODELO_GLM)

# D-100 (DD-17), con las dos reglas: formalidad_clase_cal_bloque = la columna vigente en los
# ocupados del bloque no asalariado (condicion_formalidad fuera de NIVELES_CF_OBSERVADA, NA
# incluido: bloque_predicho()), NA en el resto. Con la regla A es el τ del bloque; con la B la
# columna vigente es la _ocup, así que coincide con formalidad_clase_cal en esas filas. Es la
# única columna nueva de la salida con B (criterio de V5). Las filas de `serie` están alineadas
# con las del panel (transmute no las reordena ni las filtra).
e11a_en_bloque <- panel$condicion_actividad %in% "Ocupado" & bloque_predicho(panel$condicion_formalidad)
serie <- serie %>%
  mutate(formalidad_clase_cal_bloque = if_else(e11a_en_bloque, as.character(panel[[COL_CLASE_CAL]]),
                                               NA_character_),
         .after = formalidad_clase_cal)
rm(e11a_en_bloque)

# Producto matcheable: conservar solo filas efectivamente estimadas por el
# modelo (alguna probabilidad no-NA). Las filas sin estimación no aportan
# información para el match y solo inflan el archivo.
serie <- serie %>% filter(!is.na(prob_formal) | !is.na(prob_formal_edad))

# ── EXTENSIÓN: trimestres posteriores al panel del modelo (dato OFICIAL) ─────
# El panel del backcasting llega hasta su último trimestre procesado. Los
# trimestres de capa2 POSTERIORES se incorporan con la MEDICIÓN OFICIAL de
# INDEC (formalidad_empleo, que desde el rediseño, PRIMER_TRIMESTRE_REDISENO, cubre
# a TODOS los ocupados) como valor de la serie híbrida: dato observado, sin modelo.
# D-100 (DD-7): la lógica no cambia. La etiqueta de fuente se alinea con la de la
# parte del panel: con la regla A, «Observado dual» (es la clasificación oficial
# binarizada, la misma regla dual del rediseño); con la regla B, «Ground truth» (hasta D-099).
# Decisión de Germán (2026-07-02): la parte histórica no se toca y el informe
# refleja el estado de situación al último trimestre publicado. La serie PURA
# (todo GLM) no se extiende (no hay predicción); queda hasta el fin del panel.
ULT_PANEL <- max(serie$periodo_id)
per_de_archivo <- function(f) sub("^EPH(\\d{4})_T(\\d)\\.RData$", "\\1_T\\2", basename(f))
archivos_capa2 <- list.files(RUTA_BASES, pattern = "^EPH\\d{4}_T\\d\\.RData$", full.names = TRUE)
nuevos <- archivos_capa2[per_de_archivo(archivos_capa2) > ULT_PANEL]
if (length(nuevos) > 0) {
  cat("── EXTENSIÓN con dato oficial:", paste(per_de_archivo(nuevos), collapse = ", "),
      "(panel del modelo hasta", ULT_PANEL, ")\n")
  ext <- purrr::map_dfr(nuevos, function(f) {
    e <- new.env(); load(f, envir = e)
    e$datos %>%
      filter(condicion_actividad == "Ocupado") %>%
      transmute(
        id_individuo      = as.character(id_individuo),
        id_individuo_hist = as.character(id_individuo_hist),
        periodo_id        = paste0(anio, "_T", trimestre),
        anio              = as.integer(anio),
        trimestre         = as.integer(trimestre),
        condicion_actividad = as.character(condicion_actividad),
        tipo_estimacion_pea  = "Observado (oficial)",
        tipo_estimacion_edad = NA_character_,
        pondera           = as.numeric(pondera),
        prob_formal_raw   = NA_real_,
        prob_formal       = NA_real_,
        formalidad_clase_youden   = NA_character_,
        formalidad_clase_cal      = NA_character_,
        prob_formal_edad          = NA_real_,
        formalidad_clase_cal_edad = NA_character_,
        formalidad_empleo = as.character(formalidad_empleo),
        formalidad_valida = NA_character_,
        condicion_formalidad_rev = as.character(condicion_formalidad),
        # Híbrida en la extensión = OFICIAL binarizada (todo ocupado, observada)
        formalidad_hibrida = oficial_a_binario(formalidad_empleo),
        fuente_hibrida = if_else(!is.na(oficial_a_binario(formalidad_empleo)),
                                 if (SERIE_OBSERVADA_REDISENO) "Observado dual" else "Ground truth",
                                 NA_character_),
        sufijo_modelo = SUFIJO_MODELO_GLM
      )
  })
  # D-100 (DD-17): la extensión no tiene modelo, así que tampoco clase del bloque
  ext <- ext %>% mutate(formalidad_clase_cal_bloque = NA_character_, .after = formalidad_clase_cal)
  # el spine de e11c exige condicion_actividad comparable: unificar a character
  serie <- serie %>% mutate(condicion_actividad = as.character(condicion_actividad),
                            formalidad_empleo   = as.character(formalidad_empleo)) %>%
    bind_rows(ext)
  cat("   Filas agregadas:", format(nrow(ext), big.mark = ","),
      "| híbrida observada:", format(sum(!is.na(ext$formalidad_hibrida)), big.mark = ","), "\n")
}

cat("── Resumen de la serie estimada (universo PEA) ──\n")
cat("   Períodos:", length(unique(serie$periodo_id)),
    "(", min(serie$periodo_id), "→", max(serie$periodo_id), ")\n")
cat("   Obs con clase estimada (cal):",
    format(sum(!is.na(serie$formalidad_clase_cal)), big.mark = ","), "\n")
cat("   Obs ocupadas:",
    format(sum(serie$condicion_actividad == "Ocupado", na.rm = TRUE), big.mark = ","), "\n")

# Guardado: RDS (completo) + CSV (matcheable / portable)
saveRDS(serie, PATH_SERIE_ESTIMADA)
readr::write_csv(serie, PATH_SERIE_EST_CSV)

cat("── Guardado:\n   →", PATH_SERIE_ESTIMADA, "\n   →", PATH_SERIE_EST_CSV, "\n")
cat("[e11a] Extracción completada.\n")
