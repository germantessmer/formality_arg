# 🌟 e08j_comp_retropredictivo.R 🌟 ####
# Reporte comparativo de backcasting puro (sin imputacion) -- LPM vs GLM vs SLS (sufijo dinámico)
# Proyecto: formalidad_back  |  Capa 6 -- Reportes Comparativos
#
# INPUT PRINCIPAL:
#   rdos/datos/08_panel_formalidad_{SLS_SUFIJO}.rds  (110 cols -- contiene LPM y GLM heredadas)
# INPUTS ESCALARES:
#   rdos/contratos/e08{a,b,c}_contrato_backcasting_{SUFIJO}.rds  x3
# INPUT AUXILIAR:
#   rdos/datos/02_panel_con_taxonomia.rds  (condicion_formalidad para S2)
#
# OUTPUT:
#   rdos/reportes/e08j_comp_retropredictivo.html
#   rdos/reportes/e08j_comp_retropredictivo_notas.txt
#   rdos/figuras/e08j_comp_retropredictivo/*.pdf   (via guardar_figura)
#
# ESTETICA: theme_paper() + scale_color_modelos() + guardar_figura()
#   coherente con 07e_/08b_/08c_/09a_  (funciones_comunes.R -> theme_paper.R)
#   COL_LPM / COL_GLM / COL_SLS / COL_OBSERVADO -- no valores hexadecimales hardcodeados
#
# ESTRATEGIA:
#   - Panel leido UNA SOLA VEZ; gc() agresivo tras cada calculo de panel
#   - Todo el calculo en R base (seccion 2-10) antes del Rmd
#   - Objetos pasados al Rmd via save()/load() [L56]
#   - Densidades S4: histogramas precalculados (no datos crudos)
#   - TRIM_OBS / TRIM_PANDEMIA desde parametros.R (TRIMESTRES_FORMALIDAD / PANDEMIA)
#   - Secciones:
#       S0  Benchmark (contratos; τ y métricas de las dos reglas del nivel, D-100)
#       S1  Validacion directa (trimestres de la ventana)
#       S2  Coherencia historica asalariados
#       S3  Series completas (3 universos x 3 modelos)
#       S4  Pred fuera [0,1] -- tabla + densidades precalculadas
#       S5  Formalidad potencial (desocupados e inactivos)
#       S6  Matriz de correlacion 6x6 entre series
#       S7  Recomendacion para el paper
#
# D-100 (regla A de D-093, DD-3): todo este reporte es retroprediccion pura, que clasifica a todos
# los ocupados (y a los desocupados potenciales): las series usan la columna gemela
# formalidad_clase_cal_ocup_<SUF>_pea, con el τ calibrado sobre todos los ocupados
# (umbral_calibracion_regla_B de cada familia). Con la regla B es idéntica a la vigente y las
# salidas son las de hasta D-099. El contrato nombra el τ usado (umbral_series_*).
# D-100 (PLAN §3.13, B1): la serie del universo de 18 a 60 usa la columna de edad,
# formalidad_clase_cal_<SUF>_edad, que lleva siempre el τ de todos los ocupados (DD-3) y está
# escrita para los inactivos. Hasta acá usaba la columna _pea, NA fuera de la PEA: los inactivos
# se caían por na.rm y la serie de edad quedaba en la PEA de 18 a 60 (sin los inactivos
# potenciales). El cambio vale también con la regla B (la columna _pea es NA para los
# Potencial_inactivo con las dos reglas): cambian series_edad, la figura series_edad_05, la fila
# «Edad 18-60» de tab_s3_resumen, las cifras de edad de S3 en el HTML y rango_modelos$edad.

# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(knitr)
  library(kableExtra)
  library(ggplot2)
  library(patchwork)
  library(rmarkdown)
  library(scales)
  library(tictoc)
})

# 🔧 Cargar configuración y funciones ------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ── Nombres dinámicos de columnas por modelo ────────────────────────────────
# D-100 (DD-3): la clase calibrada de este reporte es la de la columna _ocup (τ de todos los
# ocupados): validación directa, coherencia de asalariados y series por universo clasifican a
# todos los ocupados, no al bloque no asalariado. Con la regla B es la misma columna de hasta D-099.
COL_CLASE_CAL_LPM  <- paste0("formalidad_clase_cal_ocup_", SUFIJO_MODELO_LPM, "_pea")
COL_CLASE_CAL_GLM  <- paste0("formalidad_clase_cal_ocup_", SUFIJO_MODELO_GLM, "_pea")
COL_CLASE_CAL_SLS  <- paste0("formalidad_clase_cal_ocup_", SUFIJO_MODELO_SLS, "_pea")
# D-100 (PLAN §3.13, B1; DD-3): clase calibrada del universo de 18 a 60 (inactivos incluidos), con
# el τ de todos los ocupados de cada familia y las dos reglas. Sin gemela.
e08j_col_cal_edad_lpm <- paste0("formalidad_clase_cal_", SUFIJO_MODELO_LPM, "_edad")
e08j_col_cal_edad_glm <- paste0("formalidad_clase_cal_", SUFIJO_MODELO_GLM, "_edad")
e08j_col_cal_edad_sls <- paste0("formalidad_clase_cal_", SUFIJO_MODELO_SLS, "_edad")
COL_CLASE_LPM      <- paste0("formalidad_clase_", SUFIJO_MODELO_LPM, "_pea")
COL_CLASE_GLM      <- paste0("formalidad_clase_", SUFIJO_MODELO_GLM, "_pea")
COL_CLASE_SLS      <- paste0("formalidad_clase_", SUFIJO_MODELO_SLS, "_pea")
COL_PROB_LPM       <- paste0("prob_formal_", SUFIJO_MODELO_LPM, "_pea")
COL_PROB_GLM       <- paste0("prob_formal_", SUFIJO_MODELO_GLM, "_pea")
COL_PROB_SLS       <- paste0("prob_formal_", SUFIJO_MODELO_SLS, "_pea")
COL_FLAG_LPM       <- paste0("flag_pred_", SUFIJO_MODELO_LPM, "_pea")
COL_FLAG_GLM       <- paste0("flag_pred_", SUFIJO_MODELO_GLM, "_pea")
COL_FLAG_SLS       <- paste0("flag_pred_", SUFIJO_MODELO_SLS, "_pea")

# ⌛ Inicio contador de tiempo -------------------------------------------------

tic("09b - Comparativo Retropredictivo")
cat("===================================================================\n")
cat("SCRIPT 09b - COMPARATIVO BACKCASTING LPM / GLM / SLS\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

# 🪫 1. CARGA ----------------------------------------------------------------
cat("-- 1. Carga -----------------------------------------------------------\n")

PATH_PANEL    <- PATH_08_PANEL_SLS          # panel SLS consolidado (110 cols)
PATH_02_TAX   <- PATH_02_PANEL_TAX          # panel con condicion_formalidad
PATH_C08_LPM  <- PATH_08_CONTRATO_LPM
PATH_C08_GLM  <- PATH_08_CONTRATO_GLM
PATH_C08_SLS  <- PATH_08_CONTRATO_SLS
# Contratos 07b: contienen metricas_clf con Sens/Esp Youden (DEUDA-2)
PATH_C07B_LPM <- PATH_07B_CONTRATO_LPM
PATH_C07B_GLM <- PATH_07B_CONTRATO_GLM
PATH_C07B_SLS <- PATH_07B_CONTRATO_SLS

hard_stop(file.exists(PATH_PANEL),    paste0("No existe 08_panel_formalidad_", SUFIJO_MODELO_SLS, ".rds"))
hard_stop(file.exists(PATH_C08_LPM),  paste0("No existe e08a_contrato_backcasting_", SUFIJO_MODELO_LPM, ".rds"))
hard_stop(file.exists(PATH_C08_GLM),  paste0("No existe e08b_contrato_backcasting_", SUFIJO_MODELO_GLM, ".rds"))
hard_stop(file.exists(PATH_C08_SLS),  paste0("No existe e08c_contrato_backcasting_", SUFIJO_MODELO_SLS, ".rds"))
hard_stop(file.exists(PATH_C07B_LPM), "No existe e07b_contrato_postlasso LPM")
hard_stop(file.exists(PATH_C07B_GLM), "No existe e07g_contrato_postlasso GLM")
hard_stop(file.exists(PATH_C07B_SLS), "No existe e07l_contrato_postlasso SLS")
dir.create(DIR_REPORTES, showWarnings = FALSE, recursive = TRUE)

c08_lpm  <- readRDS(PATH_C08_LPM)
c08_glm  <- readRDS(PATH_C08_GLM)
c08_sls  <- readRDS(PATH_C08_SLS)
c07b_lpm <- readRDS(PATH_C07B_LPM)
c07b_glm <- readRDS(PATH_C07B_GLM)
c07b_sls <- readRDS(PATH_C07B_SLS)
cat("   [OK] Contratos 08: LPM (", length(names(c08_lpm)),
    ") | GLM (", length(names(c08_glm)),
    ") | SLS (", length(names(c08_sls)), ") campos\n")
cat("   [OK] Contratos 07b: LPM | GLM | SLS (Sens/Esp Youden disponibles)\n")
# D-100 (DD-4, DD-6): τ y métricas de las dos reglas en los tres contratos de e08a/b/c
e08j_campos_tau <- c("umbral_calibracion", "umbral_calibracion_regla_B", "metricas_calibracion",
                     "metricas_calibracion_regla_B", "regla_nivel")
e08j_faltan_tau <- c(setdiff(e08j_campos_tau, names(c08_lpm)), setdiff(e08j_campos_tau, names(c08_glm)),
                     setdiff(e08j_campos_tau, names(c08_sls)))
hard_stop(length(e08j_faltan_tau) == 0,
          paste0("e08j: faltan campos de τ de D-100 en los contratos de e08a/b/c: ",
                 paste(unique(e08j_faltan_tau), collapse = ", ")))
# Subcomponentes de metricas_calibracion_regla_B que leen S0, S1, el resumen y la recomendación
e08j_campos_mcal_B <- c("f1", "mcc", "accuracy", "sensibilidad", "especificidad", "delta_max_pp")
e08j_faltan_mcal_B <- c(setdiff(e08j_campos_mcal_B, names(c08_lpm$metricas_calibracion_regla_B)),
                        setdiff(e08j_campos_mcal_B, names(c08_glm$metricas_calibracion_regla_B)),
                        setdiff(e08j_campos_mcal_B, names(c08_sls$metricas_calibracion_regla_B)))
hard_stop(length(e08j_faltan_mcal_B) == 0,
          paste0("e08j: metricas_calibracion_regla_B de e08a/b/c sin: ", paste(unique(e08j_faltan_mcal_B), collapse = ", ")))
# Frenos de D-100: los de presencia de campos y columnas van sin id (como los file.exists() de
# arriba); los invariantes llevan id y dejan su fila en controles.csv (D-068)
e08j_regla_contratos <- vapply(list(c08_lpm, c08_glm, c08_sls),
                               function(c08) identical(c08$regla_nivel, REGLA_NIVEL), logical(1))
hard_stop(all(e08j_regla_contratos),
          paste0("e08j: los contratos de e08a/b/c se escribieron con otra regla que la vigente (", REGLA_NIVEL, ")"),
          id = NULL, valor = sum(!e08j_regla_contratos), umbral = 0,
          metrica = "contratos de e08a/b/c escritos con otra regla que REGLA_NIVEL",
          universo = "contratos de e08a/b/c", n = length(e08j_regla_contratos))
e08j_poblacion_tau <- if (TAU_POBLACION == "bloque") "bloque no asalariado" else "todos los ocupados"

# Columnas necesarias del panel
cols_09b <- c(
  "id_individuo", "periodo_id", "pondera",
  "tipo_estimacion_pea", "tipo_estimacion_edad",
  "categoria_ocupacional",
  COL_CLASE_CAL_LPM, COL_CLASE_CAL_GLM, COL_CLASE_CAL_SLS,
  e08j_col_cal_edad_lpm, e08j_col_cal_edad_glm, e08j_col_cal_edad_sls,   # D-100, B1
  COL_CLASE_LPM,     COL_CLASE_GLM,     COL_CLASE_SLS,
  COL_PROB_LPM,      COL_PROB_GLM,      COL_PROB_SLS,
  COL_FLAG_LPM,      COL_FLAG_GLM,      COL_FLAG_SLS
)

cat("   Cargando panel SLS...\n")
panel_full <- readRDS(PATH_PANEL)
# D-100: todas las columnas tienen que estar, la _ocup incluida (la escriben e08a/b/c desde D-100);
# sin alguna, las series quedarían sin clase o sin peso en silencio
e08j_faltan_cols <- setdiff(cols_09b, names(panel_full))
hard_stop(length(e08j_faltan_cols) == 0,
          paste0("e08j: el panel consolidado no trae las columnas de D-100 (o alguna de hoy): ",
                 paste(e08j_faltan_cols, collapse = ", ")))
panel      <- panel_full[, cols_09b]
rm(panel_full); gc()
cat(sprintf("   [OK] Panel: %s obs x %d cols retenidas\n",
            format(nrow(panel), big.mark = ","), ncol(panel)))

# condicion_formalidad para S2
cat("   Cargando condicion_formalidad...\n")
panel_tax <- readRDS(PATH_02_TAX) %>%
  select(id_individuo, periodo_id, condicion_formalidad) %>%
  filter(!is.na(condicion_formalidad))
panel <- panel %>% left_join(panel_tax, by = c("id_individuo", "periodo_id"))
rm(panel_tax); gc()
cat(sprintf("   [OK] condicion_formalidad: %s obs con valor\n",
            format(sum(!is.na(panel$condicion_formalidad)), big.mark = ",")))

# 🪫 2. CONSTANTES Y HELPERS -------------------------------------------------
cat("\n-- 2. Constantes y helpers -------------------------------------------\n")

TRIM_OBS      <- TRIMESTRES_FORMALIDAD   # desde parametros.R
TRIM_PANDEMIA <- TRIMESTRES_PANDEMIA     # desde parametros.R
# Rangos de los textos del reporte (D-098): panel y ventana derivados de config, sin literales
e08j_per           <- function(p) sub("(\\d{4})_T([1-4])", "\\1T\\2", p)              # "2024_T4" -> "2024T4"
e08j_rango_panel   <- paste0(e08j_per(TRIMESTRES_PANEL[1]), "-", e08j_per(max(TRIMESTRES_PANEL)))
e08j_rango_ventana <- paste0(e08j_per(min(TRIM_OBS)), "-", e08j_per(max(TRIM_OBS)))

fmt_n   <- function(x) format(as.integer(x), big.mark = ",")
fmt_num <- function(x, d = 4) {
  if (is.null(x) || length(x) == 0 || is.na(x)) return("N/D")
  formatC(as.numeric(x), digits = d, format = "f")
}
fmt_pct <- function(x, d = 2) {
  if (is.null(x) || length(x) == 0 || is.na(x)) return("N/D")
  sprintf(paste0("%.", d, "f%%"), as.numeric(x))
}
safe_s <- function(fn, fb = NA_real_) {
  v <- tryCatch(fn(), error = function(e) fb)
  if (is.null(v) || length(v) == 0) return(fb)
  suppressWarnings(as.numeric(v[[1]]))
}
metricas_serie <- function(back, viej) {
  d <- back - viej
  list(corr = round(cor(back, viej, use = "complete.obs"), 4),
       mae  = round(mean(abs(d), na.rm = TRUE), 2),
       rmse = round(sqrt(mean(d^2, na.rm = TRUE)), 2),
       max  = round(max(abs(d), na.rm = TRUE), 2))
}
# D-078: lo mismo en pp y sin redondear, para el paper (CAPA_PRESENTACION §6 de formalidad_rev).
# metricas_serie() redondea a 2 decimales una diferencia de tasas en proporción (0,02 = 2 pp); así
# siguen los campos mae_hist_* y rmse_hist_* del contrato, que ya leen la tesis y los reportes.
metricas_serie_pp <- function(back, viej) {
  d <- (back - viej) * 100
  list(mae  = mean(abs(d), na.rm = TRUE),
       rmse = sqrt(mean(d^2, na.rm = TRUE)),
       max  = max(abs(d), na.rm = TRUE))
}

cat("   [OK] Helpers definidos\n")

# 🪫 3. S0 -- TABLA BENCHMARK (desde contratos) ------------------------------
cat("\n-- 3. S0 Benchmark ----------------------------------------------------\n")

# D-100 (DD-4, DD-6): «calibracion» = τ de la regla vigente, con sus métricas sobre la población de
# ese τ (metricas_calibracion$universo); «todos los ocupados» = τ de la regla B, el de la columna
# _ocup con que se arman las series de este reporte, con sus métricas (metricas_calibracion_regla_B).
# Con la regla B las dos filas de cada par coinciden.
e08j_filas_regla_B <- function(c08) c(
  fmt_num(c08$umbral_calibracion_regla_B, 4),
  fmt_num(c08$metricas_calibracion_regla_B$f1, 4),
  fmt_num(c08$metricas_calibracion_regla_B$mcc, 4),
  fmt_num(c08$metricas_calibracion_regla_B$accuracy, 4),
  fmt_num(c08$metricas_calibracion_regla_B$sensibilidad, 4),
  fmt_num(c08$metricas_calibracion_regla_B$especificidad, 4),
  sprintf("%.2f pp", c08$metricas_calibracion_regla_B$delta_max_pp)
)
e08j_metricas_regla_B <- c(
  "Umbral todos los ocupados (series de este reporte)",
  "F1 (umbral todos los ocupados)",
  "MCC (umbral todos los ocupados)",
  "Accuracy (umbral todos los ocupados)",
  "Sensibilidad (umbral todos los ocupados)",
  "Especificidad (umbral todos los ocupados)",
  "Delta max tasa -- umbral todos los ocupados (pp)"
)

tab_s0 <- tibble(
  Metrica = c(
    "Umbral Youden",
    paste0("Umbral calibracion (regla ", REGLA_NIVEL, ": ", e08j_poblacion_tau, ")"),
    "AUC-ROC (train global)",
    "F1 (umbral calibracion)",
    "MCC (umbral calibracion)",
    "Accuracy (umbral calibracion)",
    "Sensibilidad (umbral calibracion)",
    "Especificidad (umbral calibracion)",
    "Delta max tasa -- umbral Youden (pp)",
    "Delta max tasa -- umbral Cal. (pp)",
    "% pred. fuera [0,1] -- union PEA",
    e08j_metricas_regla_B
  ),
  LPM = c(
    fmt_num(c08_lpm$umbral_youden, 4),
    fmt_num(c08_lpm$umbral_calibracion, 4),
    fmt_num(c08_lpm$auc_global_train, 4),
    fmt_num(safe_s(function() c08_lpm$metricas_calibracion$f1), 4),
    fmt_num(safe_s(function() c08_lpm$metricas_calibracion$mcc), 4),
    fmt_num(safe_s(function() c08_lpm$metricas_calibracion$accuracy), 4),
    fmt_num(safe_s(function() c08_lpm$metricas_calibracion$sensibilidad), 4),
    fmt_num(safe_s(function() c08_lpm$metricas_calibracion$especificidad), 4),
    sprintf("%.2f pp", safe_s(function() c08_lpm$delta_max_pp)),
    sprintf("%.2f pp", safe_s(function() c08_lpm$metricas_calibracion$delta_max_pp)),
    fmt_pct(safe_s(function() c08_lpm$pct_pred_fuera_01_union), 2),
    e08j_filas_regla_B(c08_lpm)
  ),
  GLM = c(
    fmt_num(c08_glm$umbral_youden, 4),
    fmt_num(c08_glm$umbral_calibracion, 4),
    fmt_num(c08_glm$auc_global_train, 4),
    fmt_num(safe_s(function() c08_glm$metricas_calibracion$f1), 4),
    fmt_num(safe_s(function() c08_glm$metricas_calibracion$mcc), 4),
    fmt_num(safe_s(function() c08_glm$metricas_calibracion$accuracy), 4),
    fmt_num(safe_s(function() c08_glm$metricas_calibracion$sensibilidad), 4),
    fmt_num(safe_s(function() c08_glm$metricas_calibracion$especificidad), 4),
    sprintf("%.2f pp", safe_s(function() c08_glm$delta_max_pp)),
    sprintf("%.2f pp", safe_s(function() c08_glm$metricas_calibracion$delta_max_pp)),
    "0.00% (binomial)",
    e08j_filas_regla_B(c08_glm)
  ),
  SLS = c(
    fmt_num(c08_sls$umbral_youden, 4),
    fmt_num(c08_sls$umbral_calibracion, 4),
    fmt_num(c08_sls$auc_global_train, 4),
    fmt_num(safe_s(function() c08_sls$metricas_calibracion$f1), 4),
    fmt_num(safe_s(function() c08_sls$metricas_calibracion$mcc), 4),
    fmt_num(safe_s(function() c08_sls$metricas_calibracion$accuracy), 4),
    fmt_num(safe_s(function() c08_sls$metricas_calibracion$sensibilidad), 4),
    fmt_num(safe_s(function() c08_sls$metricas_calibracion$especificidad), 4),
    sprintf("%.2f pp", safe_s(function() c08_sls$delta_max_pp)),
    sprintf("%.2f pp", safe_s(function() c08_sls$metricas_calibracion$delta_max_pp)),
    fmt_pct(safe_s(function() c08_sls$pct_pred_fuera_01_union), 2),
    e08j_filas_regla_B(c08_sls)
  )
)

# Indices para colorear
s0_auc  <- which(grepl("AUC", tab_s0$Metrica))
s0_clf  <- which(grepl("F1|MCC|Accuracy", tab_s0$Metrica))
s0_del  <- which(grepl("Delta", tab_s0$Metrica))
s0_fue  <- which(grepl("fuera", tab_s0$Metrica))

cat(sprintf("   [OK] S0: %d metricas\n", nrow(tab_s0)))

# 🪫 4. S1 -- VALIDACION DIRECTA ---------------------------------------------
cat("\n-- 4. S1 Validacion directa ------------------------------------------\n")

# tasa_obs de referencia: desde contrato LPM (observable EPH, igual en los tres; todos los
# ocupados con formalidad observada, el universo de la columna _ocup)
hard_stop(is.data.frame(c08_lpm$comp_por_trimestre) &&
            all(c("periodo", "n", "tasa_obs") %in% names(c08_lpm$comp_por_trimestre)),
          "e08j: comp_por_trimestre del contrato de e08a no disponible (periodo, n, tasa_obs)")
tasa_obs_ref <- c08_lpm$comp_por_trimestre %>%
  rename(periodo_id = periodo) %>%
  filter(periodo_id %in% TRIM_OBS) %>%
  select(periodo_id, n_obs = n, tasa_obs)

# Tasa calibrada por modelo sobre ocupados en trims de validacion (columna _ocup, D-100)
comp_s1 <- panel %>%
  filter(tipo_estimacion_pea %in% c("Observado", "Backcasting"),
         periodo_id %in% TRIM_OBS) %>%
  group_by(periodo_id) %>%
  summarise(
    n_ocup       = n(),
    cal_lpm = weighted.mean(.data[[COL_CLASE_CAL_LPM]] == "Formal", pondera, na.rm = TRUE),
    cal_glm = weighted.mean(.data[[COL_CLASE_CAL_GLM]] == "Formal", pondera, na.rm = TRUE),
    cal_sls = weighted.mean(.data[[COL_CLASE_CAL_SLS]] == "Formal", pondera, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(tasa_obs_ref, by = "periodo_id") %>%
  mutate(
    delta_lpm = round((cal_lpm - tasa_obs) * 100, 2),
    delta_glm = round((cal_glm - tasa_obs) * 100, 2),
    delta_sls = round((cal_sls - tasa_obs) * 100, 2)
  )

cat(sprintf("   S1: delta ocup. prom -- LPM=%.2f | GLM=%.2f | SLS=%.2f pp\n",
            mean(abs(comp_s1$delta_lpm)),
            mean(abs(comp_s1$delta_glm)),
            mean(abs(comp_s1$delta_sls))))

# Tabla de metricas de clasificacion S1d -- desde contratos. D-100 (DD-3, DD-6): las columnas «Cal.»
# son las del τ de todos los ocupados (metricas_calibracion_regla_B), la población y el τ de la serie
# que valida esta sección; con la regla B son bit a bit las de metricas_calibracion (e08a/b/c)
e08j_cal_s1d <- function(c08) {
  m <- c08$metricas_calibracion_regla_B
  c(fmt_pct(m$accuracy * 100, 2), fmt_pct(m$sensibilidad * 100, 2), fmt_pct(m$especificidad * 100, 2),
    fmt_num(m$f1, 4), fmt_num(m$mcc, 4), sprintf("%.2f pp", m$delta_max_pp))
}
tab_s1d <- tibble(
  Metrica     = c("Accuracy", "Sensibilidad", "Especificidad", "F1", "MCC",
                  "Delta max tasa (pp)"),
  `Youden LPM`  = c(fmt_pct(safe_s(function() c08_lpm$accuracy_train)   * 100, 2),
                     fmt_pct(safe_s(function() c07b_lpm$metricas_clf$sensibilidad)  * 100, 2),
                     fmt_pct(safe_s(function() c07b_lpm$metricas_clf$especificidad) * 100, 2),
                     fmt_num(safe_s(function() c08_lpm$f1_train),  4),
                     fmt_num(safe_s(function() c08_lpm$mcc_train), 4),
                     sprintf("%.2f pp", safe_s(function() c08_lpm$delta_max_pp))),
  `Cal. LPM`  = e08j_cal_s1d(c08_lpm),
  `Youden GLM`  = c(fmt_pct(safe_s(function() c08_glm$accuracy_train)   * 100, 2),
                     fmt_pct(safe_s(function() c07b_glm$metricas_clf$sensibilidad)  * 100, 2),
                     fmt_pct(safe_s(function() c07b_glm$metricas_clf$especificidad) * 100, 2),
                     fmt_num(safe_s(function() c08_glm$f1_train),  4),
                     fmt_num(safe_s(function() c08_glm$mcc_train), 4),
                     sprintf("%.2f pp", safe_s(function() c08_glm$delta_max_pp))),
  `Cal. GLM`  = e08j_cal_s1d(c08_glm),
  `Youden SLS`  = c(fmt_pct(safe_s(function() c08_sls$accuracy_train)   * 100, 2),
                     fmt_pct(safe_s(function() c07b_sls$metricas_clf$sensibilidad)  * 100, 2),
                     fmt_pct(safe_s(function() c07b_sls$metricas_clf$especificidad) * 100, 2),
                     fmt_num(safe_s(function() c08_sls$f1_train),  4),
                     fmt_num(safe_s(function() c08_sls$mcc_train), 4),
                     sprintf("%.2f pp", safe_s(function() c08_sls$delta_max_pp))),
  `Cal. SLS`  = e08j_cal_s1d(c08_sls)
)
cat("   [OK] S1\n")

# 🪫 5. S2 -- COHERENCIA HISTORICA ASALARIADOS --------------------------------
cat("\n-- 5. S2 Coherencia historica ----------------------------------------\n")

serie_asal_vieja <- panel %>%
  filter(condicion_formalidad %in% c("Formal", "No formal")) %>%
  group_by(periodo_id) %>%
  summarise(
    n_vieja          = n(),
    tasa_formal_viej = weighted.mean(condicion_formalidad == "Formal", pondera, na.rm = TRUE),
    .groups = "drop"
  ) %>% arrange(periodo_id)

serie_asal_back <- panel %>%
  filter(tipo_estimacion_pea %in% c("Observado", "Backcasting"),
         categoria_ocupacional == "Empleado") %>%
  group_by(periodo_id) %>%
  summarise(
    n_back   = n(),
    tasa_lpm = weighted.mean(.data[[COL_CLASE_CAL_LPM]] == "Formal", pondera, na.rm = TRUE),
    tasa_glm = weighted.mean(.data[[COL_CLASE_CAL_GLM]] == "Formal", pondera, na.rm = TRUE),
    tasa_sls = weighted.mean(.data[[COL_CLASE_CAL_SLS]] == "Formal", pondera, na.rm = TRUE),
    .groups = "drop"
  ) %>% arrange(periodo_id)

serie_s2 <- serie_asal_vieja %>%
  inner_join(serie_asal_back, by = "periodo_id") %>%
  mutate(
    delta_lpm   = round((tasa_lpm - tasa_formal_viej) * 100, 2),
    delta_glm   = round((tasa_glm - tasa_formal_viej) * 100, 2),
    delta_sls   = round((tasa_sls - tasa_formal_viej) * 100, 2),
    es_pandemia = periodo_id %in% TRIM_PANDEMIA,
    es_obs      = periodo_id %in% TRIM_OBS
  )

serie_s2_sp <- serie_s2 %>% filter(!es_pandemia)

n_trim_s2       <- nrow(serie_s2)
n_trim_pandemia <- sum(serie_s2$es_pandemia)

met_lpm_t  <- metricas_serie(serie_s2$tasa_lpm,    serie_s2$tasa_formal_viej)
met_glm_t  <- metricas_serie(serie_s2$tasa_glm,    serie_s2$tasa_formal_viej)
met_sls_t  <- metricas_serie(serie_s2$tasa_sls,    serie_s2$tasa_formal_viej)
met_lpm_sp <- metricas_serie(serie_s2_sp$tasa_lpm, serie_s2_sp$tasa_formal_viej)
met_glm_sp <- metricas_serie(serie_s2_sp$tasa_glm, serie_s2_sp$tasa_formal_viej)
met_sls_sp <- metricas_serie(serie_s2_sp$tasa_sls, serie_s2_sp$tasa_formal_viej)
met_pp_lpm_t  <- metricas_serie_pp(serie_s2$tasa_lpm,    serie_s2$tasa_formal_viej)
met_pp_glm_t  <- metricas_serie_pp(serie_s2$tasa_glm,    serie_s2$tasa_formal_viej)
met_pp_sls_t  <- metricas_serie_pp(serie_s2$tasa_sls,    serie_s2$tasa_formal_viej)
met_pp_lpm_sp <- metricas_serie_pp(serie_s2_sp$tasa_lpm, serie_s2_sp$tasa_formal_viej)
met_pp_glm_sp <- metricas_serie_pp(serie_s2_sp$tasa_glm, serie_s2_sp$tasa_formal_viej)
met_pp_sls_sp <- metricas_serie_pp(serie_s2_sp$tasa_sls, serie_s2_sp$tasa_formal_viej)

tab_s2_met <- tibble(
  Serie       = rep(c("Total","Sin pandemia"), each = 3),
  Modelo      = rep(c("LPM","GLM","SLS"), 2),
  N           = c(rep(n_trim_s2, 3), rep(nrow(serie_s2_sp), 3)),
  Correlacion = c(met_lpm_t$corr, met_glm_t$corr, met_sls_t$corr,
                  met_lpm_sp$corr, met_glm_sp$corr, met_sls_sp$corr),
  MAE_pp      = c(met_lpm_t$mae, met_glm_t$mae, met_sls_t$mae,
                  met_lpm_sp$mae, met_glm_sp$mae, met_sls_sp$mae),
  RMSE_pp     = c(met_lpm_t$rmse, met_glm_t$rmse, met_sls_t$rmse,
                  met_lpm_sp$rmse, met_glm_sp$rmse, met_sls_sp$rmse),
  Delta_max_pp= c(met_lpm_t$max, met_glm_t$max, met_sls_t$max,
                  met_lpm_sp$max, met_glm_sp$max, met_sls_sp$max)
)

cat(sprintf("   S2: trims=%d | pandemia=%d | corr total LPM=%.4f GLM=%.4f SLS=%.4f\n",
            n_trim_s2, n_trim_pandemia,
            met_lpm_t$corr, met_glm_t$corr, met_sls_t$corr))

# 🪫 6. S3 -- SERIES COMPLETAS (3 universos x 3 modelos) ---------------------
cat("\n-- 6. S3 Series completas --------------------------------------------\n")

# Ocupados (tipo_estimacion_pea: Observado + Backcasting)
series_ocup <- panel %>%
  filter(tipo_estimacion_pea %in% c("Observado", "Backcasting")) %>%
  group_by(periodo_id) %>%
  summarise(
    n       = n(),
    cal_lpm = weighted.mean(.data[[COL_CLASE_CAL_LPM]] == "Formal", pondera, na.rm = TRUE),
    cal_glm = weighted.mean(.data[[COL_CLASE_CAL_GLM]] == "Formal", pondera, na.rm = TRUE),
    cal_sls = weighted.mean(.data[[COL_CLASE_CAL_SLS]] == "Formal", pondera, na.rm = TRUE),
    you_lpm = weighted.mean(.data[[COL_CLASE_LPM]]     == "Formal", pondera, na.rm = TRUE),
    you_glm = weighted.mean(.data[[COL_CLASE_GLM]]     == "Formal", pondera, na.rm = TRUE),
    you_sls = weighted.mean(.data[[COL_CLASE_SLS]]     == "Formal", pondera, na.rm = TRUE),
    .groups = "drop"
  ) %>% arrange(periodo_id)

# PEA (agrega desocupados potenciales)
series_pea <- panel %>%
  filter(tipo_estimacion_pea %in% c("Observado", "Backcasting", "Potencial_desocupado")) %>%
  group_by(periodo_id) %>%
  summarise(
    n       = n(),
    cal_lpm = weighted.mean(.data[[COL_CLASE_CAL_LPM]] == "Formal", pondera, na.rm = TRUE),
    cal_glm = weighted.mean(.data[[COL_CLASE_CAL_GLM]] == "Formal", pondera, na.rm = TRUE),
    cal_sls = weighted.mean(.data[[COL_CLASE_CAL_SLS]] == "Formal", pondera, na.rm = TRUE),
    .groups = "drop"
  ) %>% arrange(periodo_id)

# Edad 18-60 (agrega inactivos potenciales)
# D-100 (PLAN §3.13, B1): clase de la columna de edad (τ de todos los ocupados, DD-3), no la _pea,
# que es NA para los inactivos. Antes de agregar, cero NA de la clase en todo el universo de edad:
# un NA dejaría afuera a esa persona en silencio por el na.rm.
e08j_tipos_edad <- c("Observado", "Backcasting", "Potencial_desocupado", "Potencial_inactivo")
e08j_en_edad    <- panel$tipo_estimacion_edad %in% e08j_tipos_edad
e08j_na_edad    <- vapply(c(e08j_col_cal_edad_lpm, e08j_col_cal_edad_glm, e08j_col_cal_edad_sls),
                          function(col) sum(is.na(panel[[col]][e08j_en_edad])), integer(1))
hard_stop(any(e08j_en_edad) && all(e08j_na_edad == 0),
          paste0("e08j: la clase de la columna de edad tiene NA en el universo de 18 a 60 (o el universo está vacío): ",
                 paste(names(e08j_na_edad), e08j_na_edad, sep = " = ", collapse = ", ")))
series_edad <- panel %>%
  filter(tipo_estimacion_edad %in% e08j_tipos_edad) %>%
  group_by(periodo_id) %>%
  summarise(
    n       = n(),
    cal_lpm = weighted.mean(.data[[e08j_col_cal_edad_lpm]] == "Formal", pondera, na.rm = TRUE),
    cal_glm = weighted.mean(.data[[e08j_col_cal_edad_glm]] == "Formal", pondera, na.rm = TRUE),
    cal_sls = weighted.mean(.data[[e08j_col_cal_edad_sls]] == "Formal", pondera, na.rm = TRUE),
    .groups = "drop"
  ) %>% arrange(periodo_id)

# Long format para graficos
series_ocup_long <- series_ocup %>%
  pivot_longer(cols = c(cal_lpm, cal_glm, cal_sls),
               names_to = "modelo", values_to = "tasa") %>%
  mutate(modelo = case_when(                               # [L76] recode() deprecado
    modelo == "cal_lpm" ~ "LPM",
    modelo == "cal_glm" ~ "GLM",
    modelo == "cal_sls" ~ "SLS",
    TRUE ~ modelo))

series_pea_long <- series_pea %>%
  pivot_longer(cols = c(cal_lpm, cal_glm, cal_sls),
               names_to = "modelo", values_to = "tasa") %>%
  mutate(modelo = case_when(                               # [L76] recode() deprecado
    modelo == "cal_lpm" ~ "LPM",
    modelo == "cal_glm" ~ "GLM",
    modelo == "cal_sls" ~ "SLS",
    TRUE ~ modelo))

series_edad_long <- series_edad %>%
  pivot_longer(cols = c(cal_lpm, cal_glm, cal_sls),
               names_to = "modelo", values_to = "tasa") %>%
  mutate(modelo = case_when(                               # [L76] recode() deprecado
    modelo == "cal_lpm" ~ "LPM",
    modelo == "cal_glm" ~ "GLM",
    modelo == "cal_sls" ~ "SLS",
    TRUE ~ modelo))

# Tabla resumen S3 (ultimos 3 trims observados + primer y ultimo backcasting)
trims_todos <- sort(unique(series_ocup$periodo_id))
trim_idx_obs_start <- which(trims_todos == TRIM_OBS[1])
trim_back_1 <- trims_todos[1]
trim_back_n <- trims_todos[trim_idx_obs_start - 1]

tab_s3_resumen <- bind_rows(
  series_ocup  %>% mutate(universo = "Ocupados"),
  series_pea   %>% mutate(universo = "PEA"),
  series_edad  %>% mutate(universo = "Edad 18-60")
) %>%
  filter(periodo_id %in% c(trim_back_1, trim_back_n, TRIM_OBS)) %>%
  arrange(universo, periodo_id) %>%
  mutate(
    LPM     = paste0(round(cal_lpm * 100, 1), "%"),
    GLM     = paste0(round(cal_glm * 100, 1), "%"),
    SLS     = paste0(round(cal_sls * 100, 1), "%"),
    es_obs  = periodo_id %in% TRIM_OBS
  ) %>%
  select(Universo = universo, Trimestre = periodo_id, LPM, GLM, SLS, es_obs)

cat(sprintf("   S3: %d trims ocupados | %d PEA | %d Edad\n",
            nrow(series_ocup), nrow(series_pea), nrow(series_edad)))

# D-100 (DD-19, lista de Paper 12 del 27/11, F48): rango entre los tres modelos de la tasa
# trimestral, por universo, en pp y sin redondear: por trimestre (máximo menos mínimo de las tres
# familias), y sobre los trimestres históricos (anteriores al primero con formalidad observada,
# min(TRIMESTRES_OBSERVADOS)) su máximo, su media y la media del último año calendario histórico
# completo (con todos los trimestres del año que tiene el panel).
e08j_trims_del_anio <- unique(sub("^\\d{4}_T", "", TRIMESTRES_PANEL))
e08j_rango_modelos <- function(s, universo) {
  d <- data.frame(periodo_id = s$periodo_id,
                  rango_pp   = 100 * (pmax(s$cal_lpm, s$cal_glm, s$cal_sls) - pmin(s$cal_lpm, s$cal_glm, s$cal_sls)),
                  historico  = s$periodo_id < min(TRIMESTRES_OBSERVADOS),
                  stringsAsFactors = FALSE)
  h <- d[d$historico, ]
  hard_stop(nrow(h) > 0 && all(is.finite(h$rango_pp)),
            paste0("e08j: rango entre modelos sin trimestres históricos o con tasas no finitas (", universo, ")"),
            id = NULL, valor = sum(!is.finite(h$rango_pp)), umbral = 0,
            metrica = "trimestres históricos con rango entre modelos no finito (frena también con n = 0)",
            universo = universo, n = nrow(h))
  anio      <- substr(h$periodo_id, 1, 4)
  completos <- tapply(sub("^\\d{4}_T", "", h$periodo_id), anio, function(q) setequal(q, e08j_trims_del_anio))
  hard_stop(any(completos), paste0("e08j: ningún año histórico completo para el rango entre modelos (", universo, ")"),
            id = NULL, valor = sum(completos), umbral = 1,
            metrica = "años históricos completos para el rango entre modelos (frena por debajo del umbral)",
            universo = universo, n = length(completos))
  ult <- max(names(completos)[completos])
  list(universo = universo, max_pp = max(h$rango_pp), media_pp = mean(h$rango_pp),
       ultimo_anio_hist = ult, media_ultimo_anio_hist_pp = mean(h$rango_pp[anio == ult]),
       n_trims_historicos = nrow(h), por_trimestre = d)
}
e08j_rango <- list(
  ocupados = e08j_rango_modelos(series_ocup, "ocupados (Observado + Backcasting)"),
  pea      = e08j_rango_modelos(series_pea,  "PEA (+ desocupados potenciales)"),
  edad     = e08j_rango_modelos(series_edad, paste0("edad ", BACKCAST_EDAD_MIN, "-", BACKCAST_EDAD_MAX,
                                                    " (tipo_estimacion_edad, clase de la columna _edad)"))
)
cat(sprintf("   Rango entre modelos (históricos, pp): ocupados máx %.2f media %.2f | PEA máx %.2f media %.2f | edad máx %.2f media %.2f\n",
            e08j_rango$ocupados$max_pp, e08j_rango$ocupados$media_pp, e08j_rango$pea$max_pp,
            e08j_rango$pea$media_pp, e08j_rango$edad$max_pp, e08j_rango$edad$media_pp))

# 🪫 7. S4 -- PRED FUERA [0,1]: TABLA + HISTOGRAMAS PRECALCULADOS ------------
cat("\n-- 7. S4 Pred fuera [0,1] -------------------------------------------\n")

tab_s4 <- tibble(
  Contexto   = c("Entrenamiento (07b)",
                 "Prediccion OOS -- test (07b)",
                 "Backcasting -- union PEA (08)"),
  LPM        = c("N/D (no en 07b)",                                    # train no guardado en c07b_lpm
                 fmt_pct(safe_s(function() c07b_lpm$pct_fuera_01), 2),  # test
                 fmt_pct(safe_s(function() c08_lpm$pct_pred_fuera_01_union), 2)),
  GLM        = c("0.00% (binomial)", "0.00% (binomial)", "0.00% (binomial)"),
  SLS        = c(paste0(fmt_pct(safe_s(function() c07b_sls$pct_fuera_01_train), 2),
                        " ✅ (κ̂γ)"),                                  # 0% por construcción
                 fmt_pct(safe_s(function() c07b_sls$pct_fuera_01_test), 2),  # test
                 fmt_pct(safe_s(function() c08_sls$pct_pred_fuera_01_union), 2))
)

# Histogramas precalculados: distribucion de probabilidades predichas
# Muestra estratificada 100K obs (evita objetos pesados en el env del Rmd)
set.seed(SEED_GLOBAL)
idx_sample <- sample(nrow(panel), min(100000L, nrow(panel)))
prob_sample <- panel[idx_sample, ] %>%
  filter(tipo_estimacion_pea %in% c("Observado", "Backcasting")) %>%
  select(all_of(c(COL_PROB_LPM, COL_PROB_GLM, COL_PROB_SLS))) %>%
  pivot_longer(everything(), names_to = "modelo", values_to = "prob") %>%
  filter(!is.na(prob)) %>%
  mutate(modelo = case_when(                               # [L76] recode() deprecado
    modelo == COL_PROB_LPM ~ "LPM",
    modelo == COL_PROB_GLM ~ "GLM",
    modelo == COL_PROB_SLS ~ "SLS",
    TRUE ~ modelo),
    fuera_rango = prob < 0 | prob > 1)

n_fuera_s4 <- prob_sample %>%
  group_by(modelo) %>%
  summarise(n_total = n(),
            n_fuera = sum(fuera_rango),
            pct_fuera = round(mean(fuera_rango) * 100, 2),
            .groups = "drop")

cat(sprintf("   S4: muestra=%s | fuera LPM=%.2f%% | GLM=%.2f%% | SLS=%.2f%%\n",
            format(nrow(prob_sample), big.mark = ","),
            n_fuera_s4$pct_fuera[n_fuera_s4$modelo == "LPM"],
            n_fuera_s4$pct_fuera[n_fuera_s4$modelo == "GLM"],
            n_fuera_s4$pct_fuera[n_fuera_s4$modelo == "SLS"]))
rm(idx_sample); gc()

# 🪫 8. S5 -- FORMALIDAD POTENCIAL (desde contratos) -------------------------
cat("\n-- 8. S5 Formalidad potencial ----------------------------------------\n")

tab_s5 <- tibble(
  Grupo    = c("Desocupados (universo PEA)", "Desocupados (universo PEA)",
               "Inactivos 18-60 (universo Edad)", "Inactivos 18-60 (universo Edad)"),
  # D-100 (DD-3): las tasas «Calibracion» de los contratos usan el τ de todos los ocupados (columna
  # _ocup para los desocupados, columna de edad para los inactivos), con las dos reglas
  Umbral   = c("Youden", "Calibracion (todos los ocupados)", "Youden", "Calibracion (todos los ocupados)"),
  LPM      = c(
    fmt_pct(safe_s(function() c08_lpm$universo_pea$tasa_formal_desocupados_youden) * 100, 1),
    fmt_pct(safe_s(function() c08_lpm$universo_pea$tasa_formal_desocupados_cal)    * 100, 1),
    fmt_pct(safe_s(function() c08_lpm$universo_edad$tasa_formal_inactivos_youden)  * 100, 1),
    fmt_pct(safe_s(function() c08_lpm$universo_edad$tasa_formal_inactivos_cal)     * 100, 1)
  ),
  GLM      = c(
    fmt_pct(safe_s(function() c08_glm$universo_pea$tasa_formal_desocupados_youden) * 100, 1),
    fmt_pct(safe_s(function() c08_glm$universo_pea$tasa_formal_desocupados_cal)    * 100, 1),
    fmt_pct(safe_s(function() c08_glm$universo_edad$tasa_formal_inactivos_youden)  * 100, 1),
    fmt_pct(safe_s(function() c08_glm$universo_edad$tasa_formal_inactivos_cal)     * 100, 1)
  ),
  SLS      = c(
    fmt_pct(safe_s(function() c08_sls$universo_pea$tasa_formal_desocupados_youden) * 100, 1),
    fmt_pct(safe_s(function() c08_sls$universo_pea$tasa_formal_desocupados_cal)    * 100, 1),
    fmt_pct(safe_s(function() c08_sls$universo_edad$tasa_formal_inactivos_youden)  * 100, 1),
    fmt_pct(safe_s(function() c08_sls$universo_edad$tasa_formal_inactivos_cal)     * 100, 1)
  )
)

n_desoc_pea  <- sum(panel$tipo_estimacion_pea == "Potencial_desocupado", na.rm = TRUE)
n_inact_edad <- sum(panel$tipo_estimacion_edad == "Potencial_inactivo",   na.rm = TRUE)

cat(sprintf("   S5: desocupados PEA=%s | inactivos edad=%s\n",
            fmt_n(n_desoc_pea), fmt_n(n_inact_edad)))

# 🪫 9. S6 -- MATRIZ DE CORRELACION 6x6 --------------------------------------
cat("\n-- 9. S6 Correlacion -------------------------------------------------\n")

# 6 series: {Youden, Cal} x {LPM, GLM, SLS} sobre ocupados
mat_series <- series_ocup %>%
  select(periodo_id,
         LPM_you = you_lpm, GLM_you = you_glm, SLS_you = you_sls,
         LPM_cal = cal_lpm, GLM_cal = cal_glm, SLS_cal = cal_sls)

cor_mat <- round(cor(mat_series %>% select(-periodo_id), use = "complete.obs"), 4)
rownames(cor_mat) <- c("LPM (Youden)","GLM (Youden)","SLS (Youden)",
                        "LPM (Cal.)","GLM (Cal.)","SLS (Cal.)")
colnames(cor_mat) <- rownames(cor_mat)

cat("   S6 [OK]\n")

# Liberar panel — ya no se necesita
rm(panel); gc()
cat("   Panel liberado de memoria\n")

# 🪫 10. ESCALARES PARA NOTAS Y RMD ------------------------------------------
cat("\n-- 10. Escalares para Rmd -------------------------------------------\n")

n_panel      <- safe_s(function() c08_lpm$n_panel_total)
n_union_lpm  <- safe_s(function() c08_lpm$n_union)
n_union_glm  <- safe_s(function() c08_glm$n_union)
n_union_sls  <- safe_s(function() c08_sls$n_union)

umb_you_lpm  <- safe_s(function() c08_lpm$umbral_youden)
umb_cal_lpm  <- safe_s(function() c08_lpm$umbral_calibracion)
umb_you_glm  <- safe_s(function() c08_glm$umbral_youden)
umb_cal_glm  <- safe_s(function() c08_glm$umbral_calibracion)
umb_you_sls  <- safe_s(function() c08_sls$umbral_youden)
umb_cal_sls  <- safe_s(function() c08_sls$umbral_calibracion)
# D-100 (DD-4): τ de todos los ocupados, el de la columna _ocup con que se arman las series
e08j_umb_ocup_lpm <- c08_lpm$umbral_calibracion_regla_B
e08j_umb_ocup_glm <- c08_glm$umbral_calibracion_regla_B
e08j_umb_ocup_sls <- c08_sls$umbral_calibracion_regla_B
# Trimestres sobre los que se calcula el Delta max de las métricas de calibración (del contrato)
e08j_n_trims_delta_cal <- nrow(c08_glm$metricas_calibracion$comp_por_trimestre)
hard_stop(length(e08j_n_trims_delta_cal) == 1 && e08j_n_trims_delta_cal > 0,
          "e08j: metricas_calibracion$comp_por_trimestre del contrato de e08b vacío o ausente")

auc_lpm      <- safe_s(function() c08_lpm$auc_global_train)
auc_glm      <- safe_s(function() c08_glm$auc_global_train)
auc_sls      <- safe_s(function() c08_sls$auc_global_train)
hl_pval_glm  <- safe_s(function() c07b_glm$hl_pval)   # H-L p-valor GLM (desde c07b)

cat("   [OK] Escalares listos\n")

# 🪫 11. NOTAS TXT -----------------------------------------------------------
cat("\n-- 11. Notas TXT -----------------------------------------------------\n")

notas <- c(
  "e08j_comp_retropredictivo -- Backcasting comparativo LPM / GLM / SLS",
  paste0("Generado: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "",
  paste0("Regla del nivel: ", REGLA_NIVEL, ". Series con el umbral de todos los ocupados (columna _ocup): LPM=",
         fmt_num(e08j_umb_ocup_lpm, 4), " | GLM=", fmt_num(e08j_umb_ocup_glm, 4), " | SLS=", fmt_num(e08j_umb_ocup_sls, 4),
         ". Umbral de calibracion vigente (", e08j_poblacion_tau, "): LPM=", fmt_num(umb_cal_lpm, 4),
         " | GLM=", fmt_num(umb_cal_glm, 4), " | SLS=", fmt_num(umb_cal_sls, 4)),
  "",
  "-- BENCHMARK (S0; metricas 'cal' sobre la poblacion del umbral vigente) --",
  paste0("AUC train:  LPM=", sprintf("%.4f", auc_lpm),
         " | GLM=", sprintf("%.4f", auc_glm),
         " | SLS=", sprintf("%.4f", auc_sls)),
  paste0("F1 cal:     LPM=", fmt_num(safe_s(function() c08_lpm$metricas_calibracion$f1), 4),
         " | GLM=", fmt_num(safe_s(function() c08_glm$metricas_calibracion$f1), 4),
         " | SLS=", fmt_num(safe_s(function() c08_sls$metricas_calibracion$f1), 4)),
  paste0("MCC cal:    LPM=", fmt_num(safe_s(function() c08_lpm$metricas_calibracion$mcc), 4),
         " | GLM=", fmt_num(safe_s(function() c08_glm$metricas_calibracion$mcc), 4),
         " | SLS=", fmt_num(safe_s(function() c08_sls$metricas_calibracion$mcc), 4)),
  paste0("Delta max (cal):  LPM=",
         sprintf("%.2f", safe_s(function() c08_lpm$metricas_calibracion$delta_max_pp)),
         " | GLM=",
         sprintf("%.2f", safe_s(function() c08_glm$metricas_calibracion$delta_max_pp)),
         " | SLS=",
         sprintf("%.2f", safe_s(function() c08_sls$metricas_calibracion$delta_max_pp))),
  "",
  "-- VALIDACION DIRECTA S1 (delta promedio ocupados) --",
  paste0("LPM: ", round(mean(abs(comp_s1$delta_lpm)), 2), " pp"),
  paste0("GLM: ", round(mean(abs(comp_s1$delta_glm)), 2), " pp"),
  paste0("SLS: ", round(mean(abs(comp_s1$delta_sls)), 2), " pp"),
  "",
  "-- COHERENCIA HISTORICA S2 (asalariados, serie total) --",
  paste0("Corr LPM=", met_lpm_t$corr, " | MAE=", met_lpm_t$mae, " pp | RMSE=", met_lpm_t$rmse, " pp"),
  paste0("Corr GLM=", met_glm_t$corr, " | MAE=", met_glm_t$mae, " pp | RMSE=", met_glm_t$rmse, " pp"),
  paste0("Corr SLS=", met_sls_t$corr, " | MAE=", met_sls_t$mae, " pp | RMSE=", met_sls_t$rmse, " pp"),
  "",
  "-- PRED FUERA [0,1] S4 (backcasting union PEA) --",
  paste0("LPM: ", fmt_pct(safe_s(function() c08_lpm$pct_pred_fuera_01_union), 2)),
  "GLM: 0.00% (invariante binomial)",
  paste0("SLS: ", fmt_pct(safe_s(function() c08_sls$pct_pred_fuera_01_union), 2)),
  "",
  "-- CORRELACION SERIES (ocupados, Cal.) --",
  paste0("LPM vs GLM: ", cor_mat["LPM (Cal.)", "GLM (Cal.)"]),
  paste0("LPM vs SLS: ", cor_mat["LPM (Cal.)", "SLS (Cal.)"]),
  paste0("GLM vs SLS: ", cor_mat["GLM (Cal.)", "SLS (Cal.)"]),
  "",
  "-- RANGO ENTRE MODELOS (tasa trimestral, trimestres historicos, pp) --",
  vapply(e08j_rango, function(r) sprintf("%s: max %.2f | media %.2f | media %s %.2f (%d trimestres)",
                                         r$universo, r$max_pp, r$media_pp, r$ultimo_anio_hist,
                                         r$media_ultimo_anio_hist_pp, r$n_trims_historicos), character(1))
)

writeLines(notas, PATH_09B_NOTAS)
cat(sprintf("   [OK] Notas: %s\n", PATH_09B_NOTAS))

# 🪫 11b. CONTRATO -- escalares para 10_paper_html.R -------------------------
cat("\n-- 11b. Contrato 09b -------------------------------------------------\n")

contrato_09b <- list(
  script              = "e08j_comp_retropredictivo.R",
  fecha               = Sys.time(),
  sufijo_lpm          = SUFIJO_MODELO_LPM,
  sufijo_glm          = SUFIJO_MODELO_GLM,
  sufijo_sls          = SUFIJO_MODELO_SLS,
  # Coherencia histórica S2 sin pandemia (referencia principal del paper)
  corr_hist_lpm       = met_lpm_sp$corr,
  corr_hist_glm       = met_glm_sp$corr,
  corr_hist_sls       = met_sls_sp$corr,
  mae_hist_lpm        = met_lpm_sp$mae,
  mae_hist_glm        = met_glm_sp$mae,
  mae_hist_sls        = met_sls_sp$mae,
  rmse_hist_lpm       = met_lpm_sp$rmse,
  rmse_hist_glm       = met_glm_sp$rmse,
  rmse_hist_sls       = met_sls_sp$rmse,
  # Coherencia histórica S2 serie total (con pandemia)
  corr_hist_total_lpm = met_lpm_t$corr,
  corr_hist_total_glm = met_glm_t$corr,
  corr_hist_total_sls = met_sls_t$corr,
  # Validación directa S1 — delta promedio (pp) en 3 trims de validación
  delta_s1_lpm        = round(mean(abs(comp_s1$delta_lpm)), 4),
  delta_s1_glm        = round(mean(abs(comp_s1$delta_glm)), 4),
  delta_s1_sls        = round(mean(abs(comp_s1$delta_sls)), 4),
  # N trimestres usados en S2
  n_trim_s2           = n_trim_s2,
  n_trim_pandemia     = n_trim_pandemia,
  # D-078: coherencia histórica S2 en pp y sin redondear (para el paper). Sin pandemia: MAE y RMSE;
  # serie total (con pandemia): MAE, RMSE y desvío máximo absoluto
  mae_hist_pp_lpm        = met_pp_lpm_sp$mae,
  mae_hist_pp_glm        = met_pp_glm_sp$mae,
  mae_hist_pp_sls        = met_pp_sls_sp$mae,
  rmse_hist_pp_lpm       = met_pp_lpm_sp$rmse,
  rmse_hist_pp_glm       = met_pp_glm_sp$rmse,
  rmse_hist_pp_sls       = met_pp_sls_sp$rmse,
  mae_hist_total_pp_lpm  = met_pp_lpm_t$mae,
  mae_hist_total_pp_glm  = met_pp_glm_t$mae,
  mae_hist_total_pp_sls  = met_pp_sls_t$mae,
  rmse_hist_total_pp_lpm = met_pp_lpm_t$rmse,
  rmse_hist_total_pp_glm = met_pp_glm_t$rmse,
  rmse_hist_total_pp_sls = met_pp_sls_t$rmse,
  max_dev_total_pp_lpm   = met_pp_lpm_t$max,
  max_dev_total_pp_glm   = met_pp_glm_t$max,
  max_dev_total_pp_sls   = met_pp_sls_t$max,
  # ── D-100 (regla del nivel, D-093): campos nuevos; los de arriba conservan nombre y sentido ──
  # τ con que se clasifican las series de este contrato (columna _ocup, DD-3): el de todos los
  # ocupados de cada familia, con las dos reglas
  regla_nivel             = REGLA_NIVEL,
  poblacion_umbral_series = "ocupados",
  umbral_series_lpm       = e08j_umb_ocup_lpm,
  umbral_series_glm       = e08j_umb_ocup_glm,
  umbral_series_sls       = e08j_umb_ocup_sls,
  # DD-19 (lista de Paper 12 del 27/11, F48): rango entre los tres modelos de la tasa trimestral por
  # universo (ocupados, pea, edad), en pp sin redondear: máximo, media y media del último año
  # histórico completo sobre los trimestres anteriores a min(TRIMESTRES_OBSERVADOS), y la tabla por
  # trimestre (todos los trimestres, con la marca `historico`)
  rango_modelos           = e08j_rango
)

saveRDS(contrato_09b, PATH_09B_COMP_CONTRATO)
cat(sprintf("   [OK] Contrato: %s\n", basename(PATH_09B_COMP_CONTRATO)))

# 🪫 12. CONSTRUIR RMD  [L56] ------------------------------------------------
cat("\n-- 12. Construyendo Rmd ----------------------------------------------\n")

rds_env  <- tempfile(fileext = ".rds")
save(
  tab_s0, s0_auc, s0_clf, s0_del, s0_fue,
  comp_s1, tasa_obs_ref, tab_s1d,
  serie_s2, serie_s2_sp, tab_s2_met,
  n_trim_s2, n_trim_pandemia,
  series_ocup, series_pea, series_edad,
  series_ocup_long, series_pea_long, series_edad_long,
  tab_s3_resumen, trims_todos, trim_idx_obs_start,
  tab_s4, prob_sample, n_fuera_s4,
  tab_s5, n_desoc_pea, n_inact_edad,
  cor_mat,
  n_panel, n_union_lpm, n_union_glm, n_union_sls,
  umb_you_lpm, umb_cal_lpm, umb_you_glm, umb_cal_glm, umb_you_sls, umb_cal_sls,
  auc_lpm, auc_glm, auc_sls,
  TRIM_OBS, TRIM_PANDEMIA, e08j_rango_panel, e08j_rango_ventana,
  DIR_FIGURAS_09B,
  SUFIJO_MODELO_LPM, SUFIJO_MODELO_GLM, SUFIJO_MODELO_SLS,
  # D-100: regla del nivel, τ de las series (todos los ocupados) y trimestres del Delta max
  REGLA_NIVEL, e08j_poblacion_tau, e08j_umb_ocup_lpm, e08j_umb_ocup_glm, e08j_umb_ocup_sls,
  e08j_n_trims_delta_cal, e08j_rango,
  file = rds_env
)

rds_path <- gsub("\\\\", "/", rds_env)
rmd_temp <- tempfile(fileext = ".Rmd")
con <- file(rmd_temp, open = "wt", encoding = "UTF-8")

# ---- YAML ----
cat('---
title: "Comparativo Backcasting: ', SUFIJO_MODELO_LPM, ' vs ', SUFIJO_MODELO_GLM, ' vs ', SUFIJO_MODELO_SLS, paste0('"
subtitle: "Proyecto EPH Argentina -- Formalidad Laboral ', e08j_rango_panel, ' | Capa 6 | Backcasting sin imputacion"
date: "Generado: `r format(Sys.time(), \'%d/%m/%Y %H:%M\')`"
output:
  html_document:
    theme: flatly
    toc: true
    toc_float:
      collapsed: false
    toc_depth: 3
    number_sections: true
    code_folding: hide
    df_print: kable
---

'), file = con)

# ---- SETUP ----
# [FIX] Partido en dos cat() para evitar conflicto de % en sprintf:
# la primera parte usa sprintf solo para interpolar rds_path (%s),
# la segunda usa cat() plano para el codigo con %% / %d / %f.
cat(sprintf('```{r setup, include=FALSE}
knitr::opts_chunk$set(echo=FALSE, warning=FALSE, message=FALSE,
                      fig.width=11, fig.height=5.5, dpi=150)
suppressPackageStartupMessages({
  library(tidyverse); library(knitr); library(kableExtra)
  library(ggplot2); library(patchwork); library(scales)
})
load("%s")
source(here::here("lib", "funciones_comunes.R"))
', rds_path), file = con)
cat('fmt_n   <- function(x) format(as.integer(x), big.mark=",")
fmt_pct <- function(x, d=2) sprintf(paste0("%%.%df%%%%"), d, as.numeric(x))
n_trims <- length(trims_todos)
idx_obs <- trim_idx_obs_start
```

', file = con)

# ---- RESUMEN EJECUTIVO ----
cat('# Resumen Ejecutivo {.unnumbered}

```{r resumen_ej}
kpi <- tibble(
  Indicador = c(
    "Panel total (obs)",
    "N elegible union PEA: LPM / GLM / SLS",
    "Umbrales Youden: LPM / GLM / SLS",
    paste0("Umbrales calibracion (regla ", REGLA_NIVEL, ", ", e08j_poblacion_tau, "): LPM / GLM / SLS"),
    "Umbrales todos los ocupados (series de este reporte): LPM / GLM / SLS",
    "AUC-ROC (train, ocupados): LPM / GLM / SLS",
    "F1 (umbral todos los ocupados): LPM / GLM / SLS",
    "MCC (umbral todos los ocupados): LPM / GLM / SLS",
    "Delta max tasa (umbral todos los ocupados, pp): LPM / GLM / SLS",
    "% pred. fuera [0,1] backcasting: LPM / GLM / SLS",
    "Correlacion series cal. (ocupados): LPM-GLM / LPM-SLS / GLM-SLS",
    "Ranking global"
  ),
  Valor = c(
    fmt_n(n_panel),
    paste0(fmt_n(n_union_lpm)," / ",fmt_n(n_union_glm)," / ",fmt_n(n_union_sls)),
    paste0(umb_you_lpm," / ",umb_you_glm," / ",umb_you_sls),
    paste0(umb_cal_lpm," / ",umb_cal_glm," / ",umb_cal_sls),
    paste0(e08j_umb_ocup_lpm," / ",e08j_umb_ocup_glm," / ",e08j_umb_ocup_sls),
    paste0(round(auc_lpm,4)," / ",round(auc_glm,4)," / ",round(auc_sls,4)),
    paste(tab_s0$LPM[tab_s0$Metrica=="F1 (umbral todos los ocupados)"],
          tab_s0$GLM[tab_s0$Metrica=="F1 (umbral todos los ocupados)"],
          tab_s0$SLS[tab_s0$Metrica=="F1 (umbral todos los ocupados)"], sep=" / "),
    paste(tab_s0$LPM[tab_s0$Metrica=="MCC (umbral todos los ocupados)"],
          tab_s0$GLM[tab_s0$Metrica=="MCC (umbral todos los ocupados)"],
          tab_s0$SLS[tab_s0$Metrica=="MCC (umbral todos los ocupados)"], sep=" / "),
    paste(tab_s0$LPM[tab_s0$Metrica=="Delta max tasa -- umbral todos los ocupados (pp)"],
          tab_s0$GLM[tab_s0$Metrica=="Delta max tasa -- umbral todos los ocupados (pp)"],
          tab_s0$SLS[tab_s0$Metrica=="Delta max tasa -- umbral todos los ocupados (pp)"], sep=" / "),
    paste(tab_s0$LPM[tab_s0$Metrica=="% pred. fuera [0,1] -- union PEA"],
          tab_s0$GLM[tab_s0$Metrica=="% pred. fuera [0,1] -- union PEA"],
          tab_s0$SLS[tab_s0$Metrica=="% pred. fuera [0,1] -- union PEA"], sep=" / "),
    paste0(cor_mat["LPM (Cal.)","GLM (Cal.)"]," / ",
           cor_mat["LPM (Cal.)","SLS (Cal.)"]," / ",
           cor_mat["GLM (Cal.)","SLS (Cal.)"]),
    "GLM > LPM >= SLS (AUC, calibracion, acotamiento [0,1])"
  )
)
kable(kpi, format="html", align=c("l","l"),
      caption=paste0("Indicadores clave -- Comparativo backcasting ", SUFIJO_MODELO_LPM, " / ", SUFIJO_MODELO_GLM, " / ", SUFIJO_MODELO_SLS)) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, position="center") %>%
  row_spec(c(6,7,8,12), bold=TRUE, background="#d4edda") %>%
  row_spec(10, background="#fff3cd") %>%
  column_spec(1, width="32em")
```

---

', file = con)

# ---- S0 BENCHMARK ----
cat('# Benchmark de metricas {#s0}

```{r s0_tabla}
tab_s0 %>%
  kbl(format="html", align=c("l","c","c","c"),
      caption=paste0("S0: Benchmark de metricas -- ", SUFIJO_MODELO_LPM, " / ", SUFIJO_MODELO_GLM, " / ", SUFIJO_MODELO_SLS, " (backcasting sin imputacion)")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  row_spec(s0_auc, bold=TRUE, background="#d4edda") %>%
  row_spec(s0_clf, background="#d4edda") %>%
  row_spec(s0_del, background="#fff3cd") %>%
  row_spec(s0_fue, background="#ffe8d6") %>%
  column_spec(1, bold=TRUE, width="28em") %>%
  column_spec(3, background="#e3f2fd")
```

<small>
Cal. = umbral calibracion de la regla `r REGLA_NIVEL`, calibrado sobre `r e08j_poblacion_tau` (LPM: `r round(umb_cal_lpm, 3)` | GLM: `r round(umb_cal_glm, 3)` | SLS: `r round(umb_cal_sls, 3)`); sus metricas se calculan sobre esa poblacion.
Las series de este reporte clasifican a todos los ocupados con el umbral de todos los ocupados
(LPM: `r round(e08j_umb_ocup_lpm, 3)` | GLM: `r round(e08j_umb_ocup_glm, 3)` | SLS: `r round(e08j_umb_ocup_sls, 3)`), con sus metricas en las filas «todos los ocupados».
GLM: 0% predicciones fuera de [0,1] por construccion binomial.
Delta max tasa = diferencia maxima entre tasa estimada y tasa observada en los `r e08j_n_trims_delta_cal` trimestres de validacion.
</small>

---

', file = con)

# ---- S1 VALIDACION DIRECTA ----
cat('# Validacion directa -- `r length(TRIM_OBS)` trimestres de la ventana {#s1}

> **Universo:** ocupados con formalidad registrada EPH (`r e08j_rango_ventana`).
> Los tres modelos estiman sobre el mismo universo (Observados + Backcasting).
> Se compara la tasa calibrada de cada modelo (umbral de todos los ocupados) contra la tasa observada EPH.
> Las metricas «Cal.» de la tabla de clasificacion son las del umbral de todos los ocupados, el de la serie que se valida.

## Tabla de deltas por modelo

```{r s1_tabla}
comp_s1 %>%
  mutate(
    tasa_obs  = paste0(round(tasa_obs   *100,2),"%"),
    tasa_lpm  = paste0(round(cal_lpm    *100,2),"%"),
    tasa_glm  = paste0(round(cal_glm    *100,2),"%"),
    tasa_sls  = paste0(round(cal_sls    *100,2),"%"),
    d_lpm     = paste0(ifelse(delta_lpm>=0,"+",""), delta_lpm," pp"),
    d_glm     = paste0(ifelse(delta_glm>=0,"+",""), delta_glm," pp"),
    d_sls     = paste0(ifelse(delta_sls>=0,"+",""), delta_sls," pp")
  ) %>%
  select(Trimestre=periodo_id, N_Ocup=n_ocup,
         `Obs. (EPH)`=tasa_obs,
         `LPM (Cal.)`=tasa_lpm, `Delta LPM`=d_lpm,
         `GLM (Cal.)`=tasa_glm, `Delta GLM`=d_glm,
         `SLS (Cal.)`=tasa_sls, `Delta SLS`=d_sls) %>%
  mutate(N_Ocup = format(N_Ocup, big.mark=",")) %>%
  kbl(format="html", align=c("l","r","r","r","r","r","r","r","r"),
      caption="S1: Tasa observada vs. estimaciones calibradas -- ocupados") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(5, background="#eff5fb") %>%
  column_spec(7, background="#e3f2fd", bold=TRUE) %>%
  column_spec(9, background="#f3e5f5")
```

## Grafico comparativo

```{r s1_graf, fig.height=5}
# fig. 9.1a de la tesis -- estandar canonico D-019/D-022 (portado del redibujo definitivo R13)
SER_S1 <- c("Observada (EPH)", "LPM", "GLM", "SLS")
s1_long <- bind_rows(
  tasa_obs_ref %>% transmute(periodo_id, tasa = tasa_obs, serie = "Observada (EPH)"),
  comp_s1 %>% transmute(periodo_id, tasa = cal_lpm, serie = "LPM"),
  comp_s1 %>% transmute(periodo_id, tasa = cal_glm, serie = "GLM"),
  comp_s1 %>% transmute(periodo_id, tasa = cal_sls, serie = "SLS")
) %>% mutate(serie = factor(serie, levels = SER_S1))
p_s1 <- ggplot(s1_long, aes(x = periodo_id, y = tasa, color = serie,
                            group = serie, linetype = serie)) +
  geom_line(linewidth = 1.0) + geom_point(size = 2.4) +
  scale_color_manual(values = setNames(c(COL_OBSERVADO, COL_LPM, COL_GLM, COL_SLS), SER_S1),
                     name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "dashed", "solid", "dotted"), SER_S1),
                        name = NULL) +
  scale_y_continuous(labels = pct_coma(1)) +
  labs(x = NULL, y = "Tasa de formalidad") +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  theme(legend.position = "bottom")
guardar_figura(p_s1, DIR_FIGURAS_09B, "validacion_directa", 1,
               width = ANCHO_CANON_MEDIO, height = 3.7)
p_s1
```

## Metricas de clasificacion (sobre observados)

```{r s1d_tabla}
tab_s1d %>%
  kbl(format="html", align=c("l",rep("c",6)),
      caption=paste0("S1: Metricas de clasificacion por modelo y umbral (", e08j_rango_ventana, ")")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(c(3,5,7), bold=TRUE, background="#d4edda") %>%
  row_spec(c(4,5), background="#f0f0f0")
```

---

', file = con)

# ---- S2 COHERENCIA HISTORICA ----
cat('# Coherencia historica -- asalariados {#s2}

> **Metodologia:** Se comparan las series de tasa de formalidad de asalariados
> estimadas por cada modelo (umbral de todos los ocupados) contra la serie de `condicion_formalidad`
> de la metodologia anterior (INDEC). Serie completa `r e08j_rango_panel`.
> Los trimestres pandemia (`r paste0(sub("_T", "T", min(TRIM_PANDEMIA)), "-", sub("_T", "T", max(TRIM_PANDEMIA)))`) se analizan por separado por cambios
> metodologicos en la EPH.

## Tabla de metricas

```{r s2_met}
tab_s2_met %>%
  mutate(across(c(Correlacion, MAE_pp, RMSE_pp, Delta_max_pp),
                ~round(., 4))) %>%
  kbl(format="html",
      col.names=c("Serie","Modelo","N","Corr.","MAE (pp)","RMSE (pp)","Delta max (pp)"),
      caption="S2: Coherencia historica asalariados -- serie completa y sin pandemia") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  row_spec(which(tab_s2_met$Modelo=="GLM"), background="#e3f2fd") %>%
  column_spec(4, bold=TRUE)
```

## Grafico: series de formalidad asalariados

```{r s2_graf, fig.height=5.5}
# fig. 9.1b de la tesis -- estandar canonico D-019/D-022 (portado del redibujo definitivo R13);
# el join vieja/back del redibujo ya existe en el reporte como serie_s2
SER_S2 <- c("Metodología anterior", "LPM", "GLM", "SLS")
s2_long <- serie_s2 %>%
  pivot_longer(cols = c(tasa_formal_viej, tasa_lpm, tasa_glm, tasa_sls),
               names_to = "serie", values_to = "tasa") %>%
  mutate(serie = case_when(
    serie == "tasa_formal_viej" ~ "Metodología anterior",
    serie == "tasa_lpm" ~ "LPM", serie == "tasa_glm" ~ "GLM",
    serie == "tasa_sls" ~ "SLS"),
    serie = factor(serie, levels = SER_S2),
    fecha = periodo_a_fecha(periodo_id))
p_s2 <- ggplot(s2_long, aes(x = fecha, y = tasa, color = serie,
                            linetype = serie, group = serie)) +
  banda_pandemia() +
  banda_observada() +
  geom_line(linewidth = 0.8) + geom_point(size = 1.0) +
  scale_color_manual(values = setNames(c(COL_OBSERVADO, COL_LPM, COL_GLM, COL_SLS), SER_S2),
                     name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "dashed", "solid", "dotted"), SER_S2),
                        name = NULL) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma(1)) +
  labs(x = NULL, y = "Tasa de formalidad") +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  theme(legend.position = "bottom")
guardar_figura(p_s2, DIR_FIGURAS_09B, "coherencia_historica", 2,
               width = ANCHO_CANON_MEDIO, height = 3.7)
p_s2
```

---

', file = con)

# ---- S3 SERIES COMPLETAS ----
cat('# Series completas -- 3 universos x 3 modelos {#s3}

> **Universos:** Ocupados (Obs+Back) | PEA (+ desocupados potenciales) |
> Edad 18-60 (+ inactivos potenciales).
> Umbral de todos los ocupados en cada modelo (columna _ocup: clasifica a todos los ocupados;
> en Edad 18-60, columna _edad, con el mismo umbral e inactivos incluidos).
> Zona sombreada = desde el primer trimestre de la ventana (`r sub("_T", "T", TRIM_OBS[1])`) hasta el final del panel.
> Rango entre modelos en los trimestres historicos (pp, maximo / media):
> ocupados `r round(e08j_rango$ocupados$max_pp, 2)` / `r round(e08j_rango$ocupados$media_pp, 2)`,
> PEA `r round(e08j_rango$pea$max_pp, 2)` / `r round(e08j_rango$pea$media_pp, 2)`,
> edad `r round(e08j_rango$edad$max_pp, 2)` / `r round(e08j_rango$edad$media_pp, 2)`.

## Universo: Ocupados

```{r s3_ocup, fig.height=5.5}
# fig. 8.1 de la tesis (series retropoladas por universo) -- estandar canonico
# D-019/D-022 (portado del redibujo definitivo R10); helper compartido por los
# tres universos, sobre las series anchas ya calculadas en el reporte
.f_obs_ini <- periodo_a_fecha(TRIM_OBS[1])
.plot_universo_canon <- function(serie) {
  df <- serie %>%
    pivot_longer(c(cal_lpm, cal_glm, cal_sls), names_to = "modelo", values_to = "tasa") %>%
    mutate(modelo = case_when(
      modelo == "cal_lpm" ~ "LPM", modelo == "cal_glm" ~ "GLM",
      modelo == "cal_sls" ~ "SLS", TRUE ~ modelo),
      fecha = periodo_a_fecha(periodo_id))
  ggplot(df, aes(x = fecha, y = tasa, color = modelo,
                 linetype = modelo, shape = modelo)) +
    annotate("rect", xmin = .f_obs_ini - 0.125, xmax = max(df$fecha) + 0.125,
             ymin = -Inf, ymax = Inf, fill = COL_BANDA_CELESTE, alpha = 0.12) +
    geom_line(linewidth = 0.9) + geom_point(size = 1.3) +
    scale_color_modelos(name = NULL) +
    scale_linetype_modelos(name = NULL) +
    scale_shape_modelos(name = NULL) +
    scale_y_continuous(labels = pct_coma(1)) +
    scale_x_continuous(breaks = 2016:2025) +
    theme_paper(base_size = BASE_SIZE_CANON) +
    theme(legend.position = "bottom") +
    labs(x = NULL, y = "Tasa de formalidad")
}
p_s3_ocup <- .plot_universo_canon(series_ocup)
guardar_figura(p_s3_ocup, DIR_FIGURAS_09B, "series_ocup", 3,
               width = ANCHO_CANON, height = 2.7)
p_s3_ocup
```

## Universo: PEA

```{r s3_pea, fig.height=5.5}
# fig. 8.1 de la tesis -- estandar canonico D-019/D-022 (helper de s3_ocup)
p_s3_pea <- .plot_universo_canon(series_pea)
guardar_figura(p_s3_pea, DIR_FIGURAS_09B, "series_pea", 4,
               width = ANCHO_CANON, height = 2.7)
p_s3_pea
```

## Universo: Edad 18-60

```{r s3_edad, fig.height=5.5}
# fig. 8.1 de la tesis -- estandar canonico D-019/D-022 (helper de s3_ocup)
p_s3_edad <- .plot_universo_canon(series_edad)
guardar_figura(p_s3_edad, DIR_FIGURAS_09B, "series_edad", 5,
               width = ANCHO_CANON, height = 2.7)
p_s3_edad
```

## Tabla resumen (trims extremos + observados)

```{r s3_tabla}
tab_s3_resumen %>%
  select(-es_obs) %>%
  kbl(format="html", align=c("l","l","c","c","c"),
      caption="S3: Tasas de formalidad (Cal.) -- trims seleccionados por universo") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  row_spec(which(tab_s3_resumen$es_obs), bold=TRUE, background="#fff3cd") %>%
  column_spec(4, background="#e3f2fd")
```

---

', file = con)

# ---- S4 PRED FUERA [0,1] ----
cat('# Predicciones fuera de [0,1] {#s4}

> **LPM y SLS** son modelos lineales: pueden producir probabilidades predichas
> fuera del rango [0,1], especialmente para observaciones en los extremos del
> espacio de covariables. **GLM** garantiza predicciones en (0,1) por construccion
> (funcion logistica). Las predicciones se clipean a [0,1] antes de clasificar.

## Tabla resumen por contexto

```{r s4_tabla}
tab_s4 %>%
  kbl(format="html", align=c("l","c","c","c"),
      caption="S4: Predicciones fuera de [0,1] por contexto y modelo") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(1, bold=TRUE, width="24em") %>%
  column_spec(3, background="#e3f2fd", bold=TRUE) %>%
  row_spec(3, background="#fff3cd")
```

## Distribucion de probabilidades predichas

```{r s4_dens, fig.height=6}
# fig. 7.4 de la tesis -- estandar canonico D-019/D-022 (portado del redibujo
# definitivo R13); clipeo a [-0.2, 1.2] para visualizar la cola fuera de rango
prob_plot <- prob_sample %>%
  mutate(prob_clip = pmax(-0.2, pmin(1.2, prob)),
         modelo = factor(modelo, levels = c("LPM", "GLM", "SLS")))
p_dens <- ggplot(prob_plot, aes(x = prob_clip, fill = modelo, color = modelo)) +
  geom_density(alpha = 0.25, linewidth = 0.7) +
  geom_vline(xintercept = c(0, 1), color = COL_OBSERVADO,
             linetype = "dashed", linewidth = 0.7) +
  scale_fill_modelos(guide = "none") +
  scale_color_modelos(guide = "none") +
  scale_x_continuous(limits = c(-0.2, 1.2), breaks = seq(-0.2, 1.2, by = 0.2),
                     labels = lbl_coma(1)) +
  facet_wrap(~modelo, ncol = 3) +
  labs(x = "Probabilidad predicha", y = "Densidad") +
  theme_paper(base_size = 12) +
  theme(strip.text = element_text(face = "bold"))
p_box <- ggplot(prob_plot %>% filter(prob >= -0.1 & prob <= 1.1),
                aes(x = modelo, y = prob, fill = modelo)) +
  geom_boxplot(alpha = 0.6, outlier.size = 0.5, outlier.alpha = 0.3) +
  geom_hline(yintercept = c(0, 1), color = COL_OBSERVADO, linetype = "dashed") +
  scale_fill_modelos(guide = "none") +
  scale_y_continuous(labels = lbl_coma(1)) +
  labs(x = NULL, y = "Probabilidad") +
  theme_paper(base_size = 12)
p_s4 <- (p_dens / p_box) + plot_layout(heights = c(2, 1))
guardar_figura(p_s4, DIR_FIGURAS_09B, "pred_fuera_01", 6,
               width = ANCHO_CANON, height = 5.2)
p_s4
```

```{r s4_pct_fuera}
n_fuera_s4 %>%
  kbl(format="html",
      col.names=c("Modelo","N en muestra","N fuera [0,1]","% fuera [0,1]"),
      caption="S4: Frecuencia de predicciones fuera de [0,1] en muestra ocupados") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  row_spec(which(n_fuera_s4$modelo=="GLM"), background="#e3f2fd", bold=TRUE)
```

---

', file = con)

# ---- S5 FORMALIDAD POTENCIAL ----
cat('# Formalidad potencial -- desocupados e inactivos {#s5}

> Tasas de formalidad **potencial** estimadas para quienes no tienen empleo actual.
> Se usan variables del ultimo empleo (coalesce <= 3 anos) para desocupados;
> variables imputadas con moda del training para inactivos.
> Interpretar con cautela: no es formalidad realizada sino potencial de absorcion formal.

```{r s5_tabla}
tab_s5 %>%
  kbl(format="html", align=c("l","c","c","c","c"),
      caption="S5: Formalidad potencial por grupo, umbral y modelo") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(1, bold=TRUE) %>%
  column_spec(4, background="#e3f2fd", bold=TRUE) %>%
  row_spec(c(1,3), background="#f0f0f0")
```

<small>
N desocupados PEA: `r fmt_n(n_desoc_pea)` obs. N inactivos Edad 18-60: `r fmt_n(n_inact_edad)` obs.
Los tres modelos aplican la misma logica de imputacion de variables laborales;
las diferencias en tasas reflejan diferencias en los coeficientes/parametros de cada modelo.
</small>

---

', file = con)

# ---- S6 CORRELACION ----
cat('# Matriz de correlacion entre series {#s6}

> Correlacion de Pearson entre las 6 series temporales de tasa de formalidad
> sobre el universo de **ocupados** (Observados + Backcasting).
> Series: Youden y Calibracion para cada uno de los tres modelos.

```{r s6_cor}
cor_df <- as.data.frame(cor_mat) %>%
  rownames_to_column("Serie")

cor_df %>%
  kbl(format="html", digits=4,
      caption=paste0("S6: Correlacion entre series de formalidad (ocupados, ", e08j_rango_panel, ")")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(1, bold=TRUE) %>%
  column_spec(which(colnames(cor_df)=="GLM (Cal.)"), background="#e3f2fd") %>%
  row_spec(which(cor_df$Serie=="GLM (Cal.)"), background="#e3f2fd")
```

---

', file = con)

# ---- S7 RECOMENDACION ----
cat('# Recomendacion para el paper {#s7}

## Ranking de modelos

```{r s7_ranking}
tibble(
  Criterio         = c("AUC-ROC (train, ocupados)",
                       "F1 (umbral todos los ocupados)",
                       "MCC (umbral todos los ocupados)",
                       "Delta max tasa -- umbral todos los ocupados (pp)",
                       "% pred. fuera [0,1] -- backcasting",
                       "Calibracion nativa (H-L test 07b)",
                       "Coherencia historica asalariados (corr)",
                       "Convergencia de series (corr par minimo)"),
  LPM = c(
    as.character(round(auc_lpm, 4)),
    tab_s0$LPM[tab_s0$Metrica=="F1 (umbral todos los ocupados)"],
    tab_s0$LPM[tab_s0$Metrica=="MCC (umbral todos los ocupados)"],
    tab_s0$LPM[tab_s0$Metrica=="Delta max tasa -- umbral todos los ocupados (pp)"],
    tab_s0$LPM[tab_s0$Metrica=="% pred. fuera [0,1] -- union PEA"],
    "No disponible",
    as.character(met_lpm_t$corr),
    as.character(min(cor_mat["LPM (Cal.)",c("GLM (Cal.)","SLS (Cal.)")]))
  ),
  GLM = c(
    as.character(round(auc_glm, 4)),
    tab_s0$GLM[tab_s0$Metrica=="F1 (umbral todos los ocupados)"],
    tab_s0$GLM[tab_s0$Metrica=="MCC (umbral todos los ocupados)"],
    tab_s0$GLM[tab_s0$Metrica=="Delta max tasa -- umbral todos los ocupados (pp)"],
    "0.00% (binomial)",
    sprintf("p=%.4f (excelente)", hl_pval_glm),
    as.character(met_glm_t$corr),
    as.character(min(cor_mat["GLM (Cal.)",c("LPM (Cal.)","SLS (Cal.)")]))
  ),
  SLS = c(
    as.character(round(auc_sls, 4)),
    tab_s0$SLS[tab_s0$Metrica=="F1 (umbral todos los ocupados)"],
    tab_s0$SLS[tab_s0$Metrica=="MCC (umbral todos los ocupados)"],
    tab_s0$SLS[tab_s0$Metrica=="Delta max tasa -- umbral todos los ocupados (pp)"],
    tab_s0$SLS[tab_s0$Metrica=="% pred. fuera [0,1] -- union PEA"],
    "No disponible",
    as.character(met_sls_t$corr),
    as.character(min(cor_mat["SLS (Cal.)",c("LPM (Cal.)","GLM (Cal.)")]))
  ),
  Ganador = c("GLM","GLM","GLM","LPM","GLM","GLM","LPM~GLM","GLM~LPM")
) %>%
  kbl(format="html", align=c("l","c","c","c","c"),
      caption="S7: Criterios de seleccion de modelo para el paper") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=TRUE, font_size=11) %>%
  column_spec(3, background="#e3f2fd", bold=TRUE) %>%
  column_spec(5, bold=TRUE) %>%
  row_spec(c(1,2,3,5,6), background="#d4edda")
```

## Conclusion

**GLM es el modelo recomendado** como serie principal del paper:
AUC = `r round(auc_glm, 4)`, calibracion nativa (H-L p=`r sprintf("%.4f", hl_pval_glm)`), 0% predicciones fuera
de [0,1] y coherencia historica comparable con LPM.
Las series LPM y SLS operan como **robustness checks**: confirman la tendencia
principal con diferencias menores de `r round(abs(met_glm_t$corr - met_lpm_t$corr), 4)` pp en correlacion historica.

**Siguiente paso:** e08k -- Comparativo variable hibrida (con imputacion ground truth).
', file = con)

close(con)
cat("   [OK] Rmd escrito:", rmd_temp, "\n\n")

# 🪫 13. RENDER HTML ---------------------------------------------------------
cat("-- 13. Renderizando HTML ---------------------------------------------\n")

tic("render")
rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_09B_HTML,
  quiet       = TRUE,
  envir       = new.env()
)
toc()
unlink(rmd_temp)
unlink(rds_env)

cat(sprintf("   [OK] HTML: %s (%.1f KB)\n",
            PATH_09B_HTML, file.size(PATH_09B_HTML) / 1024))

# 📑 14. CHECKLIST -----------------------------------------------------------
cat("\n-- 14. Checklist -----------------------------------------------------\n")
cat("   HTML    :", basename(PATH_09B_HTML),
    if (file.exists(PATH_09B_HTML))           "[OK]" else "[FALTA]", "\n")
cat("   Notas   :", basename(PATH_09B_NOTAS),
    if (file.exists(PATH_09B_NOTAS))          "[OK]" else "[FALTA]", "\n")
cat("   Contrato:", basename(PATH_09B_COMP_CONTRATO),
    if (file.exists(PATH_09B_COMP_CONTRATO))  "[OK]" else "[FALTA]", "\n")

cat("\n===================================================================\n")
cat("SCRIPT 09b COMPLETADO\n")
cat("  HTML    :", basename(PATH_09B_HTML),       "\n")
cat("  TXT     :", basename(PATH_09B_NOTAS),      "\n")
cat("  Contrato:", basename(PATH_09B_COMP_CONTRATO), "\n")
cat("===================================================================\n")

toc()
