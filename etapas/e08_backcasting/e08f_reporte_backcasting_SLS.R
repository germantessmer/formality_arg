# 🌟 e08f_reporte_backcasting_SLS.R 🌟 ####
# OBJETIVO:
#    Reporte HTML del backcasting SLS — estructura de embudo de comparabilidad.
#    Cada seccion expande el universo (de mayor a menor certeza):
#
#    S1 — Validacion directa (4 trimestres observados)
#         1a: tasa obs vs serie ocupados (Obs+Back)     — universo mas comparable
#         1b: tasa obs vs serie PEA (Obs+Back+Desoc)    — universo ampliado
#         1c: descomposicion del delta (contribucion desocupados)
#         1d: metricas de clasificacion por umbral
#    S2 — Coherencia historica vs. metodologia anterior (asalariados 2016-2025)
#         con y sin trimestres pandemia
#    S3 — Extension a otras categorias (cta. propia, patron, otros)
#         3a: solo ocupados  |  3b: + desocupados potenciales (ultimo empleo)
#    S4 — Series temporales completas (tres universos)
#    S5 — Formalidad potencial (desocupados e inactivos)
#    S6 — Cobertura del backcasting
#    S7 — Notas metodologicas
#         [LN4] Seccion especial: predicciones fuera de [0,1] — ACTIVA en SLS
#              (a diferencia de GLM, donde esta seccion no aplica)
#
# DIFERENCIAS CLAVE vs 08b LPM:
#    - Colores: COL_SLS / COL_SLS_CLARO (violeta oscuro / violeta claro)
#    - S7: seccion [LN4] ACTIVA — pred fuera [0,1] presente (SLS es lineal)
#    - KPI tabla: "N coeficientes (lm)" en lugar de "Lambda (1se)"
#    - S7 AUC: referencia es c07a$auc_test (LASSO SLS) — sin HC
#
# INPUTS:
#    - rdos/datos/08_panel_formalidad_{SUFIJO_MODELO_SLS}.rds         (e08c)
#    - rdos/contratos/e08c_contrato_backcasting_{SUFIJO_MODELO_SLS}.rds (e08c)
#    - rdos/contratos/e07k_contrato_lasso_{SUFIJO_MODELO_SLS}.rds      (e07k)
#    - rdos/contratos/e07l_contrato_postlasso_{SUFIJO_MODELO_SLS}.rds  (e07l)
#    - rdos/datos/02_panel_con_taxonomia.rds             (e05c)
#
# OUTPUTS:
#    - rdos/reportes/e08f_reporte_backcasting_{SUFIJO_MODELO_SLS}.html
#    - rdos/reportes/e08f_notas_paper_{SUFIJO_MODELO_SLS}.txt
#    - rdos/figuras/e08f_reporte_backcasting_SLS/  (11 PDFs)
#
# D-100 (regla A, PLAN_regla_A.md §3.4 y DD-3): cada serie usa el τ calibrado sobre el
#    universo que clasifica. Las series de todos los ocupados, de la PEA y de las categorías
#    (S1a-S1c, S2, S3, S4) leen la columna gemela _ocup (τ de todos los ocupados,
#    umbral_calibracion_regla_B) con su etiqueta LBL_CAL_OCUP. La columna vigente
#    (umbral_calibracion, LBL_CAL) queda para la validación del bloque no asalariado (S1e).
#    Las clases del panel ya vienen de la predicción del lm de e08c (recortada a [0,1]).
#    Con la regla B las dos columnas y los dos τ coinciden y las figuras de hoy salen iguales.
#
# TIEMPO ESTIMADO: ~3 minutos


# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(knitr)
  library(kableExtra)
  library(ggplot2)
  library(patchwork)
  library(rmarkdown)
  library(tictoc)
})


# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "theme_paper.R"))
source(here::here("lib", "regla_hibrida.R"))   # D-100: bloque_predicho()

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b


# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e08f - Reporte Backcasting SLS")
start_time <- Sys.time()
cat("===================================================================\n")
cat("SCRIPT 08b - REPORTE BACKCASTING SLS (embudo de comparabilidad)\n")
cat("[LN4] Seccion pred fuera [0,1] ACTIVA (estructura SLS)\n")
cat("Inicio:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")


# 🪫 1. CARGA -------------------------------------------------------------------
cat("-- 1. Carga -----------------------------------------------------------\n")

# Usar paths definidos en parametros.R — sin HC de rutas
PATH_08B_HTML <- PATH_08B_HTML_SLS
PATH_TXT_08B  <- file.path(DIR_REPORTES, paste0("e08f_notas_paper_", SUFIJO_MODELO_SLS, ".txt"))

hard_stop(file.exists(PATH_08_PANEL_SLS),    paste0("No existe 08_panel_formalidad_", SUFIJO_MODELO_SLS, ".rds"))
hard_stop(file.exists(PATH_08_CONTRATO_SLS), paste0("No existe e08c_contrato_backcasting_", SUFIJO_MODELO_SLS, ".rds"))
hard_stop(file.exists(PATH_07_CONTRATO_SLS), paste0("No existe e07k_contrato_lasso_", SUFIJO_MODELO_SLS, ".rds"))
hard_stop(file.exists(PATH_07B_CONTRATO_SLS),paste0("No existe e07l_contrato_postlasso_", SUFIJO_MODELO_SLS, ".rds"))
dir.create(DIR_REPORTES,        showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_FIGURAS_08B_SLS, showWarnings = FALSE, recursive = TRUE)

c08  <- readRDS(PATH_08_CONTRATO_SLS)
c07a <- readRDS(PATH_07_CONTRATO_SLS)
c07b <- readRDS(PATH_07B_CONTRATO_SLS)
cat("   [OK] Contrato c08.  Campos:", length(names(c08)),  "\n")
cat("   [OK] Contrato c07a. Campos:", length(names(c07a)), "\n")
cat("   [OK] Contrato c07b. Campos:", length(names(c07b)), "\n")

# Columnas dinámicas basadas en SUFIJO_MODELO_SLS (evitar HC "SLS3T")
SUFIJO <- SUFIJO_MODELO_SLS
COL_CLASE_PEA      <- paste0("formalidad_clase_", SUFIJO, "_pea")
COL_CLASE_CAL_PEA  <- paste0("formalidad_clase_cal_", SUFIJO, "_pea")        # τ de la regla vigente
COL_CLASE_CAL_OCUP_PEA <- paste0("formalidad_clase_cal_ocup_", SUFIJO, "_pea") # D-100: τ de todos los ocupados
COL_CLASE_EDAD     <- paste0("formalidad_clase_", SUFIJO, "_edad")
COL_CLASE_CAL_EDAD <- paste0("formalidad_clase_cal_", SUFIJO, "_edad")
COL_PROB_PEA       <- paste0("prob_formal_", SUFIJO, "_pea")
COL_FLAG_PEA       <- paste0("flag_pred_", SUFIJO, "_pea")

cols_necesarias <- c(
  "id_individuo", "periodo_id", "pondera",
  "tipo_estimacion_pea",  "tipo_estimacion_edad",
  COL_CLASE_PEA,      COL_CLASE_CAL_PEA,
  COL_CLASE_EDAD,     COL_CLASE_CAL_EDAD,
  COL_CLASE_CAL_OCUP_PEA,
  "formalidad_valida",
  COL_PROB_PEA, COL_FLAG_PEA,
  "categoria_ocupacional"
)

cat("   Cargando panel 08 SLS...\n")
panel_full <- readRDS(PATH_08_PANEL_SLS)
# D-100: las dos columnas calibradas de PEA las escribe e08c; sin ellas el reporte no tiene qué leer
hard_stop(all(c(COL_CLASE_CAL_PEA, COL_CLASE_CAL_OCUP_PEA, "formalidad_valida") %in% names(panel_full)),
          paste0("e08f: el panel 08 no trae ", COL_CLASE_CAL_PEA, ", ", COL_CLASE_CAL_OCUP_PEA,
                 " o formalidad_valida (e08c de D-100)"))
cols_ok    <- intersect(cols_necesarias, names(panel_full))
panel      <- panel_full[, cols_ok]
rm(panel_full); gc()
cat("   [OK] Panel:", format(nrow(panel), big.mark = ","), "obs |",
    ncol(panel), "cols retenidas\n")

# --- condicion_formalidad desde panel 02 ---
cat("   Cargando condicion_formalidad desde panel 02...\n")
tiene_tax <- file.exists(PATH_02_PANEL_TAX)
if (tiene_tax) {
  panel_tax <- readRDS(PATH_02_PANEL_TAX) %>%
    select(id_individuo, condicion_formalidad) %>%
    filter(!is.na(condicion_formalidad))
  panel <- panel %>% left_join(panel_tax, by = "id_individuo")
  rm(panel_tax); gc()
  cat("   [OK] Join condicion_formalidad completado:\n")
  print(table(panel$condicion_formalidad, useNA = "ifany"))
} else {
  warning("02_panel_con_taxonomia.rds no encontrado. S2 no disponible.")
  panel$condicion_formalidad <- NA_character_
}
cat("\n")


# 🪫 2. CALCULOS PARA EL REPORTE ------------------------------------------------
cat("-- 2. Calculos --------------------------------------------------------\n")

fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE)

# Leer desde parametros.R (evitar HC)
TRIM_OBS      <- TRIMESTRES_FORMALIDAD   # c("2024_T4","2025_T1","2025_T2","2025_T3")
TRIM_PANDEMIA <- TRIMESTRES_PANDEMIA     # c("2020_T1",...,"2021_T2")

# Rangos de trimestres de los textos del reporte (D-098): derivados de config, sin literales.
# Panel = TRIMESTRES_PANEL; ventana = TRIM_OBS; formalidad observada = TRIMESTRES_OBSERVADOS.
e08f_per              <- function(p) sub("(\\d{4})_T([1-4])", "\\1T\\2", p)          # "2024_T4" -> "2024T4"
e08f_rango            <- function(x) paste0(e08f_per(min(x)), "-", e08f_per(max(x)))
e08f_rango_panel      <- e08f_rango(TRIMESTRES_PANEL)
e08f_rango_ventana    <- e08f_rango(TRIM_OBS)
e08f_rango_observados <- e08f_rango(TRIMESTRES_OBSERVADOS)
# L1 de las limitaciones: condicionada al hold-out del contrato (hoy SÍ hay: los observados posteriores)
e08f_l1 <- if (is.null(c08$metricas_holdout)) {
  c(lim = "Hold-out no disponible",
    det = paste0("Formalidad observada solo en ", e08f_rango_observados,
                 ". Validacion temporal restringida al training."))
} else {
  c(lim = paste0("Hold-out acotado a ", paste(e08f_per(c08$metricas_holdout$periodos), collapse = ", ")),
    det = sprintf("Formalidad observada en %s; hold-out posterior a la ventana: %s (n = %s, AUC %.4f).",
                  e08f_rango_observados, paste(e08f_per(c08$metricas_holdout$periodos), collapse = ", "),
                  fmt_n(c08$metricas_holdout$n), c08$metricas_holdout$auc))
}

tipos_activos <- c("Observado", "Backcasting")

label_tipo_pea <- c(
  "Observado"            = tr("Observado"),
  "Backcasting"          = tr("Backcasting"),
  "Potencial_desocupado" = tr("Desoc. potencial formal"),
  "No_aplica"            = tr("No aplica"),
  "Sin_theta"            = tr("Sin theta")
)

# Helper: categoria ocupacional canonica
cat_simple_fn <- function(x) {
  case_when(
    x == "Empleado"                          ~ tr("Asalariado"),
    startsWith(as.character(x), "Patr")      ~ tr("Patron"),
    x == "Cuenta Propia"                     ~ tr("Cta. propia"),
    x == "Familiar"                          ~ tr("Otros"),
    TRUE                                     ~ NA_character_
  )
}

# Helper: metricas de ajuste de la serie (backcasting vs. vieja)
metricas_serie <- function(df) {
  tibble(
    n_trim    = nrow(df),
    corr      = round(cor(df$tasa_formal_back, df$tasa_formal_viej, use = "complete.obs"), 4),
    mae       = round(mean(abs(df$delta_formal_pp)), 2),
    rmse      = round(sqrt(mean(df$delta_formal_pp^2)), 2),
    max_delta = round(max(abs(df$delta_formal_pp)), 2)
  )
}

# ── 2a. Series base (tres universos) ─────────────────────────────────────────
cat("   2a. Series base...\n")

# D-100 (DD-3): las series de todos los ocupados y de la PEA clasifican con la columna _ocup
# (τ de todos los ocupados); la de edad ya lleva ese τ con las dos reglas.
serie_ocupados <- panel %>%
  filter(tipo_estimacion_pea %in% tipos_activos) %>%
  group_by(periodo_id) %>%
  summarise(
    n                = n(),
    tasa_youden      = weighted.mean(.data[[COL_CLASE_PEA]]     == "Formal", pondera, na.rm = TRUE),
    tasa_calibracion = weighted.mean(.data[[COL_CLASE_CAL_OCUP_PEA]] == "Formal", pondera, na.rm = TRUE),
    .groups = "drop") %>% arrange(periodo_id)

serie_pea <- panel %>%
  filter(tipo_estimacion_pea %in% c("Observado", "Backcasting", "Potencial_desocupado")) %>%
  group_by(periodo_id) %>%
  summarise(
    n                = n(),
    tasa_youden      = weighted.mean(.data[[COL_CLASE_PEA]]     == "Formal", pondera, na.rm = TRUE),
    tasa_calibracion = weighted.mean(.data[[COL_CLASE_CAL_OCUP_PEA]] == "Formal", pondera, na.rm = TRUE),
    .groups = "drop") %>% arrange(periodo_id)

serie_edad <- panel %>%
  filter(tipo_estimacion_edad %in% c("Observado", "Backcasting",
                                      "Potencial_desocupado", "Potencial_inactivo")) %>%
  group_by(periodo_id) %>%
  summarise(
    n                = n(),
    tasa_youden      = weighted.mean(.data[[COL_CLASE_EDAD]]     == "Formal", pondera, na.rm = TRUE),
    tasa_calibracion = weighted.mean(.data[[COL_CLASE_CAL_EDAD]] == "Formal", pondera, na.rm = TRUE),
    .groups = "drop") %>% arrange(periodo_id)

# ── 2b. S1 — Validacion directa ──────────────────────────────────────────────
cat("   2b. S1 - Validacion directa...\n")

comp_trim <- c08$comp_por_trimestre %>% rename(periodo_id = periodo)

comp_s1 <- serie_ocupados %>%
  filter(periodo_id %in% TRIM_OBS) %>%
  select(periodo_id, n_ocup = n, tasa_ocup_cal = tasa_calibracion) %>%
  left_join(
    serie_pea %>% filter(periodo_id %in% TRIM_OBS) %>%
      select(periodo_id, n_pea = n, tasa_pea_cal = tasa_calibracion),
    by = "periodo_id") %>%
  left_join(
    comp_trim %>% select(periodo_id, n_obs = n, tasa_obs, delta_pr_pp),
    by = "periodo_id") %>%
  mutate(
    n_desoc_pot   = n_pea  - n_ocup,
    pct_desoc_pea = round(n_desoc_pot / n_pea * 100, 1),
    delta_ocup_pp = round((tasa_ocup_cal - tasa_obs) * 100, 2),
    delta_pea_pp  = round((tasa_pea_cal  - tasa_obs) * 100, 2),
    contrib_desoc = round((tasa_pea_cal  - tasa_ocup_cal) * 100, 2)
  )

cat(sprintf("   comp_s1 OK: delta_ocup prom=%.2f pp | delta_pea prom=%.2f pp\n",
            mean(abs(comp_s1$delta_ocup_pp)), mean(abs(comp_s1$delta_pea_pp))))

# ── 2c. S2 — Coherencia historica asalariados ────────────────────────────────
cat("   2c. S2 - Coherencia historica asalariados...\n")

serie_asal_vieja <- panel %>%
  filter(condicion_formalidad %in% c("Formal", "No formal")) %>%
  group_by(periodo_id) %>%
  summarise(
    n_vieja          = n(),
    tasa_formal_viej = weighted.mean(condicion_formalidad == "Formal",    pondera, na.rm = TRUE),
    tasa_infor_viej  = weighted.mean(condicion_formalidad == "No formal", pondera, na.rm = TRUE),
    .groups = "drop") %>% arrange(periodo_id)

serie_asal_back <- panel %>%
  filter(tipo_estimacion_pea %in% tipos_activos,
         !is.na(.data[[COL_CLASE_CAL_OCUP_PEA]]),
         categoria_ocupacional == "Empleado") %>%
  group_by(periodo_id) %>%
  summarise(
    n_back           = n(),
    tasa_formal_back = weighted.mean(.data[[COL_CLASE_CAL_OCUP_PEA]] == "Formal",   pondera, na.rm = TRUE),
    tasa_infor_back  = weighted.mean(.data[[COL_CLASE_CAL_OCUP_PEA]] == "Informal", pondera, na.rm = TRUE),
    .groups = "drop") %>% arrange(periodo_id)

serie_asal_comp <- serie_asal_vieja %>%
  inner_join(serie_asal_back, by = "periodo_id") %>%
  mutate(
    delta_formal_pp = round((tasa_formal_back - tasa_formal_viej) * 100, 2),
    es_observado    = periodo_id %in% TRIM_OBS,
    es_pandemia     = periodo_id %in% TRIM_PANDEMIA
  )

trim_pandemia_en_datos <- TRIM_PANDEMIA[TRIM_PANDEMIA %in% serie_asal_comp$periodo_id]
n_trim_pandemia        <- length(trim_pandemia_en_datos)

met_total <- metricas_serie(serie_asal_comp)
met_sin_p <- metricas_serie(serie_asal_comp %>% filter(!es_pandemia))

cat(sprintf("   Serie asal.: %d trims | %d pandemia | corr total=%.4f | sin pand=%.4f\n",
            met_total$n_trim, n_trim_pandemia, met_total$corr, met_sin_p$corr))

# ── 2d. S3 — Categorias ocupacionales ────────────────────────────────────────
cat("   2d. S3 - Categorias ocupacionales...\n")

panel_cat <- panel %>%
  filter(tipo_estimacion_pea %in% tipos_activos,
         !is.na(.data[[COL_CLASE_CAL_OCUP_PEA]]),
         !is.na(categoria_ocupacional),
         categoria_ocupacional != "No corresponde",
         !(categoria_ocupacional %in% c("Ns/Nr", ""))) %>%
  mutate(cat_simple = cat_simple_fn(categoria_ocupacional),
         condicion  = .data[[COL_CLASE_CAL_OCUP_PEA]]) %>%
  filter(!is.na(cat_simple))

panel_cat_pea <- panel %>%
  filter(tipo_estimacion_pea %in% c("Observado", "Backcasting", "Potencial_desocupado"),
         !is.na(.data[[COL_CLASE_CAL_OCUP_PEA]]),
         !is.na(categoria_ocupacional),
         categoria_ocupacional != "No corresponde",
         !(categoria_ocupacional %in% c("Ns/Nr", ""))) %>%
  mutate(cat_simple    = cat_simple_fn(categoria_ocupacional),
         condicion      = .data[[COL_CLASE_CAL_OCUP_PEA]],
         es_desocupado  = tipo_estimacion_pea == "Potencial_desocupado") %>%
  filter(!is.na(cat_simple))

tab_cat_global <- panel_cat %>%
  group_by(cat_simple) %>%
  summarise(
    n_total    = n(),
    n_formal   = sum(condicion == "Formal",   na.rm = TRUE),
    n_informal = sum(condicion == "Informal", na.rm = TRUE),
    tasa_formal = weighted.mean(condicion == "Formal", pondera, na.rm = TRUE),
    .groups = "drop") %>% arrange(desc(n_total))

tab_cat_global_pea <- panel_cat_pea %>%
  group_by(cat_simple) %>%
  summarise(
    n_total    = n(),
    n_ocup     = sum(!es_desocupado),
    n_desoc    = sum(es_desocupado),
    pct_desoc  = round(mean(es_desocupado) * 100, 1),
    tasa_formal = weighted.mean(condicion == "Formal", pondera, na.rm = TRUE),
    .groups = "drop") %>% arrange(desc(n_total))

comp_cat_trim <- panel_cat %>%
  group_by(periodo_id, cat_simple, condicion) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(periodo_id) %>%
  mutate(pct = n / sum(n)) %>% ungroup()

serie_cat <- panel_cat %>%
  group_by(periodo_id, cat_simple) %>%
  summarise(tasa = weighted.mean(condicion == "Formal", pondera, na.rm = TRUE),
            .groups = "drop")

serie_cat_pea <- panel_cat_pea %>%
  group_by(periodo_id, cat_simple) %>%
  summarise(tasa    = weighted.mean(condicion == "Formal", pondera, na.rm = TRUE),
            n_desoc = sum(es_desocupado),
            n_total = n(),
            .groups = "drop")

# ── 2e. Cobertura PEA ────────────────────────────────────────────────────────
cat("   2e. Cobertura...\n")
cob_pea <- panel %>%
  filter(!is.na(tipo_estimacion_pea)) %>%
  group_by(periodo_id, tipo_estimacion_pea) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(periodo_id) %>%
  mutate(n_total = sum(n), pct = n / n_total) %>%
  ungroup() %>%
  mutate(tipo_label = ifelse(tipo_estimacion_pea %in% names(label_tipo_pea),
                             label_tipo_pea[tipo_estimacion_pea],
                             tipo_estimacion_pea))

n_desoc_pea <- sum(panel$tipo_estimacion_pea == "Potencial_desocupado", na.rm = TRUE)
cat(sprintf("   N desocupados PEA: %s\n", fmt_n(n_desoc_pea)))

# ── 2f. Metricas S1d y variables S7 ──────────────────────────────────────────
cat("   2f. Metricas por umbral...\n")

UMBRAL_YOUDEN <- as.numeric(c08$umbral_youden)
UMBRAL_CAL    <- as.numeric(c08$umbral_calibracion)
hard_stop(!is.na(UMBRAL_YOUDEN) && UMBRAL_YOUDEN > 0 && UMBRAL_YOUDEN < 1,
          paste("[08b SLS] UMBRAL_YOUDEN invalido desde c08:", UMBRAL_YOUDEN))
hard_stop(!is.na(UMBRAL_CAL) && UMBRAL_CAL > 0 && UMBRAL_CAL < 1,
          paste("[08b SLS] UMBRAL_CAL invalido desde c08:", UMBRAL_CAL))
# D-100 (DD-4): τ de todos los ocupados (regla B) para las series que leen la columna _ocup.
# Con la regla B es el mismo número que UMBRAL_CAL.
UMBRAL_CAL_OCUP <- as.numeric(campo_contrato(c08, "umbral_calibracion_regla_B", "e08c"))
hard_stop(length(UMBRAL_CAL_OCUP) == 1 && UMBRAL_CAL_OCUP > 0 && UMBRAL_CAL_OCUP < 1,
          paste("[08b SLS] UMBRAL_CAL_OCUP invalido desde c08:", UMBRAL_CAL_OCUP))
e08f_regla <- campo_contrato(c08, "regla_nivel", "e08c")
hard_stop(identical(e08f_regla, REGLA_NIVEL),
          paste0("e08f: el contrato de e08c es de la regla ", e08f_regla, " y config dice ", REGLA_NIVEL))
e08f_regla_A <- identical(e08f_regla, "A")
# Población del τ vigente, desde el contrato (metricas_calibracion$universo, DD-6)
e08f_univ_vig <- c08$metricas_calibracion$universo
hard_stop(identical(e08f_univ_vig, if (e08f_regla_A) "bloque_no_asalariado" else "ocupados"),
          paste0("e08f: metricas_calibracion$universo (", paste(e08f_univ_vig, collapse = ", "),
                 ") no corresponde a la regla ", e08f_regla))
e08f_pob_vig  <- if (e08f_regla_A) "bloque no asalariado" else "todos los ocupados"
e08f_regla_txt <- if (e08f_regla_A) "regla del bloque" else "regla de todos los ocupados"
e08f_n_trim_tau <- length(campo_contrato(c08, "calibracion_tau", "e08c")$trimestres)
cat(sprintf("   Umbrales desde c08: Youden=%.4f | Cal=%.4f (%s) | Cal. todos los ocupados=%.4f\n",
            UMBRAL_YOUDEN, UMBRAL_CAL, e08f_regla_txt, UMBRAL_CAL_OCUP))

# Metricas umbral Youden: leer de c07b$metricas_clf (fila del umbral Youden)
# c07b$metricas_clf es 1x8 con el umbral Youden del post-LASSO
acc_youden   <- round(c07b$metricas_clf$accuracy[1]      * 100, 2)
sens_youden  <- round(c07b$metricas_clf$sensibilidad[1]  * 100, 2)
esp_youden   <- round(c07b$metricas_clf$especificidad[1] * 100, 2)
f1_youden    <- round(c07b$metricas_clf$f1[1],  4)
mcc_youden   <- round(c07b$metricas_clf$mcc[1], 4)
delta_youden <- round(c08$delta_max_pp, 2)

# Metricas umbral calibracion: desde c08$metricas_calibracion
acc_cal   <- round(c08$metricas_calibracion$accuracy      * 100, 2)
sens_cal  <- round(c08$metricas_calibracion$sensibilidad  * 100, 2)
esp_cal   <- round(c08$metricas_calibracion$especificidad * 100, 2)
f1_cal    <- round(c08$metricas_calibracion$f1,  4)
mcc_cal   <- round(c08$metricas_calibracion$mcc, 4)
delta_cal <- round(c08$metricas_calibracion$delta_max_pp, 2)

# D-100 (DD-6): las mismas métricas sobre todos los ocupados con el τ de la regla B
e08f_mcal_B <- campo_contrato(c08, "metricas_calibracion_regla_B", "e08c")
acc_cal_b   <- round(e08f_mcal_B$accuracy      * 100, 2)
sens_cal_b  <- round(e08f_mcal_B$sensibilidad  * 100, 2)
esp_cal_b   <- round(e08f_mcal_B$especificidad * 100, 2)
f1_cal_b    <- round(e08f_mcal_B$f1,  4)
mcc_cal_b   <- round(e08f_mcal_B$mcc, 4)
delta_cal_b <- round(e08f_mcal_B$delta_max_pp, 2)

# Tasa calibrada de los desocupados potenciales (columna _ocup), para el texto
e08f_tasa_desoc_cal <- round(campo_contrato(c08$universo_pea, "tasa_formal_desocupados_cal", "e08c$universo_pea") * 100, 1)
# D-100: resumen_tipos trae la tasa de la columna vigente sobre el bloque de cada tipo (tabla de S6)
hard_stop("tasa_formal_cal_bloque" %in% names(campo_contrato(c08$universo_pea, "resumen_tipos", "e08c$universo_pea")),
          "e08f: universo_pea$resumen_tipos del contrato de e08c no trae tasa_formal_cal_bloque (D-100)")

cat(sprintf("   Metricas S1d OK: Acc Youden=%.2f%% | Acc Cal=%.2f%%\n",
            acc_youden, acc_cal))

# pct_fuera_01 en Observados backcasting (calculado desde panel — no en c08)
pct_fuera_01_obs_back <- panel %>%
  filter(tipo_estimacion_pea == "Observado", !is.na(.data[[COL_PROB_PEA]])) %>%
  summarise(pct = mean(.data[[COL_PROB_PEA]] < 0 | .data[[COL_PROB_PEA]] > 1) * 100) %>%
  pull(pct) %>% round(1)
cat(sprintf("   Pred fuera [0,1] en Observados: %.1f%%\n", pct_fuera_01_obs_back))

# S7: AUC y pct_fuera_01 test (desde c07a)
auc_test_c07a     <- c07a$auc_test
pct_fuera_01_test <- c07a$pct_pred_fuera_01

# ── 2g. S1e — Validación del bloque no asalariado (D-100, §3.4) ──────────────
# La clase vigente (COL_CLASE_CAL_PEA, τ de la regla vigente, sobre la predicción del lm de e08c)
# contra lo observado del bloque no asalariado (condicion_formalidad fuera de
# NIVELES_CF_OBSERVADA, NA incluido: bloque_predicho()) en cada trimestre con formalidad
# observada, con la ventana y los trimestres fuera de ella por separado. Con la regla A es el
# universo sobre el que se calibra τ; con la B, el τ de todos los ocupados aplicado al bloque.
cat("   2g. S1e - Validacion del bloque no asalariado...\n")
hard_stop(tiene_tax, "e08f: sin 02_panel_con_taxonomia.rds no se puede marcar el bloque no asalariado (D-100)")
e08f_bl <- panel %>%
  filter(tipo_estimacion_pea == "Observado",
         periodo_id %in% TRIMESTRES_OBSERVADOS,
         bloque_predicho(condicion_formalidad))
hard_stop(nrow(e08f_bl) > 0 && all(!is.na(e08f_bl[[COL_CLASE_CAL_PEA]])) && all(!is.na(e08f_bl$formalidad_valida)),
          paste0("e08f: bloque no asalariado observado vacío o con ", COL_CLASE_CAL_PEA,
                 " / formalidad_valida NA"))
e08f_val_bloque <- e08f_bl %>%
  group_by(periodo_id) %>%
  summarise(
    n         = n(),
    tasa_obs  = weighted.mean(formalidad_valida == "Formal oficial", pondera),
    tasa_pred = weighted.mean(.data[[COL_CLASE_CAL_PEA]] == "Formal", pondera),
    .groups = "drop") %>%
  mutate(delta_pp = (tasa_pred - tasa_obs) * 100,
         tramo    = if_else(periodo_id %in% TRIM_OBS, "Ventana", "Fuera de la ventana")) %>%
  arrange(periodo_id)
rm(e08f_bl)
hard_stop(setequal(e08f_val_bloque$periodo_id, TRIMESTRES_OBSERVADOS),
          paste0("e08f: la validación del bloque no cubre TRIMESTRES_OBSERVADOS (faltan ",
                 paste(setdiff(TRIMESTRES_OBSERVADOS, e08f_val_bloque$periodo_id), collapse = ", "), ")"))
e08f_val_bloque_res <- e08f_val_bloque %>%
  mutate(tramo = factor(tramo, levels = c("Ventana", "Fuera de la ventana"))) %>%
  group_by(tramo, .drop = TRUE) %>%
  summarise(n_trim   = n(),
            n        = sum(n),
            sesgo_pp = mean(delta_pp),
            mae_pp   = mean(abs(delta_pp)),
            max_pp   = max(abs(delta_pp)),
            .groups = "drop") %>%
  mutate(tramo = as.character(tramo))
cat(sprintf("   Bloque (%s): %s\n", e08f_regla_txt,
            paste(sprintf("%s %d trims, MAE %.2f pp, max %.2f pp", e08f_val_bloque_res$tramo,
                          e08f_val_bloque_res$n_trim, e08f_val_bloque_res$mae_pp, e08f_val_bloque_res$max_pp),
                  collapse = " | ")))

cat("   Calculos completados.\n\n")


# 🪫 3. CONSTRUIR RMD -----------------------------------------------------------
cat("-- 3. Construyendo Rmd ------------------------------------------------\n")

rmd_temp <- tempfile(fileext = ".Rmd")
con      <- file(rmd_temp, open = "wt", encoding = "UTF-8")

writeLines('---
title: "Backcasting SLS -- Reporte Capa 5"
subtitle: "Proyecto EPH Argentina - Formalidad Laboral `r e08f_rango_panel`"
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
---', con)

writeLines('
```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,
                      fig.width = 6, fig.height = 3.7, dpi = 150)
library(tidyverse); library(knitr); library(kableExtra)
library(ggplot2);   library(patchwork);  library(scales)

# Colores semanticos formalidad — distintos de colores de modelos
# HC documentado: representan concepto formalidad, no un modelo especifico
COL_FORMAL   <- COL_SLS          # violeta — formal = SLS (coherencia)
COL_INFORMAL <- PAL_DESCRIPTIVO[3]  # naranja — informal (evita rojo/verde)

TRIM_OBS      <- TRIMESTRES_FORMALIDAD
TRIM_PANDEMIA <- TRIMESTRES_PANDEMIA
cats_orden    <- tr(c("Asalariado","Patron","Cta. propia","Otros"))

# Categorias ocupacionales: PAL_DESCRIPTIVO (no son modelos)
colores_cat <- setNames(
  c(PAL_DESCRIPTIVO[1], PAL_DESCRIPTIVO[4], PAL_DESCRIPTIVO[3], PAL_DESCRIPTIVO[5]),
  tr(c("Asalariado", "Patron", "Cta. propia", "Otros"))
)

# Series temporales S4: mismo color COL_SLS, diferencia por linetype + linewidth
# (Edad 18-60) > (PEA) > (Ocupados) en tamano poblacional
linetypes_series  <- setNames(c("solid","dashed","dotted"), tr(c("Ocupados","PEA","Edad 18-60")))
linewidths_series <- setNames(c(0.6, 0.9, 1.2),            tr(c("Ocupados","PEA","Edad 18-60")))
shapes_series     <- setNames(c(16L, 17L, 15L),             tr(c("Ocupados","PEA","Edad 18-60")))

# Labels dinamicos desde umbrales del contrato (via envir=environment())
# D-100: LBL_CAL (τ vigente) para la validacion del bloque; LBL_CAL_OCUP (τ de todos los
# ocupados) para las series que leen la columna _ocup. Con la regla B son el mismo texto.
LBL_CAL       <- sprintf("Cal.%.3g",  UMBRAL_CAL)
LBL_CAL_OCUP  <- sprintf("Cal.%.3g",  UMBRAL_CAL_OCUP)
LBL_YOUDEN    <- sprintf("Youden (%.4f)", UMBRAL_YOUDEN)
LBL_BACK_CAL  <- paste0("Backcasting SLS (", LBL_CAL_OCUP, ")")
LBL_ESTIM_CAL <- paste0(tr("Estimada ocupados"), " (", LBL_CAL_OCUP, ")")
```
', con)

# ── RESUMEN EJECUTIVO ─────────────────────────────────────────────────────────
writeLines('
# Resumen Ejecutivo {.unnumbered}

```{r resumen_ejecutivo}
kpi <- tibble(
  Indicador = c(
    "N panel total","N elegible PEA","N elegible Edad 18-60",
    "N union (PEA U Edad 18-60)","Modelo base","N coeficientes (lm)",
    "Umbral Youden", paste0("Umbral calibracion (", e08f_regla_txt, ")"),
    "AUC-ROC (Observados, train)","MAE (Observados, train)",
    paste0("F1 (umbral calibracion, ", e08f_pob_vig, ")"),
    paste0("MCC (umbral calibracion, ", e08f_pob_vig, ")"),
    "Delta max tasa (Youden)", paste0("Delta max tasa (Calibracion, ", e08f_pob_vig, ")"),
    "Pred. fuera [0,1] (union PEA)"
  ),
  Valor = c(
    fmt_n(c08$n_panel_total), fmt_n(c08$universo_pea$n_elegible),
    fmt_n(c08$universo_edad$n_elegible), fmt_n(c08$n_union),
    c08$modelo_origen, sprintf("%d predictores", c08$n_coefs_lm - 1L),
    sprintf("%.4f", c08$umbral_youden), sprintf("%.4f", c08$umbral_calibracion),
    sprintf("%.4f", c08$auc_global_train), sprintf("%.4f", c08$mae_global_train),
    sprintf("%.4f", c08$metricas_calibracion$f1),
    sprintf("%.4f", c08$metricas_calibracion$mcc),
    sprintf("%.2f pp", c08$delta_max_pp),
    sprintf("%.2f pp", c08$metricas_calibracion$delta_max_pp),
    sprintf("%.1f%%", c08$pct_pred_fuera_01_union)
  )
)
# D-100: con la regla del bloque, el umbral y las metricas de la regla de todos los ocupados al final
if (e08f_regla_A) kpi <- bind_rows(kpi, tibble(
  Indicador = c("Umbral calibracion (regla de todos los ocupados)",
                "F1 (umbral calibracion, todos los ocupados)",
                "MCC (umbral calibracion, todos los ocupados)",
                "Delta max tasa (Calibracion, todos los ocupados)"),
  Valor = c(sprintf("%.4f", UMBRAL_CAL_OCUP), sprintf("%.4f", f1_cal_b), sprintf("%.4f", mcc_cal_b),
            sprintf("%.2f pp", delta_cal_b))))
kable(kpi, format="html", align=c("l","r"),
      caption="Indicadores clave del backcasting SLS -- Capa 5") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, position="center") %>%
  row_spec(c(9,14), bold=TRUE, background="#d4edda") %>%
  row_spec(13, bold=TRUE, background="#fff3cd") %>%
  row_spec(15, bold=TRUE, background="#fdebd0") %>%
  column_spec(1, width="22em")
```

---

> **Embudo de comparabilidad:** Cada seccion expande el universo y la incertidumbre.
> **S1** valida en los `r N_TRIMESTRES_TRAINING` trimestres de la ventana con medicion directa: primero sobre ocupados,
> luego sobre PEA completa, y despues sobre el bloque no asalariado en los
> `r length(TRIMESTRES_OBSERVADOS)` trimestres con formalidad observada (S1e). **S2** verifica coherencia historica vs. metodologia
> anterior (asalariados, con y sin pandemia). **S3** extiende a otras categorias
> con la misma logica de embudo. **S4** presenta las series completas.
> **S7** documenta la propiedad estructural del SLS: acotamiento garantizado en
> entrenamiento (kappa), no fuera de muestra.

---
', con)

# ── S1: VALIDACION DIRECTA ────────────────────────────────────────────────────
writeLines('
# Validacion directa -- `r N_TRIMESTRES_TRAINING` trimestres de la ventana

> **Universo de referencia:** `r fmt_n(sum(comp_trim$n))` Observados — ocupados con
> formalidad registrada bajo la nueva metodologia INDEC (`r e08f_rango_ventana`).
>
> Esta seccion progresa en tres pasos:
> **1a** compara la tasa observada con la serie estimada para ocupados (universo mas
> comparable, deltas esperados pequenos). **1b** introduce la estimacion para PEA
> completa (incluye desocupados potenciales). **1c** descompone la diferencia entre
> ambas estimaciones, cuantificando la contribucion de los desocupados.

## S1a: Serie estimada ocupados vs. tasa observada

> **Universo de estimacion:** todos los ocupados en esos `r N_TRIMESTRES_TRAINING` trimestres =
> Observados + Backcasting (`r fmt_n(min(comp_s1$n_ocup))` a
> `r fmt_n(max(comp_s1$n_ocup))` obs por trimestre).
> La tasa de referencia es la observada sobre los
> `r fmt_n(sum(comp_trim$n))` Observados unicamente.
> Como ambos universos son ocupados, los deltas deberan ser pequenos.
> Clase con el umbral de la regla de todos los ocupados (`r LBL_CAL_OCUP`).

```{r s1a_graf, fig.height=3.7}
s1a_long <- bind_rows(
  comp_trim %>% select(periodo_id, tasa=tasa_obs) %>%
    mutate(serie=tr("Observada (EPH)"), linea=tr("Observada")),
  comp_s1   %>% select(periodo_id, tasa=tasa_ocup_cal) %>%
    mutate(serie=LBL_ESTIM_CAL, linea=tr("Estimada"))
)
cols_s1a <- setNames(c(PAL_DESCRIPTIVO[2], COL_SLS),
                     c(tr("Observada (EPH)"), LBL_ESTIM_CAL))
p_s1a <- ggplot(s1a_long, aes(x=periodo_id, y=tasa, color=serie, group=serie, linetype=linea)) +
  geom_line(linewidth=1.0) + geom_point(size=3.0) +
  scale_color_manual(values=cols_s1a, name=NULL) +
  scale_linetype_manual(values=setNames(c("solid","dashed"), tr(c("Observada","Estimada"))), guide="none") +
  scale_y_continuous(labels=percent_format(accuracy=0.1)) +
  tr_labs(title="S1a: Tasa observada vs. serie estimada -- Ocupados",
       subtitle=paste0("Umbral ", LBL_CAL_OCUP, " | N estimacion incluye Backcasting adicional"),
       x=NULL, y="Tasa de formalidad") +
  theme_paper() +
  theme(axis.text.x=element_text(angle=20, hjust=1), legend.position="bottom")
guardar_figura(p_s1a, DIR_FIGURAS_08B_SLS, "s1a", 1)
p_s1a
```

```{r s1a_tabla}
comp_s1 %>%
  mutate(
    n_obs     = format(n_obs,  big.mark=","),
    n_ocup    = format(n_ocup, big.mark=","),
    tasa_obs  = paste0(round(tasa_obs    *100,2), "%"),
    tasa_ocup = paste0(round(tasa_ocup_cal*100,2), "%"),
    delta     = paste0(ifelse(delta_ocup_pp>=0,"+",""), delta_ocup_pp, " pp")
  ) %>%
  select(Trimestre=periodo_id,
         `N Observados`=n_obs, `Tasa obs.`=tasa_obs,
         `N Ocupados (back.)`=n_ocup, `Tasa ocup. (Cal.)`=tasa_ocup,
         `Delta (pp)`=delta) %>%
  kable(format="html", align=c("l","r","r","r","r","r"),
        caption=paste0("S1a: Tasa observada vs. estimacion sobre ocupados (",
                       LBL_CAL_OCUP, ")")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  column_spec(6, bold=TRUE, background="#d4edda")
```

## S1b: Serie estimada PEA vs. tasa observada

> **Universo de estimacion:** Ocupados + Desocupados potencialmente formales
> (`r fmt_n(min(comp_s1$n_pea))` a `r fmt_n(max(comp_s1$n_pea))` obs por trimestre).
> Los desocupados tienen tasa formal baja (`r num_coma(e08f_tasa_desoc_cal, 1)`%, contrato de e08c, `r LBL_CAL_OCUP`), por lo que al incluirlos la tasa
> agregada baja y el delta respecto a la observada sube respecto a S1a.

```{r s1b_graf, fig.height=3.7}
s1b_long <- bind_rows(
  comp_trim %>% select(periodo_id, tasa=tasa_obs)      %>% mutate(serie=tr("Observada (EPH)")),
  comp_s1   %>% select(periodo_id, tasa=tasa_ocup_cal) %>% mutate(serie=tr("Estimada ocupados")),
  comp_s1   %>% select(periodo_id, tasa=tasa_pea_cal)  %>% mutate(serie=tr("Estimada PEA"))
)
cols_s1b <- setNames(c(PAL_DESCRIPTIVO[2], COL_SLS, COL_SLS_CLARO),
                     tr(c("Observada (EPH)", "Estimada ocupados", "Estimada PEA")))
p_s1b <- ggplot(s1b_long, aes(x=periodo_id, y=tasa, color=serie, group=serie, linetype=serie)) +
  geom_line(linewidth=1.0) + geom_point(size=2.5) +
  scale_color_manual(values=cols_s1b, name=NULL) +
  scale_linetype_manual(
    values=setNames(c("solid","dashed","dotted"),
                    tr(c("Observada (EPH)", "Estimada ocupados", "Estimada PEA"))), name=NULL) +
  scale_y_continuous(labels=percent_format(accuracy=0.1)) +
  tr_labs(title="S1b: Tasa observada vs. estimaciones (Ocupados y PEA)",
       subtitle=paste0("Umbral ", LBL_CAL_OCUP),
       x=NULL, y="Tasa de formalidad") +
  theme_paper() +
  theme(axis.text.x=element_text(angle=20, hjust=1), legend.position="bottom")
guardar_figura(p_s1b, DIR_FIGURAS_08B_SLS, "s1b", 2)
p_s1b
```

```{r s1b_tabla}
comp_s1 %>%
  mutate(
    tasa_obs  = paste0(round(tasa_obs    *100,2), "%"),
    tasa_ocup = paste0(round(tasa_ocup_cal*100,2), "%"),
    tasa_pea  = paste0(round(tasa_pea_cal *100,2), "%"),
    d_ocup    = paste0(ifelse(delta_ocup_pp>=0,"+",""), delta_ocup_pp, " pp"),
    d_pea     = paste0(ifelse(delta_pea_pp >=0,"+",""), delta_pea_pp,  " pp")
  ) %>%
  select(Trimestre=periodo_id,
         `Tasa obs.`=tasa_obs,
         `Ocup. (Cal.)`=tasa_ocup, `Delta ocup.`=d_ocup,
         `PEA (Cal.)`=tasa_pea,   `Delta PEA`=d_pea) %>%
  kable(format="html", align=c("l","r","r","r","r","r"),
        caption="S1b: Comparacion de deltas -- Ocupados vs. PEA") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  column_spec(4, bold=TRUE, background="#d4edda") %>%
  column_spec(6, bold=TRUE, background="#fff3cd")
```

## S1c: Descomposicion del delta -- contribucion de los desocupados

```{r s1c_tabla}
comp_s1 %>%
  mutate(
    n_ocup      = format(n_ocup,      big.mark=","),
    n_pea       = format(n_pea,       big.mark=","),
    n_desoc_pot = format(n_desoc_pot, big.mark=","),
    pct_desoc   = paste0(pct_desoc_pea, "%"),
    contrib     = paste0(ifelse(contrib_desoc>=0,"+",""), contrib_desoc, " pp")
  ) %>%
  select(Trimestre=periodo_id,
         `N Ocupados`=n_ocup, `N PEA`=n_pea,
         `N Desoc. pot.`=n_desoc_pot, `% desoc. en PEA`=pct_desoc,
         `Contribucion desoc. (pp)`=contrib) %>%
  kable(format="html", align=c("l","r","r","r","r","r"),
        caption="S1c: Contribucion de desocupados potenciales al delta PEA vs. Ocupados") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  column_spec(6, bold=TRUE, background="#fff3cd")
```

```{r s1c_barras, fig.height=3.7}
delta_df <- comp_s1 %>%
  select(periodo_id, delta_ocup_pp, contrib_desoc) %>%
  pivot_longer(-periodo_id, names_to="componente", values_to="pp") %>%
  mutate(componente = case_when(
    componente == "delta_ocup_pp" ~ tr("Delta ocupados vs obs."),
    componente == "contrib_desoc" ~ tr("Contribucion desocupados"),
    TRUE ~ componente
  ))
p_s1c <- ggplot(delta_df, aes(x=periodo_id, y=pp, fill=componente)) +
  geom_col(position="dodge", width=0.6) +
  geom_hline(yintercept=0, linewidth=0.4) +
  scale_fill_manual(
    values=setNames(c(COL_SLS, PAL_DESCRIPTIVO[3]),
                    tr(c("Delta ocupados vs obs.", "Contribucion desocupados"))), name=NULL) +
  scale_y_continuous(labels=function(x) paste0(x," pp")) +
  tr_labs(title="S1c: Descomposicion del delta -- Ocupados y PEA",
       subtitle=paste0("Delta ocupados: diferencia estimacion vs. observada\n",
                       "Contribucion desocupados: diferencia adicional al ampliar a PEA"),
       x=NULL, y="Diferencia (pp)") +
  theme_paper() +
  theme(legend.position="bottom")
guardar_figura(p_s1c, DIR_FIGURAS_08B_SLS, "s1c", 3)
p_s1c
```

## S1d: Metricas de clasificacion por umbral

```{r s1d_metricas}
tibble(
  Metrica  = c("Umbral","Accuracy","Sensibilidad","Especificidad",
               "F1","MCC","Delta max tasa (pp)"),
  v_youden = c(
    sprintf("%.4f", c08$umbral_youden),
    paste0(acc_youden,"%"), paste0(sens_youden,"%"), paste0(esp_youden,"%"),
    sprintf("%.4f", f1_youden), sprintf("%.4f", mcc_youden),
    paste0(delta_youden," pp")),
  v_cal    = c(
    sprintf("%.4f", c08$umbral_calibracion),
    paste0(acc_cal,"%"), paste0(sens_cal,"%"), paste0(esp_cal,"%"),
    sprintf("%.4f", f1_cal), sprintf("%.4f", mcc_cal),
    paste0(delta_cal," pp"))
) %>% {
  tbl <- .
  # D-100: con la regla del bloque, una columna mas con la regla de todos los ocupados
  if (e08f_regla_A) tbl$v_cal_b <- c(
    sprintf("%.4f", UMBRAL_CAL_OCUP),
    paste0(acc_cal_b,"%"), paste0(sens_cal_b,"%"), paste0(esp_cal_b,"%"),
    sprintf("%.4f", f1_cal_b), sprintf("%.4f", mcc_cal_b),
    paste0(delta_cal_b," pp"))
  names(tbl)[2] <- sprintf("Youden (%.4f)", UMBRAL_YOUDEN)
  names(tbl)[3] <- sprintf("Calibracion, %s (%.3g)", e08f_pob_vig, UMBRAL_CAL)
  if (e08f_regla_A) names(tbl)[4] <- sprintf("Calibracion, todos los ocupados (%.3g)", UMBRAL_CAL_OCUP)
  tbl
} %>% {
  tbl <- .
  kable(tbl, format="html", align=c("l", rep("r", ncol(tbl) - 1)),
        caption=paste0("Metricas de clasificacion por umbral (Youden: metricas del test de e07l, ",
                       "delta max sobre los observados de ", length(TRIMESTRES_VALIDACION), " trimestres (e08c); calibracion: ",
                       "observados de ", length(TRIMESTRES_VALIDACION), " trimestres, ventana y posteriores, ",
                       "sobre la poblacion de cada umbral)"))
} %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  row_spec(7, bold=TRUE, background="#d4edda") %>%
  column_spec(3, bold=TRUE)
```

> **Umbral de la serie:** calibracion, `r e08f_regla_txt` (`r sprintf("%.3g", UMBRAL_CAL)`), calibrado sobre
> `r e08f_pob_vig` con formalidad observada en `r e08f_n_trim_tau` trimestres.
> Delta max = `r delta_cal` pp por trimestre sobre esa poblacion.
> Las series de todos los ocupados de este reporte (S1a a S1c, S2, S3 y S4) usan el umbral
> de la regla de todos los ocupados (`r sprintf("%.3g", UMBRAL_CAL_OCUP)`, delta max `r delta_cal_b` pp).

## S1e: Bloque no asalariado -- tasa observada vs. clase vigente

> **Universo:** ocupados del bloque no asalariado (condicion_formalidad fuera de
> `r paste(NIVELES_CF_OBSERVADA, collapse = " y ")`) con formalidad observada, en los
> `r length(TRIMESTRES_OBSERVADOS)` trimestres observados (`r e08f_rango_observados`).
> Clase con el umbral vigente (`r LBL_CAL`, `r e08f_regla_txt`) sobre la prediccion del lm recortada a [0,1].
> La ventana (`r e08f_rango_ventana`) y los trimestres fuera de ella se resumen por separado.

```{r s1e_graf, fig.height=3.7}
LBL_OBS_BL <- tr("Observada (EPH), bloque no asalariado")
LBL_EST_BL <- paste0(tr("Estimada bloque"), " (", LBL_CAL, ")")
s1e_long <- bind_rows(
  e08f_val_bloque %>% select(periodo_id, tasa=tasa_obs)  %>% mutate(serie=LBL_OBS_BL, linea=tr("Observada")),
  e08f_val_bloque %>% select(periodo_id, tasa=tasa_pred) %>% mutate(serie=LBL_EST_BL, linea=tr("Estimada"))
)
idx_vent_bl <- which(sort(unique(s1e_long$periodo_id)) %in% TRIM_OBS)
p_s1e <- ggplot(s1e_long, aes(x=periodo_id, y=tasa, color=serie, group=serie, linetype=linea)) +
  scale_x_discrete() +
  annotate("rect", xmin=min(idx_vent_bl)-0.5, xmax=max(idx_vent_bl)+0.5,
           ymin=-Inf, ymax=Inf, fill=COL_BANDA_CELESTE, alpha=0.12) +
  geom_line(linewidth=1.0) + geom_point(size=3.0) +
  scale_color_manual(values=setNames(c(PAL_DESCRIPTIVO[2], COL_SLS), c(LBL_OBS_BL, LBL_EST_BL)), name=NULL) +
  scale_linetype_manual(values=setNames(c("solid","dashed"), tr(c("Observada","Estimada"))), guide="none") +
  scale_y_continuous(labels=percent_format(accuracy=0.1)) +
  tr_labs(title="S1e: Bloque no asalariado -- tasa observada vs. clase vigente",
       subtitle=paste0("Umbral ", LBL_CAL, " (", e08f_regla_txt, ") | Banda celeste = ventana"),
       x=NULL, y="Tasa de formalidad") +
  theme_paper() +
  theme(axis.text.x=element_text(angle=20, hjust=1), legend.position="bottom")
guardar_figura(p_s1e, DIR_FIGURAS_08B_SLS, "s1e_bloque", 11)
p_s1e
```

```{r s1e_tabla}
e08f_val_bloque %>%
  mutate(
    n         = format(n, big.mark=","),
    tasa_obs  = paste0(round(tasa_obs *100,2), "%"),
    tasa_pred = paste0(round(tasa_pred*100,2), "%"),
    delta     = paste0(ifelse(delta_pp>=0,"+",""), round(delta_pp,2), " pp")
  ) %>%
  select(Trimestre=periodo_id, Tramo=tramo, `N bloque obs.`=n,
         `Tasa obs.`=tasa_obs, `Tasa clase vigente`=tasa_pred, `Delta (pp)`=delta) %>%
  kable(format="html", align=c("l","l","r","r","r","r"),
        caption=paste0("S1e: Bloque no asalariado por trimestre (", LBL_CAL, ")")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  column_spec(6, bold=TRUE)
```

```{r s1e_resumen}
e08f_val_bloque_res %>%
  mutate(n=format(n, big.mark=","),
         sesgo_pp=sprintf("%+.2f pp", sesgo_pp),
         mae_pp=sprintf("%.2f pp", mae_pp),
         max_pp=sprintf("%.2f pp", max_pp)) %>%
  select(Tramo=tramo, Trimestres=n_trim, `N bloque obs.`=n,
         `Delta medio`=sesgo_pp, `Delta abs. medio`=mae_pp, `Delta abs. max`=max_pp) %>%
  kable(format="html", align=c("l","r","r","r","r","r"),
        caption="S1e: Resumen -- ventana y fuera de la ventana por separado") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE)
```

---
', con)

# ── S2: COHERENCIA HISTORICA ──────────────────────────────────────────────────
writeLines('
# Coherencia historica -- Asalariados (`r e08f_rango_panel`)

> **Logica:** `condicion_formalidad` mide formalidad directa para asalariados en toda
> la serie. Si el backcasting reproduce esa serie con precision, el modelo es confiable
> para extrapolar a categorias sin etiqueta (S3).
>
> **Universo:** `categoria_ocupacional == "Empleado"`, Observado o Backcasting.
> Umbral calibracion de la regla de todos los ocupados (`r LBL_CAL_OCUP`).

## Serie backcasting vs. metodologia anterior

```{r s2_serie, fig.height=5.5}
# Versión SLS de la fig. 8.5c de la tesis (que es la de e08e, GLM): el mismo bloque, con el color, el
# rótulo y la carpeta del SLS (D-080; antes, la leyenda de una fila desbordaba la página y los colores no
# seguían el canon D67).
# Canon formal/informal D67: Formal → color canonico del modelo (solid).
# Informal → version clara del mismo hue (dashed).
LBL_MET_ANT <- "Metodología anterior"
LBL_BACK    <- "Backcasting SLS"
s2_long <- bind_rows(
  serie_asal_vieja %>%
    select(periodo_id, Formal=tasa_formal_viej, Informal=tasa_infor_viej) %>%
    pivot_longer(-periodo_id, names_to="condicion", values_to="tasa") %>%
    mutate(fuente=LBL_MET_ANT),
  serie_asal_back %>%
    select(periodo_id, Formal=tasa_formal_back, Informal=tasa_infor_back) %>%
    pivot_longer(-periodo_id, names_to="condicion", values_to="tasa") %>%
    mutate(fuente=LBL_BACK)
) %>%
  mutate(serie = paste0(condicion, " — ", fuente),
         fecha = periodo_a_fecha(periodo_id))

nms_s2 <- c(paste0("Formal — ",   LBL_MET_ANT),
            paste0("Informal — ", LBL_MET_ANT),
            paste0("Formal — ",   LBL_BACK),
            paste0("Informal — ", LBL_BACK))
cols_s2_4 <- setNames(c(COL_OBSERVADO, COL_OBSERVADO_CLARO, COL_SLS, COL_SLS_CLARO), nms_s2)
lty_s2_4  <- setNames(c("solid",       "dashed",             "solid", "dashed"),       nms_s2)

f_pand <- range(periodo_a_fecha(TRIM_PANDEMIA))
f_obs  <- c(periodo_a_fecha(TRIM_OBS[1]), max(s2_long$fecha))
p_s2 <- ggplot(s2_long,
               aes(x=fecha, y=tasa, color=serie, linetype=serie, group=serie)) +
  annotate("rect", xmin=f_pand[1]-0.125, xmax=f_pand[2]+0.125,
           ymin=-Inf, ymax=Inf, fill=COL_BANDA_GRIS, alpha=0.10) +
  annotate("rect", xmin=f_obs[1]-0.125, xmax=f_obs[2]+0.125,
           ymin=-Inf, ymax=Inf, fill=COL_BANDA_CELESTE, alpha=0.12) +
  geom_line(linewidth=0.9) + geom_point(size=1.3) +
  scale_color_manual(values=cols_s2_4, name=NULL) +
  scale_linetype_manual(values=lty_s2_4, name=NULL) +
  scale_y_continuous(labels=pct_coma(0)) +
  scale_x_continuous(breaks=2016:2025) +
  guides(color    = guide_legend(nrow=2, byrow=TRUE),
         linetype = guide_legend(nrow=2, byrow=TRUE)) +
  theme_paper(base_size=BASE_SIZE_CANON) +
  theme(legend.position="bottom") +
  tr_labs(title="S2: Backcasting asalariados vs. metodologia anterior",
       subtitle="Banda celeste = trimestres observados | Banda gris = pandemia (COVID)",
       x=NULL, y="Tasa")
guardar_figura(p_s2, DIR_FIGURAS_08B_SLS, "s2", 4,
               width=ANCHO_CANON, height=3.0)
p_s2
```

## Metricas de ajuste: serie completa vs. sin pandemia

```{r s2_metricas}
tibble(
  Metrica          = c("Trimestres comparados","Correlacion (formal)",
                       "MAE (pp)","RMSE (pp)","Delta max (pp)"),
  `Serie completa` = c(as.character(met_total$n_trim),
                       sprintf("%.4f",met_total$corr),
                       sprintf("%.2f",met_total$mae),
                       sprintf("%.2f",met_total$rmse),
                       sprintf("%.2f",met_total$max_delta)),
  `Sin pandemia`   = c(sprintf("%d (-%d)",met_sin_p$n_trim,
                               met_total$n_trim-met_sin_p$n_trim),
                       sprintf("%.4f",met_sin_p$corr),
                       sprintf("%.2f",met_sin_p$mae),
                       sprintf("%.2f",met_sin_p$rmse),
                       sprintf("%.2f",met_sin_p$max_delta)),
  Mejora           = c(sprintf("-%d trims", n_trim_pandemia),
                       sprintf("%+.4f",met_sin_p$corr -met_total$corr),
                       sprintf("%+.2f pp",met_total$mae  -met_sin_p$mae),
                       sprintf("%+.2f pp",met_total$rmse -met_sin_p$rmse),
                       sprintf("%+.2f pp",met_total$max_delta-met_sin_p$max_delta))
) %>%
  kable(format="html", align=c("l","r","r","r"),
        caption=paste0("Metricas de ajuste: serie completa vs. sin pandemia (",
                       n_trim_pandemia," trims COVID excluidos)")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  row_spec(2, bold=TRUE, background="#d4edda") %>%
  column_spec(4, bold=TRUE)
```

```{r s2_delta_tabla}
serie_asal_comp %>%
  mutate(
    tasa_formal_viej=paste0(round(tasa_formal_viej*100,2),"%"),
    tasa_infor_viej =paste0(round(tasa_infor_viej *100,2),"%"),
    tasa_formal_back=paste0(round(tasa_formal_back*100,2),"%"),
    tasa_infor_back =paste0(round(tasa_infor_back *100,2),"%"),
    delta_formal_pp =paste0(ifelse(delta_formal_pp>=0,"+",""),
                             round(delta_formal_pp,2)," pp"),
    flag=case_when(es_observado~"[OBS]",es_pandemia~"[PND]",TRUE~"")
  ) %>%
  select(Trimestre=periodo_id, Flag=flag,
         `Formal (vieja)`=tasa_formal_viej, `Informal (vieja)`=tasa_infor_viej,
         `Formal (back.)`=tasa_formal_back, `Informal (back.)`=tasa_infor_back,
         `Delta formal`=delta_formal_pp) %>%
  kable(format="html", align=c("l","c","r","r","r","r","r"),
        caption="S2: Tasas por trimestre. [OBS]=observado, [PND]=pandemia COVID.") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(7, bold=TRUE)
```

---
', con)

# ── S3: OTRAS CATEGORIAS ─────────────────────────────────────────────────────
writeLines('
# Extension -- Otras categorias ocupacionales

> **Racionalidad:** S1-S2 establecen precision sobre asalariados. La confianza
> en cuenta propistas, patrones y otros se deduce de ese resultado.
> Se sigue la misma logica de embudo: primero solo ocupados (S3a), luego
> incluyendo desocupados potenciales segun ultimo empleo (S3b).

## S3a: Solo ocupados

```{r s3a_global}
tab_cat_global %>%
  mutate(n_total   =format(n_total,   big.mark=","),
         n_formal  =format(n_formal,  big.mark=","),
         n_informal=format(n_informal,big.mark=","),
         tasa_formal=paste0(round(tasa_formal*100,1),"%")) %>%
  rename(Categoria=cat_simple,`N total`=n_total,
         `N formal`=n_formal,`N informal`=n_informal,
         `Tasa formal (Cal.)`=tasa_formal) %>%
  kable(format="html", align=c("l","r","r","r","r"),
        caption=paste0("S3a: Formalidad por categoria -- solo ocupados (",
                       LBL_CAL_OCUP, ")")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  row_spec(which(tab_cat_global$cat_simple=="Asalariado"),
           bold=TRUE, background="#d4edda")
```

```{r s3a_serie, fig.height=3.7}
trim_ids_cat <- sort(unique(serie_cat$periodo_id))
n_trim_cat   <- length(trim_ids_cat)
idx_obs_cat  <- which(trim_ids_cat == TRIMESTRES_FORMALIDAD[1])

p_s3a_serie <- serie_cat %>%
  filter(cat_simple %in% cats_orden) %>%
  mutate(cat_simple=factor(cat_simple, levels=cats_orden)) %>%
  ggplot(aes(x=periodo_id, y=tasa, color=cat_simple, group=cat_simple)) +
  annotate("rect", xmin=idx_obs_cat-0.5, xmax=n_trim_cat+0.5,
           ymin=-Inf, ymax=Inf, fill="#f39c12", alpha=0.08) +
  geom_line(linewidth=0.9) + geom_point(size=1.6) +
  scale_color_manual(values=colores_cat, name=tr("Categoria")) +
  scale_y_continuous(labels=percent_format(accuracy=1)) +
  scale_x_discrete(breaks=trim_ids_cat[seq(1,n_trim_cat,by=4)]) +
  tr_labs(title="S3a: Tasa de formalidad por categoria -- solo ocupados",
       subtitle=paste0("Umbral ", LBL_CAL_OCUP, " | Zona sombreada = trimestres observados"),
       x=NULL, y="Tasa de formalidad") +
  theme_paper() +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=7),
        legend.position="bottom")
guardar_figura(p_s3a_serie, DIR_FIGURAS_08B_SLS, "s3a_serie", 5)
p_s3a_serie
```

```{r s3a_comp, fig.height=3.7}
colores_cond <- setNames(c(COL_FORMAL, COL_INFORMAL), tr(c("Formal","Informal")))
p_s3a_comp <- comp_cat_trim %>%
  filter(cat_simple %in% cats_orden) %>%
  mutate(cat_simple=factor(cat_simple, levels=cats_orden),
         condicion=tr(condicion)) %>%
  ggplot(aes(x=periodo_id, y=pct, fill=condicion)) +
  geom_col(width=0.85) +
  facet_wrap(~cat_simple, ncol=2) +
  scale_fill_manual(values=colores_cond, name=NULL) +
  scale_y_continuous(labels=percent_format(accuracy=1)) +
  tr_labs(title="S3a: Composicion formal/informal por categoria -- solo ocupados",
       subtitle=paste0("Umbral ", LBL_CAL_OCUP), x=NULL, y="Proporcion") +
  scale_x_discrete(breaks=trim_ids_cat[seq(1, n_trim_cat, by=3)]) +
  theme_paper() +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=6),
        strip.text=element_text(face="bold"),
        legend.position="bottom")
guardar_figura(p_s3a_comp, DIR_FIGURAS_08B_SLS, "s3a_comp", 6)
p_s3a_comp
```

## S3b: Incluyendo desocupados potenciales (por ultimo empleo)

> Los desocupados llevan `categoria_ocupacional` de su ultimo empleo (coalesce <=3
> anios para quienes tienen experiencia reciente). Al incluirlos, el universo crece
> y la tasa formal de cada categoria se ve afectada por el perfil de los desocupados
> de ese sector.

```{r s3b_global}
tab_cat_global_pea %>%
  mutate(n_total =format(n_total, big.mark=","),
         n_ocup  =format(n_ocup,  big.mark=","),
         n_desoc =format(n_desoc, big.mark=","),
         pct_desoc=paste0(pct_desoc,"%"),
         tasa_formal=paste0(round(tasa_formal*100,1),"%")) %>%
  rename(Categoria=cat_simple, `N total`=n_total,
         `N ocupados`=n_ocup, `N desoc. pot.`=n_desoc,
         `% desoc.`=pct_desoc, `Tasa formal`=tasa_formal) %>%
  kable(format="html", align=c("l","r","r","r","r","r"),
        caption="S3b: Formalidad por categoria -- ocupados + desocupados potenciales") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  row_spec(which(tab_cat_global_pea$cat_simple=="Asalariado"),
           bold=TRUE, background="#d4edda")
```

```{r s3b_delta}
tab_cat_global %>%
  select(cat_simple, tasa_ocup=tasa_formal) %>%
  left_join(tab_cat_global_pea %>% select(cat_simple, tasa_pea=tasa_formal),
            by="cat_simple") %>%
  mutate(delta     =round((tasa_pea-tasa_ocup)*100,2),
         tasa_ocup =paste0(round(tasa_ocup*100,1),"%"),
         tasa_pea  =paste0(round(tasa_pea *100,1),"%"),
         delta_fmt =paste0(ifelse(delta>=0,"+",""),delta," pp")) %>%
  select(-delta) %>%
  rename(Categoria=cat_simple,
         `Tasa solo ocup.`=tasa_ocup,
         `Tasa + desoc. pot.`=tasa_pea,
         `Impacto (pp)`=delta_fmt) %>%
  kable(format="html", align=c("l","r","r","r"),
        caption="S3: Impacto de incluir desocupados potenciales por categoria") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  column_spec(4, bold=TRUE, background="#fff3cd")
```

```{r s3b_serie, fig.height=3.7}
serie_comp_cat <- bind_rows(
  serie_cat     %>% mutate(universo=tr("Solo ocupados")),
  serie_cat_pea %>% select(periodo_id,cat_simple,tasa) %>%
    mutate(universo=tr("Ocupados + Desoc. pot."))
) %>% filter(cat_simple %in% cats_orden) %>%
  mutate(cat_simple=factor(cat_simple, levels=cats_orden))

trim_ids_s3b <- sort(unique(serie_comp_cat$periodo_id))
n_s3b        <- length(trim_ids_s3b)
idx_obs_s3b  <- which(trim_ids_s3b == TRIMESTRES_FORMALIDAD[1])

p_s3b <- ggplot(serie_comp_cat,
       aes(x=periodo_id, y=tasa, color=universo, linetype=universo, group=universo)) +
  annotate("rect", xmin=idx_obs_s3b-0.5, xmax=n_s3b+0.5,
           ymin=-Inf, ymax=Inf, fill="#f39c12", alpha=0.08) +
  geom_line(linewidth=0.9) + geom_point(size=1.4) +
  facet_wrap(~cat_simple, ncol=2, scales="free_y") +
  scale_color_manual(
    values=setNames(c(COL_SLS, PAL_DESCRIPTIVO[3]),
                    tr(c("Solo ocupados", "Ocupados + Desoc. pot."))),
    name=NULL) +
  scale_linetype_manual(
    values=setNames(c("solid","dashed"),
                    tr(c("Solo ocupados", "Ocupados + Desoc. pot."))),
    name=NULL) +
  scale_y_continuous(labels=percent_format(accuracy=1)) +
  scale_x_discrete(breaks=trim_ids_s3b[seq(1,n_s3b,by=4)]) +
  tr_labs(title="S3b: Tasa de formalidad por categoria -- ocupados vs. PEA",
       subtitle=paste0("Umbral ", LBL_CAL_OCUP, " | Escala libre por categoria"),
       x=NULL, y="Tasa de formalidad") +
  theme_paper() +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=6),
        strip.text=element_text(face="bold"),
        legend.position="bottom")
guardar_figura(p_s3b, DIR_FIGURAS_08B_SLS, "s3b", 7)
p_s3b
```

---
', con)

# ── S4: SERIES COMPLETAS ─────────────────────────────────────────────────────
writeLines('
# Series temporales completas

> **Tres universos progresivos:** la confianza en cada expansion descansa en S1-S3.
> Series de todos los ocupados, de la PEA y de edad: umbral de la regla de todos los ocupados (**`r LBL_CAL_OCUP`**).
> La serie publicada del bloque no asalariado usa el umbral vigente (`r LBL_CAL`, `r e08f_regla_txt`, S1e).

## `r LBL_YOUDEN`

```{r s4_youden, fig.height=3.7}
trim_ids    <- sort(unique(serie_ocupados$periodo_id))
n_trim      <- length(trim_ids)
idx_ini_obs <- which(trim_ids == TRIMESTRES_FORMALIDAD[1])

series_youden <- bind_rows(
  serie_ocupados %>% select(periodo_id, tasa=tasa_youden)      %>% mutate(serie=tr("Ocupados")),
  serie_pea      %>% select(periodo_id, tasa=tasa_youden)      %>% mutate(serie=tr("PEA")),
  serie_edad     %>% select(periodo_id, tasa=tasa_youden)      %>% mutate(serie=tr("Edad 18-60"))
) %>% mutate(serie=factor(serie, levels=tr(c("Ocupados","PEA","Edad 18-60"))))

p_s4_youden <- ggplot(series_youden,
       aes(x=periodo_id, y=tasa, color=serie, linetype=serie,
           linewidth=serie, shape=serie, group=serie)) +
  annotate("rect", xmin=idx_ini_obs-0.5, xmax=n_trim+0.5,
           ymin=-Inf, ymax=Inf, fill="#f39c12", alpha=0.08) +
  geom_line() + geom_point(size=1.6) +
  scale_color_manual(
    values=setNames(rep(COL_SLS, 3), tr(c("Ocupados","PEA","Edad 18-60"))),
    name=tr("Universo")) +
  scale_linetype_manual(values=linetypes_series, name=tr("Universo")) +
  scale_linewidth_manual(values=linewidths_series, name=tr("Universo")) +
  scale_shape_manual(values=shapes_series, name=tr("Universo")) +
  scale_y_continuous(labels=percent_format(accuracy=0.1), limits=c(0,NA)) +
  scale_x_discrete(breaks=trim_ids[seq(1,n_trim,by=4)]) +
  tr_labs(title=paste0("S4: Series de formalidad -- ", LBL_YOUDEN),
       subtitle=sprintf("Zona sombreada = %d trimestres desde el inicio de la ventana", n_trim - idx_ini_obs + 1L),
       x=NULL, y="Tasa de formalidad") +
  theme_paper() +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=7),
        legend.position="bottom")
guardar_figura(p_s4_youden, DIR_FIGURAS_08B_SLS, "s4_youden", 8)
p_s4_youden
```

## `r LBL_CAL_OCUP`

```{r s4_cal, fig.height=3.7}
series_cal <- bind_rows(
  serie_ocupados %>% select(periodo_id, tasa=tasa_calibracion) %>% mutate(serie=tr("Ocupados")),
  serie_pea      %>% select(periodo_id, tasa=tasa_calibracion) %>% mutate(serie=tr("PEA")),
  serie_edad     %>% select(periodo_id, tasa=tasa_calibracion) %>% mutate(serie=tr("Edad 18-60"))
) %>% mutate(serie=factor(serie, levels=tr(c("Ocupados","PEA","Edad 18-60"))))

p_s4_cal <- ggplot(series_cal,
       aes(x=periodo_id, y=tasa, color=serie, linetype=serie,
           linewidth=serie, shape=serie, group=serie)) +
  annotate("rect", xmin=idx_ini_obs-0.5, xmax=n_trim+0.5,
           ymin=-Inf, ymax=Inf, fill="#f39c12", alpha=0.08) +
  geom_line() + geom_point(size=1.6) +
  scale_color_manual(
    values=setNames(rep(COL_SLS, 3), tr(c("Ocupados","PEA","Edad 18-60"))),
    name=tr("Universo")) +
  scale_linetype_manual(values=linetypes_series, name=tr("Universo")) +
  scale_linewidth_manual(values=linewidths_series, name=tr("Universo")) +
  scale_shape_manual(values=shapes_series, name=tr("Universo")) +
  scale_y_continuous(labels=percent_format(accuracy=0.1), limits=c(0,NA)) +
  scale_x_discrete(breaks=trim_ids[seq(1,n_trim,by=4)]) +
  tr_labs(title=paste0("S4: Series de formalidad -- ", LBL_CAL_OCUP),
       subtitle=sprintf("Zona sombreada = %d trimestres desde el inicio de la ventana", n_trim - idx_ini_obs + 1L),
       x=NULL, y="Tasa de formalidad") +
  theme_paper() +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=7),
        legend.position="bottom")
guardar_figura(p_s4_cal, DIR_FIGURAS_08B_SLS, "s4_cal", 9)
p_s4_cal
```

## Tabla comparativa de universos (`r LBL_CAL_OCUP`)

```{r s4_tabla}
tab_series <- serie_ocupados %>%
  select(Trimestre=periodo_id, N_ocup=n, Ocupados=tasa_calibracion) %>%
  left_join(serie_pea  %>% select(periodo_id, N_pea=n, PEA=tasa_calibracion),
            by=c("Trimestre"="periodo_id")) %>%
  left_join(serie_edad %>% select(periodo_id, N_edad=n, Edad18_60=tasa_calibracion),
            by=c("Trimestre"="periodo_id")) %>%
  mutate(
    gap_pea  = round((PEA-Ocupados)*100,2),
    gap_edad = round((Edad18_60-Ocupados)*100,2),
    es_obs   = Trimestre %in% TRIM_OBS,
    N_ocup   = format(N_ocup, big.mark=","),
    N_pea    = format(N_pea,  big.mark=","),
    N_edad   = format(N_edad, big.mark=","),
    Ocupados  = paste0(round(Ocupados *100,1),"%"),
    PEA       = paste0(round(PEA      *100,1),"%"),
    Edad18_60 = paste0(round(Edad18_60*100,1),"%"),
    gap_pea   = paste0(ifelse(gap_pea >=0,"+",""),gap_pea, " pp"),
    gap_edad  = paste0(ifelse(gap_edad>=0,"+",""),gap_edad," pp")
  )

tab_series %>%
  select(Trimestre, N_ocup, Ocupados, N_pea, PEA, `Gap PEA`=gap_pea,
         N_edad, `Edad 18-60`=Edad18_60, `Gap Edad`=gap_edad) %>%
  kable(format="html", align=c("l","r","r","r","r","r","r","r","r"),
        caption=paste0("S4: Comparacion de universos -- Umbral calibracion (",
                       LBL_CAL_OCUP, ")")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=12) %>%
  row_spec(which(tab_series$es_obs), bold=TRUE, background="#fff3cd") %>%
  column_spec(c(6,9), bold=TRUE)
```

---
', con)

# ── S5: FORMALIDAD POTENCIAL ─────────────────────────────────────────────────
writeLines('
# Formalidad potencial

## Desocupados

```{r s5_desoc}
# HC documentado: theta_A medio desoc./obs. y pct_fuera no guardados en c08.
# Ver c08$nota_desocupados para contexto.
tibble(
  Metrica=c("N elegible","Tasa formal (Youden)",
            paste0("Tasa formal (Calibracion, ", LBL_CAL_OCUP, ")"),
            "Pred. fuera [0,1]","Nota estructural"),
  `Universo PEA`=c(
    fmt_n(n_desoc_pea),
    paste0(round(c08$universo_pea$tasa_formal_desocupados_youden*100,1),"%"),
    paste0(round(c08$universo_pea$tasa_formal_desocupados_cal   *100,1),"%"),
    paste0(round(c08$universo_pea$pct_pred_fuera_01,1),
           "% (vs. ", sprintf("%.1f%%", pct_fuera_01_test)," en test SLS)"),
    "SLS no garantiza acotamiento OOS. Clipping pmax/pmin aplicado."
  )
) %>%
  kable(format="html", align=c("l","r"),
        caption="Desocupados: formalidad potencial (SLS)") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  row_spec(4, background="#fdebd0") %>%
  row_spec(5, background="#f8f9fa")
```

> `r c08$nota_desocupados`
>
> **Advertencia:** alta proporcion de predicciones fuera de [0,1] en desocupados.
> Extrapola fuera del soporte del entrenamiento (kappa). El GLM es mas apropiado
> para este subgrupo. Resultados con cautela.

## Inactivos 18-60

```{r s5_inact}
tibble(
  Metrica=c("N elegible","Tasa formal (Youden)",
            paste0("Tasa formal (Calibracion, ", LBL_CAL_OCUP, ")")),
  Valor=c(
    fmt_n(c08$n_solo_edad),
    paste0(round(c08$universo_edad$tasa_formal_inactivos_youden*100,1),"%"),
    paste0(round(c08$universo_edad$tasa_formal_inactivos_cal   *100,1),"%")
  )
) %>%
  kable(format="html", align=c("l","r"),
        caption="Inactivos 18-60: formalidad potencial") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE)
```

> `r c08$nota_inactivos`

---
', con)

# ── S6: COBERTURA ────────────────────────────────────────────────────────────
writeLines('
# Cobertura del Backcasting

## Universo PEA

```{r s6_cob_graf, fig.height=3.7}
tipos_orden <- tr(c("Observado","Backcasting","Desoc. potencial formal","No aplica","Sin theta"))
colores_tipos <- setNames(
  c(COL_OBSERVADO, COL_SLS, PAL_DESCRIPTIVO[3], COL_BANDA, PAL_DESCRIPTIVO[5]),
  tipos_orden
)

p_s6 <- cob_pea %>%
  mutate(tipo_label=tr(tipo_label)) %>%
  mutate(tipo_label=factor(tipo_label, levels=tipos_orden)) %>%
  ggplot(aes(x=periodo_id, y=n/1e3, fill=tipo_label)) +
  geom_col(width=0.8) +
  scale_fill_manual(values=colores_tipos, name=NULL) +
  scale_y_continuous(labels=comma_format(suffix=" k")) +
  tr_labs(title="Cobertura por tipo de estimacion -- Universo PEA",
       subtitle="Observaciones por trimestre (miles)", x=NULL, y="Obs (miles)") +
  scale_x_discrete(breaks = function(x) x[seq(1, length(x), by = 2)]) +
  theme_paper() +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=7),
        legend.position="bottom")
guardar_figura(p_s6, DIR_FIGURAS_08B_SLS, "s6_cob", 10)
p_s6
```

```{r s6_tab_pea}
# Computado desde c08$universo_pea$resumen_tipos (no HC)
tipos_lbl_pea <- c(
  "Backcasting"         = "Backcasting",
  "Observado"           = "Observado",
  "Potencial_desocupado"= "Desoc. potencial formal",
  "No_aplica"           = "No aplica",
  "Sin_theta"           = "Sin theta"
)
orden_pea <- c("Backcasting","Observado","Potencial_desocupado","No_aplica","Sin_theta")

tab_pea <- c08$universo_pea$resumen_tipos %>%
  filter(tipo_estimacion_pea %in% names(tipos_lbl_pea)) %>%
  mutate(
    Tipo   = factor(tipos_lbl_pea[tipo_estimacion_pea],
                    levels = tipos_lbl_pea[orden_pea]),
    N      = fmt_n(n),
    pct_fmt= ifelse(n < 50, "~0%", paste0(round(pct, 1), "%")),
    tasa_y = ifelse(is.nan(tasa_formal_youden), "---",
                    paste0(round(tasa_formal_youden, 1), "%")),
    tasa_c = ifelse(is.nan(tasa_formal_cal), "---",
                    paste0(round(tasa_formal_cal, 1), "%")),
    # D-100: la columna vigente sobre los ocupados del bloque de cada tipo (NA fuera del bloque)
    tasa_b = ifelse(is.na(tasa_formal_cal_bloque), "---",
                    paste0(round(tasa_formal_cal_bloque, 1), "%"))
  ) %>%
  arrange(Tipo) %>%
  select(Tipo, N, `% panel`=pct_fmt,
         `Tasa formal (Youden)`=tasa_y, `Tasa formal (Cal.)`=tasa_c,
         `Tasa formal bloque (Cal. vigente)`=tasa_b)
names(tab_pea)[5] <- paste0("Tasa formal (", LBL_CAL_OCUP, ")")
names(tab_pea)[6] <- paste0("Tasa formal bloque no asalariado (", LBL_CAL, ")")

tab_pea %>%
  kable(format="html", align=c("l","r","r","r","r","r"),
        caption="Distribucion por tipo -- Universo PEA") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  row_spec(1:2, bold=TRUE, background="#d4edda") %>%
  row_spec(3, background="#fff3cd")
```

## Universo Edad 18-60

```{r s6_tab_edad}
# Computado desde c08$universo_edad$resumen_tipos (no HC)
tipos_lbl_edad <- c(
  "Backcasting"         = "Backcasting",
  "Observado"           = "Observado",
  "Potencial_desocupado"= "Desoc. potencial formal",
  "Potencial_inactivo"  = "Inactivo potencial formal",
  "No_aplica"           = "No aplica",
  "Sin_theta"           = "Sin theta"
)
orden_edad <- c("Backcasting","Observado","Potencial_desocupado",
                "Potencial_inactivo","No_aplica","Sin_theta")

tab_edad <- c08$universo_edad$resumen_tipos %>%
  filter(tipo_estimacion_edad %in% names(tipos_lbl_edad)) %>%
  mutate(
    Tipo   = factor(tipos_lbl_edad[tipo_estimacion_edad],
                    levels = tipos_lbl_edad[orden_edad]),
    N      = fmt_n(n),
    pct_fmt= paste0(round(pct, 1), "%"),
    tasa_y = ifelse(is.nan(tasa_formal_youden), "---",
                    paste0(round(tasa_formal_youden, 1), "%")),
    tasa_c = ifelse(is.nan(tasa_formal_cal), "---",
                    paste0(round(tasa_formal_cal, 1), "%"))
  ) %>%
  arrange(Tipo) %>%
  select(Tipo, N, `% panel`=pct_fmt,
         `Tasa formal (Youden)`=tasa_y, `Tasa formal (Cal.)`=tasa_c)

tab_edad %>%
  kable(format="html", align=c("l","r","r","r","r"),
        caption="Distribucion por tipo -- Universo Edad 18-60") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE) %>%
  row_spec(1:2, bold=TRUE, background="#d4edda") %>%
  row_spec(3:4, background="#fff3cd")
```

---
', con)

# ── S7: NOTAS METODOLOGICAS ──────────────────────────────────────────────────
writeLines('
# Notas Metodologicas

## `r if (e08f_regla_A) "Tres" else "Dos"` umbrales de clasificacion

> `r c08$nota_calibracion`

## [LN4] Predicciones fuera de [0,1] -- propiedad estructural del SLS

> **Esta seccion es especifica del SLS.** El GLM (binomial) garantiza predicciones en [0,1]
> por construccion. El LPM es lineal y puede extrapolar fuera, pero en menor medida.
> El SLS (Sequential Least Squares, Horrace & Oaxaca 2003) garantiza acotamiento en
> el subconjunto de entrenamiento kappa, pero NO fuera de muestra.

```{r s7_pred}
tibble(
  Contexto=c(
    paste0("kappa (train SLS",
           if (!is.null(c08$n_kappa_train)) paste0(", ", fmt_n(c08$n_kappa_train), " obs") else "",
           ") -- acotado por construccion"),
    paste0("Test set 07a (SLS, ", fmt_n(c07a$n_test), " obs) -- benchmark OOS"),
    paste0("Observados backcasting (", fmt_n(sum(comp_trim$n)), " obs)"),
    paste0("PEA completa -- union (", fmt_n(c08$n_union), " obs)")
  ),
  `% fuera [0,1]`=c(
    "0.00%",
    sprintf("%.2f%%", pct_fuera_01_test),
    sprintf("%.1f%%", pct_fuera_01_obs_back),
    paste0(round(c08$pct_pred_fuera_01_union,1),"%")
  ),
  Nota=c(
    "Garantia del algoritmo SLS",
    "c07a$pct_pred_fuera_01 (benchmark HANDOFF)",
    "Referencia correcta para el paper (calculado desde panel)",
    "Incluye desocupados y backcasting historico"
  )
) %>%
  kable(format="html", align=c("l","r","l"),
        caption="[LN4] Predicciones fuera de [0,1] en distintos contextos (SLS)") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=TRUE) %>%
  row_spec(1, bold=TRUE, background="#d4edda") %>%
  row_spec(3, bold=TRUE, background="#fff3cd") %>%
  row_spec(4, background="#fdebd0")
```

> **Interpretacion:** el incremento de 0% (kappa) al valor OOS (test) y al backcasting
> completo no es degradacion del modelo. Refleja que el panel historico incluye perfiles
> de theta_A fuera del soporte del subconjunto kappa. Los desocupados son el driver
> principal (theta_A alto + beta negativo de theta_A). Clipping pmax(0, pmin(1, pred))
> aplicado en todas las clasificaciones. Ref: Horrace & Oaxaca (2003).

## AUC backcasting vs. AUC test 07a

AUC backcasting (**`r sprintf("%.4f", c08$auc_global_train)`**) < test SLS (**`r sprintf("%.4f", auc_test_c07a)`**).
No es degradacion: el AUC test se calcula sobre el split 80/20 dentro de los `r N_TRIMESTRES_TRAINING` trimestres
de entrenamiento (sin ponderar). El AUC backcasting se calcula sobre los
`r fmt_n(sum(comp_trim$n))` Observados del panel completo.

## Limitaciones

```{r s7_limit}
tibble(
  ID=paste0("L",1:5),
  Limitacion=c(e08f_l1[["lim"]],"Desocupados -- extrapolacion masiva",
               "Inactivos -- imputacion laboral",
               "Pred. fuera [0,1] (SLS -- sin garantia OOS)",
               "Clustering EPH"),
  Detalle=c(
    e08f_l1[["det"]],
    paste0("SLS: pred. fuera [0,1] en desocupados structuralmente alta (",
           round(c08$universo_pea$pct_pred_fuera_01, 1),"%). ",
           "Causa: theta_A de desocupados fuera del soporte de kappa. ",
           "GLM mas apropiado para este subgrupo."),
    "Variables laborales imputadas con moda del training. Tasa refleja theta+educacion+demografia.",
    paste0("SLS garantiza [0,1] solo en kappa. OOS: clipping aplicado. ",
           "Backcasting completo: ", round(c08$pct_pred_fuera_01_union,1), "% fuera. ",
           "Ref: Horrace & Oaxaca (2003)."),
    "Mismo hogar (codusu) hasta 2 veces en training. Corregido con foldid (CV) y vcovCL (OLS) en 07b."
  )
) %>%
  kable(format="html", align=c("c","l","l"),
        caption="Limitaciones metodologicas del backcasting SLS") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=TRUE, font_size=12) %>%
  column_spec(3, width="40em")
```

---
', con)

# ── CONCLUSION ────────────────────────────────────────────────────────────────
writeLines('
# Conclusion {.unnumbered}

El backcasting SLS aplica el modelo 07b (post-LASSO Sequential Least Squares) al panel
completo `r e08f_rango_panel` (`r fmt_n(c08$n_union)` obs elegibles). El reporte construye
confianza en cuatro escalones:

**S1** valida en los `r N_TRIMESTRES_TRAINING` trimestres de la ventana. La serie de ocupados (`r LBL_CAL_OCUP`) tiene delta
`r sprintf("%.2f pp", mean(abs(comp_s1$delta_ocup_pp)))` promedio respecto a la tasa
observada; al ampliar a PEA el delta sube a
`r sprintf("%.2f pp", mean(abs(comp_s1$delta_pea_pp)))` por el efecto dilutivo de
los desocupados potenciales
(`r round(mean(comp_s1$pct_desoc_pea),1)`% del universo PEA en training, tasa formal `r num_coma(e08f_tasa_desoc_cal, 1)`%).
En el bloque no asalariado (S1e, `r LBL_CAL`, `r e08f_regla_txt`) el delta absoluto medio es
`r paste(sprintf("%.2f pp (%s)", e08f_val_bloque_res$mae_pp, tolower(e08f_val_bloque_res$tramo)), collapse = " y ")`.

**S2** verifica coherencia historica sobre asalariados con la metodologia anterior:
correlacion `r sprintf("%.4f", met_total$corr)` (serie completa) y
`r sprintf("%.4f", met_sin_p$corr)` (sin pandemia COVID), MAE
`r sprintf("%.2f pp", met_total$mae)` y
`r sprintf("%.2f pp", met_sin_p$mae)` respectivamente.

**S3** extiende a cuenta propia, patron y otros con la misma logica de embudo.

**S4** presenta las tres series completas con el umbral de la regla de todos los ocupados (`r LBL_CAL_OCUP`);
la serie del bloque no asalariado usa el umbral vigente (`r LBL_CAL`, `r e08f_regla_txt`).

**[LN4]** Propiedad SLS: acotamiento garantizado en kappa (0%), esperado ~`r sprintf("%.1f%%", pct_fuera_01_test)` OOS
(test), observado `r sprintf("%.1f%%", pct_fuera_01_obs_back)` en Observados y
`r round(c08$pct_pred_fuera_01_union,1)`% en backcasting completo.
Clipping pmax/pmin aplicado en todas las clasificaciones.

**Siguiente paso:** e08i -- Reporte variable hibrida (SLS).
', con)

close(con)
cat("   [OK] Rmd escrito:", rmd_temp, "\n\n")


# 🪫 4. RENDER HTML -------------------------------------------------------------
cat("-- 4. Renderizando HTML -----------------------------------------------\n")

rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_08B_HTML,
  quiet       = TRUE,
  envir       = environment()
)
unlink(rmd_temp)
cat("   [OK] HTML generado:", PATH_08B_HTML, "\n\n")


# 🪫 5. GENERAR TXT PARA EL PAPER -----------------------------------------------
cat("-- 5. Generando TXT para el paper ------------------------------------\n")

LBL_CAL_TXT      <- sprintf("Cal.%.3g", UMBRAL_CAL)       # para uso fuera del chunk Rmd
LBL_CAL_OCUP_TXT <- sprintf("Cal.%.3g", UMBRAL_CAL_OCUP)  # D-100: series de todos los ocupados

txt_lines <- c(
  "# =================================================================",
  "# NOTAS PARA EL PAPER -- Backcasting SLS",
  paste0("# Generado: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "# Script:   e08f_reporte_backcasting_SLS.R (Capa 5)",
  "# =================================================================",
  "",
  "## MODELO APLICADO",
  paste0("Modelo origen:       ", c08$modelo_origen),
  paste0("Tipo modelo:         ", c08$tipo_modelo),
  paste0("N coefs (lm):        ", c08$n_coefs_lm),
  paste0("Umbral Youden:       ", sprintf("%.4f", c08$umbral_youden)),
  paste0("Umbral calibracion:  ", sprintf("%.4f", c08$umbral_calibracion),
         " (", e08f_regla_txt, ", ", e08f_pob_vig, ", ", e08f_n_trim_tau, " trimestres)"),
  paste0("Umbral cal. t. ocup.:", sprintf("%.4f", UMBRAL_CAL_OCUP),
         " (regla de todos los ocupados; series de ocupados, PEA, edad y categorias)"),
  paste0("AUC-ROC test 07a (LASSO SLS): ", sprintf("%.4f (c07a$auc_test)", auc_test_c07a)),
  paste0("Pred fuera [0,1] test: ", sprintf("%.2f%% (c07a$pct_pred_fuera_01)", pct_fuera_01_test)),
  "",
  "## COBERTURA BACKCASTING",
  paste0("N panel total:       ", fmt_n(c08$n_panel_total)),
  paste0("N elegible PEA:      ", fmt_n(c08$universo_pea$n_elegible)),
  paste0("N elegible Edad:     ", fmt_n(c08$universo_edad$n_elegible)),
  paste0("N union:             ", fmt_n(c08$n_union)),
  paste0("N solo PEA:          ", fmt_n(c08$n_solo_pea)),
  paste0("N solo Edad (inact): ", fmt_n(c08$n_solo_edad)),
  paste0("N ambos:             ", fmt_n(c08$n_ambos)),
  "",
  paste0("## VALIDACION S1 -- Ocupados (", N_TRIMESTRES_TRAINING, " trims de la ventana, ", LBL_CAL_OCUP_TXT, ")"),
  paste0("AUC global:           ", sprintf("%.4f", c08$auc_global_train)),
  paste0("MAE global:           ", sprintf("%.4f", c08$mae_global_train)),
  paste0("F1 (Cal.):            ", sprintf("%.4f", c08$metricas_calibracion$f1), " (", e08f_pob_vig, ")"),
  paste0("MCC (Cal.):           ", sprintf("%.4f", c08$metricas_calibracion$mcc), " (", e08f_pob_vig, ")"),
  paste0("Delta max (Cal.):     ", sprintf("%.2f pp", c08$metricas_calibracion$delta_max_pp), " (", e08f_pob_vig, ")"),
  if (e08f_regla_A) c(
    paste0("F1 (Cal. t. ocup.):   ", sprintf("%.4f", f1_cal_b)),
    paste0("MCC (Cal. t. ocup.):  ", sprintf("%.4f", mcc_cal_b)),
    paste0("Delta max (Cal. t.o.):", sprintf("%.2f pp", delta_cal_b))),
  paste0("Delta ocup. prom.:    ", sprintf("%.2f pp", mean(abs(comp_s1$delta_ocup_pp)))),
  paste0("Delta PEA prom.:      ", sprintf("%.2f pp", mean(abs(comp_s1$delta_pea_pp)))),
  paste0("% desoc. en PEA:      ", sprintf("%.1f%%", mean(comp_s1$pct_desoc_pea))),
  paste0("Pred fuera [0,1] union: ", sprintf("%.1f%%", c08$pct_pred_fuera_01_union)),
  paste0("Pred fuera [0,1] kappa: 0.00%  (garantia SLS)"),
  paste0("Pred fuera [0,1] test:  ", sprintf("%.2f%%", pct_fuera_01_test),
         "  (c07a$pct_pred_fuera_01)"),
  "",
  paste0("## VALIDACION S1e -- Bloque no asalariado (", LBL_CAL_TXT, ", ", e08f_regla_txt, ")"),
  sprintf("%s: %s obs | obs %.2f%% | clase %.2f%% | delta %+.2f pp | %s",
          e08f_val_bloque$periodo_id, fmt_n(e08f_val_bloque$n), e08f_val_bloque$tasa_obs * 100,
          e08f_val_bloque$tasa_pred * 100, e08f_val_bloque$delta_pp, e08f_val_bloque$tramo),
  sprintf("%s: %d trims | delta medio %+.2f pp | abs. medio %.2f pp | abs. max %.2f pp",
          e08f_val_bloque_res$tramo, e08f_val_bloque_res$n_trim, e08f_val_bloque_res$sesgo_pp,
          e08f_val_bloque_res$mae_pp, e08f_val_bloque_res$max_pp),
  "",
  "## S1d METRICAS POR UMBRAL",
  paste0("  [fuente sens/esp Youden: c07b$metricas_clf]"),
  "                     Youden       Calibracion",
  paste0("Umbral:              ",
         sprintf("%.4f", c08$umbral_youden), "       ",
         sprintf("%.4f", c08$umbral_calibracion)),
  paste0("Accuracy:            ", acc_youden, "%       ", acc_cal, "%"),
  paste0("Sensibilidad:        ", sens_youden, "%       ", sens_cal, "%"),
  paste0("Especificidad:       ", esp_youden, "%       ", esp_cal, "%"),
  paste0("F1:                  ", sprintf("%.4f", f1_youden), "       ", sprintf("%.4f", f1_cal)),
  paste0("MCC:                 ", sprintf("%.4f", mcc_youden), "       ", sprintf("%.4f", mcc_cal)),
  paste0("Delta max tasa:      ", delta_youden, " pp      ", delta_cal, " pp"),
  paste0("  [Calibracion: ", e08f_pob_vig, ", ", e08f_regla_txt, "]"),
  if (e08f_regla_A) c(
    paste0("  Regla de todos los ocupados (", sprintf("%.4f", UMBRAL_CAL_OCUP), "): Acc ", acc_cal_b,
           "% | Sens ", sens_cal_b, "% | Esp ", esp_cal_b, "% | F1 ", sprintf("%.4f", f1_cal_b),
           " | MCC ", sprintf("%.4f", mcc_cal_b), " | Delta max ", delta_cal_b, " pp")),
  "",
  "## COHERENCIA HISTORICA S2 -- Asalariados",
  paste0("Trims comparados:      ", met_total$n_trim),
  paste0("Trims pandemia:        ", n_trim_pandemia),
  paste0("Correlacion (total):   ", sprintf("%.4f", met_total$corr)),
  paste0("Correlacion (sin p.):  ", sprintf("%.4f", met_sin_p$corr)),
  paste0("MAE (total):           ", sprintf("%.2f pp", met_total$mae)),
  paste0("MAE (sin pand.):       ", sprintf("%.2f pp", met_sin_p$mae)),
  paste0("RMSE (total):          ", sprintf("%.2f pp", met_total$rmse)),
  paste0("RMSE (sin pand.):      ", sprintf("%.2f pp", met_sin_p$rmse)),
  paste0("Delta max (total):     ", sprintf("%.2f pp", met_total$max_delta)),
  paste0("Delta max (sin pand.): ", sprintf("%.2f pp", met_sin_p$max_delta)),
  "",
  paste0("## DESGLOSE CATEGORIA OCUPACIONAL (", LBL_CAL_OCUP_TXT, ")"),
  {
    tab_cat_global %>%
      mutate(linea=paste0(cat_simple,": tasa=",round(tasa_formal*100,1),
                          "%, N=",format(n_total, big.mark=","))) %>%
      pull(linea)
  },
  "",
  "## FORMALIDAD POTENCIAL",
  paste0("Desoc (PEA) N:       ", fmt_n(n_desoc_pea)),
  paste0("Desoc tasa (Youden): ",
         sprintf("%.1f%%", c08$universo_pea$tasa_formal_desocupados_youden*100)),
  paste0("Desoc tasa (Cal.):   ",
         sprintf("%.1f%%", c08$universo_pea$tasa_formal_desocupados_cal*100), " (", LBL_CAL_OCUP_TXT, ")"),
  paste0("Inact (Edad) N:      ", fmt_n(c08$n_solo_edad)),
  paste0("Inact tasa (Youden): ",
         sprintf("%.1f%%", c08$universo_edad$tasa_formal_inactivos_youden*100)),
  paste0("Inact tasa (Cal.):   ",
         sprintf("%.1f%%", c08$universo_edad$tasa_formal_inactivos_cal*100), " (", LBL_CAL_OCUP_TXT, ")"),
  "",
  "## [LN4] PREDICCIONES FUERA [0,1] -- SLS",
  "kappa (train):       0.00%  (acotamiento garantizado)",
  paste0("Test SLS (07a):      ", sprintf("%.2f%%", pct_fuera_01_test),
         "  (c07a$pct_pred_fuera_01)"),
  paste0("Observados back.:    ", sprintf("%.1f%%", pct_fuera_01_obs_back),
         "  (calculado desde panel)"),
  paste0("Union PEA:           ", sprintf("%.1f%%", c08$pct_pred_fuera_01_union)),
  "Ref: Horrace & Oaxaca (2003). Clipping pmax(0,pmin(1,pred)) aplicado.",
  "",
  "## AUC",
  paste0("AUC test 07a (LASSO):    ", sprintf("%.4f", auc_test_c07a),
         " (c07a$auc_test)"),
  paste0("AUC global back.:        ", sprintf("%.4f", c08$auc_global_train)),
  "",
  "## LIMITACIONES",
  paste0("L1: ", e08f_l1[["lim"]], " -- ", e08f_l1[["det"]]),
  paste0("L2: Desocupados -- pred fuera [0,1]: ",
         round(c08$universo_pea$pct_pred_fuera_01, 1), "%. GLM mas apropiado."),
  "L3: Inactivos -- variables laborales imputadas con moda training",
  paste0("L4: SLS: acotamiento garantizado solo en kappa. OOS: ",
         round(c08$pct_pred_fuera_01_union, 1), "%. Ref: Horrace & Oaxaca (2003)"),
  "L5: Clustering EPH corregido (foldid codusu CV + vcovCL OLS)",
  "",
  "## FIGURAS EXPORTADAS",
  paste0("Directorio: rdos/figuras/", basename(DIR_FIGURAS_08B_SLS), "/"),
  "01: s1a -- tasa obs vs estimada ocupados",
  "02: s1b -- tasa obs vs ocupados y PEA",
  "03: s1c -- descomposicion delta",
  "04: s2  -- coherencia historica asalariados",
  "05: s3a_serie -- series por categoria",
  "06: s3a_comp  -- composicion por categoria",
  "07: s3b -- categorias con desoc potenciales",
  "08: s4_youden -- series tres universos (Youden)",
  "09: s4_cal    -- series tres universos (Cal.)",
  "10: s6_cob    -- cobertura PEA por tipo",
  "11: s1e_bloque -- validacion del bloque no asalariado (D-100)",
  "",
  "## SIGUIENTE PASO",
  "e08i -- Reporte variable hibrida (SLS)"
)

writeLines(txt_lines, PATH_TXT_08B)
cat("   [OK] TXT generado:", PATH_TXT_08B, "\n\n")


# 📑 Checklist -----------------------------------------------------------------
cat("-- 6. Checklist de salidas -------------------------------------------\n")
cat("   [OK] HTML:", file.exists(PATH_08B_HTML), "\n")
cat("   [OK] TXT: ", file.exists(PATH_TXT_08B),  "\n")

n_pdfs <- length(list.files(DIR_FIGURAS_08B_SLS, pattern="\\.pdf$"))
cat(sprintf("   [OK] PDFs en figuras: %d/11\n", n_pdfs))

rm(list = c("panel","cob_pea","e08f_val_bloque","e08f_val_bloque_res",
            "serie_ocupados","serie_pea","serie_edad",
            "comp_trim","comp_s1",
            "serie_asal_vieja","serie_asal_back","serie_asal_comp",
            "panel_cat","panel_cat_pea",
            "tab_cat_global","tab_cat_global_pea",
            "comp_cat_trim","serie_cat","serie_cat_pea",
            "cols_ok","cols_necesarias"))
gc()

cat("\n===================================================================\n")
cat("SCRIPT 08b SLS COMPLETADO\n")
cat("  HTML:", basename(PATH_08B_HTML), "\n")
cat("  TXT: ", basename(PATH_TXT_08B),  "\n")
cat(sprintf("  PDFs: %d/11 en %s\n", n_pdfs, basename(DIR_FIGURAS_08B_SLS)))
cat("===================================================================\n")

toc()
