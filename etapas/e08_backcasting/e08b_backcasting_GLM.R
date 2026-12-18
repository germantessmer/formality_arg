# 🌟 e08b_backcasting_GLM.R 🌟 ####
# OBJETIVO: Aplicar modelo LASSO-GLM (07b base, sin interacciones) al panel
#           completo (1.79M obs, 2016T4–2025T3) para predecir formalidad donde
#           no está observada. Doble universo de backcasting:
#             _pea  → PEA (Ocupados + Desocupados) con θ
#             _edad → Población 18-60 años con θ (incluye inactivos)
#
# INPUTS:
#   DIR_DATOS     / 08_panel_formalidad_{LPM}.rds   ← base de 90 cols (input)
#   DIR_MODELOS   / e07f_modelo_lasso_{GLM}.rds       (cv.glmnet binomial)
#   DIR_MODELOS   / e07f_recipe_lasso_{GLM}.rds       (recipe prepped para bake)
#   DIR_CONTRATOS / e07f_contrato_lasso_{GLM}.rds    (vars seleccionadas)
#   DIR_CONTRATOS / e07g_contrato_postlasso_{GLM}.rds (umbral Youden = 0.5872)
#
# OUTPUTS:
#   DIR_DATOS     / 08_panel_formalidad_{GLM}.rds   (~100 cols, LPM + 10 GLM)
#   DIR_CONTRATOS / e08b_contrato_backcasting_{GLM}.rds
#   Con --variante interacciones (D-123; Paper 36, 14/12/2026): lee la receta, el LASSO y el GLM posterior de
#   e07i (PATH_07D_*), no escribe panel ni contrato base, escribe PATH_08_CONTRATO_INTER_GLM (tasa por
#   trimestre base contra interacciones) y sus controles van a DIR_CONTROLES/variante_interacciones.
#
# DIFERENCIAS CLAVE vs e08a_backcasting_LPM.R:
#   - Panel INPUT es el panel LPM (90 cols), NO 06_theta_predichos.rds
#   - tipo_estimacion_pea/edad NO se recrean (LN1 — ya existen del LPM)
#   - predict(..., type = "response") → probabilidades en [0,1] nativas (L63)
#   - NO se necesita clipping: flag_pred siempre FALSE (LN3)
#   - 10 columnas nuevas con sufijo _{SUFIJO} (sin tipo_estimacion, sin cols aux)
#   - umbral Youden = 0.5872 (hardcodeado; fuente primaria: c07b$umbral_youden)
#   - Desocupados: GLM es más apropiado que LPM (no hay extrapolación fuera [0,1])
#
# LECCIONES APLICADAS: 26 (MCC as.numeric), 38 (%||%), 44 (c07b$umbral[1]),
#   45 (theta_A/B → theta_A_mA/B_mA), 56 (motor Rmd), 58 (MCC N>50k as.numeric),
#   61 (step_normalize na_rm=TRUE), 63 (type="response"), 65 (gsub 4 barras),
#   LN1 (no recrear tipo_estimacion), LN2 (umbral cal en 08), LN3 (flag FALSE),
#   LN4 (no mencionar pred fuera [0,1] en reportes)
#
# TIEMPO ESTIMADO: ~3-5 min (bake 1.3M obs + predict sparse binomial)


# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(tidymodels)
  library(glmnet)
  library(Matrix)
  library(pROC)
  library(tictoc)
})


# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "fuera_muestra.R"))   # D-098: fuera de muestra por trimestre (ESPEC §5.3)
source(here::here("lib", "regla_hibrida.R"))   # D-100: bloque_predicho() e hibrida_regla()
source(here::here("lib", "posterior.R"), encoding = "UTF-8")   # D-105: predecir_posterior(), verificar_ajuste()

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b


# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e08b Backcasting GLM")
start_time <- Sys.time()
cat("═══════════════════════════════════════════════════════════════════\n")
cat("SCRIPT 08 — BACKCASTING DE FORMALIDAD LABORAL (GLM)\n")
cat("Doble universo: PEA (_pea) + Edad 18-60 (_edad)\n")
cat("Inicio:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("═══════════════════════════════════════════════════════════════════\n\n")

set.seed(SEED_GLOBAL)


# 🔑 Paths locales -------------------------------------------------------------
# ── Constantes ────────────────────────────────────────────────────────────────
SUFIJO     <- SUFIJO_MODELO_GLM   # e.g. "GLM4T" — definido en parametros.R
EDAD_MIN   <- BACKCAST_EDAD_MIN
EDAD_MAX   <- BACKCAST_EDAD_MAX
ID_VAR     <- "id_individuo_hist"

NIVELES_VALIDOS <- c("Formal oficial", "Informal oficial")

# Umbral Youden — leído desde contrato (fuente primaria: c07b$umbral_youden)
# La variable UMBRAL_YOUDEN_HARDCODE se elimina; el umbral se extrae post-readRDS.
# Ver sección [1] más abajo.

# Labels que indican "no aplica" en variables laborales → convertir a NA
# para que step_impute_mode del recipe las impute con la moda del training
# LABELS_NO_APLICA: config/parametros.R §12 (D-105, DP-8)

# ── Nombres dinámicos de columnas de predicción ─────────────────────────────
COL_PROB_RAW_PEA   <- paste0("prob_formal_raw_", SUFIJO, "_pea")
COL_PROB_PEA       <- paste0("prob_formal_", SUFIJO, "_pea")
COL_CLASE_PEA      <- paste0("formalidad_clase_", SUFIJO, "_pea")
COL_FLAG_PEA       <- paste0("flag_pred_", SUFIJO, "_pea")
COL_CLASE_CAL_PEA  <- paste0("formalidad_clase_cal_", SUFIJO, "_pea")
COL_PROB_RAW_EDAD  <- paste0("prob_formal_raw_", SUFIJO, "_edad")
COL_PROB_EDAD      <- paste0("prob_formal_", SUFIJO, "_edad")
COL_CLASE_EDAD     <- paste0("formalidad_clase_", SUFIJO, "_edad")
COL_FLAG_EDAD      <- paste0("flag_pred_", SUFIJO, "_edad")
COL_CLASE_CAL_EDAD <- paste0("formalidad_clase_cal_", SUFIJO, "_edad")
# D-100 (DD-3, DD-7): gemela con el τ de todos los ocupados (universo PEA), y la híbrida con su origen,
# escritas para todas las filas del panel. Carácter, como las demás columnas de clase.
COL_CLASE_CAL_OCUP_PEA <- paste0("formalidad_clase_cal_ocup_", SUFIJO, "_pea")
COL_HIBRIDA_PEA        <- paste0("formalidad_hibrida_", SUFIJO, "_pea")
COL_ORIGEN_HIBRIDA_PEA <- paste0("origen_hibrida_", SUFIJO, "_pea")

# Columnas LPM esperadas en el panel de entrada
COL_LPM_PROB_RAW_PEA  <- paste0("prob_formal_raw_", SUFIJO_MODELO_LPM, "_pea")
COL_LPM_PROB_PEA      <- paste0("prob_formal_", SUFIJO_MODELO_LPM, "_pea")
COL_LPM_CLASE_PEA     <- paste0("formalidad_clase_", SUFIJO_MODELO_LPM, "_pea")
COL_LPM_CLASE_CAL_PEA <- paste0("formalidad_clase_cal_", SUFIJO_MODELO_LPM, "_pea")
COL_LPM_FLAG_PEA      <- paste0("flag_pred_", SUFIJO_MODELO_LPM, "_pea")
COL_LPM_PROB_RAW_EDAD <- paste0("prob_formal_raw_", SUFIJO_MODELO_LPM, "_edad")
COL_LPM_PROB_EDAD     <- paste0("prob_formal_", SUFIJO_MODELO_LPM, "_edad")
COL_LPM_CLASE_EDAD    <- paste0("formalidad_clase_", SUFIJO_MODELO_LPM, "_edad")
COL_LPM_CLASE_CAL_EDAD <- paste0("formalidad_clase_cal_", SUFIJO_MODELO_LPM, "_edad")
COL_LPM_FLAG_EDAD     <- paste0("flag_pred_", SUFIJO_MODELO_LPM, "_edad")
COL_LPM_CLASE_CAL_OCUP_PEA <- paste0("formalidad_clase_cal_ocup_", SUFIJO_MODELO_LPM, "_pea")   # D-100
COL_LPM_HIBRIDA_PEA        <- paste0("formalidad_hibrida_", SUFIJO_MODELO_LPM, "_pea")          # D-100
COL_LPM_ORIGEN_HIBRIDA_PEA <- paste0("origen_hibrida_", SUFIJO_MODELO_LPM, "_pea")              # D-100

# ── Paths ─────────────────────────────────────────────────────────────────────
# Input base: panel LPM ya construido (90 cols con tipo_estimacion)
PATH_PANEL        <- file.path(DIR_DATOS,     paste0("08_panel_formalidad_", SUFIJO_MODELO_LPM, ".rds"))
PATH_MODELO       <- file.path(DIR_MODELOS,   paste0("e07f_modelo_lasso_",    SUFIJO, ".rds"))
PATH_RECIPE       <- file.path(DIR_MODELOS,   paste0("e07f_recipe_lasso_",    SUFIJO, ".rds"))
PATH_07A_CONTRATO <- file.path(DIR_CONTRATOS, paste0("e07f_contrato_lasso_", SUFIJO, ".rds"))
PATH_07B_CONTRATO <- file.path(DIR_CONTRATOS, paste0("e07g_contrato_postlasso_", SUFIJO, ".rds"))

PATH_PANEL_OUT    <- file.path(DIR_DATOS,     paste0("08_panel_formalidad_", SUFIJO, ".rds"))
PATH_CONTRATO_OUT <- file.path(DIR_CONTRATOS, paste0("e08b_contrato_backcasting_", SUFIJO, ".rds"))

# ── Variante por argumento (D-123; Paper 36, pedido de Germán del 14/12/2026) ──
# Rscript e08b_backcasting_GLM.R --variante interacciones: la misma retroproyección con la receta, el LASSO,
# el GLM posterior y el umbral de Youden de e07i. Calibración τ, regla híbrida y fuera de muestra corren igual.
# No escribe el panel ni el contrato base: escribe PATH_08_CONTRATO_INTER_GLM, la comparación por trimestre con
# la serie base (PATH_08_PANEL_GLM), y sus controles van a una subcarpeta (controles.csv queda como la referencia).
e08b_args     <- commandArgs(trailingOnly = TRUE)
e08b_i_var    <- match("--variante", e08b_args)
E08B_VARIANTE <- if (is.na(e08b_i_var)) "base" else e08b_args[e08b_i_var + 1L]
if (!E08B_VARIANTE %in% c("base", "interacciones"))
  stop("❌ e08b: --variante admite «interacciones» (sin argumento, la serie base); llegó «", E08B_VARIANTE, "»", call. = FALSE)
if (E08B_VARIANTE == "interacciones") {
  DIR_CONTROLES <- file.path(DIR_CONTROLES, "variante_interacciones")
  dir.create(DIR_CONTROLES, showWarnings = FALSE, recursive = TRUE)
  PATH_MODELO       <- PATH_07D_MODELO_GLM
  PATH_RECIPE       <- PATH_07D_RECIPE_GLM
  PATH_PANEL_OUT    <- NA_character_            # no se escribe panel
  PATH_CONTRATO_OUT <- PATH_08_CONTRATO_INTER_GLM
  hard_stop(AJUSTE_PROYECCION == "posterior" && file.exists(PATH_07D_CONTRATO_GLM) && file.exists(PATH_08_PANEL_GLM),
            "e08b --variante interacciones: requiere el ajuste posterior, el contrato de e07i y el panel base de e08b")
  cat("  VARIANTE: interacciones (e07i) — controles en", DIR_CONTROLES, "\n")
}
rm(e08b_args, e08b_i_var)


# 🪫 1. CARGA DE DATOS Y OBJETOS ------------------------------------------------
cat("── 1. Carga de datos y objetos ────────────────────────────────────\n")

hard_stop(file.exists(PATH_PANEL),
          paste("Panel LPM no encontrado:", PATH_PANEL))
hard_stop(file.exists(PATH_MODELO),
          paste("Modelo GLM no encontrado:", PATH_MODELO))
hard_stop(file.exists(PATH_RECIPE),
          paste("Recipe GLM no encontrado:", PATH_RECIPE))
hard_stop(file.exists(PATH_07A_CONTRATO),
          paste("Contrato 07a GLM no encontrado:", PATH_07A_CONTRATO))
hard_stop(file.exists(PATH_07B_CONTRATO),
          paste("Contrato 07b GLM no encontrado:", PATH_07B_CONTRATO))
hard_stop(file.exists(PATH_02_PANEL_TAX),
          paste("Panel 02 (condicion_formalidad) no encontrado:", PATH_02_PANEL_TAX))

# D-098 (fase 1): condicion_formalidad del panel 02, para el universo «bloque predicho» del
# fuera de muestra (D-093; el panel 08 no la trae). Se lee antes del panel 08 para no sumar
# picos de RAM; se une a id_cols_union en la sección 5 y no va al panel de salida.
e08b_cf <- readRDS(PATH_02_PANEL_TAX)[, c(ID_VAR, "periodo_id", "condicion_formalidad")]
hard_stop(anyDuplicated(e08b_cf[, c(ID_VAR, "periodo_id")]) == 0,
          "e08b: PATH_02_PANEL_TAX con claves (id_individuo_hist, periodo_id) duplicadas")
invisible(gc(verbose = FALSE))

panel        <- readRDS(PATH_PANEL)
# D-100 (DD-7): condicion_formalidad alineada al panel COMPLETO, solo para armar la híbrida de la
# sección 10 para todas las filas (también las de fuera de la unión, como «Sin_theta», que reciben la
# medida vieja). Vector de trabajo: no va al panel. left_join many-to-one conserva el orden del panel.
e08b_cf_panel <- dplyr::left_join(panel[, c(ID_VAR, "periodo_id")], e08b_cf, by = c(ID_VAR, "periodo_id"),
                                  relationship = "many-to-one")$condicion_formalidad
hard_stop(length(e08b_cf_panel) == nrow(panel),
          "e08b: el join de condicion_formalidad con el panel completo cambió el n")
e08b_n_cols_entrada <- ncol(panel)   # D-100: para nota_estructura (calculada, no escrita a mano)
cv_fit       <- readRDS(PATH_MODELO)
recipe_lasso <- readRDS(PATH_RECIPE)
c07a         <- readRDS(PATH_07A_CONTRATO)
c07b         <- readRDS(PATH_07B_CONTRATO)
# D-105 (DP-4): el posterior de e07g y el panel de e08a, hechos con el mismo ajuste que este script
verificar_ajuste(c07b, "e07g")
if (file.exists(PATH_08_CONTRATO_LPM) || AJUSTE_PROYECCION == "posterior")
  verificar_ajuste(readRDS(PATH_08_CONTRATO_LPM), "e08a")
if (AJUSTE_PROYECCION == "posterior")
  hard_stop(!is.null(c07b$coef_post) && isTRUE(c07b$post_convergio),
            "e08b: el contrato de e07g no trae coef_post de un posterior que convergió (D-105, DP-5)",
            id = "F-08B-COEF-POST", metrica = "contrato de e07g con coef_post de un posterior que convergió (1 = sí)",
            valor = as.numeric(!is.null(c07b$coef_post) && isTRUE(c07b$post_convergio)), umbral = 1)
# Coeficientes con que se proyecta: los de e07g, o los del GLM posterior de e07i con la variante
e08b_coef_post <- c07b$coef_post
if (E08B_VARIANTE == "interacciones") {
  c07d <- readRDS(PATH_07D_CONTRATO_GLM)
  hard_stop(!is.null(c07d$coef_post) && isTRUE(c07d$post_convergio) && is.numeric(c07d$umbral_youden_post) &&
              c07d$umbral_youden_post > 0 && c07d$umbral_youden_post < 1,
            "e08b --variante interacciones: el contrato de e07i no trae coef_post convergido ni umbral_youden_post en (0, 1)",
            id = "F-08B-COEF-POST-INTER", metrica = "contrato de e07i con coef_post y umbral_youden_post (1 = sí)",
            valor = as.numeric(!is.null(c07d$coef_post) && isTRUE(c07d$post_convergio)), umbral = 1)
  e08b_coef_post <- c07d$coef_post
}

# D-100 (DD-19, A15 de §3.13): los valores con que la receta preparada llena todo NA de un predictor:
# la moda de entrenamiento de cada nominal (step_impute_mode; sección, calificación y categoría entre
# ellos) y la mediana de entrenamiento de cada numérico (step_impute_median; antigüedad entre ellos),
# leídas con tidy() de cada paso. Solo los recibe el inactivo que llega con ese dato en NA: el que trajo
# su antigüedad de la ocupación anterior (lib/limpieza.R::armar_antiguedad) o una sección o calificación
# válida (fuera de LABELS_NO_APLICA y de las etiquetas que los step_mutate de la receta pasan a NA)
# conserva la suya. No depende de la predicción: igual con el ajuste penalizado y con el posterior. nota_inactivos no cambia (B2 de §3.13, decisión aparte).
e08b_pasos_receta <- tidy(recipe_lasso)
e08b_valores_imputados <- lapply(c(moda = "impute_mode", mediana = "impute_median"), function(tipo) {
  k <- which(e08b_pasos_receta$type == tipo)
  hard_stop(length(k) == 1L, paste0("e08b: la receta preparada no tiene un único paso step_", tipo, " (A15 de §3.13)"))
  d <- tidy(recipe_lasso, number = k)
  hard_stop(isTRUE(e08b_pasos_receta$trained[k]) && all(c("terms", "value") %in% names(d)),
            paste0("e08b: el paso step_", tipo, " de la receta no está preparado o tidy() no trae terms y value (A15)"))
  v <- unlist(d$value, use.names = FALSE)
  # Un NA en value es el valor real de la receta: el predictor no tuvo dato en el entrenamiento y el paso no
  # tiene con qué imputarlo (en V24, la mediana de busqueda_formal). Se informa tal cual; se exige una fila por variable
  hard_stop(nrow(d) > 0 && length(v) == nrow(d) && !anyNA(d$terms),
            paste0("e08b: tidy() del paso step_", tipo, " no trae una fila por variable (A15)"))
  data.frame(variable = d$terms, valor = if (tipo == "impute_mode") as.character(v) else as.numeric(v),
             stringsAsFactors = FALSE)
})
rm(e08b_pasos_receta)

cat("  Panel LPM cargado:", format(nrow(panel), big.mark = ","), "obs ×", ncol(panel), "vars\n")
cat("  Modelo GLM (cv.glmnet binomial): λ.1se =", round(cv_fit$lambda.1se, 6), "\n")
cat("  Vars seleccionadas (c07a):", c07a$n_vars_sel_1se, "\n")

# ── Umbral Youden desde contrato (fuente primaria) ────────────────────────────
umbral <- if (E08B_VARIANTE == "interacciones") c07d$umbral_youden_post else c07b$umbral_youden   # D-065: un solo campo
# D-066: el p-valor de Hosmer-Lemeshow viene del contrato de e07g (hasta D-066 el contrato de
# e08b llevaba 0,457 escrito a mano, y los reportes de e08h lo leían de ahí)
hl_pval_07b <- c07b$hl_pval
hard_stop(is.numeric(hl_pval_07b) && length(hl_pval_07b) == 1 && !is.na(hl_pval_07b),
          "e08b: el contrato de e07g no trae hl_pval (D-066)")
hard_stop(!is.null(c07b$hl_stat) && !is.null(c07b$auc_roc) && !is.null(c07b$pct_fuera_01),
          "e08b: el contrato de e07g no trae hl_stat, auc_roc o pct_fuera_01 (D-066)")

hard_stop(!is.na(umbral) && umbral > 0 && umbral < 1,
          paste("Umbral Youden no recuperado de c07b — revisar contrato:", PATH_07B_CONTRATO),
          id = "F-YOUDEN", valor = umbral, metrica = "umbral de Youden del contrato de e07g en (0, 1)", universo = "contrato")
cat("  Umbral Youden (c07b):", round(umbral, 4), "\n")


# 🪫 2. VERIFICACIONES INICIALES ------------------------------------------------
cat("\n── 2. Verificaciones iniciales ─────────────────────────────────────\n")

N_PANEL_ORIGINAL <- nrow(panel)  # guardar para verificar integridad post-proceso
hard_stop(ID_VAR %in% names(panel),
          paste(ID_VAR, "no encontrado en el panel"))
hard_stop("periodo_id" %in% names(panel),
          "periodo_id no encontrada en el panel")
hard_stop("condicion_actividad" %in% names(panel),
          "condicion_actividad no encontrada en el panel")
hard_stop(all(c("theta_A", "theta_B") %in% names(panel)),
          "theta_A y/o theta_B no encontradas en el panel")
hard_stop("edad" %in% names(panel),
          "Variable edad no encontrada en el panel")
hard_stop("formalidad_empleo" %in% names(panel),
          "formalidad_empleo no encontrada en el panel")

# Verificar que tipo_estimacion ya existe del LPM (LN1)
hard_stop("tipo_estimacion_pea" %in% names(panel),
          "tipo_estimacion_pea NO encontrada en panel LPM — revisar input")
hard_stop("tipo_estimacion_edad" %in% names(panel),
          "tipo_estimacion_edad NO encontrada en panel LPM — revisar input")

cat("  [✅] tipo_estimacion_pea y tipo_estimacion_edad presentes (heredados de LPM)\n")

# Verificar formalidad_valida (puede ya existir del LPM)
if (!"formalidad_valida" %in% names(panel)) {
  panel <- panel %>%
    mutate(
      formalidad_valida = if_else(
        formalidad_empleo %in% NIVELES_VALIDOS,
        formalidad_empleo,
        NA_character_
      )
    )
  cat("  formalidad_valida creada\n")
} else {
  cat("  formalidad_valida heredada del LPM\n")
}

# Periodos con formalidad observada
periodos_con_formalidad <- panel %>%
  filter(!is.na(formalidad_valida)) %>%
  pull(periodo_id) %>% unique() %>% sort()

cat("  Periodos con formalidad observada:",
    paste(periodos_con_formalidad, collapse = ", "), "\n")
hard_stop(length(periodos_con_formalidad) >= 1,
          "No se encontraron periodos con formalidad observada")

# D-098 (fase 1): la ventana es el parámetro, sin auto-detección (el parámetro existe siempre;
# la rama de respaldo era un respaldo encubierto). Los observados los frena e05b (F-OBSERVADOS).
TRIMESTRES_TRAINING <- TRIMESTRES_FORMALIDAD
cat("  Usando TRIMESTRES_FORMALIDAD de parametros.R:",
    paste(TRIMESTRES_FORMALIDAD, collapse = ", "), "\n")

# D-098 (fase 1): hogares con alguna fila del panel en un trimestre de la ventana (clave limpia,
# lib/fuera_muestra.R): define la muestra «no vistos» del fuera de muestra
e08b_hogares_ventana <- unique(hogar_de_id_hist(panel[[ID_VAR]][panel$periodo_id %in% TRIMESTRES_FORMALIDAD]))
cat("  Hogares con alguna fila en la ventana:", format(length(e08b_hogares_ventana), big.mark = ","), "\n")

# Distribución de tipo_estimacion
cat("\n  tipo_estimacion_pea:\n")
print(table(panel$tipo_estimacion_pea, useNA = "ifany"))
cat("\n  tipo_estimacion_edad:\n")
print(table(panel$tipo_estimacion_edad, useNA = "ifany"))

# Cobertura θ por condición de actividad
cat("\n  Cobertura θ por condicion_actividad:\n")
panel %>%
  group_by(condicion_actividad) %>%
  summarise(
    n_total      = n(),
    n_con_theta  = sum(!is.na(theta_A) & !is.na(theta_B)),
    pct_cobertura = round(n_con_theta / n_total * 100, 1),
    .groups = "drop"
  ) %>%
  print()

# Ronda v4 (Paper 35, 14/12/2026): ocupados sin θ, que la serie excluye (tipo «Sin_theta», no se imputan),
# en número y en peso ponderado sobre los ocupados del panel
e08b_ocup      <- panel$condicion_actividad == "Ocupado"
e08b_sin_theta <- e08b_ocup & (is.na(panel$theta_A) | is.na(panel$theta_B))
hard_stop(all(panel$tipo_estimacion_pea[e08b_sin_theta] == "Sin_theta"),
          "e08b: hay ocupados sin θ que no están marcados Sin_theta", id = "F-08B-SIN-THETA")
e08b_n_ocupados          <- sum(e08b_ocup)
e08b_n_sin_theta_ocup    <- sum(e08b_sin_theta)
e08b_pct_sin_theta_ocup_w <- 100 * sum(panel$pondera[e08b_sin_theta]) / sum(panel$pondera[e08b_ocup])
cat(sprintf("  Ocupados sin θ: %d de %d (%.4f%% ponderado)\n", e08b_n_sin_theta_ocup, e08b_n_ocupados,
            e08b_pct_sin_theta_ocup_w))
rm(e08b_ocup, e08b_sin_theta)

cat("  Rango de edad:", range(panel$edad, na.rm = TRUE), "\n")
cat("  N en rango", EDAD_MIN, "-", EDAD_MAX, ":",
    format(sum(panel$edad >= EDAD_MIN & panel$edad <= EDAD_MAX, na.rm = TRUE),
           big.mark = ","), "\n")

cat("  [✅] Verificaciones iniciales OK\n")


# 🪫 3. TIPO_ESTIMACION — NO SE RECREA (LN1) ------------------------------------
cat("\n── 3. tipo_estimacion — heredado del panel LPM ─────────────────────\n")
cat("  (LN1) tipo_estimacion_pea y tipo_estimacion_edad ya existen del LPM.\n")
cat("  No se recrean. Se reutilizan directamente para el universo GLM.\n")

# Verificar consistencia: no debe haber NAs en tipo_estimacion
n_na_pea  <- sum(is.na(panel$tipo_estimacion_pea))
n_na_edad <- sum(is.na(panel$tipo_estimacion_edad))
if (n_na_pea  > 0) cat("  ⚠️ WARN:", n_na_pea,  "NAs en tipo_estimacion_pea\n")
if (n_na_edad > 0) cat("  ⚠️ WARN:", n_na_edad, "NAs en tipo_estimacion_edad\n")

cat("  [✅] tipo_estimacion verificados — sin recreación\n")


# 🪫 4. UNIVERSO UNIÓN ----------------------------------------------------------
cat("\n── 4. Construcción del universo unión ──────────────────────────────\n")

TIPOS_ELEGIBLES_PEA  <- c("Observado", "Backcasting", "Potencial_desocupado")
TIPOS_ELEGIBLES_EDAD <- c("Observado", "Backcasting", "Potencial_desocupado",
                           "Potencial_inactivo")

panel <- panel %>%
  mutate(
    elegible_pea   = tipo_estimacion_pea  %in% TIPOS_ELEGIBLES_PEA,
    elegible_edad  = tipo_estimacion_edad %in% TIPOS_ELEGIBLES_EDAD,
    elegible_union = elegible_pea | elegible_edad
  )

n_elegible_pea   <- sum(panel$elegible_pea)
n_elegible_edad  <- sum(panel$elegible_edad)
n_elegible_union <- sum(panel$elegible_union)
n_solo_pea       <- sum(panel$elegible_pea & !panel$elegible_edad)
n_solo_edad      <- sum(!panel$elegible_pea & panel$elegible_edad)
n_ambos          <- sum(panel$elegible_pea & panel$elegible_edad)

cat("  Elegibles PEA:        ", format(n_elegible_pea,   big.mark = ","), "\n")
cat("  Elegibles Edad 18-60: ", format(n_elegible_edad,  big.mark = ","), "\n")
cat("  Unión:                ", format(n_elegible_union, big.mark = ","), "\n")
cat("    Solo PEA:           ", format(n_solo_pea,  big.mark = ","),
    "(PEA fuera de 18-60)\n")
cat("    Solo Edad:          ", format(n_solo_edad, big.mark = ","),
    "(Inactivos 18-60 con θ)\n")
cat("    Ambos:              ", format(n_ambos, big.mark = ","), "\n")

# Guardar posiciones para re-armado por posición (más seguro que join)
idx_union <- which(panel$elegible_union)

universo_union <- panel[idx_union, ]
cat("  Universo unión extraído:", format(nrow(universo_union), big.mark = ","), "obs\n")

cat("  [✅] Universo unión construido\n")


# 🪫 5. BAKE — PREPARACIÓN DE FEATURES ------------------------------------------
cat("\n── 5. Preparación de features (bake) ──────────────────────────────\n")

# Guardar columnas de identificación antes de manipular
id_cols_union <- universo_union %>%
  select(all_of(ID_VAR), periodo_id, condicion_actividad,
         tipo_estimacion_pea, tipo_estimacion_edad,
         elegible_pea, elegible_edad,
         formalidad_valida, pondera)

# D-098 (fase 1): condicion_formalidad (panel 02) y las columnas de trabajo del fuera de muestra.
# left_join many-to-one conserva el orden de x: máscaras, τ y panel de salida quedan igual.
e08b_n_ic <- nrow(id_cols_union)
id_cols_union <- id_cols_union %>%
  left_join(mutate(e08b_cf, e08b_en_02 = TRUE), by = c(ID_VAR, "periodo_id"),
            relationship = "many-to-one") %>%
  mutate(e08b_hogar           = hogar_de_id_hist(.data[[ID_VAR]]),
         e08b_bloque_predicho = bloque_predicho(condicion_formalidad))   # D-100 (DD-2): la definición única
hard_stop(nrow(id_cols_union) == e08b_n_ic,
          "e08b: el join con condicion_formalidad cambió el n del universo unión")
rm(e08b_cf); invisible(gc(verbose = FALSE))
e08b_eval_fm <- id_cols_union$tipo_estimacion_pea %in% "Observado" &
  id_cols_union$periodo_id %in% c(TRIMESTRES_PREVIOS, TRIMESTRES_POSTERIORES)
hard_stop(!anyNA(id_cols_union$e08b_hogar) && all(id_cols_union$e08b_en_02[e08b_eval_fm] %in% TRUE),
          paste("e08b: hay filas sin clave de hogar, o filas evaluadas fuera de muestra",
                "sin su fila en el panel 02 («no vistos» o «bloque predicho» saldrían mal)"),
          id = "F-FM-INSUMOS", valor = sum(!id_cols_union$e08b_en_02[e08b_eval_fm] %in% TRUE), umbral = 0,
          metrica = "filas evaluadas fuera de muestra sin clave de hogar o sin condicion_formalidad",
          universo = "Observado en TRIMESTRES_PREVIOS y TRIMESTRES_POSTERIORES", n = sum(e08b_eval_fm))
# D-100 (DD-12): las filas que calibran τ (Observado de TRIMESTRES_TAU y TRIMESTRES_TAU_ALT) tienen su
# fila en el panel 02; sin ella condicion_formalidad sería NA y la fila entraría en silencio al bloque.
e08b_eval_tau <- id_cols_union$tipo_estimacion_pea %in% "Observado" &
  id_cols_union$periodo_id %in% union(TRIMESTRES_TAU, TRIMESTRES_TAU_ALT)
hard_stop(all(id_cols_union$e08b_en_02[e08b_eval_tau] %in% TRUE),
          "e08b: hay filas que calibran τ sin su fila en el panel 02 (entrarían al bloque no asalariado por NA)",
          id = "F-TAU-INSUMOS", valor = sum(!id_cols_union$e08b_en_02[e08b_eval_tau] %in% TRUE), umbral = 0,
          metrica = "filas que calibran τ sin condicion_formalidad del panel 02",
          universo = "Observado en TRIMESTRES_TAU y TRIMESTRES_TAU_ALT", n = sum(e08b_eval_tau))

# 5a. Recodificar lugar_nacimiento (misma lógica que 07a)
if ("lugar_nacimiento" %in% names(universo_union)) {
  universo_union <- universo_union %>%
    mutate(lugar_nacimiento = case_when(
      lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
      lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
      lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
      TRUE ~ lugar_nacimiento
    ))
  cat("  lugar_nacimiento recodificado (3 niveles)\n")
}

# 5b. Excluir variables que no son predictores
# Incluye las columnas LPM ya presentes en el panel base
vars_excluir <- c("pondera", "formalidad_empleo", "formalidad_valida", "codusu",
                   ID_VAR, "id_individuo", "periodo_id", "anio",
                   "periodo_num", "condicion_actividad",
                   # NOTA: trimestre NO se excluye — es regresor estacional en 07a
                   # Columnas creadas aquí / heredadas de LPM
                   "tipo_estimacion_pea", "tipo_estimacion_edad",
                   "elegible_pea", "elegible_edad", "elegible_union",
                   # Columnas LPM en el panel (no predictores del GLM)
                   COL_LPM_PROB_RAW_PEA, COL_LPM_PROB_PEA,
                   COL_LPM_CLASE_PEA, COL_LPM_CLASE_CAL_PEA,
                   COL_LPM_FLAG_PEA,
                   COL_LPM_PROB_RAW_EDAD, COL_LPM_PROB_EDAD,
                   COL_LPM_CLASE_EDAD, COL_LPM_CLASE_CAL_EDAD,
                   COL_LPM_FLAG_EDAD,
                   # D-100: la gemela y la híbrida del LPM (no son predictores)
                   COL_LPM_CLASE_CAL_OCUP_PEA, COL_LPM_HIBRIDA_PEA, COL_LPM_ORIGEN_HIBRIDA_PEA,
                   "formalidad_valida")

vars_excluir_presentes <- intersect(vars_excluir, names(universo_union))
features_union <- universo_union %>%
  select(-all_of(vars_excluir_presentes))

# 5c. Renombrar theta_A/theta_B → theta_A_mA/theta_B_mA (lección 45)
# El recipe fue entrenado con sufijo _mA (modelo A del heterofactor)
if ("theta_A" %in% names(features_union) && !"theta_A_mA" %in% names(features_union)) {
  features_union <- features_union %>%
    rename(theta_A_mA = theta_A, theta_B_mA = theta_B)
  cat("  theta_A → theta_A_mA, theta_B → theta_B_mA (match recipe)\n")
}

# 5d. Convertir labels "No aplica" a NA para imputación por recipe
n_converted <- 0L
features_union <- features_union %>%
  mutate(across(where(is.character), function(x) {
    mask <- x %in% LABELS_NO_APLICA
    n_converted <<- n_converted + sum(mask, na.rm = TRUE)
    if_else(mask, NA_character_, x)
  }))
cat("  Labels 'No aplica' convertidas a NA:", format(n_converted, big.mark = ","), "\n")

# 5e. Agregar formalidad_bin = NA (outcome dummy para el recipe)
features_union <- features_union %>%
  mutate(formalidad_bin = NA_real_)

# 5f. Verificar variables del recipe
vars_recipe         <- recipe_lasso$var_info$variable
vars_faltantes_recipe <- setdiff(vars_recipe, names(features_union))
if (length(vars_faltantes_recipe) > 0) {
  cat("  ⚠️ Variables esperadas por recipe NO encontradas en features:\n")
  cat("    ", paste(vars_faltantes_recipe, collapse = ", "), "\n")
}

vars_extra <- setdiff(names(features_union), vars_recipe)
if (length(vars_extra) > 0) {
  cat("  Variables extra (no en recipe, se ignoran):", length(vars_extra), "\n")
  features_union <- features_union %>% select(any_of(vars_recipe))
}

cat("  Dimensiones features para bake:", nrow(features_union), "×", ncol(features_union), "\n")

# 5g. BAKE
cat("  Ejecutando bake()...\n")
tic("bake")
baked_union <- bake(recipe_lasso, new_data = features_union)
toc()

# Eliminar outcome del resultado
if ("formalidad_bin" %in% names(baked_union)) {
  baked_union <- baked_union %>% select(-formalidad_bin)
}

cat("  Dimensiones post-bake:", nrow(baked_union), "×", ncol(baked_union), "\n")

# Verificar NAs post-bake
n_na_post_bake <- sum(is.na(baked_union))
if (n_na_post_bake > 0) {
  cat("  ⚠️ WARN:", format(n_na_post_bake, big.mark = ","),
      "NAs post-bake. Columnas con NAs:\n")
  na_por_col <- colSums(is.na(baked_union))
  print(na_por_col[na_por_col > 0])
}

cat("  [✅] Bake completado\n")


# 🪫 6. PREDICT (cv.glmnet binomial — type = "response") ------------------------
cat("\n── 6. Predicción (cv.glmnet binomial) ──────────────────────────────\n")

# 6a. Convertir a sparse matrix (dgCMatrix) — eficiente para 1.3M obs
cat("  Convirtiendo a sparse matrix...\n")
tic("sparse matrix")
X_union <- Matrix(as.matrix(baked_union), sparse = TRUE)
toc()
cat("  Dimensiones X_union:", nrow(X_union), "×", ncol(X_union), "\n")

# Liberar memoria del tibble baked
rm(baked_union, features_union); gc(verbose = FALSE)

# 6b. Predict con cv.glmnet binomial — type = "response" → probs en [0,1]
# (lección L63) El GLM garantiza [0,1] nativamente — NO se necesita clipping
cat("  Ejecutando predict(cv_fit, type = 'response', s = 'lambda.1se')...\n")
tic("predict")
if (AJUSTE_PROYECCION == "posterior") {   # D-105 (DP-8): el posterior de e07g por el camino único (DP-7)
  pred_raw <- predecir_posterior(X_union, e08b_coef_post, "binomial")   # e07g, o e07i con la variante
  # D-106: e09c sigue clasificando probabilidades del LASSO penalizado (DP-2); su τ de todos los
  # ocupados se calibra sobre esas probabilidades (§8e, umbral_calibracion_regla_B_penalizado), como
  # el τ del LASSO del placebo (DP-13). Solo con el posterior: con el penalizado es el mismo τ.
  e08b_pred_pen <- as.vector(predict(cv_fit, newx = X_union, s = "lambda.1se", type = "response"))
} else {
pred_raw <- as.vector(
  predict(cv_fit, newx = X_union, s = "lambda.1se", type = "response")
)
}
toc()
if (AJUSTE_PROYECCION == "posterior") {   # D-105 (DP-9): exposición a la separación, por trimestre, ocupados
  e08b_ocu <- id_cols_union$condicion_actividad %in% "Ocupado"
  e08b_ext <- (pred_raw < DIAG_POST_PROB_EXTREMA | pred_raw > 1 - DIAG_POST_PROB_EXTREMA) %in% TRUE
  e08b_pct <- 100 * tapply(id_cols_union$pondera[e08b_ocu] * e08b_ext[e08b_ocu], id_cols_union$periodo_id[e08b_ocu], sum) /
    tapply(id_cols_union$pondera[e08b_ocu], id_cols_union$periodo_id[e08b_ocu], sum)
  informe("I-POST-SEPARACION", max(e08b_pct),
          paste0("máximo por trimestre del % ponderado de ocupados con probabilidad < ", DIAG_POST_PROB_EXTREMA,
                 " o > 1 - ", DIAG_POST_PROB_EXTREMA, " (DIAG_POST_PROB_EXTREMA)"), "universo unión, ocupados",
          n = length(e08b_pct))
  rm(e08b_ocu, e08b_ext)
}

# Liberar matrix
rm(X_union); gc(verbose = FALSE)

cat("  Predicciones generadas:", format(length(pred_raw), big.mark = ","), "\n")
hard_stop(length(pred_raw) == nrow(universo_union),
          "Longitud de predicciones != N universo unión")

# 6c. Verificar rango [0,1] (invariante del GLM binomial)
n_fuera     <- sum(pred_raw < 0 | pred_raw > 1, na.rm = TRUE)
n_fuera_neg <- sum(pred_raw < 0, na.rm = TRUE)
n_fuera_pos <- sum(pred_raw > 1, na.rm = TRUE)
pct_fuera   <- round(mean(pred_raw < 0 | pred_raw > 1) * 100, 4)

# (LN3) El GLM garantiza [0,1] → flag siempre FALSE.
# pred_clip = pred_raw sin modificación, pero se mantiene el nombre para
# consistencia estructural con el pipeline LPM.
pred_clip <- pred_raw   # [0,1] nativo, no se modifica

if (n_fuera > 0) {
  cat(sprintf("  ⚠️ WARN: %d pred fuera de [0,1] (%.4f%%) — inesperado en GLM binomial\n",
              n_fuera, pct_fuera))
  cat("    Negativas:", n_fuera_neg, "| Positivas:", n_fuera_pos, "\n")
  # Clipping de seguridad solo si se detectan valores anómalos
  pred_clip <- pmax(0, pmin(1, pred_raw))
  cat("  Clipping de seguridad aplicado.\n")
} else {
  cat(sprintf("  Pred fuera de [0,1]: %d (%.4f%%) ✅ — invariante GLM confirmada\n",
              n_fuera, pct_fuera))
}

pred_clase <- if_else(pred_clip >= umbral, "Formal", "Informal")
flag_fuera <- pred_raw < 0 | pred_raw > 1   # siempre FALSE en GLM

cat("  Media prob_formal:", round(mean(pred_clip), 4), "\n")
cat("  Umbral Youden:", round(umbral, 4), "\n")
cat("  Tasa formal predicha (unión):",
    round(mean(pred_clase == "Formal") * 100, 2), "%\n")

cat("  [✅] Predicción completada\n")


# 🪫 7. ASIGNACIÓN DOBLE — SPLIT _pea / _edad -----------------------------------
cat("\n── 7. Asignación doble de predicciones ─────────────────────────────\n")

pred_union <- tibble(
  prob_raw   = pred_raw,
  prob_clip  = pred_clip,
  clase      = pred_clase,
  flag_fuera = flag_fuera
)

en_pea  <- id_cols_union$elegible_pea
en_edad <- id_cols_union$elegible_edad

pred_union <- pred_union %>%
  mutate(
    # Columnas PEA
    !!COL_PROB_RAW_PEA  := if_else(en_pea, prob_raw,   NA_real_),
    !!COL_PROB_PEA      := if_else(en_pea, prob_clip,  NA_real_),
    !!COL_CLASE_PEA     := if_else(en_pea, clase,      NA_character_),
    !!COL_FLAG_PEA      := if_else(en_pea, flag_fuera, NA),
    # Columnas Edad
    !!COL_PROB_RAW_EDAD := if_else(en_edad, prob_raw,   NA_real_),
    !!COL_PROB_EDAD     := if_else(en_edad, prob_clip,  NA_real_),
    !!COL_CLASE_EDAD    := if_else(en_edad, clase,      NA_character_),
    !!COL_FLAG_EDAD     := if_else(en_edad, flag_fuera, NA)
  )

cat("  Universo PEA:\n")
cat("    N con predicción:", format(sum(en_pea), big.mark = ","), "\n")
cat("    Tasa formal:", round(mean(pred_union[[COL_CLASE_PEA]] == "Formal",
                                    na.rm = TRUE) * 100, 2), "%\n")
cat("    Pred fuera [0,1]:", round(mean(pred_union[[COL_FLAG_PEA]],
                                         na.rm = TRUE) * 100, 4), "%\n")

cat("  Universo Edad 18-60:\n")
cat("    N con predicción:", format(sum(en_edad), big.mark = ","), "\n")
cat("    Tasa formal:", round(mean(pred_union[[COL_CLASE_EDAD]] == "Formal",
                                    na.rm = TRUE) * 100, 2), "%\n")
cat("    Pred fuera [0,1]:", round(mean(pred_union[[COL_FLAG_EDAD]],
                                         na.rm = TRUE) * 100, 4), "%\n")

cat("  [✅] Asignación doble completada\n")


# 🪫 8. VALIDACIÓN EN VENTANA DE TRAINING ---------------------------------------
cat("\n── 8. Validación en ventana de training ────────────────────────────\n")

# Observados: Ocupados con formalidad válida (idénticos en ambos universos).
# D-098 (fase 1): en TRIMESTRES_VALIDACION (ventana + observados posteriores), el conjunto que
# comp_por_trimestre y afines tenían hasta D-098; los previos a la ventana van al fuera de muestra.
mask_obs <- id_cols_union$tipo_estimacion_pea == "Observado" &
  id_cols_union$periodo_id %in% TRIMESTRES_VALIDACION

comp_training <- tibble(
  y_obs     = as.integer(id_cols_union$formalidad_valida[mask_obs] == "Formal oficial"),
  pred_prob = pred_clip[mask_obs],
  pred_cls  = pred_clase[mask_obs],
  pondera   = id_cols_union$pondera[mask_obs],
  periodo   = id_cols_union$periodo_id[mask_obs],
  bloque    = id_cols_union$e08b_bloque_predicho[mask_obs]   # D-100 (DD-6): población del τ del bloque
)

cat("  N Observados para validación:", format(nrow(comp_training), big.mark = ","), "\n")

# 8a. AUC global (sin ponderar: pROC::roc() ignora el argumento weights, D-084)
roc_train <- roc(response  = comp_training$y_obs,
                 predictor = comp_training$pred_prob,
                 weights   = comp_training$pondera / mean(comp_training$pondera),
                 quiet     = TRUE)
auc_global_train <- as.numeric(auc(roc_train))
cat("  AUC global (training, sin ponderar):", round(auc_global_train, 4), "\n")

# 8b. MAE global
mae_global_train <- mean(abs(comp_training$pred_prob - comp_training$y_obs))
cat("  MAE global (training):", round(mae_global_train, 4), "\n")

# 8c. Comparación tasa obs vs pred por trimestre (umbral Youden)
comp_por_trimestre <- comp_training %>%
  group_by(periodo = periodo) %>%
  summarise(
    n            = n(),
    tasa_obs     = round(weighted.mean(y_obs, pondera), 4),
    tasa_pred_cl = round(weighted.mean(as.integer(pred_cls == "Formal"), pondera), 4),
    tasa_pred_pr = round(weighted.mean(pred_prob, pondera), 4),
    .groups      = "drop"
  ) %>%
  mutate(
    delta_cl_pp = round((tasa_pred_cl - tasa_obs) * 100, 2),
    delta_pr_pp = round((tasa_pred_pr - tasa_obs) * 100, 2)
  )

cat("\n  Comparación tasa obs vs pred por trimestre:\n")
cat(sprintf("  (tasa_pred_cl = clasificación con umbral Youden %.4f; tasa_pred_pr = prob media)\n", umbral))
print(comp_por_trimestre, n = Inf)

delta_max <- max(abs(comp_por_trimestre$delta_cl_pp))
control("A-DELTA-CAL", delta_max, DIAG_DELTA_CAL_MAX_PP, "<=", "delta máximo |tasa predicha (Youden) - observada| (pp)",
        "ventana y observados posteriores", n = nrow(comp_por_trimestre))
if (delta_max > DIAG_DELTA_CAL_NOTA_PP) {
  cat("       NOTA: delta >", DIAG_DELTA_CAL_NOTA_PP, "pp. El umbral Youden optimiza sens+esp, no la calibración de tasas;",
      "el umbral de calibración (sección 8e) lo corrige.\n")
}

# 8d. Tabla de confusión
pred_clase_obs <- as.integer(comp_training$pred_cls == "Formal")
cm <- table(Real = comp_training$y_obs, Predicho = pred_clase_obs)
cat("\n  Matriz de confusión (no ponderada):\n")
print(cm)

tp <- as.numeric(cm[2, 2]); tn <- as.numeric(cm[1, 1])
fp <- as.numeric(cm[1, 2]); fn <- as.numeric(cm[2, 1])
n_cm <- tp + tn + fp + fn

acc_train  <- (tp + tn) / n_cm
sens_train <- tp / (tp + fn)
esp_train  <- tn / (tn + fp)
f1_train   <- 2 * (tp / (tp + fp)) * sens_train / ((tp / (tp + fp)) + sens_train)

# MCC — lección 26 + 58: as.numeric() en todos los términos
mcc_train  <- (as.numeric(tp) * as.numeric(tn) - as.numeric(fp) * as.numeric(fn)) /
  sqrt(as.numeric(tp + fp) * as.numeric(tp + fn) *
         as.numeric(tn + fp) * as.numeric(tn + fn))

cat(sprintf("  Accuracy: %.4f | Sens: %.4f | Esp: %.4f | F1: %.4f | MCC: %.4f\n",
            acc_train, sens_train, esp_train, f1_train, mcc_train))

# 8e. Umbral de calibración (iguala tasa predicha ≈ tasa observada)
# (LN2) El umbral de calibración GLM se determina aquí empíricamente,
# usando la misma metodología que el LPM.
# Nota: H-L p=0.457 indica calibración nativa excelente del GLM binomial.
# El umbral de calibración complementa esta calibración probabilística
# con una alineación de tasas de clasificación.
# D-098 (fase 1): τ se calibra sobre TRIMESTRES_TAU (TAU_UNIVERSO, config §2: "ventana" u
# "observados"), en el orden de id_cols_union: con los ajustes viejos es el mismo subconjunto y
# el mismo orden que antes (τ bit a bit). Se calcula además el τ alternativo sobre
# TRIMESTRES_TAU_ALT (D-099: se informa, no se usa).
# D-100 (DD-4, regla del nivel de D-093): sobre esos trimestres se calibran SIEMPRE, con las dos
# reglas, dos τ: el del bloque no asalariado (condicion_formalidad fuera de NIVELES_CF_OBSERVADA,
# regla A) y el de todos los ocupados (regla B, el de hasta D-099). TAU_POBLACION elige el vigente
# (umbral_calibracion); el otro va a la ranura alternativa del fuera de muestra (DD-5).
# (D-106: prob es la probabilidad sobre id_cols_union que se calibra; pred_clip salvo el τ del LASSO
# penalizado con el posterior)
e08b_calibrar_tau <- function(trims, poblacion, prob = pred_clip) {
  m <- id_cols_union$tipo_estimacion_pea == "Observado" & id_cols_union$periodo_id %in% trims
  if (identical(poblacion, "bloque")) m <- m & id_cols_union$e08b_bloque_predicho
  y <- as.integer(id_cols_union$formalidad_valida[m] == "Formal oficial")
  p <- prob[m]
  w <- id_cols_union$pondera[m]
  tasa_obs <- weighted.mean(y, w)
  tasas    <- sapply(GRILLA_UMBRAL_CALIBRACION, function(u) weighted.mean(as.integer(p >= u), w))
  k        <- which.min(abs(tasas - tasa_obs))
  list(n = length(y), n_hogares = length(unique(id_cols_union$e08b_hogar[m])), tasa_obs = tasa_obs,
       umbral = GRILLA_UMBRAL_CALIBRACION[k], tasa_pred = tasas[k],
       en_borde_grilla = k %in% c(1L, length(GRILLA_UMBRAL_CALIBRACION)))
}
e08b_tau_A    <- e08b_calibrar_tau(TRIMESTRES_TAU, "bloque")
e08b_tau_B    <- e08b_calibrar_tau(TRIMESTRES_TAU, "ocupados")
e08b_tau      <- if (TAU_POBLACION == "bloque") e08b_tau_A else e08b_tau_B   # vigente
e08b_tau_otra <- if (TAU_POBLACION == "bloque") e08b_tau_B else e08b_tau_A   # ranura alternativa (DD-5)
e08b_tau_alt  <- e08b_calibrar_tau(TRIMESTRES_TAU_ALT, TAU_POBLACION)          # alternativa de universo (D-099)
if (AJUSTE_PROYECCION == "posterior") {   # D-106: τ de todos los ocupados sobre el LASSO penalizado (lo lee e09c)
  e08b_tau_B_pen <- e08b_calibrar_tau(TRIMESTRES_TAU, "ocupados", e08b_pred_pen)
  hard_stop(!e08b_tau_B_pen$en_borde_grilla,
            sprintf("e08b: el τ de todos los ocupados sobre el LASSO penalizado (%.4f) cae en un extremo de GRILLA_UMBRAL_CALIBRACION (censurado)",
                    e08b_tau_B_pen$umbral))
  rm(e08b_pred_pen)
}
e08b_tasa_obs_tau  <- e08b_tau$tasa_obs
umbral_calibracion <- e08b_tau$umbral
tasa_pred_cal      <- e08b_tau$tasa_pred

cat(sprintf("\n  Umbral de calibración: %.4f (iguala tasa obs %.2f%% ≈ pred %.2f%%, población '%s')\n",
            umbral_calibracion, e08b_tasa_obs_tau * 100, tasa_pred_cal * 100, TAU_POBLACION))
cat(sprintf("  τ calibrado sobre '%s' (%s; n = %s) | alternativo sobre '%s': %.4f (n = %s)\n",
            TAU_UNIVERSO, paste(TRIMESTRES_TAU, collapse = ", "), format(e08b_tau$n, big.mark = ","),
            TAU_UNIVERSO_ALT, e08b_tau_alt$umbral, format(e08b_tau_alt$n, big.mark = ",")))
cat(sprintf("  τ de las dos reglas (regla vigente %s): bloque no asalariado %.4f (n = %s) | todos los ocupados %.4f (n = %s)\n",
            REGLA_NIVEL, e08b_tau_A$umbral, format(e08b_tau_A$n, big.mark = ","),
            e08b_tau_B$umbral, format(e08b_tau_B$n, big.mark = ",")))
hard_stop(!e08b_tau_A$en_borde_grilla && !e08b_tau_B$en_borde_grilla,
          sprintf("e08b: τ en un extremo de GRILLA_UMBRAL_CALIBRACION (censurado): bloque %.4f, todos los ocupados %.4f",
                  e08b_tau_A$umbral, e08b_tau_B$umbral),
          id = "F-TAU-GRILLA", valor = sum(e08b_tau_A$en_borde_grilla, e08b_tau_B$en_borde_grilla), umbral = 0,
          metrica = "τ de regla (bloque, todos los ocupados) en el primer o el último punto de la grilla",
          universo = "Observado de TRIMESTRES_TAU", n = 2L)
# (texto de la métrica fijo: es parte de la clave con que comparar_controles() empareja filas)
informe("I-TAU-BLOQUE", e08b_tau_A$umbral, "τ de la regla del bloque (no asalariados ocupados)",
        "Observado de TRIMESTRES_TAU", n = e08b_tau_A$n)
informe("I-TAU-BLOQUE", e08b_tau_B$umbral, "τ de la regla de todos los ocupados",
        "Observado de TRIMESTRES_TAU", n = e08b_tau_B$n)
informe("I-TAU-BLOQUE", e08b_tau_A$umbral - e08b_tau_B$umbral, "τ del bloque menos τ de todos los ocupados",
        "Observado de TRIMESTRES_TAU", n = e08b_tau_A$n)
# Campos de calibración del contrato (DD-4): los de hasta D-099 primero y en su orden, los nuevos después
e08b_tau_lista <- function(t, regla, poblacion) list(
  universo = TAU_UNIVERSO, trimestres = TRIMESTRES_TAU, n = t$n, tasa_obs = t$tasa_obs, umbral = t$umbral,
  regla = regla, poblacion = poblacion, n_hogares = t$n_hogares, tasa_pred = t$tasa_pred,
  en_borde_grilla = t$en_borde_grilla,
  descripcion = sprintf("%s con formalidad observada, %d trimestres de '%s' (%s a %s)",
                        if (identical(poblacion, "bloque_no_asalariado"))
                          paste0("ocupados no asalariados (condicion_formalidad fuera de ",
                                 paste(NIVELES_CF_OBSERVADA, collapse = " y "), ")") else "ocupados",
                        length(TRIMESTRES_TAU), TAU_UNIVERSO, per_corto(min(TRIMESTRES_TAU)), per_corto(max(TRIMESTRES_TAU))))

# Métricas con umbral de calibración. D-100 (DD-6): sobre la población del τ vigente
# (metricas_calibracion) y sobre todos los ocupados con el τ de la regla B (metricas_calibracion_regla_B).
# Con la regla B las dos son el objeto de hasta D-099, bit a bit (mismas filas en el mismo orden).
e08b_metricas_cal <- function(m, u) {
  d <- comp_training[m, ]
  pc <- as.integer(d$pred_prob >= u)
  cm <- table(Real = factor(d$y_obs, levels = 0:1), Predicho = factor(pc, levels = 0:1))
  tp <- as.numeric(cm[2, 2]); tn <- as.numeric(cm[1, 1])
  fp <- as.numeric(cm[1, 2]); fn <- as.numeric(cm[2, 1])
  cpt <- d %>%
    group_by(periodo = periodo) %>%
    summarise(
      tasa_obs      = round(weighted.mean(y_obs, pondera), 4),
      tasa_pred_cal = round(weighted.mean(as.integer(pred_prob >= u), pondera), 4),
      .groups = "drop"
    ) %>%
    mutate(delta_cal_pp = round((tasa_pred_cal - tasa_obs) * 100, 2))
  list(umbral = u, accuracy = (tp + tn) / sum(cm), sensibilidad = tp / (tp + fn), especificidad = tn / (tn + fp),
       f1 = 2 * tp / (2 * tp + fp + fn),
       mcc = (tp * tn - fp * fn) / sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)),
       delta_max_pp = max(abs(cpt$delta_cal_pp)), comp_por_trimestre = cpt)
}
e08b_universo_tau <- if (TAU_POBLACION == "bloque") "bloque_no_asalariado" else "ocupados"
e08b_mcal   <- e08b_metricas_cal(if (TAU_POBLACION == "bloque") comp_training$bloque else rep(TRUE, nrow(comp_training)),
                                 umbral_calibracion)
e08b_mcal_B <- e08b_metricas_cal(rep(TRUE, nrow(comp_training)), e08b_tau_B$umbral)
acc_cal  <- e08b_mcal$accuracy;     sens_cal <- e08b_mcal$sensibilidad
esp_cal  <- e08b_mcal$especificidad; f1_cal  <- e08b_mcal$f1
mcc_cal  <- e08b_mcal$mcc

cat(sprintf("  Métricas umbral calibración (%s): Acc %.4f | Sens %.4f | Esp %.4f | F1 %.4f | MCC %.4f\n",
            e08b_universo_tau, acc_cal, sens_cal, esp_cal, f1_cal, mcc_cal))
if (TAU_POBLACION == "bloque")
  cat(sprintf("  Métricas con el τ de todos los ocupados (regla B): Acc %.4f | Sens %.4f | Esp %.4f | F1 %.4f | MCC %.4f\n",
              e08b_mcal_B$accuracy, e08b_mcal_B$sensibilidad, e08b_mcal_B$especificidad, e08b_mcal_B$f1, e08b_mcal_B$mcc))

# Comparación por trimestre con umbral de calibración (población vigente)
comp_por_trim_cal <- e08b_mcal$comp_por_trimestre

cat("\n  Delta por trimestre con umbral calibración:\n")
print(comp_por_trim_cal, n = Inf)
delta_max_cal <- e08b_mcal$delta_max_pp
cat("  Delta máximo (calibración):", delta_max_cal, "pp\n")

cat("  [✅] Validación training completada\n")


# 🪫 9. HOLD-OUT (si hay obs con formalidad fuera de ventana training) ----------
cat("\n── 9. Validación hold-out ──────────────────────────────────────────\n")

# D-098 (fase 1): el hold-out son los observados POSTERIORES a la ventana (hasta D-098, «no en la
# ventana», que con el vintage nuevo juntaría 4T2023..3T2024 con 4T2025); los previos van al
# fuera de muestra (sección 9b). Con T5, vacío como antes.
mask_holdout <- !is.na(id_cols_union$formalidad_valida) &
  id_cols_union$periodo_id %in% TRIMESTRES_POSTERIORES

metricas_holdout <- NULL

if (sum(mask_holdout) >= BACKCAST_N_MIN_HOLDOUT) {
  cat("  Obs hold-out encontradas:", format(sum(mask_holdout), big.mark = ","), "\n")

  holdout <- tibble(
    y_obs     = as.integer(id_cols_union$formalidad_valida[mask_holdout] == "Formal oficial"),
    pred_prob = pred_clip[mask_holdout],
    pondera   = id_cols_union$pondera[mask_holdout],
    periodo   = id_cols_union$periodo_id[mask_holdout]
  )

  roc_ho <- roc(holdout$y_obs, holdout$pred_prob, quiet = TRUE)

  metricas_holdout <- list(
    periodos = unique(holdout$periodo),
    n        = nrow(holdout),
    auc      = as.numeric(auc(roc_ho)),
    mae      = mean(abs(holdout$pred_prob - holdout$y_obs)),
    accuracy = mean((holdout$pred_prob >= umbral) == holdout$y_obs)
  )

  cat("  AUC hold-out:", round(metricas_holdout$auc, 4), "\n")
  cat("  MAE hold-out:", round(metricas_holdout$mae, 4), "\n")

  control("A-AUC-HOLDOUT", metricas_holdout$auc, DIAG_AUC_HOLDOUT_MIN, ">=", "AUC en el hold-out",
          "observados posteriores a la ventana de entrenamiento", n = metricas_holdout$n)
} else {
  cat("  No hay suficientes obs con formalidad fuera de ventana training (",
      sum(mask_holdout), " encontradas).\n")
  cat("  Hold-out no disponible. Documentar en paper.\n")
}


# 🪫 9b. FUERA DE MUESTRA POR TRIMESTRE (D-098, D-099) ---------------------------
# Previos y posteriores a la ventana, por trimestre × muestra (todos | no vistos) × universo
# (ocupados | bloque predicho), con τ vigente y alternativo (lib/fuera_muestra.R, ESPEC §5.3).
# Universo: Observado (ocupados con θ y formalidad válida), predicción PEA (pred_clip).
cat("\n── 9b. Fuera de muestra por trimestre ──────────────────────────────\n")

e08b_y_fm <- if_else(id_cols_union$tipo_estimacion_pea %in% "Observado",
                     as.integer(id_cols_union$formalidad_valida == "Formal oficial"), NA_integer_)
e08b_fm <- metricas_fuera_muestra(
  y = e08b_y_fm, p = pred_clip, w = id_cols_union$pondera, periodo = id_cols_union$periodo_id,
  hogar = id_cols_union$e08b_hogar, bloque = id_cols_union$e08b_bloque_predicho,
  # D-100 (DD-5): la ranura alternativa lleva el τ de la otra regla, calibrado sobre TRIMESTRES_TAU
  umbral = umbral_calibracion, umbral_alt = e08b_tau_otra$umbral,
  previos = TRIMESTRES_PREVIOS, posteriores = TRIMESTRES_POSTERIORES,
  hogares_ventana = e08b_hogares_ventana, trimestres_tau_alt = TRIMESTRES_TAU)
cat("  Trimestres evaluados: previos {", paste(TRIMESTRES_PREVIOS, collapse = ", "),
    "} | posteriores {", paste(TRIMESTRES_POSTERIORES, collapse = ", "), "}\n")
if (nrow(e08b_fm$fuera_muestra) > 0) print(e08b_fm$fuera_muestra, row.names = FALSE, digits = 4)

# % de filas vistas (hogar con alguna fila en la ventana) por trimestre evaluado. Con la
# rotación 2-2-2 el trimestre contiguo a la ventana comparte grupos con ella: 0 % de vistos
# ahí es que la clave no casa (freno estructural, sin umbral calibrado).
e08b_fm_t  <- e08b_fm$fuera_muestra[e08b_fm$fuera_muestra$muestra == "todos" &
                                      e08b_fm$fuera_muestra$universo == "ocupados", ]
e08b_fm_nv <- e08b_fm$fuera_muestra[e08b_fm$fuera_muestra$muestra == "no_vistos" &
                                      e08b_fm$fuera_muestra$universo == "ocupados", ]
e08b_pct_vistos <- setNames(100 * (1 - e08b_fm_nv$n[match(e08b_fm_t$periodo, e08b_fm_nv$periodo)] / e08b_fm_t$n),
                            e08b_fm_t$periodo)
for (e08b_per in names(e08b_pct_vistos)) {
  informe("I-FM-VISTOS", e08b_pct_vistos[[e08b_per]],
          paste0("% de filas de hogares con alguna fila en la ventana, ", e08b_per),
          "Observado del trimestre evaluado fuera de muestra", n = e08b_fm_t$n[e08b_fm_t$periodo == e08b_per])
}
e08b_contiguos <- intersect(c(trimestre_anterior(min(TRIMESTRES_FORMALIDAD)),
                              trimestre_siguiente(max(TRIMESTRES_FORMALIDAD))), names(e08b_pct_vistos))
# Sin observados en el contiguo, % de vistos sale NaN y F-FM-VISTOS daría un motivo falso.
hard_stop(all(e08b_fm_t$n[e08b_fm_t$periodo %in% e08b_contiguos] > 0),
          paste0("e08b: trimestre contiguo a la ventana sin observados (", paste(e08b_contiguos, collapse = ", "),
                 "): TRIMESTRES_PREVIOS/POSTERIORES no casan con el panel"))
hard_stop(all(!is.na(e08b_pct_vistos[e08b_contiguos]) & e08b_pct_vistos[e08b_contiguos] > 0),
          paste0("e08b: 0 % de filas vistas en el trimestre contiguo a la ventana (",
                 paste(e08b_contiguos, collapse = ", "), "): la clave de hogar no casa con la de la ventana"),
          id = "F-FM-VISTOS",
          valor = if (length(e08b_contiguos)) min(e08b_pct_vistos[e08b_contiguos]) else NA, umbral = 0,
          metrica = "% mínimo de filas vistas en los trimestres evaluados contiguos a la ventana (> 0)",
          universo = "Observado del trimestre contiguo a la ventana", n = length(e08b_contiguos))


# 🪫 10. ENSAMBLADO DEL PANEL FINAL ---------------------------------------------
cat("\n── 10. Ensamblado del panel final ──────────────────────────────────\n")

# Seleccionar columnas nuevas del pred_union (solo las del SUFIJO)
cols_nuevas <- pred_union %>%
  select(all_of(c(COL_PROB_RAW_PEA, COL_PROB_PEA, COL_CLASE_PEA, COL_FLAG_PEA,
                  COL_PROB_RAW_EDAD, COL_PROB_EDAD, COL_CLASE_EDAD, COL_FLAG_EDAD)))

# Inicializar 10 columnas GLM en el panel completo como NA
panel[[COL_PROB_RAW_PEA]]  <- NA_real_
panel[[COL_PROB_PEA]]      <- NA_real_
panel[[COL_CLASE_PEA]]     <- NA_character_
panel[[COL_FLAG_PEA]]      <- NA
panel[[COL_PROB_RAW_EDAD]] <- NA_real_
panel[[COL_PROB_EDAD]]     <- NA_real_
panel[[COL_CLASE_EDAD]]    <- NA_character_
panel[[COL_FLAG_EDAD]]     <- NA

# Asignar por posición (idx_union mapea panel → universo_union)
panel[[COL_PROB_RAW_PEA]][idx_union]  <- cols_nuevas[[COL_PROB_RAW_PEA]]
panel[[COL_PROB_PEA]][idx_union]      <- cols_nuevas[[COL_PROB_PEA]]
panel[[COL_CLASE_PEA]][idx_union]     <- cols_nuevas[[COL_CLASE_PEA]]
panel[[COL_FLAG_PEA]][idx_union]      <- cols_nuevas[[COL_FLAG_PEA]]
panel[[COL_PROB_RAW_EDAD]][idx_union] <- cols_nuevas[[COL_PROB_RAW_EDAD]]
panel[[COL_PROB_EDAD]][idx_union]     <- cols_nuevas[[COL_PROB_EDAD]]
panel[[COL_CLASE_EDAD]][idx_union]    <- cols_nuevas[[COL_CLASE_EDAD]]
panel[[COL_FLAG_EDAD]][idx_union]     <- cols_nuevas[[COL_FLAG_EDAD]]

# Columnas con umbral de calibración (determinado en sección 8e). D-100 (DD-3): cada objeto usa el τ
# calibrado sobre el universo que clasifica. PEA: la columna vigente (τ de la regla vigente) y la
# gemela _ocup (τ de todos los ocupados). Edad: siempre el τ de todos los ocupados, sin gemela.
# Con la regla B los dos τ coinciden y las tres columnas son las de hasta D-099.
clase_cal_raw      <- if_else(pred_clip >= umbral_calibracion, "Formal", "Informal")
e08b_clase_cal_ocup <- if_else(pred_clip >= e08b_tau_B$umbral, "Formal", "Informal")

panel[[COL_CLASE_CAL_PEA]]      <- NA_character_
panel[[COL_CLASE_CAL_OCUP_PEA]] <- NA_character_
panel[[COL_CLASE_CAL_EDAD]]     <- NA_character_
panel[[COL_CLASE_CAL_PEA]][idx_union]      <- if_else(en_pea,  clase_cal_raw,       NA_character_)
panel[[COL_CLASE_CAL_OCUP_PEA]][idx_union] <- if_else(en_pea,  e08b_clase_cal_ocup, NA_character_)
panel[[COL_CLASE_CAL_EDAD]][idx_union]     <- if_else(en_edad, e08b_clase_cal_ocup, NA_character_)
rm(e08b_clase_cal_ocup)

cat("  Clasificación con umbral calibración (", round(umbral_calibracion, 4), ", regla ", REGLA_NIVEL,
    "; columna _ocup y edad con ", round(e08b_tau_B$umbral, 4), ") agregada\n", sep = "")

# D-100 (DD-7): la híbrida y su origen, para TODAS las filas del panel, con la regla vigente
# (lib/regla_hibrida.R). Los consumidores (e08k, e08g/h/i, e09d, e11a, el exportador) la leen en
# vez de rearmarla. Desde el rediseño, con la regla A, la fila Observado es la clasificación dual.
e08b_hib <- hibrida_regla(condicion_formalidad = e08b_cf_panel, periodo_id = panel$periodo_id,
                          tipo_estimacion_pea = panel$tipo_estimacion_pea,
                          formalidad_valida = panel$formalidad_valida,
                          clase_vigente = panel[[COL_CLASE_CAL_PEA]], clase_ocup = panel[[COL_CLASE_CAL_OCUP_PEA]],
                          regla = REGLA_NIVEL)
panel[[COL_HIBRIDA_PEA]]        <- e08b_hib$clase
panel[[COL_ORIGEN_HIBRIDA_PEA]] <- e08b_hib$origen
rm(e08b_hib)
if (SERIE_OBSERVADA_REDISENO) {
  e08b_m_red <- panel$periodo_id %in% TRIMESTRES_OBSERVADOS & panel$tipo_estimacion_pea %in% "Observado"
  e08b_dual  <- oficial_a_binario(as.character(panel$formalidad_valida[e08b_m_red]))
  e08b_ok    <- !is.na(panel[[COL_HIBRIDA_PEA]][e08b_m_red]) & !is.na(e08b_dual) &
    panel[[COL_ORIGEN_HIBRIDA_PEA]][e08b_m_red] %in% "observado_dual" &
    panel[[COL_HIBRIDA_PEA]][e08b_m_red] == e08b_dual
  hard_stop(all(e08b_ok),
            "e08b: en el rediseño hay filas Observado cuya híbrida no es la clasificación dual (o es NA)",
            id = "F-HIBRIDA-REDISENO", valor = sum(!e08b_ok), umbral = 0,
            metrica = "filas Observado del rediseño con híbrida distinta de la clasificación dual o NA",
            universo = "Observado en TRIMESTRES_OBSERVADOS", n = sum(e08b_m_red))
  rm(e08b_m_red, e08b_dual, e08b_ok)
}
cat("  Híbrida (regla ", REGLA_NIVEL, ") por origen: ",
    paste(names(table(panel[[COL_ORIGEN_HIBRIDA_PEA]], useNA = "ifany")),
          table(panel[[COL_ORIGEN_HIBRIDA_PEA]], useNA = "ifany"), sep = " = ", collapse = " | "), "\n", sep = "")

# Eliminar columnas auxiliares de elegibilidad
panel <- panel %>%
  select(-elegible_pea, -elegible_edad, -elegible_union)

cat("  Panel final:", format(nrow(panel), big.mark = ","), "×", ncol(panel), "\n")
cat("  Columnas nuevas", SUFIJO, ": 13 (2 prob_raw, 2 prob, 2 clase_youden,",
    "2 clase_cal, 1 clase_cal_ocup, 2 flag, híbrida y origen)\n")

# Verificar: N total no cambió
hard_stop(nrow(panel) == N_PANEL_ORIGINAL,
          paste("Panel final tiene", nrow(panel), "obs — esperadas", N_PANEL_ORIGINAL))

# Verificar: no hay NAs inesperados en elegibles
n_na_prob_pea  <- sum(is.na(panel[[COL_PROB_PEA]]) &
                        panel$tipo_estimacion_pea %in% TIPOS_ELEGIBLES_PEA)
n_na_prob_edad <- sum(is.na(panel[[COL_PROB_EDAD]]) &
                        panel$tipo_estimacion_edad %in% TIPOS_ELEGIBLES_EDAD)

if (n_na_prob_pea  > 0) cat("  ⚠️ WARN:", n_na_prob_pea,  "NAs en", COL_PROB_PEA, "para PEA elegible\n")
if (n_na_prob_edad > 0) cat("  ⚠️ WARN:", n_na_prob_edad, "NAs en", COL_PROB_EDAD, "para Edad elegible\n")

# Distribución final — Universo PEA
cat("\n  Distribución final — Universo PEA:\n")
resumen_pea <- panel %>%
  group_by(tipo_estimacion_pea) %>%
  summarise(
    n = n(),
    pct = round(n / nrow(panel) * 100, 2),
    n_con_pred = sum(!is.na(.data[[COL_PROB_PEA]])),
    tasa_formal_youden = round(mean(.data[[COL_CLASE_PEA]] == "Formal", na.rm = TRUE) * 100, 1),
    # D-100 (DD-3): con el τ de todos los ocupados (el sentido de hasta D-099; igual con la regla B)
    tasa_formal_cal    = round(mean(.data[[COL_CLASE_CAL_OCUP_PEA]] == "Formal", na.rm = TRUE) * 100, 1),
    .groups = "drop"
  )
# D-100: la columna vigente sobre los ocupados del bloque no asalariado de cada tipo (NA en
# Potencial_desocupado, que no es bloque aunque su condicion_formalidad sea NA)
e08b_blq_panel <- bloque_predicho(e08b_cf_panel)
resumen_pea$tasa_formal_cal_bloque <- vapply(seq_len(nrow(resumen_pea)), function(i) {
  t <- resumen_pea$tipo_estimacion_pea[i]
  if (identical(t, HIBRIDA_TIPO_DESOCUP)) return(NA_real_)
  m <- panel$tipo_estimacion_pea %in% t & e08b_blq_panel
  if (!any(m)) return(NA_real_)
  round(mean(panel[[COL_CLASE_CAL_PEA]][m] == "Formal", na.rm = TRUE) * 100, 1)
}, numeric(1))
rm(e08b_blq_panel, e08b_cf_panel)   # último uso del vector de condicion_formalidad (DD-7: se libera)
print(resumen_pea)

# Distribución final — Universo Edad
cat("\n  Distribución final — Universo Edad 18-60:\n")
resumen_edad <- panel %>%
  group_by(tipo_estimacion_edad) %>%
  summarise(
    n = n(),
    pct = round(n / nrow(panel) * 100, 2),
    n_con_pred = sum(!is.na(.data[[COL_PROB_EDAD]])),
    tasa_formal_youden = round(mean(.data[[COL_CLASE_EDAD]] == "Formal", na.rm = TRUE) * 100, 1),
    tasa_formal_cal    = round(mean(.data[[COL_CLASE_CAL_EDAD]] == "Formal", na.rm = TRUE) * 100, 1),
    .groups = "drop"
  )
print(resumen_edad)

cat("  [✅] Panel final ensamblado\n")


# 🪫 11. GUARDADO: PANEL + CONTRATO ---------------------------------------------
cat("\n── 11. Guardado de outputs ─────────────────────────────────────────\n")

# 11a. Panel final (la variante no escribe panel: D-123, sin copias)
if (E08B_VARIANTE == "base") {
saveRDS(panel, PATH_PANEL_OUT)
cat("  [✅] Panel guardado:", basename(PATH_PANEL_OUT), "\n")
cat("       ", format(nrow(panel), big.mark = ","), "×", ncol(panel), "\n")
}

# 11b. Contrato
# D-100 (DD-3): la tasa calibrada de los desocupados con la columna _ocup (τ de todos los ocupados;
# igual con la regla B) y, aparte e informativa, con la columna vigente (_cal_bloque)
resumen_desocu_pea <- panel %>%
  filter(tipo_estimacion_pea == "Potencial_desocupado") %>%
  summarise(
    n = n(),
    tasa_formal_youden = mean(.data[[COL_CLASE_PEA]] == "Formal", na.rm = TRUE),
    tasa_formal_cal    = mean(.data[[COL_CLASE_CAL_OCUP_PEA]] == "Formal", na.rm = TRUE),
    tasa_formal_cal_bloque = mean(.data[[COL_PROB_PEA]] >= e08b_tau_A$umbral, na.rm = TRUE)   # D-100: τ del bloque, con las dos reglas
  )

resumen_inactivos_edad <- panel %>%
  filter(tipo_estimacion_edad == "Potencial_inactivo") %>%
  summarise(
    n = n(),
    tasa_formal_youden = mean(.data[[COL_CLASE_EDAD]] == "Formal", na.rm = TRUE),
    tasa_formal_cal    = mean(.data[[COL_CLASE_CAL_EDAD]] == "Formal", na.rm = TRUE),
    tasa_formal_cal_bloque = mean(.data[[COL_PROB_EDAD]] >= e08b_tau_A$umbral, na.rm = TRUE)   # D-100, informativo: τ del bloque
  )

# D-100 (DD-19, lista de Paper 12 del 27/11): los desocupados potenciales por trimestre, ponderados por
# pondera: n, probabilidad media (no depende de τ) y tasa clasificada con la columna _ocup; y la
# probabilidad media agrupada. Hasta D-099 solo había la tasa clasificada agrupada y sin ponderar.
e08b_desoc <- panel$tipo_estimacion_pea %in% "Potencial_desocupado"
e08b_desocupados_trim <- data.frame(periodo_id = panel$periodo_id[e08b_desoc], w = panel$pondera[e08b_desoc],
                                    p = panel[[COL_PROB_PEA]][e08b_desoc],
                                    f = as.integer(panel[[COL_CLASE_CAL_OCUP_PEA]][e08b_desoc] == "Formal")) %>%
  group_by(periodo_id) %>%
  summarise(n = n(), n_con_pred = sum(!is.na(p)),
            prob_formal_media_pond = weighted.mean(p[!is.na(p)], w[!is.na(p)]),
            tasa_formal_cal_pond   = weighted.mean(f[!is.na(f)], w[!is.na(f)]), .groups = "drop") %>%
  as.data.frame()
e08b_ok_p <- e08b_desoc & !is.na(panel[[COL_PROB_PEA]])
e08b_prob_media_desoc <- weighted.mean(panel[[COL_PROB_PEA]][e08b_ok_p], panel$pondera[e08b_ok_p])
rm(e08b_desoc, e08b_ok_p)

contrato_08 <- list(
  script              = "e08b_backcasting_GLM.R",
  fecha               = Sys.time(),
  sufijo_modelo       = SUFIJO,
  ajuste_proyeccion   = AJUSTE_PROYECCION,   # D-105 (DP-4)
  # Ronda v4 (Paper 35, 14/12/2026): ocupados del panel y los sin θ que la serie excluye
  n_ocupados_panel        = e08b_n_ocupados,
  n_sin_theta_ocup        = e08b_n_sin_theta_ocup,
  pct_sin_theta_ocup_pond = e08b_pct_sin_theta_ocup_w,

  # Modelo usado
  modelo_origen       = if (AJUSTE_PROYECCION == "posterior") "07g (posterior sin penalizar, glm binomial, D-105)" else "07b (base, sin interacciones, cv.glmnet binomial)",
  lambda_1se          = cv_fit$lambda.1se,
  umbral_youden       = umbral,
  umbral_calibracion  = umbral_calibracion,

  # Métricas de referencia (07b test)
  auc_roc_test_07b    = c07b$auc_roc,   # D-066: del contrato de e07g
  hl_pvalue_07b       = hl_pval_07b,   # D-066: del contrato de e07g
  hl_chi2_07b         = c07b$hl_stat,
  pred_fuera_01_07b   = c07b$pct_fuera_01,

  # Panel
  id_var_usada        = ID_VAR,
  panel_input         = paste0("08_panel_formalidad_", SUFIJO_MODELO_LPM, ".rds"),
  n_panel_total       = nrow(panel),
  n_cols_panel        = ncol(panel),
  nota_estructura     = paste0(   # D-100: calculada desde el panel (hasta D-099, «(90 cols) + 10 cols» a mano)
    "Panel ", SUFIJO, " = panel ", SUFIJO_MODELO_LPM, " (", e08b_n_cols_entrada, " cols) + ",
    ncol(panel) - e08b_n_cols_entrada, " cols ", SUFIJO, ". ",
    "tipo_estimacion_pea/edad heredados del LPM (no recreados). ",
    "formalidad_valida heredada del LPM."
  ),

  # Universos
  universo_pea = list(
    n_elegible          = n_elegible_pea,
    n_por_tipo          = table(panel$tipo_estimacion_pea),
    pct_pred_fuera_01   = round(mean(panel[[COL_FLAG_PEA]], na.rm = TRUE) * 100, 4),
    pred_fuera_negativas = sum(panel[[COL_PROB_RAW_PEA]] < 0, na.rm = TRUE),
    pred_fuera_positivas = sum(panel[[COL_PROB_RAW_PEA]] > 1, na.rm = TRUE),
    media_prob_formal   = round(mean(panel[[COL_PROB_PEA]], na.rm = TRUE), 4),
    resumen_tipos       = resumen_pea,
    n_desocupados_pred  = resumen_desocu_pea$n,
    tasa_formal_desocupados_youden = round(resumen_desocu_pea$tasa_formal_youden, 4),
    tasa_formal_desocupados_cal    = round(resumen_desocu_pea$tasa_formal_cal, 4),
    # D-100: informativos y de la lista de Paper 12 (DD-19)
    tasa_formal_desocupados_cal_bloque = round(resumen_desocu_pea$tasa_formal_cal_bloque, 4),
    prob_formal_media_desocupados_pond = e08b_prob_media_desoc,
    desocupados_por_trimestre          = e08b_desocupados_trim
  ),

  universo_edad = list(
    edad_min            = EDAD_MIN,
    edad_max            = EDAD_MAX,
    n_elegible          = n_elegible_edad,
    n_por_tipo          = table(panel$tipo_estimacion_edad),
    pct_pred_fuera_01   = round(mean(panel[[COL_FLAG_EDAD]], na.rm = TRUE) * 100, 4),
    pred_fuera_negativas = sum(panel[[COL_PROB_RAW_EDAD]] < 0, na.rm = TRUE),
    pred_fuera_positivas = sum(panel[[COL_PROB_RAW_EDAD]] > 1, na.rm = TRUE),
    media_prob_formal   = round(mean(panel[[COL_PROB_EDAD]], na.rm = TRUE), 4),
    resumen_tipos       = resumen_edad,
    n_inactivos_pred    = resumen_inactivos_edad$n,
    tasa_formal_inactivos_youden = round(resumen_inactivos_edad$tasa_formal_youden, 4),
    tasa_formal_inactivos_cal    = round(resumen_inactivos_edad$tasa_formal_cal, 4),
    tasa_formal_inactivos_cal_bloque = round(resumen_inactivos_edad$tasa_formal_cal_bloque, 4),   # D-100, informativo
    # D-100 (DD-19, lista de Paper 12): A15 de §3.13 (A7 a A9 no aplican: la logística no sale de [0,1])
    valores_imputados_inactivos = e08b_valores_imputados   # list(moda, mediana): data.frame(variable, valor)
  ),

  # Unión
  n_union             = n_elegible_union,
  n_solo_pea          = n_solo_pea,
  n_solo_edad         = n_solo_edad,
  n_ambos             = n_ambos,

  # Predicciones globales
  pct_pred_fuera_01_union = pct_fuera,

  # Validación en ventana training
  auc_global_train    = auc_global_train,
  mae_global_train    = mae_global_train,
  accuracy_train      = acc_train,
  f1_train            = f1_train,
  mcc_train           = mcc_train,
  comp_por_trimestre  = comp_por_trimestre,
  delta_max_pp        = delta_max,
  nota_calibracion    = paste0(
    sprintf("GLM binomial garantiza pred en [0,1] nativamente (H-L p = %.3f en prueba, contrato de e07g). ", hl_pval_07b),
    "Delta max (clasificación Youden) = ", delta_max, " pp. ",
    "Umbral Youden (", round(umbral, 4), ") optimiza sens+esp. ",
    if (TAU_POBLACION == "bloque")
      paste0("Umbral calibración (", round(umbral_calibracion, 4), ", regla del bloque, D-093) iguala la tasa ",
             "clasificada del bloque no asalariado a la observada en ", length(TRIMESTRES_TAU), " trimestres (",
             TAU_UNIVERSO, "); el τ de todos los ocupados (", round(e08b_tau_B$umbral, 4), ") va en ",
             "umbral_calibracion_regla_B. ")
    else paste0("Umbral calibración (", round(umbral_calibracion, 4), ") iguala tasa predicha ≈ observada. "),
    "A diferencia del LPM, no hay clipping: pred_raw = pred_clip siempre."
  ),

  # Métricas con umbral de calibración. D-100 (DD-6): sobre la población del τ vigente ($universo)
  metricas_calibracion = c(e08b_mcal, list(universo = e08b_universo_tau)),
  metricas_calibracion_regla_B = c(e08b_mcal_B, list(universo = "ocupados")),   # D-100: todos los ocupados, τ de B

  # D-100 (DD-4): τ de las dos reglas, calculados siempre (REGLA_NIVEL solo elige el vigente)
  regla_nivel                = REGLA_NIVEL,
  umbral_calibracion_regla_A = e08b_tau_A$umbral,
  umbral_calibracion_regla_B = e08b_tau_B$umbral,
  calibracion_regla_A = e08b_tau_lista(e08b_tau_A, "A", "bloque_no_asalariado"),
  calibracion_regla_B = e08b_tau_lista(e08b_tau_B, "B", "ocupados"),

  # Hold-out
  metricas_holdout    = metricas_holdout,

  # D-098 / D-099 (fase 1, campos nuevos; ESPEC §5.3): ventana y conjuntos de trimestres,
  # calibración de τ (vigente y alternativa) y error fuera de muestra por trimestre
  ventana_y_observados = list(
    etiqueta    = ETIQUETA_VENTANA,
    ventana     = TRIMESTRES_FORMALIDAD,
    observados  = TRIMESTRES_OBSERVADOS,
    previos     = TRIMESTRES_PREVIOS,
    posteriores = TRIMESTRES_POSTERIORES,
    validacion  = TRIMESTRES_VALIDACION,
    primer_trimestre_rediseno = PRIMER_TRIMESTRE_REDISENO
  ),
  # D-100 (DD-4): calibracion_tau describe el τ vigente; los subcampos de hasta D-099 (universo,
  # trimestres, n, tasa_obs, umbral) van primero y sin cambio, los nuevos después
  calibracion_tau = e08b_tau_lista(e08b_tau, REGLA_NIVEL, e08b_universo_tau),
  calibracion_alternativa = list(universo = TAU_UNIVERSO_ALT, trimestres = TRIMESTRES_TAU_ALT,
                                 n = e08b_tau_alt$n, tasa_obs = e08b_tau_alt$tasa_obs, umbral = e08b_tau_alt$umbral,
                                 poblacion = e08b_universo_tau),
  fuera_muestra         = e08b_fm$fuera_muestra,
  fuera_muestra_resumen = e08b_fm$fuera_muestra_resumen,
  hogares_ventana = list(
    n_hogares = length(e08b_hogares_ventana),
    regla     = "hogar (codusu limpio, de id_individuo_hist) con alguna fila del panel en un trimestre de la ventana"
  ),

  # Notas metodológicas
  nota_desocupados    = paste0(
    "Desocupados (Potencial_desocupado): el GLM binomial es más apropiado que el LPM ",
    "para este subgrupo porque garantiza probabilidades en [0,1] sin clipping. ",
    "En el LPM, el 81% de desocupados tenía pred < 0 (clipping masivo). ",
    "Con el GLM, las probabilidades son válidas aunque el perfil θ_A sea extremo ",
    "(función logística acota la extrapolación). Variables laborales provienen del ",
    "empleo anterior (coalesce ≤3 años) para desocupados con experiencia reciente. ",
    "Sin experiencia laboral reciente: imputación genérica por step_impute_mode."
  ),
  nota_inactivos      = paste0(
    "Inactivos 18-60 (Potencial_inactivo, solo universo _edad): ",
    "formalidad potencial estructural dado perfil latente (θ) y covariables. ",
    "Variables laborales imputadas por step_impute_mode (moda del training). ",
    "Interpretar con cautela en paper. El GLM produce probabilidades acotadas ",
    "incluso para perfiles extremos, lo que mejora la calidad de la imputación ",
    "respecto al LPM (sin clipping masivo)."
  )
)

if (AJUSTE_PROYECCION == "posterior") contrato_08$separacion_post_pct <- e08b_pct   # D-105 (DP-3, DP-9): por trimestre
# D-106 (campo nuevo, solo con el posterior): τ de todos los ocupados calibrado sobre las probabilidades
# del LASSO penalizado, con la regla y la población de umbral_calibracion_regla_B; lo lee e09c (DP-2)
if (AJUSTE_PROYECCION == "posterior") contrato_08$umbral_calibracion_regla_B_penalizado <- e08b_tau_B_pen$umbral
if (E08B_VARIANTE == "base") {
saveRDS(contrato_08, PATH_CONTRATO_OUT)
cat("  [✅] Contrato guardado:", basename(PATH_CONTRATO_OUT), "\n")
} else {
  # 11c. Variante interacciones: tasa de formalidad de los ocupados por trimestre, ponderada por pondera, con la
  # serie híbrida PEA (la canónica, la que extrae e11a) y con la clase calibrada de todos los ocupados (_ocup),
  # base (panel de e08b) contra interacciones (este panel). Diferencias en puntos porcentuales.
  e08b_cols <- c(ID_VAR, "periodo_id", "pondera", "condicion_actividad", COL_HIBRIDA_PEA, COL_CLASE_CAL_OCUP_PEA)
  hard_stop(all(e08b_cols %in% names(panel)), "e08b --variante interacciones: faltan columnas en el panel de la variante")
  panel <- panel[, e08b_cols]; gc(verbose = FALSE)
  e08b_base <- readRDS(PATH_08_PANEL_GLM)
  hard_stop(all(e08b_cols %in% names(e08b_base)), "e08b --variante interacciones: faltan columnas en el panel base")
  e08b_base <- e08b_base[, e08b_cols]; gc(verbose = FALSE)
  # Mismas filas, en el mismo orden y con el mismo ponderador: ata el panel base a la entrada de esta corrida
  hard_stop(nrow(e08b_base) == nrow(panel) && identical(e08b_base[[ID_VAR]], panel[[ID_VAR]]) &&
              identical(e08b_base$periodo_id, panel$periodo_id) && identical(e08b_base$pondera, panel$pondera),
            "e08b --variante interacciones: el panel base no tiene las mismas filas, orden o pondera que esta corrida",
            id = "F-08B-INTER-FILAS", metrica = "filas del panel base distintas de las de la variante", valor = 0L,
            umbral = 0, n = nrow(panel))
  e08b_tasa <- function(d, col) {
    ok <- d$condicion_actividad %in% "Ocupado" & d[[col]] %in% c("Formal", "Informal")
    data.frame(periodo_id = d$periodo_id[ok], w = d$pondera[ok], f = d[[col]][ok] == "Formal") %>%
      group_by(periodo_id) %>% summarise(tasa = sum(w * f) / sum(w), .groups = "drop")
  }
  e08b_comp <- e08b_tasa(e08b_base, COL_HIBRIDA_PEA) %>% rename(tasa_hib_base = tasa) %>%
    full_join(e08b_tasa(panel, COL_HIBRIDA_PEA) %>% rename(tasa_hib_inter = tasa), by = "periodo_id") %>%
    full_join(e08b_tasa(e08b_base, COL_CLASE_CAL_OCUP_PEA) %>% rename(tasa_cal_base = tasa), by = "periodo_id") %>%
    full_join(e08b_tasa(panel, COL_CLASE_CAL_OCUP_PEA) %>% rename(tasa_cal_inter = tasa), by = "periodo_id") %>%
    arrange(periodo_id) %>%
    mutate(dif_hib_pp = 100 * (tasa_hib_inter - tasa_hib_base),
           dif_cal_pp = 100 * (tasa_cal_inter - tasa_cal_base),
           retroproyectado = !periodo_id %in% TRIMESTRES_OBSERVADOS) %>%
    as.data.frame()
  hard_stop(!anyNA(e08b_comp[, c("tasa_hib_base", "tasa_hib_inter", "tasa_cal_base", "tasa_cal_inter")]) &&
              any(e08b_comp$retroproyectado),
            "e08b --variante interacciones: hay trimestres sin tasa en alguna de las dos series, o ninguno retroproyectado")
  e08b_resumir <- function(dif, trim) {
    k <- which.max(abs(dif))
    list(dif_max_abs_pp = abs(dif[k]), dif_max_pp = dif[k], trimestre_max = trim[k], dif_media_abs_pp = mean(abs(dif)))
  }
  e08b_r <- e08b_comp$retroproyectado
  e08b_base_c08 <- readRDS(PATH_08_CONTRATO_GLM)
  contrato_inter <- list(
    script     = "e08b_backcasting_GLM.R --variante interacciones",
    fecha      = Sys.time(),
    modelo     = "GLM posterior de e07i (interacciones sección × categoría ocupacional)",
    n_trimestres = nrow(e08b_comp), n_retroproyectados = sum(e08b_r),
    umbral_youden_inter      = umbral,
    umbral_calibracion_inter = umbral_calibracion,
    umbral_calibracion_base  = e08b_base_c08$umbral_calibracion,
    # τ de todos los ocupados: el que define la columna _ocup (tasa_cal_*)
    umbral_calibracion_regla_B_inter = e08b_tau_B$umbral,
    umbral_calibracion_regla_B_base  = e08b_base_c08$umbral_calibracion_regla_B,
    auc_holdout_inter = if (is.null(metricas_holdout)) NA_real_ else metricas_holdout$auc,
    auc_holdout_base  = e08b_base_c08$metricas_holdout$auc %||% NA_real_,
    hib_retro  = e08b_resumir(e08b_comp$dif_hib_pp[e08b_r], e08b_comp$periodo_id[e08b_r]),
    hib_todos  = e08b_resumir(e08b_comp$dif_hib_pp,         e08b_comp$periodo_id),
    cal_retro  = e08b_resumir(e08b_comp$dif_cal_pp[e08b_r], e08b_comp$periodo_id[e08b_r]),
    cal_todos  = e08b_resumir(e08b_comp$dif_cal_pp,         e08b_comp$periodo_id),
    por_trimestre = e08b_comp
  )
  saveRDS(contrato_inter, PATH_CONTRATO_OUT)
  cat("  [✅] Contrato de comparación guardado:", basename(PATH_CONTRATO_OUT), "\n")
  cat(sprintf("  Híbrida, retroproyectados: dif. máx. abs. %.2f pp (%s) | media abs. %.2f pp\n",
              contrato_inter$hib_retro$dif_max_abs_pp, contrato_inter$hib_retro$trimestre_max,
              contrato_inter$hib_retro$dif_media_abs_pp))
  cat(sprintf("  Calibrada _ocup, retroproyectados: dif. máx. abs. %.2f pp (%s) | media abs. %.2f pp\n",
              contrato_inter$cal_retro$dif_max_abs_pp, contrato_inter$cal_retro$trimestre_max,
              contrato_inter$cal_retro$dif_media_abs_pp))
  cat(sprintf("  τ calibración: base %.4f | interacciones %.4f | Youden interacciones %.4f\n",
              contrato_inter$umbral_calibracion_base, umbral_calibracion, umbral))
  rm(e08b_base, e08b_comp, e08b_r, e08b_base_c08, e08b_tasa, e08b_resumir, e08b_cols); gc(verbose = FALSE)
}


# 📑 Checklist -----------------------------------------------------------------

end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "secs"))

cat("\n═══════════════════════════════════════════════════════════════════\n")
cat("📋 CHECKLIST SCRIPT 08 GLM:\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("   [✅] Panel: %s obs (esperado: %s)\n",
            format(nrow(panel), big.mark = ","),
            format(N_PANEL_ORIGINAL, big.mark = ",")))
cat(sprintf("   [✅] Universo PEA: %s obs con predicción\n",
            format(n_elegible_pea, big.mark = ",")))
cat(sprintf("   [✅] Universo Edad 18-60: %s obs con predicción\n",
            format(n_elegible_edad, big.mark = ",")))
cat(sprintf("   [✅] Pred fuera [0,1] (GLM garantiza 0.00%%): %.4f%%\n", pct_fuera))
cat(sprintf("   [✅] AUC global (training): %.4f\n",
            auc_global_train))
cat(sprintf("   [✅] Umbral Youden: %.4f | Umbral calibración (regla %s): %.4f | τ de todos los ocupados: %.4f\n",
            umbral, REGLA_NIVEL, umbral_calibracion, e08b_tau_B$umbral))
cat(sprintf("   [✅] Delta max (Youden): %.2f pp | (Calibración): %.2f pp\n",
            delta_max, delta_max_cal))
if (!is.null(metricas_holdout)) {
  cat(sprintf("   [✅] AUC hold-out: %.4f\n", metricas_holdout$auc))
} else {
  cat("   [ℹ️] Hold-out no disponible\n")
}
cat("───────────────────────────────────────────────────────────────────\n")
cat("   Outputs:\n")
cat("   →", PATH_PANEL_OUT, "\n")
cat("   →", PATH_CONTRATO_OUT, "\n")
cat("───────────────────────────────────────────────────────────────────\n")
cat("   SIGUIENTE: e08e_reporte_backcasting_GLM.R (reporte HTML)\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("   ⏱️  Tiempo total: %.1f segundos\n\n", elapsed))

toc()
