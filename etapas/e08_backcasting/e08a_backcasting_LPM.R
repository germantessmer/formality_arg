# 🌟 e08a_backcasting_LPM.R 🌟 ####
# OBJETIVO: Aplicar modelo LASSO-LPM (07b base, sin interacciones) al panel
#           completo (1.79M obs, 2016T4–2025T3) para predecir formalidad donde
#           no está observada. Doble universo de backcasting:
#             _pea  → PEA (Ocupados + Desocupados) con θ
#             _edad → Población 18-60 años con θ (incluye inactivos)
#
# INPUTS:
#   PATH_06_THETA = DIR_DATOS / 06_theta_predichos{,_B}.rds (según MODELO_HETEROFACTOR)
#   DIR_MODELOS   / e07a_modelo_lasso_{SUFIJO}.rds     (cv.glmnet)
#   DIR_MODELOS   / e07a_recipe_lasso_{SUFIJO}.rds     (recipe prepped para bake)
#   DIR_CONTRATOS / ee07{a,f,k}_contrato_lasso_{SUFIJO}.rds  (vars seleccionadas)
#   DIR_CONTRATOS / ee07{b,g,l}_contrato_postlasso_{SUFIJO}.rds (umbral Youden)
#
# OUTPUTS:
#   DIR_DATOS     / 08_panel_formalidad_{SUFIJO}.rds
#   DIR_CONTRATOS / e08a_contrato_backcasting_{SUFIJO}.rds
#
# LECCIONES APLICADAS: 26 (MCC as.numeric), 30 (emparejamiento_selectivo),
#   38 (%||%), 44 (c07b metricas_clf WIDE: $umbral[1]),
#   45 (theta_A/theta_B → theta_A_mA/theta_B_mA para match recipe)
#
# TIEMPO ESTIMADO: ~3-5 min (bake 1.3M obs + predict sparse)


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
tic("e08a Backcasting LPM")
start_time <- Sys.time()
cat("═══════════════════════════════════════════════════════════════════\n")
cat("SCRIPT 08 — BACKCASTING DE FORMALIDAD LABORAL (LPM)\n")
cat("Doble universo: PEA (_pea) + Edad 18-60 (_edad)\n")
cat("Inicio:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("═══════════════════════════════════════════════════════════════════\n\n")

set.seed(SEED_GLOBAL)


# 🔑 Paths locales -------------------------------------------------------------
# ── Constantes ────────────────────────────────────────────────────────────────
SUFIJO     <- SUFIJO_MODELO_LPM  # e.g. "LPM4T" — definido en parametros.R
EDAD_MIN   <- BACKCAST_EDAD_MIN
EDAD_MAX   <- BACKCAST_EDAD_MAX
ID_VAR     <- "id_individuo_hist"

NIVELES_VALIDOS <- c("Formal oficial", "Informal oficial")

# Labels que indican "no aplica" en variables laborales — convertir a NA para
# que step_impute_mode del recipe las impute con la moda del training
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

# ── Paths ─────────────────────────────────────────────────────────────────────
# D-055 (24/10/2026): el panel con θ es PATH_06_THETA, que respeta
# MODELO_HETEROFACTOR. Hasta esa fecha decía "06_theta_predichos.rds" escrito a
# mano, y en la subcorrida B (01_subcorrida_B.R) e08a/e08b/e08c aplicaban los
# modelos entrenados con los θ del B a los θ del A: la "sobrepredicción" del B
# (2,4 a 3,0 puntos) que citaba el cap. 6 era ese artefacto.
PATH_PANEL        <- PATH_06_THETA
PATH_MODELO       <- file.path(DIR_MODELOS, paste0("e07a_modelo_lasso_", SUFIJO, ".rds"))
PATH_RECIPE       <- file.path(DIR_MODELOS, paste0("e07a_recipe_lasso_", SUFIJO, ".rds"))
PATH_07A_CONTRATO <- file.path(DIR_CONTRATOS, paste0("e07a_contrato_lasso_", SUFIJO, ".rds"))
PATH_07B_CONTRATO <- file.path(DIR_CONTRATOS, paste0("e07b_contrato_postlasso_", SUFIJO, ".rds"))

PATH_PANEL_OUT    <- file.path(DIR_DATOS, paste0("08_panel_formalidad_", SUFIJO, ".rds"))
PATH_CONTRATO_OUT <- file.path(DIR_CONTRATOS, paste0("e08a_contrato_backcasting_", SUFIJO, ".rds"))


# 🪫 1. CARGA DE DATOS Y OBJETOS ------------------------------------------------
cat("── 1. Carga de datos y objetos ────────────────────────────────────\n")

hard_stop(file.exists(PATH_PANEL),
          paste("Panel no encontrado:", PATH_PANEL))
hard_stop(file.exists(PATH_MODELO),
          paste("Modelo no encontrado:", PATH_MODELO))
hard_stop(file.exists(PATH_RECIPE),
          paste("Recipe no encontrado:", PATH_RECIPE))
hard_stop(file.exists(PATH_07A_CONTRATO),
          paste("Contrato 07a no encontrado:", PATH_07A_CONTRATO))
hard_stop(file.exists(PATH_07B_CONTRATO),
          paste("Contrato 07b no encontrado:", PATH_07B_CONTRATO))
hard_stop(file.exists(PATH_02_PANEL_TAX),
          paste("Panel 02 (condicion_formalidad) no encontrado:", PATH_02_PANEL_TAX))

# D-098 (fase 1): condicion_formalidad del panel 02, para el universo «bloque predicho» del
# fuera de muestra (D-093; el panel 08 no la trae). Se lee antes del panel para no sumar
# picos de RAM; se une a id_cols_union en la sección 5 y no va al panel de salida.
e08a_cf <- readRDS(PATH_02_PANEL_TAX)[, c(ID_VAR, "periodo_id", "condicion_formalidad")]
hard_stop(anyDuplicated(e08a_cf[, c(ID_VAR, "periodo_id")]) == 0,
          "e08a: PATH_02_PANEL_TAX con claves (id_individuo_hist, periodo_id) duplicadas")
invisible(gc(verbose = FALSE))

panel        <- readRDS(PATH_PANEL)
# D-100 (DD-7): condicion_formalidad alineada al panel COMPLETO, solo para armar la híbrida de la
# sección 10 para todas las filas (también las de fuera de la unión, como «Sin_theta», que reciben la
# medida vieja). Vector de trabajo: no va al panel. left_join many-to-one conserva el orden del panel,
# y hasta el guardado el panel solo gana y pierde columnas (mutate/select, sin filtrar ni reordenar
# filas; N_PANEL_ORIGINAL lo frena en la sección 10), así que el vector sigue alineado al que se guarda.
e08a_cf_panel <- dplyr::left_join(panel[, c(ID_VAR, "periodo_id")], e08a_cf, by = c(ID_VAR, "periodo_id"),
                                  relationship = "many-to-one")$condicion_formalidad
hard_stop(length(e08a_cf_panel) == nrow(panel),
          "e08a: el join de condicion_formalidad con el panel completo cambió el n")
cv_fit       <- readRDS(PATH_MODELO)
recipe_lasso <- readRDS(PATH_RECIPE)
c07a         <- readRDS(PATH_07A_CONTRATO)
c07b         <- readRDS(PATH_07B_CONTRATO)
verificar_ajuste(c07b, "e07b")   # D-105 (DP-4)
if (AJUSTE_PROYECCION == "posterior" && !THETA_EN_MODELO)   # D-094 (subcorrida N): completo, sin θ (lo frena F-SIN-THETA, §9)
  hard_stop(!is.null(c07b$coef_post) && !anyNA(c07b$coef_post),
            "e08a: el contrato de e07b no trae coef_post completo (D-105, DP-5; modelo sin factores, D-094)",
            id = "F-08A-COEF-POST", metrica = "contrato de e07b con coef_post completo (1 = sí; modelo sin factores, D-094)",
            valor = as.numeric(!is.null(c07b$coef_post) && !anyNA(c07b$coef_post)), umbral = 1)
if (AJUSTE_PROYECCION == "posterior" && THETA_EN_MODELO)
  hard_stop(!is.null(c07b$coef_post) && !anyNA(c07b$coef_post) && "theta_A_mA" %in% names(c07b$coef_post),
            "e08a: el contrato de e07b no trae coef_post completo, con theta_A_mA (D-105, DP-5; D-066)",
            id = "F-08A-COEF-POST", metrica = "contrato de e07b con coef_post completo y theta_A_mA (1 = sí)",
            valor = as.numeric(!is.null(c07b$coef_post) && !anyNA(c07b$coef_post) && "theta_A_mA" %in% names(c07b$coef_post)),
            umbral = 1)

# D-100 (DD-19, A15 de §3.13): los valores con que la receta preparada llena todo NA de un predictor:
# la moda de entrenamiento de cada nominal (step_impute_mode; sección, calificación y categoría entre
# ellos) y la mediana de entrenamiento de cada numérico (step_impute_median; antigüedad entre ellos),
# leídas con tidy() de cada paso. Solo los recibe el inactivo que llega con ese dato en NA: el que trajo
# su antigüedad de la ocupación anterior (lib/limpieza.R::armar_antiguedad) o una sección o calificación
# válida (fuera de LABELS_NO_APLICA y de las etiquetas que los step_mutate de la receta pasan a NA)
# conserva la suya. No depende de la predicción: igual con el ajuste penalizado y con el posterior. nota_inactivos no cambia (B2 de §3.13, decisión aparte).
e08a_pasos_receta <- tidy(recipe_lasso)
e08a_valores_imputados <- lapply(c(moda = "impute_mode", mediana = "impute_median"), function(tipo) {
  k <- which(e08a_pasos_receta$type == tipo)
  hard_stop(length(k) == 1L, paste0("e08a: la receta preparada no tiene un único paso step_", tipo, " (A15 de §3.13)"))
  d <- tidy(recipe_lasso, number = k)
  hard_stop(isTRUE(e08a_pasos_receta$trained[k]) && all(c("terms", "value") %in% names(d)),
            paste0("e08a: el paso step_", tipo, " de la receta no está preparado o tidy() no trae terms y value (A15)"))
  v <- unlist(d$value, use.names = FALSE)
  # Un NA en value es el valor real de la receta: el predictor no tuvo dato en el entrenamiento y el paso no
  # tiene con qué imputarlo (en V24, la mediana de busqueda_formal). Se informa tal cual; se exige una fila por variable
  hard_stop(nrow(d) > 0 && length(v) == nrow(d) && !anyNA(d$terms),
            paste0("e08a: tidy() del paso step_", tipo, " no trae una fila por variable (A15)"))
  data.frame(variable = d$terms, valor = if (tipo == "impute_mode") as.character(v) else as.numeric(v),
             stringsAsFactors = FALSE)
})
rm(e08a_pasos_receta)

cat("  Panel cargado:", format(nrow(panel), big.mark = ","), "obs ×", ncol(panel), "vars\n")
cat("  Modelo LASSO: λ.1se =", round(cv_fit$lambda.1se, 6), "\n")
cat("  Vars seleccionadas (c07a):", c07a$n_vars_sel_1se, "\n")

# Extraer umbral Youden — lección 44: c07b$metricas_clf es WIDE
umbral <- c07b$umbral_youden
cat("  Umbral Youden (c07b):", round(umbral, 4), "\n")
hard_stop(!is.na(umbral) && umbral > 0 && umbral < 1,
          paste("Umbral Youden inválido:", umbral))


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

# Crear formalidad_valida
panel <- panel %>%
  mutate(
    formalidad_valida = if_else(
      formalidad_empleo %in% NIVELES_VALIDOS,
      formalidad_empleo,
      NA_character_
    )
  )

# Verificar periodos con formalidad observada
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
e08a_hogares_ventana <- unique(hogar_de_id_hist(panel[[ID_VAR]][panel$periodo_id %in% TRIMESTRES_FORMALIDAD]))
cat("  Hogares con alguna fila en la ventana:", format(length(e08a_hogares_ventana), big.mark = ","), "\n")

# Distribución de condicion_actividad
cat("\n  condicion_actividad:\n")
print(table(panel$condicion_actividad, useNA = "ifany"))

# Cobertura θ por condición de actividad
cat("\n  Cobertura θ por condicion_actividad:\n")
panel %>%
  group_by(condicion_actividad) %>%
  summarise(
    n_total = n(),
    n_con_theta = sum(!is.na(theta_A) & !is.na(theta_B)),
    pct_cobertura = round(n_con_theta / n_total * 100, 1),
    .groups = "drop"
  ) %>%
  print()

# Distribución de edad
cat("\n  Rango de edad:", range(panel$edad, na.rm = TRUE), "\n")
cat("  N en rango", EDAD_MIN, "-", EDAD_MAX, ":",
    format(sum(panel$edad >= EDAD_MIN & panel$edad <= EDAD_MAX, na.rm = TRUE), 
           big.mark = ","), "\n")

cat("  [✅] Verificaciones iniciales OK\n")


# 🪫 3. TIPO_ESTIMACION DOBLE ---------------------------------------------------
cat("\n── 3. Construcción de tipo_estimacion (doble universo) ────────────\n")

panel <- panel %>%
  mutate(
    # ── Universo PEA ──
    tipo_estimacion_pea = case_when(
      condicion_actividad %in% c("Inactivo", "Menor", 
                                  "No respuesta", "Ns/Nr") ~ "No_aplica",
      condicion_actividad %in% c("Ocupado", "Desocupado") &
        (is.na(theta_A) | is.na(theta_B))              ~ "Sin_theta",
      condicion_actividad == "Ocupado" &
        !is.na(formalidad_valida)                       ~ "Observado",
      condicion_actividad == "Ocupado" &
        is.na(formalidad_valida)                        ~ "Backcasting",
      condicion_actividad == "Desocupado"               ~ "Potencial_desocupado",
      TRUE                                              ~ NA_character_
    ),
    # ── Universo Edad 18-60 ──
    tipo_estimacion_edad = case_when(
      edad < EDAD_MIN | edad > EDAD_MAX                 ~ "No_aplica",
      condicion_actividad %in% c("No respuesta", "Ns/Nr") ~ "No_aplica",
      is.na(theta_A) | is.na(theta_B)                   ~ "Sin_theta",
      condicion_actividad == "Ocupado" &
        !is.na(formalidad_valida)                        ~ "Observado",
      condicion_actividad == "Ocupado" &
        is.na(formalidad_valida)                         ~ "Backcasting",
      condicion_actividad == "Desocupado"                ~ "Potencial_desocupado",
      condicion_actividad == "Inactivo"                  ~ "Potencial_inactivo",
      condicion_actividad == "Menor"                     ~ "No_aplica",
      TRUE                                               ~ NA_character_
    )
  )

cat("  tipo_estimacion_pea:\n")
print(table(panel$tipo_estimacion_pea, useNA = "ifany"))
cat("\n  tipo_estimacion_edad:\n")
print(table(panel$tipo_estimacion_edad, useNA = "ifany"))

# Verificar: no debería haber NAs en ningún tipo_estimacion
n_na_pea  <- sum(is.na(panel$tipo_estimacion_pea))
n_na_edad <- sum(is.na(panel$tipo_estimacion_edad))
if (n_na_pea > 0)  cat("  ⚠️ WARN:", n_na_pea, "NAs en tipo_estimacion_pea\n")
if (n_na_edad > 0) cat("  ⚠️ WARN:", n_na_edad, "NAs en tipo_estimacion_edad\n")

cat("  [✅] tipo_estimacion construidos\n")


# 🪫 4. UNIVERSO UNIÓN ----------------------------------------------------------
cat("\n── 4. Construcción del universo unión ──────────────────────────────\n")

# Tipos elegibles por universo
TIPOS_ELEGIBLES_PEA  <- c("Observado", "Backcasting", "Potencial_desocupado")
TIPOS_ELEGIBLES_EDAD <- c("Observado", "Backcasting", "Potencial_desocupado", 
                           "Potencial_inactivo")

# Flags de elegibilidad
panel <- panel %>%
  mutate(
    elegible_pea  = tipo_estimacion_pea  %in% TIPOS_ELEGIBLES_PEA,
    elegible_edad = tipo_estimacion_edad %in% TIPOS_ELEGIBLES_EDAD,
    elegible_union = elegible_pea | elegible_edad
  )

n_elegible_pea   <- sum(panel$elegible_pea)
n_elegible_edad  <- sum(panel$elegible_edad)
n_elegible_union <- sum(panel$elegible_union)
n_solo_pea       <- sum(panel$elegible_pea & !panel$elegible_edad)
n_solo_edad      <- sum(!panel$elegible_pea & panel$elegible_edad)
n_ambos          <- sum(panel$elegible_pea & panel$elegible_edad)

cat("  Elegibles PEA:        ", format(n_elegible_pea, big.mark = ","), "\n")
cat("  Elegibles Edad 18-60: ", format(n_elegible_edad, big.mark = ","), "\n")
cat("  Unión:                ", format(n_elegible_union, big.mark = ","), "\n")
cat("    Solo PEA:           ", format(n_solo_pea, big.mark = ","),
    "(PEA fuera de 18-60)\n")
cat("    Solo Edad:          ", format(n_solo_edad, big.mark = ","),
    "(Inactivos 18-60 con θ)\n")
cat("    Ambos:              ", format(n_ambos, big.mark = ","), "\n")

# Guardar posiciones para re-armado posterior (más seguro que join)
idx_union <- which(panel$elegible_union)

# Extraer subset del universo unión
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
e08a_n_ic <- nrow(id_cols_union)
id_cols_union <- id_cols_union %>%
  left_join(mutate(e08a_cf, e08a_en_02 = TRUE), by = c(ID_VAR, "periodo_id"),
            relationship = "many-to-one") %>%
  mutate(e08a_hogar           = hogar_de_id_hist(.data[[ID_VAR]]),
         e08a_bloque_predicho = bloque_predicho(condicion_formalidad))   # D-100 (DD-2): la definición única
hard_stop(nrow(id_cols_union) == e08a_n_ic,
          "e08a: el join con condicion_formalidad cambió el n del universo unión")
rm(e08a_cf); invisible(gc(verbose = FALSE))
e08a_eval_fm <- id_cols_union$tipo_estimacion_pea %in% "Observado" &
  id_cols_union$periodo_id %in% c(TRIMESTRES_PREVIOS, TRIMESTRES_POSTERIORES)
hard_stop(!anyNA(id_cols_union$e08a_hogar) && all(id_cols_union$e08a_en_02[e08a_eval_fm] %in% TRUE),
          paste("e08a: hay filas sin clave de hogar, o filas evaluadas fuera de muestra",
                "sin su fila en el panel 02 («no vistos» o «bloque predicho» saldrían mal)"),
          id = "F-FM-INSUMOS", valor = sum(!id_cols_union$e08a_en_02[e08a_eval_fm] %in% TRUE), umbral = 0,
          metrica = "filas evaluadas fuera de muestra sin clave de hogar o sin condicion_formalidad",
          universo = "Observado en TRIMESTRES_PREVIOS y TRIMESTRES_POSTERIORES", n = sum(e08a_eval_fm))
# D-100 (DD-12): las filas que calibran τ (Observado de TRIMESTRES_TAU y TRIMESTRES_TAU_ALT) tienen su
# fila en el panel 02; sin ella condicion_formalidad sería NA y la fila entraría en silencio al bloque.
e08a_eval_tau <- id_cols_union$tipo_estimacion_pea %in% "Observado" &
  id_cols_union$periodo_id %in% union(TRIMESTRES_TAU, TRIMESTRES_TAU_ALT)
hard_stop(all(id_cols_union$e08a_en_02[e08a_eval_tau] %in% TRUE),
          "e08a: hay filas que calibran τ sin su fila en el panel 02 (entrarían al bloque no asalariado por NA)",
          id = "F-TAU-INSUMOS", valor = sum(!id_cols_union$e08a_en_02[e08a_eval_tau] %in% TRUE), umbral = 0,
          metrica = "filas que calibran τ sin condicion_formalidad del panel 02",
          universo = "Observado en TRIMESTRES_TAU y TRIMESTRES_TAU_ALT", n = sum(e08a_eval_tau))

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

# 5b. Preparar features: excluir variables que no son predictores
vars_excluir <- c("pondera", "formalidad_empleo", "formalidad_valida", "codusu",
                   # IDs y variables auxiliares
                   ID_VAR, "id_individuo", "periodo_id", "anio",
                   "periodo_num", "condicion_actividad",
                   # NOTA: trimestre NO se excluye — es regresor estacional en 07a
                   # Columnas creadas en este script
                   "tipo_estimacion_pea", "tipo_estimacion_edad",
                   "elegible_pea", "elegible_edad", "elegible_union")

# Solo excluir las que existen
vars_excluir_presentes <- intersect(vars_excluir, names(universo_union))
features_union <- universo_union %>%
  select(-all_of(vars_excluir_presentes))

# 5c. Renombrar theta_A/theta_B → theta_A_mA/theta_B_mA
# El panel tiene theta_A y theta_B (nombres genéricos del merge en 06a).
# El recipe fue entrenado con theta_A_mA y theta_B_mA (sufijo _mA = modelo A
# del heterofactor). bake() exige los nombres exactos del training.
if ("theta_A" %in% names(features_union) && !"theta_A_mA" %in% names(features_union)) {
  features_union <- features_union %>%
    rename(theta_A_mA = theta_A, theta_B_mA = theta_B)
  cat("  theta_A → theta_A_mA, theta_B → theta_B_mA (match recipe)\n")
}

# 5e. Convertir labels "No aplica" a NA para que recipe los impute
# Necesario para inactivos en universo edad que tienen labels especiales
# en variables laborales (seccion, calificacion, etc.)
n_converted <- 0L
features_union <- features_union %>%
  mutate(across(where(is.character), function(x) {
    mask <- x %in% LABELS_NO_APLICA
    n_converted <<- n_converted + sum(mask, na.rm = TRUE)
    if_else(mask, NA_character_, x)
  }))
cat("  Labels 'No aplica' convertidas a NA:", format(n_converted, big.mark = ","), "\n")

# 5f. Agregar formalidad_bin = NA (el recipe la referencia como outcome)
features_union <- features_union %>%
  mutate(formalidad_bin = NA_real_)

# 5g. Verificar que las variables del recipe están presentes
vars_recipe <- recipe_lasso$var_info$variable
vars_faltantes_recipe <- setdiff(vars_recipe, names(features_union))
if (length(vars_faltantes_recipe) > 0) {
  cat("  ⚠️ Variables esperadas por recipe NO encontradas en features:\n")
  cat("    ", paste(vars_faltantes_recipe, collapse = ", "), "\n")
  cat("    Esto puede causar errores en bake(). Revisar pipeline.\n")
}

vars_extra <- setdiff(names(features_union), vars_recipe)
if (length(vars_extra) > 0) {
  cat("  Variables extra (no en recipe, se ignoran):", length(vars_extra), "\n")
  # Seleccionar solo las que el recipe conoce para evitar warnings
  features_union <- features_union %>% select(any_of(vars_recipe))
}

cat("  Dimensiones features para bake:", nrow(features_union), "×", ncol(features_union), "\n")

# 5h. BAKE
cat("  Ejecutando bake()...\n")
tic("bake")
baked_union <- bake(recipe_lasso, new_data = features_union)
toc()

# Eliminar formalidad_bin del resultado (es outcome, no predictor)
if ("formalidad_bin" %in% names(baked_union)) {
  baked_union <- baked_union %>% select(-formalidad_bin)
}

cat("  Dimensiones post-bake:", nrow(baked_union), "×", ncol(baked_union), "\n")

# Verificar NAs post-bake (no debería haber: recipe imputa)
n_na_post_bake <- sum(is.na(baked_union))
if (n_na_post_bake > 0) {
  cat("  ⚠️ WARN:", format(n_na_post_bake, big.mark = ","), 
      "NAs post-bake. Columnas con NAs:\n")
  na_por_col <- colSums(is.na(baked_union))
  print(na_por_col[na_por_col > 0])
}

cat("  [✅] Bake completado\n")


# 🪫 6. PREDICT -----------------------------------------------------------------
cat("\n── 6. Predicción (glmnet) ──────────────────────────────────────────\n")

# 6a. Convertir a sparse matrix (dgCMatrix) — eficiente para 1.3M obs
cat("  Convirtiendo a sparse matrix...\n")
tic("sparse matrix")
X_union <- Matrix(as.matrix(baked_union), sparse = TRUE)
toc()
cat("  Dimensiones X_union:", nrow(X_union), "×", ncol(X_union), "\n")

# Liberar memoria del tibble baked
rm(baked_union, features_union); gc(verbose = FALSE)

# 6b. Predict con cv.glmnet directo (NO tidymodels predict)
cat("  Ejecutando predict(cv_fit, s = 'lambda.1se')...\n")
tic("predict")
pred_raw <- if (AJUSTE_PROYECCION == "posterior") {   # D-105 (DP-8): el posterior de e07b por el camino único (DP-7)
  predecir_posterior(X_union, c07b$coef_post, "gaussian")
} else as.vector(predict(cv_fit, newx = X_union, s = "lambda.1se"))
toc()

# Liberar matrix
rm(X_union); gc(verbose = FALSE)

cat("  Predicciones generadas:", format(length(pred_raw), big.mark = ","), "\n")
hard_stop(length(pred_raw) == nrow(universo_union),
          "Longitud de predicciones != N universo unión")

# 6c. Clip [0,1] + clasificar
pred_clip <- pmax(0, pmin(1, pred_raw))
pred_clase <- if_else(pred_clip >= umbral, "Formal", "Informal")
flag_fuera <- pred_raw < 0 | pred_raw > 1

n_fuera      <- sum(flag_fuera)
n_fuera_neg  <- sum(pred_raw < 0)
n_fuera_pos  <- sum(pred_raw > 1)
pct_fuera    <- round(mean(flag_fuera) * 100, 2)

cat("  Pred. fuera de [0,1]:", format(n_fuera, big.mark = ","),
    sprintf("(%.2f%%)", pct_fuera), "\n")
cat("    Negativas:", format(n_fuera_neg, big.mark = ","),
    " | Positivas:", format(n_fuera_pos, big.mark = ","), "\n")
cat("  Media prob_formal (clipeada):", round(mean(pred_clip), 4), "\n")
cat("  Umbral Youden:", round(umbral, 4), "\n")
cat("  Tasa formal predicha (unión):", 
    round(mean(pred_clase == "Formal") * 100, 2), "%\n")

# Diagnóstico: pred fuera [0,1] por tipo de estimación
cat("\n  Pred fuera [0,1] por tipo (PEA):\n")
tibble(
  tipo = id_cols_union$tipo_estimacion_pea,
  fuera = flag_fuera
) %>%
  group_by(tipo) %>%
  summarise(n = n(), pct_fuera = round(mean(fuera) * 100, 2), .groups = "drop") %>%
  filter(!is.na(tipo)) %>%
  print()

cat("  [✅] Predicción completada\n")


# 🪫 7. ASIGNACIÓN DOBLE — SPLIT _pea / _edad -----------------------------------
cat("\n── 7. Asignación doble de predicciones ─────────────────────────────\n")

# Construir tibble de predicciones para el universo unión
pred_union <- tibble(
  prob_raw   = pred_raw,
  prob_clip  = pred_clip,
  clase      = pred_clase,
  flag_fuera = flag_fuera
)

# Flags de elegibilidad para el universo unión (mismas posiciones)
en_pea  <- id_cols_union$elegible_pea
en_edad <- id_cols_union$elegible_edad

# Asignar NA donde la obs no pertenece al universo correspondiente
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

# Reporte rápido por universo
cat("  Universo PEA:\n")
cat("    N con predicción:", format(sum(en_pea), big.mark = ","), "\n")
cat("    Tasa formal:", round(mean(pred_union[[COL_CLASE_PEA]] == "Formal",
                                    na.rm = TRUE) * 100, 2), "%\n")
cat("    Pred fuera [0,1]:", round(mean(pred_union[[COL_FLAG_PEA]],
                                         na.rm = TRUE) * 100, 2), "%\n")

cat("  Universo Edad 18-60:\n")
cat("    N con predicción:", format(sum(en_edad), big.mark = ","), "\n")
cat("    Tasa formal:", round(mean(pred_union[[COL_CLASE_EDAD]] == "Formal",
                                    na.rm = TRUE) * 100, 2), "%\n")
cat("    Pred fuera [0,1]:", round(mean(pred_union[[COL_FLAG_EDAD]],
                                         na.rm = TRUE) * 100, 2), "%\n")

cat("  [✅] Asignación doble completada\n")


# 🪫 8. VALIDACIÓN EN VENTANA DE TRAINING ---------------------------------------
cat("\n── 8. Validación en ventana de training ────────────────────────────\n")

# Los Observados son idénticos en ambos universos (Ocupados con formalidad válida)
# La validación se hace una sola vez sobre todos los Observados de la unión.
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
  bloque    = id_cols_union$e08a_bloque_predicho[mask_obs]   # D-100 (DD-6): población del τ del bloque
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

# 8c. Comparación tasa obs vs pred por trimestre
# Usar tasa de clasificación (pred >= umbral), no prob media — consistente con LEGACY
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
cat("  (tasa_pred_cl = clasificación con umbral Youden; tasa_pred_pr = prob media)\n")
print(comp_por_trimestre, n = Inf)

delta_max <- max(abs(comp_por_trimestre$delta_cl_pp))
control("A-DELTA-CAL", delta_max, DIAG_DELTA_CAL_MAX_PP, "<=", "delta máximo |tasa predicha (Youden) - observada| (pp)",
        "ventana y observados posteriores", n = nrow(comp_por_trimestre))
if (delta_max > DIAG_DELTA_CAL_NOTA_PP) {
  cat("       NOTA: delta >", DIAG_DELTA_CAL_NOTA_PP, "pp. El umbral Youden optimiza sens+esp, no la calibración de tasas;",
      "el umbral de calibración (sección 8e) lo corrige.\n")
}

# 8d. Tabla de confusión (sin ponderar)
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

# MCC — lección 26: as.numeric() en todos los términos
mcc_train  <- (as.numeric(tp) * as.numeric(tn) - as.numeric(fp) * as.numeric(fn)) /
  sqrt(as.numeric(tp + fp) * as.numeric(tp + fn) *
         as.numeric(tn + fp) * as.numeric(tn + fn))

cat(sprintf("  Accuracy: %.4f | Sens: %.4f | Esp: %.4f | F1: %.4f | MCC: %.4f\n",
            acc_train, sens_train, esp_train, f1_train, mcc_train))

# 8e. Umbral de calibración (iguala tasa predicha ≈ tasa observada)
# El umbral Youden maximiza sens+esp pero sub-clasifica ~5 pp.
# Para series temporales de backcasting, interesa calibración de tasas.
# D-098 (fase 1): τ se calibra sobre TRIMESTRES_TAU (TAU_UNIVERSO, config §2: "ventana" u
# "observados"), en el orden de id_cols_union: con los ajustes viejos es el mismo subconjunto y
# el mismo orden que antes (τ bit a bit). Se calcula además el τ alternativo sobre
# TRIMESTRES_TAU_ALT (D-099: se informa, no se usa).
# D-100 (DD-4, regla del nivel de D-093): sobre esos trimestres se calibran SIEMPRE, con las dos
# reglas, dos τ: el del bloque no asalariado (condicion_formalidad fuera de NIVELES_CF_OBSERVADA,
# regla A) y el de todos los ocupados (regla B, el de hasta D-099). TAU_POBLACION elige el vigente
# (umbral_calibracion); el otro va a la ranura alternativa del fuera de muestra (DD-5). Las dos
# clasifican pred_clip (la probabilidad recortada a [0,1]), como hasta D-099.
e08a_calibrar_tau <- function(trims, poblacion) {
  m <- id_cols_union$tipo_estimacion_pea == "Observado" & id_cols_union$periodo_id %in% trims
  if (identical(poblacion, "bloque")) m <- m & id_cols_union$e08a_bloque_predicho
  y <- as.integer(id_cols_union$formalidad_valida[m] == "Formal oficial")
  p <- pred_clip[m]
  w <- id_cols_union$pondera[m]
  tasa_obs <- weighted.mean(y, w)
  tasas    <- sapply(GRILLA_UMBRAL_CALIBRACION, function(u) weighted.mean(as.integer(p >= u), w))
  k        <- which.min(abs(tasas - tasa_obs))
  list(n = length(y), n_hogares = length(unique(id_cols_union$e08a_hogar[m])), tasa_obs = tasa_obs,
       umbral = GRILLA_UMBRAL_CALIBRACION[k], tasa_pred = tasas[k],
       en_borde_grilla = k %in% c(1L, length(GRILLA_UMBRAL_CALIBRACION)))
}
e08a_tau_A    <- e08a_calibrar_tau(TRIMESTRES_TAU, "bloque")
e08a_tau_B    <- e08a_calibrar_tau(TRIMESTRES_TAU, "ocupados")
e08a_tau      <- if (TAU_POBLACION == "bloque") e08a_tau_A else e08a_tau_B   # vigente
e08a_tau_otra <- if (TAU_POBLACION == "bloque") e08a_tau_B else e08a_tau_A   # ranura alternativa (DD-5)
e08a_tau_alt  <- e08a_calibrar_tau(TRIMESTRES_TAU_ALT, TAU_POBLACION)          # alternativa de universo (D-099)
e08a_tasa_obs_tau  <- e08a_tau$tasa_obs
umbral_calibracion <- e08a_tau$umbral
tasa_pred_cal      <- e08a_tau$tasa_pred

cat(sprintf("\n  Umbral de calibración: %.4f (iguala tasa obs %.2f%% ≈ pred %.2f%%, población '%s')\n",
            umbral_calibracion, e08a_tasa_obs_tau * 100, tasa_pred_cal * 100, TAU_POBLACION))
cat(sprintf("  τ calibrado sobre '%s' (%s; n = %s) | alternativo sobre '%s': %.4f (n = %s)\n",
            TAU_UNIVERSO, paste(TRIMESTRES_TAU, collapse = ", "), format(e08a_tau$n, big.mark = ","),
            TAU_UNIVERSO_ALT, e08a_tau_alt$umbral, format(e08a_tau_alt$n, big.mark = ",")))
cat(sprintf("  τ de las dos reglas (regla vigente %s): bloque no asalariado %.4f (n = %s) | todos los ocupados %.4f (n = %s)\n",
            REGLA_NIVEL, e08a_tau_A$umbral, format(e08a_tau_A$n, big.mark = ","),
            e08a_tau_B$umbral, format(e08a_tau_B$n, big.mark = ",")))
hard_stop(!e08a_tau_A$en_borde_grilla && !e08a_tau_B$en_borde_grilla,
          sprintf("e08a: τ en un extremo de GRILLA_UMBRAL_CALIBRACION (censurado): bloque %.4f, todos los ocupados %.4f",
                  e08a_tau_A$umbral, e08a_tau_B$umbral),
          id = "F-TAU-GRILLA", valor = sum(e08a_tau_A$en_borde_grilla, e08a_tau_B$en_borde_grilla), umbral = 0,
          metrica = "τ de regla (bloque, todos los ocupados) en el primer o el último punto de la grilla",
          universo = "Observado de TRIMESTRES_TAU", n = 2L)
# (texto de la métrica fijo: es parte de la clave con que comparar_controles() empareja filas)
informe("I-TAU-BLOQUE", e08a_tau_A$umbral, "τ de la regla del bloque (no asalariados ocupados)",
        "Observado de TRIMESTRES_TAU", n = e08a_tau_A$n)
informe("I-TAU-BLOQUE", e08a_tau_B$umbral, "τ de la regla de todos los ocupados",
        "Observado de TRIMESTRES_TAU", n = e08a_tau_B$n)
informe("I-TAU-BLOQUE", e08a_tau_A$umbral - e08a_tau_B$umbral, "τ del bloque menos τ de todos los ocupados",
        "Observado de TRIMESTRES_TAU", n = e08a_tau_A$n)
# Campos de calibración del contrato (DD-4): los de hasta D-099 primero y en su orden, los nuevos después
e08a_tau_lista <- function(t, regla, poblacion) list(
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
# Con la regla B las dos son el objeto de hasta D-099, bit a bit (mismas filas en el mismo orden,
# mismas fórmulas y redondeos que el cálculo de hasta D-099 de este script).
e08a_metricas_cal <- function(m, u) {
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
e08a_universo_tau <- if (TAU_POBLACION == "bloque") "bloque_no_asalariado" else "ocupados"
e08a_mcal   <- e08a_metricas_cal(if (TAU_POBLACION == "bloque") comp_training$bloque else rep(TRUE, nrow(comp_training)),
                                 umbral_calibracion)
e08a_mcal_B <- e08a_metricas_cal(rep(TRUE, nrow(comp_training)), e08a_tau_B$umbral)
acc_cal  <- e08a_mcal$accuracy;     sens_cal <- e08a_mcal$sensibilidad
esp_cal  <- e08a_mcal$especificidad; f1_cal  <- e08a_mcal$f1
mcc_cal  <- e08a_mcal$mcc

cat(sprintf("  Métricas umbral calibración (%s): Acc %.4f | Sens %.4f | Esp %.4f | F1 %.4f | MCC %.4f\n",
            e08a_universo_tau, acc_cal, sens_cal, esp_cal, f1_cal, mcc_cal))
if (TAU_POBLACION == "bloque")
  cat(sprintf("  Métricas con el τ de todos los ocupados (regla B): Acc %.4f | Sens %.4f | Esp %.4f | F1 %.4f | MCC %.4f\n",
              e08a_mcal_B$accuracy, e08a_mcal_B$sensibilidad, e08a_mcal_B$especificidad, e08a_mcal_B$f1, e08a_mcal_B$mcc))

# Comparación tasa obs vs pred con umbral de calibración por trimestre (población vigente)
comp_por_trim_cal <- e08a_mcal$comp_por_trimestre
cat("\n  Delta por trimestre con umbral calibración:\n")
print(comp_por_trim_cal, n = Inf)
delta_max_cal <- e08a_mcal$delta_max_pp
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

e08a_y_fm <- if_else(id_cols_union$tipo_estimacion_pea %in% "Observado",
                     as.integer(id_cols_union$formalidad_valida == "Formal oficial"), NA_integer_)
e08a_fm <- metricas_fuera_muestra(
  y = e08a_y_fm, p = pred_clip, w = id_cols_union$pondera, periodo = id_cols_union$periodo_id,
  hogar = id_cols_union$e08a_hogar, bloque = id_cols_union$e08a_bloque_predicho,
  # D-100 (DD-5): la ranura alternativa lleva el τ de la otra regla, calibrado sobre TRIMESTRES_TAU
  umbral = umbral_calibracion, umbral_alt = e08a_tau_otra$umbral,
  previos = TRIMESTRES_PREVIOS, posteriores = TRIMESTRES_POSTERIORES,
  hogares_ventana = e08a_hogares_ventana, trimestres_tau_alt = TRIMESTRES_TAU)
cat("  Trimestres evaluados: previos {", paste(TRIMESTRES_PREVIOS, collapse = ", "),
    "} | posteriores {", paste(TRIMESTRES_POSTERIORES, collapse = ", "), "}\n")
if (nrow(e08a_fm$fuera_muestra) > 0) print(e08a_fm$fuera_muestra, row.names = FALSE, digits = 4)

# % de filas vistas (hogar con alguna fila en la ventana) por trimestre evaluado. Con la
# rotación 2-2-2 el trimestre contiguo a la ventana comparte grupos con ella: 0 % de vistos
# ahí es que la clave no casa (freno estructural, sin umbral calibrado).
e08a_fm_t  <- e08a_fm$fuera_muestra[e08a_fm$fuera_muestra$muestra == "todos" &
                                      e08a_fm$fuera_muestra$universo == "ocupados", ]
e08a_fm_nv <- e08a_fm$fuera_muestra[e08a_fm$fuera_muestra$muestra == "no_vistos" &
                                      e08a_fm$fuera_muestra$universo == "ocupados", ]
e08a_pct_vistos <- setNames(100 * (1 - e08a_fm_nv$n[match(e08a_fm_t$periodo, e08a_fm_nv$periodo)] / e08a_fm_t$n),
                            e08a_fm_t$periodo)
for (e08a_per in names(e08a_pct_vistos)) {
  informe("I-FM-VISTOS", e08a_pct_vistos[[e08a_per]],
          paste0("% de filas de hogares con alguna fila en la ventana, ", e08a_per),
          "Observado del trimestre evaluado fuera de muestra", n = e08a_fm_t$n[e08a_fm_t$periodo == e08a_per])
}
e08a_contiguos <- intersect(c(trimestre_anterior(min(TRIMESTRES_FORMALIDAD)),
                              trimestre_siguiente(max(TRIMESTRES_FORMALIDAD))), names(e08a_pct_vistos))
# Sin observados en el contiguo, % de vistos sale NaN y F-FM-VISTOS daría un motivo falso.
hard_stop(all(e08a_fm_t$n[e08a_fm_t$periodo %in% e08a_contiguos] > 0),
          paste0("e08a: trimestre contiguo a la ventana sin observados (", paste(e08a_contiguos, collapse = ", "),
                 "): TRIMESTRES_PREVIOS/POSTERIORES no casan con el panel"))
hard_stop(all(!is.na(e08a_pct_vistos[e08a_contiguos]) & e08a_pct_vistos[e08a_contiguos] > 0),
          paste0("e08a: 0 % de filas vistas en el trimestre contiguo a la ventana (",
                 paste(e08a_contiguos, collapse = ", "), "): la clave de hogar no casa con la de la ventana"),
          id = "F-FM-VISTOS",
          valor = if (length(e08a_contiguos)) min(e08a_pct_vistos[e08a_contiguos]) else NA, umbral = 0,
          metrica = "% mínimo de filas vistas en los trimestres evaluados contiguos a la ventana (> 0)",
          universo = "Observado del trimestre contiguo a la ventana", n = length(e08a_contiguos))


# 🪫 10. ENSAMBLADO DEL PANEL FINAL ---------------------------------------------
cat("\n── 10. Ensamblado del panel final ──────────────────────────────────\n")

# Seleccionar solo las columnas nuevas del pred_union
cols_nuevas <- pred_union %>%
  select(starts_with("prob_formal_"), starts_with("formalidad_clase_"), 
         starts_with("flag_pred_"))

# Inicializar columnas nuevas en el panel completo como NA
panel[[COL_PROB_RAW_PEA]]   <- NA_real_
panel[[COL_PROB_PEA]]       <- NA_real_
panel[[COL_CLASE_PEA]]      <- NA_character_
panel[[COL_FLAG_PEA]]       <- NA
panel[[COL_PROB_RAW_EDAD]]  <- NA_real_
panel[[COL_PROB_EDAD]]      <- NA_real_
panel[[COL_CLASE_EDAD]]     <- NA_character_
panel[[COL_FLAG_EDAD]]      <- NA

# Asignar por posición (idx_union mapea panel → universo_union)
panel[[COL_PROB_RAW_PEA]][idx_union]  <- cols_nuevas[[COL_PROB_RAW_PEA]]
panel[[COL_PROB_PEA]][idx_union]      <- cols_nuevas[[COL_PROB_PEA]]
panel[[COL_CLASE_PEA]][idx_union]     <- cols_nuevas[[COL_CLASE_PEA]]
panel[[COL_FLAG_PEA]][idx_union]      <- cols_nuevas[[COL_FLAG_PEA]]
panel[[COL_PROB_RAW_EDAD]][idx_union] <- cols_nuevas[[COL_PROB_RAW_EDAD]]
panel[[COL_PROB_EDAD]][idx_union]     <- cols_nuevas[[COL_PROB_EDAD]]
panel[[COL_CLASE_EDAD]][idx_union]    <- cols_nuevas[[COL_CLASE_EDAD]]
panel[[COL_FLAG_EDAD]][idx_union]     <- cols_nuevas[[COL_FLAG_EDAD]]

# Clasificación alternativa con umbral de calibración (iguala tasa obs)
# Para series temporales de backcasting, esta clasificación es más apropiada
# que la de Youden (que optimiza sens+esp, no calibración de tasas)
# D-100 (DD-3): cada objeto usa el τ calibrado sobre el universo que clasifica. PEA: la columna
# vigente (τ de la regla vigente) y la gemela _ocup (τ de todos los ocupados). Edad: siempre el τ de
# todos los ocupados, sin gemela. Las tres clasifican pred_clip, como hasta D-099.
# Con la regla B los dos τ coinciden y las tres columnas son las de hasta D-099.
clase_cal_raw       <- if_else(pred_clip >= umbral_calibracion, "Formal", "Informal")
e08a_clase_cal_ocup <- if_else(pred_clip >= e08a_tau_B$umbral, "Formal", "Informal")

panel[[COL_CLASE_CAL_PEA]]      <- NA_character_
panel[[COL_CLASE_CAL_OCUP_PEA]] <- NA_character_
panel[[COL_CLASE_CAL_EDAD]]     <- NA_character_
panel[[COL_CLASE_CAL_PEA]][idx_union]      <- if_else(en_pea,  clase_cal_raw,       NA_character_)
panel[[COL_CLASE_CAL_OCUP_PEA]][idx_union] <- if_else(en_pea,  e08a_clase_cal_ocup, NA_character_)
panel[[COL_CLASE_CAL_EDAD]][idx_union]     <- if_else(en_edad, e08a_clase_cal_ocup, NA_character_)
rm(e08a_clase_cal_ocup)

cat("  Clasificación con umbral calibración (", round(umbral_calibracion, 4), ", regla ", REGLA_NIVEL,
    "; columna _ocup y edad con ", round(e08a_tau_B$umbral, 4), ") agregada\n", sep = "")

# D-100 (DD-7): la híbrida y su origen, para TODAS las filas del panel, con la regla vigente
# (lib/regla_hibrida.R). Los consumidores (e08k, e08g/h/i, e09d, e11a, el exportador) la leen en
# vez de rearmarla. Desde el rediseño, con la regla A, la fila Observado es la clasificación dual.
# tipo_estimacion_pea y formalidad_valida se crean en este script (secciones 2 y 3).
e08a_hib <- hibrida_regla(condicion_formalidad = e08a_cf_panel, periodo_id = panel$periodo_id,
                          tipo_estimacion_pea = panel$tipo_estimacion_pea,
                          formalidad_valida = panel$formalidad_valida,
                          clase_vigente = panel[[COL_CLASE_CAL_PEA]], clase_ocup = panel[[COL_CLASE_CAL_OCUP_PEA]],
                          regla = REGLA_NIVEL)
panel[[COL_HIBRIDA_PEA]]        <- e08a_hib$clase
panel[[COL_ORIGEN_HIBRIDA_PEA]] <- e08a_hib$origen
rm(e08a_hib)
if (SERIE_OBSERVADA_REDISENO) {
  e08a_m_red <- panel$periodo_id %in% TRIMESTRES_OBSERVADOS & panel$tipo_estimacion_pea %in% "Observado"
  e08a_dual  <- oficial_a_binario(as.character(panel$formalidad_valida[e08a_m_red]))
  e08a_ok    <- !is.na(panel[[COL_HIBRIDA_PEA]][e08a_m_red]) & !is.na(e08a_dual) &
    panel[[COL_ORIGEN_HIBRIDA_PEA]][e08a_m_red] %in% "observado_dual" &
    panel[[COL_HIBRIDA_PEA]][e08a_m_red] == e08a_dual
  hard_stop(all(e08a_ok),
            "e08a: en el rediseño hay filas Observado cuya híbrida no es la clasificación dual (o es NA)",
            id = "F-HIBRIDA-REDISENO", valor = sum(!e08a_ok), umbral = 0,
            metrica = "filas Observado del rediseño con híbrida distinta de la clasificación dual o NA",
            universo = "Observado en TRIMESTRES_OBSERVADOS", n = sum(e08a_m_red))
  rm(e08a_m_red, e08a_dual, e08a_ok)
}
cat("  Híbrida (regla ", REGLA_NIVEL, ") por origen: ",
    paste(names(table(panel[[COL_ORIGEN_HIBRIDA_PEA]], useNA = "ifany")),
          table(panel[[COL_ORIGEN_HIBRIDA_PEA]], useNA = "ifany"), sep = " = ", collapse = " | "), "\n", sep = "")

# Eliminar columnas auxiliares de flags (no necesarias en output final)
panel <- panel %>%
  select(-elegible_pea, -elegible_edad, -elegible_union)

cat("  Panel final:", format(nrow(panel), big.mark = ","), "×", ncol(panel), "\n")

# Verificar: N total no cambió
hard_stop(nrow(panel) == N_PANEL_ORIGINAL,
          paste("Panel final tiene", nrow(panel), "obs — esperadas", N_PANEL_ORIGINAL))

# Verificar: no hay NAs inesperados en PEA con θ
n_na_prob_pea <- sum(is.na(panel[[COL_PROB_PEA]]) &
                       panel$tipo_estimacion_pea %in% TIPOS_ELEGIBLES_PEA)
n_na_prob_edad <- sum(is.na(panel[[COL_PROB_EDAD]]) &
                        panel$tipo_estimacion_edad %in% TIPOS_ELEGIBLES_EDAD)

if (n_na_prob_pea > 0)  cat("  ⚠️ WARN:", n_na_prob_pea, "NAs en", COL_PROB_PEA, "para PEA elegible\n")
if (n_na_prob_edad > 0) cat("  ⚠️ WARN:", n_na_prob_edad, "NAs en", COL_PROB_EDAD, "para Edad elegible\n")

# Distribución final por tipo_estimacion (PEA)
cat("\n  Distribución final — Universo PEA:\n")
resumen_pea <- panel %>%
  group_by(tipo_estimacion_pea) %>%
  summarise(
    n = n(),
    pct = round(n / nrow(panel) * 100, 2),
    n_con_pred = sum(!is.na(.data[[COL_PROB_PEA]])),
    tasa_formal_youden = round(mean(.data[[COL_CLASE_PEA]] == "Formal", na.rm = TRUE) * 100, 1),
    # D-100 (DD-3): con el τ de todos los ocupados (el sentido de hasta D-099; igual con la regla B)
    tasa_formal_cal = round(mean(.data[[COL_CLASE_CAL_OCUP_PEA]] == "Formal", na.rm = TRUE) * 100, 1),
    .groups = "drop"
  )
# D-100: la columna vigente sobre los ocupados del bloque no asalariado de cada tipo (NA en
# Potencial_desocupado, que no es bloque aunque su condicion_formalidad sea NA)
e08a_blq_panel <- bloque_predicho(e08a_cf_panel)
resumen_pea$tasa_formal_cal_bloque <- vapply(seq_len(nrow(resumen_pea)), function(i) {
  t <- resumen_pea$tipo_estimacion_pea[i]
  if (identical(t, HIBRIDA_TIPO_DESOCUP)) return(NA_real_)
  m <- panel$tipo_estimacion_pea %in% t & e08a_blq_panel
  if (!any(m)) return(NA_real_)
  round(mean(panel[[COL_CLASE_CAL_PEA]][m] == "Formal", na.rm = TRUE) * 100, 1)
}, numeric(1))
# D-100 (DD-19, A9 de §3.13; universo de Paper 12, 27/11): % de predicciones crudas fuera de [0,1] de los
# ocupados históricos: todos los ocupados con predicción de los trimestres anteriores al rediseño,
# asalariados incluidos, filtrando por trimestre y condición de actividad (no por tipo_estimacion_pea); y
# de su bloque no asalariado (bloque_predicho()). La predicción cruda es la que el script usa
# (AJUSTE_PROYECCION), antes del recorte a [0,1]. No depende de τ ni de REGLA_NIVEL.
# «Con predicción» = con θ_A y θ_B (sin ellos el ocupado es Sin_theta, sección 3, y no entra a la unión);
# un ocupado con θ y sin predicción cruda frena en vez de quedar afuera (como A7).
e08a_trim_hist  <- TRIMESTRES_PANEL[TRIMESTRES_PANEL < PRIMER_TRIMESTRE_REDISENO]
e08a_ocup_hist  <- panel$periodo_id %in% e08a_trim_hist & panel$condicion_actividad %in% "Ocupado" &
  !is.na(panel$theta_A) & !is.na(panel$theta_B)
e08a_blq_hist   <- e08a_ocup_hist & e08a_blq_panel
hard_stop(any(e08a_ocup_hist) && any(e08a_blq_hist) && !anyNA(panel[[COL_PROB_RAW_PEA]][e08a_ocup_hist]),
          "e08a: sin ocupados históricos con θ, sin su bloque no asalariado, o con ocupados históricos con θ y sin predicción cruda (A9 de §3.13)")
e08a_fuera_raw  <- panel[[COL_PROB_RAW_PEA]] < 0 | panel[[COL_PROB_RAW_PEA]] > 1
e08a_pct_fuera_ocup_hist <- 100 * mean(e08a_fuera_raw[e08a_ocup_hist])
e08a_pct_fuera_blq_hist  <- 100 * mean(e08a_fuera_raw[e08a_blq_hist])
e08a_n_ocup_hist <- sum(e08a_ocup_hist)
e08a_n_blq_hist  <- sum(e08a_blq_hist)
cat(sprintf("  Pred cruda fuera de [0,1], ocupados históricos (%d trimestres): %.2f%% (n = %s) | bloque no asalariado: %.2f%% (n = %s)\n",
            length(e08a_trim_hist), e08a_pct_fuera_ocup_hist, format(e08a_n_ocup_hist, big.mark = ","),
            e08a_pct_fuera_blq_hist, format(e08a_n_blq_hist, big.mark = ",")))
rm(e08a_ocup_hist, e08a_blq_hist, e08a_fuera_raw)
rm(e08a_blq_panel, e08a_cf_panel)   # último uso del vector de condicion_formalidad (DD-7: se libera)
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
    tasa_formal_cal = round(mean(.data[[COL_CLASE_CAL_EDAD]] == "Formal", na.rm = TRUE) * 100, 1),
    .groups = "drop"
  )
print(resumen_edad)

cat("  [✅] Panel final ensamblado\n")


# 🪫 11. GUARDADO: PANEL + CONTRATO ---------------------------------------------
cat("\n── 11. Guardado de outputs ─────────────────────────────────────────\n")

# 11a. Panel final
saveRDS(panel, PATH_PANEL_OUT)
cat("  [✅] Panel guardado:", basename(PATH_PANEL_OUT), "\n")
cat("       ", format(nrow(panel), big.mark = ","), "×", ncol(panel), "\n")

# 11b. Contrato
# Resumen desocupados (formalidad potencial)
# D-100 (DD-3): la tasa calibrada de los desocupados con la columna _ocup (τ de todos los ocupados;
# igual con la regla B) y, aparte e informativa, con la columna vigente (_cal_bloque)
resumen_desocu_pea <- panel %>%
  filter(tipo_estimacion_pea == "Potencial_desocupado") %>%
  summarise(
    n = n(),
    tasa_formal_youden = mean(.data[[COL_CLASE_PEA]] == "Formal", na.rm = TRUE),
    tasa_formal_cal = mean(.data[[COL_CLASE_CAL_OCUP_PEA]] == "Formal", na.rm = TRUE),
    tasa_formal_cal_bloque = mean(.data[[COL_PROB_PEA]] >= e08a_tau_A$umbral, na.rm = TRUE)   # D-100: τ del bloque, con las dos reglas
  )

# D-066: lo que la nota de desocupados decía escrito a mano (81 % fuera de [0,1]; θ_A medio 0,99
# contra 0,14 en observados; β(θ_A) < 0) se calcula acá y viaja al contrato (lo leen la nota y e08d)
desocu_pea           <- panel$tipo_estimacion_pea == "Potencial_desocupado"
pct_fuera_desocu_pea <- 100 * mean(panel[[COL_PROB_RAW_PEA]][desocu_pea] < 0 |
                                   panel[[COL_PROB_RAW_PEA]][desocu_pea] > 1, na.rm = TRUE)
theta_A_medio_desocu <- mean(panel$theta_A[desocu_pea], na.rm = TRUE)
# D-098 (fase 1): «observados» = Observado en TRIMESTRES_VALIDACION (el universo de mask_obs)
theta_A_medio_observ <- mean(panel$theta_A[panel$tipo_estimacion_pea == "Observado" &
                                             panel$periodo_id %in% TRIMESTRES_VALIDACION], na.rm = TRUE)
coef_lasso_1se       <- coef(cv_fit, s = "lambda.1se")
if (THETA_EN_MODELO) {
  hard_stop("theta_A_mA" %in% rownames(coef_lasso_1se), "e08a: el modelo LASSO no trae el coeficiente de theta_A_mA (D-066)")
  beta_theta_A_lasso   <- if (AJUSTE_PROYECCION == "posterior") unname(c07b$coef_post["theta_A_mA"]) else   # D-105 (DP-8): el β que genera la predicción
    as.numeric(coef_lasso_1se["theta_A_mA", 1])
} else {
  # D-094 (subcorrida N): ni el LASSO ni el posterior pueden traer θ; sin θ no hay β(θ_A)
  e08a_n_theta_coef <- sum(grepl("^theta_", c(rownames(coef_lasso_1se), names(c07b$coef_post))))
  hard_stop(e08a_n_theta_coef == 0L,
            "e08a: con REPRO_SIN_FACTORES=1 el LASSO o el posterior de e07b traen un coeficiente θ (D-094)",
            id = "F-SIN-THETA", valor = e08a_n_theta_coef, umbral = 0L,
            metrica = "coeficientes theta_* en el LASSO (λ 1se) y en coef_post de e07b del modelo sin factores",
            universo = "coeficientes del modelo que proyecta", n = nrow(coef_lasso_1se))
  beta_theta_A_lasso <- NA_real_
}

# Resumen inactivos (solo universo edad)
resumen_inactivos_edad <- panel %>%
  filter(tipo_estimacion_edad == "Potencial_inactivo") %>%
  summarise(
    n = n(),
    tasa_formal_youden = mean(.data[[COL_CLASE_EDAD]] == "Formal", na.rm = TRUE),
    tasa_formal_cal = mean(.data[[COL_CLASE_CAL_EDAD]] == "Formal", na.rm = TRUE),
    tasa_formal_cal_bloque = mean(.data[[COL_PROB_EDAD]] >= e08a_tau_A$umbral, na.rm = TRUE)   # D-100, informativo: τ del bloque
  )

# D-100 (DD-19, A7 de §3.13): % de predicciones crudas fuera de [0,1] entre los inactivos de 18 a 60
# (Potencial_inactivo del universo _edad), con la forma de pct_fuera_desocupados (D-066). Todos tienen
# predicción (están en la unión): si alguno no la tiene, frena en vez de descartarlo.
e08a_inact_edad <- panel$tipo_estimacion_edad %in% "Potencial_inactivo"
hard_stop(any(e08a_inact_edad) && !anyNA(panel[[COL_PROB_RAW_EDAD]][e08a_inact_edad]),
          "e08a: sin inactivos de 18 a 60, o con inactivos sin predicción cruda (A7 de §3.13)")
e08a_pct_fuera_inact <- 100 * mean(panel[[COL_PROB_RAW_EDAD]][e08a_inact_edad] < 0 |
                                   panel[[COL_PROB_RAW_EDAD]][e08a_inact_edad] > 1)
rm(e08a_inact_edad)

# D-100 (DD-19, lista de Paper 12 del 27/11): los desocupados potenciales por trimestre, ponderados por
# pondera: n, probabilidad media (no depende de τ) y tasa clasificada con la columna _ocup; y la
# probabilidad media agrupada. Hasta D-099 solo había la tasa clasificada agrupada y sin ponderar.
# La probabilidad es la recortada a [0,1] (COL_PROB_PEA, pred_clip), la que clasifica.
e08a_desoc <- panel$tipo_estimacion_pea %in% "Potencial_desocupado"
e08a_desocupados_trim <- data.frame(periodo_id = panel$periodo_id[e08a_desoc], w = panel$pondera[e08a_desoc],
                                    p = panel[[COL_PROB_PEA]][e08a_desoc],
                                    f = as.integer(panel[[COL_CLASE_CAL_OCUP_PEA]][e08a_desoc] == "Formal")) %>%
  group_by(periodo_id) %>%
  summarise(n = n(), n_con_pred = sum(!is.na(p)),
            prob_formal_media_pond = weighted.mean(p[!is.na(p)], w[!is.na(p)]),
            tasa_formal_cal_pond   = weighted.mean(f[!is.na(f)], w[!is.na(f)]), .groups = "drop") %>%
  as.data.frame()
e08a_ok_p <- e08a_desoc & !is.na(panel[[COL_PROB_PEA]])
e08a_prob_media_desoc <- weighted.mean(panel[[COL_PROB_PEA]][e08a_ok_p], panel$pondera[e08a_ok_p])
rm(e08a_desoc, e08a_ok_p)

contrato_08 <- list(
  script              = "e08a_backcasting_LPM.R",
  fecha               = Sys.time(),
  sufijo_modelo       = SUFIJO,
  
  # Modelo usado
  modelo_origen       = if (AJUSTE_PROYECCION == "posterior") "07b (posterior sin penalizar, lm, D-105)" else "07b (base, sin interacciones)",
  ajuste_proyeccion   = AJUSTE_PROYECCION,   # D-105 (DP-4)
  lambda_1se          = cv_fit$lambda.1se,
  umbral_youden       = umbral,
  umbral_calibracion  = umbral_calibracion,
  
  # Panel
  id_var_usada        = ID_VAR,
  n_panel_total       = nrow(panel),
  n_cols_panel        = ncol(panel),
  
  # Universos
  universo_pea = list(
    n_elegible          = n_elegible_pea,
    n_por_tipo          = table(panel$tipo_estimacion_pea),
    pct_pred_fuera_01   = round(mean(panel[[COL_FLAG_PEA]], na.rm = TRUE) * 100, 2),
    pred_fuera_negativas = sum(panel[[COL_PROB_RAW_PEA]] < 0, na.rm = TRUE),
    pred_fuera_positivas = sum(panel[[COL_PROB_RAW_PEA]] > 1, na.rm = TRUE),
    media_prob_formal   = round(mean(panel[[COL_PROB_PEA]], na.rm = TRUE), 4),
    resumen_tipos       = resumen_pea,
    n_desocupados_pred  = resumen_desocu_pea$n,
    pct_fuera_desocupados     = round(pct_fuera_desocu_pea, 2),   # D-066
    theta_A_medio_desocupados = round(theta_A_medio_desocu, 4),
    theta_A_medio_observados  = round(theta_A_medio_observ, 4),
    beta_theta_A_lasso        = beta_theta_A_lasso,
    tasa_formal_desocupados_youden = round(resumen_desocu_pea$tasa_formal_youden, 4),
    tasa_formal_desocupados_cal = round(resumen_desocu_pea$tasa_formal_cal, 4),
    # D-100: informativos y de la lista de Paper 12 (DD-19)
    tasa_formal_desocupados_cal_bloque = round(resumen_desocu_pea$tasa_formal_cal_bloque, 4),
    prob_formal_media_desocupados_pond = e08a_prob_media_desoc,
    desocupados_por_trimestre          = e08a_desocupados_trim
  ),
  
  universo_edad = list(
    edad_min            = EDAD_MIN,
    edad_max            = EDAD_MAX,
    n_elegible          = n_elegible_edad,
    n_por_tipo          = table(panel$tipo_estimacion_edad),
    pct_pred_fuera_01   = round(mean(panel[[COL_FLAG_EDAD]], na.rm = TRUE) * 100, 2),
    pred_fuera_negativas = sum(panel[[COL_PROB_RAW_EDAD]] < 0, na.rm = TRUE),
    pred_fuera_positivas = sum(panel[[COL_PROB_RAW_EDAD]] > 1, na.rm = TRUE),
    media_prob_formal   = round(mean(panel[[COL_PROB_EDAD]], na.rm = TRUE), 4),
    resumen_tipos       = resumen_edad,
    n_inactivos_pred    = resumen_inactivos_edad$n,
    tasa_formal_inactivos_youden = round(resumen_inactivos_edad$tasa_formal_youden, 4),
    tasa_formal_inactivos_cal = round(resumen_inactivos_edad$tasa_formal_cal, 4),
    tasa_formal_inactivos_cal_bloque = round(resumen_inactivos_edad$tasa_formal_cal_bloque, 4),   # D-100, informativo
    # D-100 (DD-19, lista de Paper 12): A7 y A15 de §3.13
    pct_fuera_inactivos         = round(e08a_pct_fuera_inact, 2),
    valores_imputados_inactivos = e08a_valores_imputados   # list(moda, mediana): data.frame(variable, valor)
  ),

  # Unión (para eficiencia del cómputo)
  n_union             = n_elegible_union,
  n_solo_pea          = n_solo_pea,
  n_solo_edad         = n_solo_edad,
  n_ambos             = n_ambos,
  
  # Predicciones globales (unión)
  pct_pred_fuera_01_union = pct_fuera,
  # D-100 (DD-19, A9 de §3.13): ocupados históricos (trimestres anteriores al rediseño), predicción cruda
  pct_pred_fuera_01_ocup_hist   = round(e08a_pct_fuera_ocup_hist, 2),
  pct_pred_fuera_01_bloque_hist = round(e08a_pct_fuera_blq_hist, 2),
  n_ocup_hist                   = e08a_n_ocup_hist,
  n_bloque_hist                 = e08a_n_blq_hist,

  # Validación en ventana training
  auc_global_train    = auc_global_train,
  mae_global_train    = mae_global_train,
  accuracy_train      = acc_train,
  f1_train            = f1_train,
  mcc_train           = mcc_train,
  comp_por_trimestre  = comp_por_trimestre,
  delta_max_pp        = delta_max,
  nota_calibracion    = paste0(
    "Delta max (clasificación Youden) = ", delta_max, " pp. ",
    "Umbral Youden (", round(umbral, 4), ") optimiza sens+esp, no calibración de tasas. ",
    if (TAU_POBLACION == "bloque")
      paste0("Umbral calibración (", round(umbral_calibracion, 4), ", regla del bloque, D-093) iguala la tasa ",
             "clasificada del bloque no asalariado a la observada en ", length(TRIMESTRES_TAU), " trimestres (",
             TAU_UNIVERSO, "); el τ de todos los ocupados (", round(e08a_tau_B$umbral, 4), ") va en ",
             "umbral_calibracion_regla_B. ")
    else paste0("Umbral calibración (", round(umbral_calibracion, 4), ") iguala tasa predicha ≈ observada. "),
    "Limitación conocida del LPM. Ref: Angrist & Pischke (2009)."
  ),

  # Métricas con umbral de calibración. D-100 (DD-6): sobre la población del τ vigente ($universo)
  metricas_calibracion = c(e08a_mcal, list(universo = e08a_universo_tau)),
  metricas_calibracion_regla_B = c(e08a_mcal_B, list(universo = "ocupados")),   # D-100: todos los ocupados, τ de B

  # D-100 (DD-4): τ de las dos reglas, calculados siempre (REGLA_NIVEL solo elige el vigente)
  regla_nivel                = REGLA_NIVEL,
  umbral_calibracion_regla_A = e08a_tau_A$umbral,
  umbral_calibracion_regla_B = e08a_tau_B$umbral,
  calibracion_regla_A = e08a_tau_lista(e08a_tau_A, "A", "bloque_no_asalariado"),
  calibracion_regla_B = e08a_tau_lista(e08a_tau_B, "B", "ocupados"),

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
  calibracion_tau = e08a_tau_lista(e08a_tau, REGLA_NIVEL, e08a_universo_tau),
  calibracion_alternativa = list(universo = TAU_UNIVERSO_ALT, trimestres = TRIMESTRES_TAU_ALT,
                                 n = e08a_tau_alt$n, tasa_obs = e08a_tau_alt$tasa_obs, umbral = e08a_tau_alt$umbral,
                                 poblacion = e08a_universo_tau),
  fuera_muestra         = e08a_fm$fuera_muestra,
  fuera_muestra_resumen = e08a_fm$fuera_muestra_resumen,
  hogares_ventana = list(
    n_hogares = length(e08a_hogares_ventana),
    regla     = "hogar (codusu limpio, de id_individuo_hist) con alguna fila del panel en un trimestre de la ventana"
  ),

  # Notas metodológicas
  nota_desocupados    = paste0(
    sprintf("Desocupados (Potencial_desocupado): %.0f%% pred fuera de [0,1]. ", pct_fuera_desocu_pea),
    sprintf("Causa: θ_A medio = %.2f (vs %.2f en Observados), con β(θ_A) %s → ",
            theta_A_medio_desocu, theta_A_medio_observ,
            if (!THETA_EN_MODELO) "sin estimar (modelo sin factores, D-094)" else if (beta_theta_A_lasso < 0) "< 0" else ">= 0"),
    "extrapolación lineal produce pred ≪ 0. Variables laborales (seccion, ",
    "calificacion, categoria_ocupacional, antiguedad) provienen del empleo ",
    "anterior (coalesce, ≤3 años) para desocupados con experiencia reciente. ",
    "Solo desocupados sin experiencia laboral reciente reciben imputación ",
    "genérica (moda del training). Subgrupo no cubierto relevante: ",
    "desocupados jóvenes en búsqueda de primer empleo. ",
    sprintf("Tasa formal potencial (%.1f%% con el umbral de Youden) es cota inferior conservadora ", 100 * resumen_desocu_pea$tasa_formal_youden),
    "por clipping masivo. El GLM (acotado en [0,1]) es más apropiado para ",
    "este subgrupo."
  ),
  nota_inactivos      = paste0(
    "Inactivos 18-60 (Potencial_inactivo, solo universo _edad): ",
    "formalidad potencial estructural dado perfil latente (θ) y covariables. ",
    "Variables laborales no disponibles para inactivos (nunca fueron PEA o ",
    "sin empleo reciente) → imputadas con moda del training por ",
    "step_impute_mode (Comercio/Operativo/Empleado/antigüedad 0). ",
    "Interpretar con cautela en paper. La tasa formal potencial inactivos ",
    "refleja principalmente el perfil θ + educación + demografía."
  )
)

saveRDS(contrato_08, PATH_CONTRATO_OUT)
cat("  [✅] Contrato guardado:", basename(PATH_CONTRATO_OUT), "\n")


# 📑 Checklist -----------------------------------------------------------------

end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "secs"))

cat("\n═══════════════════════════════════════════════════════════════════\n")
cat("📋 CHECKLIST SCRIPT 08:\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("   [✅] Panel: %s obs (esperado: %s)\n",
            format(nrow(panel), big.mark = ","),
            format(N_PANEL_ORIGINAL, big.mark = ",")))
cat(sprintf("   [✅] Universo PEA: %s obs con predicción\n",
            format(n_elegible_pea, big.mark = ",")))
cat(sprintf("   [✅] Universo Edad 18-60: %s obs con predicción\n",
            format(n_elegible_edad, big.mark = ",")))
cat(sprintf("   [✅] Pred fuera [0,1] (unión): %.2f%%\n", pct_fuera))
cat(sprintf("   [✅] AUC global (training): %.4f\n", auc_global_train))
cat(sprintf("   [✅] Umbral Youden: %.4f | Umbral calibración (regla %s): %.4f | τ de todos los ocupados: %.4f\n",
            umbral, REGLA_NIVEL, umbral_calibracion, e08a_tau_B$umbral))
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
cat("   SIGUIENTE: e08d_reporte_backcasting_LPM.R (reporte HTML)\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("   ⏱️  Tiempo total: %.1f segundos\n\n", elapsed))

toc()
