# 🌟 e12b_placebo_lasso.R 🌟 ####
# OBJETIVO:
#    Arnés LASSO-GLM de la validación placebo (docs/placebo/PROTOCOLO.md, sección 4).
#    Replica el procedimiento de producción cambiando SOLO Y: mismo X efectivo, mismo
#    split, misma recipe, mismo CV por hogar, mismas reglas de umbral. Corre UN target
#    por invocación, en dos variantes (con θ / sin θ).
#    Modo "fidelidad": Y = formalidad_empleo; debe reproducir c07a (AUC test, λ.1se,
#    n variables). Si no reproduce, frena; sin fidelidad aprobada no corre ningún placebo.
#
# USO (D-071): el runner lo ejecuta con source(), sin argumentos. El script recorre
#    TARGETS_CORRIDA_PLACEBO (config/placebo_config.R): primero "fidelidad" y después
#    los tres targets; cada target es una llamada a correr_target_e12b(), que escribe
#    su contrato y sus modelos. Sin fidelidad aprobada no se corre ningún target.
#    REPRO_PLACEBO_SECUENCIAL=1 (variable de entorno): cv.glmnet y bootstrap sin
#    workers PSOCK (mismo resultado, ~2x más lento). Para máquinas con poca RAM
#    libre: N_CORES workers × ~360 MB + maestro ~1 GB.
#
# INPUTS (solo lectura):
#    - PATH_06_THETA, PATH_06_MODELO_HETERO → panel + θ del Modelo A (como e07f §1)
#    - PATH_02_PANEL_TAX                    → condicion_formalidad: el bloque no asalariado que calibra
#                                             el τ de las lecturas del bloque (D-100, desvío n.º 4)
#    - PATH_E12A_TARGETS                     → targets binarizados (e12a)
#    - PATH_07A_CONTRATO_GLM                → n_folds, family, type_measure + referencia de fidelidad
#    - PATH_07B_CONTRATO_GLM, PATH_08_CONTRATO_GLM → umbrales de referencia (informativo)
#    - PATH_PLACEBO_CONFIG                  → X nominal, C3, grillas, tolerancias
#
# OUTPUTS (prefijo e12b, D-022; carpetas estándar de rdos/):
#    - PATH_E12B_MODELO(target, variante) → cv_fit + recipe + umbrales (no en fidelidad)
#    - PATH_E12B_COEF_BOOT(target)        → matriz de coeficientes bootstrap (solo principal)
#    - PATH_E12B_CONTRATO(target)         → contrato de la corrida
#
# QUÉ REPLICA DE PRODUCCIÓN:
#    - e07f §1-5: join θ mA, universo, split 80/20 estratificado, recipe, pf(θ)=0,
#      folds por codusu, cv.glmnet binomial (AUC), evaluación en test.
#    - e07g §2/§5: GLM post-LASSO SIN ponderar → umbral Youden (ROC test, direction "<").
#      Ojo: el backcast de producción predice con cv_fit (λ.1se), no con el post-LASSO.
#    - e08b §8e: umbral de calibración sobre ocupados del overlap CON θ (train + test).
#      Grilla ampliada: desvío n.º 1 del protocolo. Desvío n.º 4 (D-093, D-100 DD-10): un τ
#      por universo de lectura. umbral_calibracion es el de la regla vigente (con la regla
#      del bloque, calibrado sobre el bloque no asalariado con θ, como e08b; con la regla B,
#      sobre todos los ocupados con θ, como hasta D-099) y umbral_calibracion_ocupados el de
#      todos los ocupados con θ, que usa la lectura `total` de e12c. En modo fidelidad el τ
#      vigente reproduce el de e08b (freno F-PLACEBO-TAU-REGLA, solo con TAU_UNIVERSO "ventana").
#    - e07f §6: bootstrap de filas con set.seed(i), glmnet a λ.1se fijo.
#    - D-105 (DP-13, desvío n.º 5 del protocolo), solo con AJUSTE_PROYECCION "posterior": el
#      post-LASSO (columnas aliasadas fuera, como e07g) predice entrenamiento y prueba y los τ del
#      desvío n.º 4 se calibran con esa probabilidad; los del LASSO van como robustez
#      (umbral_calibracion_penalizado y umbral_calibracion_ocupados_penalizado). La fidelidad suma
#      fidelidad$post contra e07g (F-PLACEBO-FIDELIDAD-POST) y el bootstrap estima en cada réplica
#      el posterior sobre el soporte del LASSO de la réplica (glm.fit sin pesos, POST_MAXIT). Con
#      "penalizado" todas las salidas quedan como estaban (DP-3).
#    - D-095 (desvío n.º 3 del protocolo, aprobado el 1/12/2026): bucle interno por familia, FAMILIAS_PLACEBO
#      (config §12; REPRO_FAMILIAS_PLACEBO, por defecto "GLM"). El GLM, si corre, va primero y su código y sus salidas
#      son los de siempre, byte a byte (ensayo de equivalencia). El LPM y el SLS siguen el procedimiento de producción
#      de su familia: LASSO gaussiano con type.measure "mse" (leídos del contrato de e07a/e07k), posterior por
#      lib/posterior_lineal.R (MCO sin pesos como e07b; recorte iterativo κ̂γ como e07l) sobre las columnas del LASSO
#      en el orden de producción (|β| decreciente, en el ajuste puntual: así las columnas aliasadas son las de
#      e07b/e07l; en las réplicas el orden es el de la matriz, que no cambia las predicciones), probabilidad recortada a
#      [0, 1] como pred_clip, fidelidad contra
#      e07a/e07b/e08a y e07k/e07l/e08c, y el mismo bootstrap con el posterior de la familia en cada réplica. Solo con
#      el ajuste posterior. Salidas con el sufijo de la familia (PATH_E12B_*(..., sufijo)).
#
# TIEMPO ESTIMADO: ~5-10 min por target (2 × cv.glmnet) | +bootstrap en el principal (por familia)

# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(pROC)
  library(doParallel)
  library(foreach)
  library(recipes)
})

# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")
source(here::here("lib", "regla_hibrida.R"))   # D-100: bloque_predicho()
source(here::here("lib", "posterior.R"), encoding = "UTF-8")   # D-105: predecir_posterior(), verificar_ajuste(), aliasadas_ajuste()
source(here::here("lib", "posterior_lineal.R"), encoding = "UTF-8")   # D-095: lpm_ajustar(), sls_ajustar()

# ⌛ Inicio contador de tiempo -------------------------------------------------
t_inicio <- proc.time()

# Lectura de artefactos: freno con mensaje si falta el archivo; los campos de los
# contratos se leen con campo_contrato() (lib/validaciones.R, D-066).
leer_rds <- function(path) {
  hard_stop(file.exists(path), paste0("Archivo no encontrado: ", path))
  readRDS(path)
}

# D-100 (DD-10): nombre del universo del τ vigente, el mismo vocabulario que calibracion_tau$poblacion de e08b
E12B_UNIVERSO_TAU <- if (TAU_POBLACION == "bloque") "bloque_no_asalariado" else "ocupados"
# D-105 (DP-1, DP-13): el ajuste que proyecta; toda rama nueva va bajo esta condición (DP-3)
E12B_POST <- AJUSTE_PROYECCION == "posterior"

SECUENCIAL <- identical(Sys.getenv("REPRO_PLACEBO_SECUENCIAL", "0"), "1")
MODOS_VALIDOS <- c(MODO_FIDELIDAD_PLACEBO, names(TARGETS_PLACEBO))
hard_stop(all(TARGETS_CORRIDA_PLACEBO %in% MODOS_VALIDOS) && TARGETS_CORRIDA_PLACEBO[1] == MODO_FIDELIDAD_PLACEBO,
          "TARGETS_CORRIDA_PLACEBO debe empezar por el modo fidelidad y contener solo targets del protocolo.")

# D-095 (desvío n.º 3): lo que depende de la familia. Con el GLM son exactamente las rutas, los productores y los
# campos de siempre; el LPM y el SLS leen los de su familia. `sfx` se agrega a los textos de los controles y
# los informes de las otras familias (con el GLM es vacío: sus filas de controles no cambian).
e12b_familia <- function(familia) {
  switch(familia,
    GLM = list(familia = "GLM", sufijo = SUFIJO_MODELO_GLM, sfx = "",
               path_07a = PATH_07A_CONTRATO_GLM, prod_07a = "e07f", campo_auc_07a = "auc_test",
               path_07b = PATH_07B_CONTRATO_GLM, prod_07b = "e07g", path_08 = PATH_08_CONTRATO_GLM, prod_08 = "e08b"),
    LPM = list(familia = "LPM", sufijo = SUFIJO_MODELO_LPM, sfx = " (familia LPM)",
               path_07a = PATH_07_CONTRATO, prod_07a = "e07a", campo_auc_07a = "auc_test",
               path_07b = PATH_07B_CONTRATO, prod_07b = "e07b", path_08 = PATH_08_CONTRATO_LPM, prod_08 = "e08a"),
    SLS = list(familia = "SLS", sufijo = SUFIJO_MODELO_SLS, sfx = " (familia SLS)",
               path_07a = PATH_07_CONTRATO_SLS, prod_07a = "e07k", campo_auc_07a = "auc_test_lasso",
               path_07b = PATH_07B_CONTRATO_SLS, prod_07b = "e07l", path_08 = PATH_08_CONTRATO_SLS, prod_08 = "e08c"),
    stop("e12b: familia desconocida '", familia, "'", call. = FALSE))
}
# Posterior de las familias lineales (D-095): LPM como e07b, SLS como e07l (lib/posterior_lineal.R)
e12b_posterior_lineal <- function(familia, X, y) {
  if (familia == "LPM") lpm_ajustar(X, y) else sls_ajustar(X, y, SLS_MAX_ITER)
}

# Un target por llamada: el cuerpo es el del script 11b del paper (docs/placebo/original_paper/),
# sin re-indentar para que el diff contra el original sea legible.
# D-095: FAMILIA elige la familia (por defecto el GLM, el de siempre)
# D-111/D-123 (placebo inverso): la ventana va por argumento, con los valores canónicos por defecto, en vez de
# copiar el script. ventana = trimestres de entrenamiento y de τ; exigir_fidelidad = FALSE salta la compuerta de §1
# (antes de 4T2023 no hay formalidad observada del bloque: la reemplaza el ensayo de equivalencia); sufijo_ventana se
# suma al de la familia en todas las salidas; dir_controles desvía las filas de controles.csv (NULL: las de siempre).
correr_target_e12b <- function(TARGET_RUN, FAMILIA = "GLM", ventana = TRIMESTRES_FORMALIDAD,
                               exigir_fidelidad = TRUE, sufijo_ventana = "", dir_controles = NULL) {

if (!is.null(dir_controles)) DIR_CONTROLES <- dir_controles   # lo lee .dir_controles() (lib/validaciones.R)
E12B_FAM <- e12b_familia(FAMILIA)
E12B_FAM$sufijo <- paste0(E12B_FAM$sufijo, sufijo_ventana)
# D-095: el LPM y el SLS entran al placebo con el desvío n.º 3, que los fija con el ajuste posterior
hard_stop(FAMILIA == "GLM" || E12B_POST,
          paste0("e12b: el placebo del ", FAMILIA, " corre solo con el ajuste posterior (desvío n.º 3 del protocolo, D-095)"))
ES_FIDELIDAD <- TARGET_RUN == MODO_FIDELIDAD_PLACEBO
VARIANTES    <- if (ES_FIDELIDAD) VARIANTES_PLACEBO[1] else VARIANTES_PLACEBO
HACER_BOOT   <- TARGET_RUN %in% TARGETS_BOOT_PLACEBO
CLAVES       <- c("id_individuo_hist", "periodo_id")

cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  🚀 SCRIPT e12b — LASSO PLACEBO | target: %s%s\n", TARGET_RUN, E12B_FAM$sfx))
cat("═══════════════════════════════════════════════════════════════════\n")

fmt_n <- function(x) format(x, big.mark = ".", decimal.mark = ",")

set.seed(SEED_GLOBAL)


# 🪫 1. Contratos de producción y condición previa ------------------------------
cat("\n── 1. Contratos de referencia ──────────────────────────────────────\n")

c07a <- leer_rds(E12B_FAM$path_07a)   # D-095: con el GLM, PATH_07A_CONTRATO_GLM
# D-105 (DP-4): F-AJUSTE-COHERENTE (e07a y e07k no están en CONTRATOS_AJUSTE: su LASSO no depende del ajuste)
if (E12B_FAM$prod_07a %in% CONTRATOS_AJUSTE) verificar_ajuste(c07a, E12B_FAM$prod_07a)

# Parámetros del CV leídos del contrato de producción (regla Anti-HC)
N_FOLDS      <- campo_contrato(c07a, "n_folds")
FAMILY_GLM   <- campo_contrato(c07a, "family")
TYPE_MEASURE <- campo_contrato(c07a, "type_measure")
hard_stop(!is.na(N_FOLDS) && !is.na(FAMILY_GLM) && !is.na(TYPE_MEASURE),
          "c07a no tiene n_folds / family / type_measure.")
cat(sprintf("   c07a: %d folds | family %s | type.measure %s\n",
            N_FOLDS, FAMILY_GLM, TYPE_MEASURE))

# Protocolo 4.1: sin test de fidelidad aprobado no se corre ningún placebo
if (!ES_FIDELIDAD && !exigir_fidelidad) cat("   [D-111] Fidelidad no exigida (ventana fuera del rediseño)\n")
if (!ES_FIDELIDAD && exigir_fidelidad) {
  path_fid <- PATH_E12B_CONTRATO(MODO_FIDELIDAD_PLACEBO, E12B_FAM$sufijo)   # D-095: la fidelidad de la familia
  hard_stop(file.exists(path_fid),
            "Falta el contrato del test de fidelidad. Correr primero: e12b fidelidad")
  e12b_c_fid <- leer_rds(path_fid)
  verificar_ajuste(e12b_c_fid, "e12b")   # D-105 (DP-4): la fidelidad se hizo con el mismo ajuste
  hard_stop(isTRUE(e12b_c_fid$fidelidad$reproduce),
            "El test de fidelidad NO reprodujo c07a. No se corre ningún placebo.")
  # D-105 (DP-13): con el posterior, la compuerta exige también la fidelidad del posterior contra e07g.
  # El freno con id F-PLACEBO-FIDELIDAD-POST queda en la corrida de fidelidad (§ final), como el del LASSO
  if (E12B_POST) {
    hard_stop(isTRUE(e12b_c_fid$fidelidad$post$reproduce),
              "El test de fidelidad NO reprodujo el posterior de e07g (fidelidad$post). No se corre ningún placebo.")
  }
  rm(e12b_c_fid)
  cat("   [✅] Test de fidelidad aprobado\n")
}


# 🪫 2. Universo: ocupados del overlap + θ del Modelo A + Y ---------------------
cat("\n── 2. Universo ─────────────────────────────────────────────────────\n")

hard_stop(file.exists(PATH_06_THETA), paste0("No existe PATH_06_THETA: ", PATH_06_THETA))
panel <- readRDS(PATH_06_THETA)

# Filtrar ANTES del join de θ (RAM): mismas filas y mismo orden que e07f, que
# joinea primero y filtra después.
univ <- panel %>%
  filter(condicion_actividad == "Ocupado",
         periodo_id %in% ventana)
rm(panel); gc(verbose = FALSE)

# ── 2a'. condicion_formalidad (D-100, DD-10, desvío n.º 4) ─────────────────────
# Ni PATH_06_THETA ni el panel 08 la traen: se une desde el panel 02 por la clave del panel,
# antes de θ. left_join many-to-one: mismas filas y mismo orden (el split depende del orden).
# bloque_predicho() (lib/regla_hibrida.R) es la definición única del bloque: NA cuenta como bloque.
hard_stop(!"condicion_formalidad" %in% names(univ),
          "PATH_06_THETA ya trae condicion_formalidad: la unión con el panel 02 la duplicaría")
e12b_cf <- leer_rds(PATH_02_PANEL_TAX) %>%
  select(all_of(CLAVES), condicion_formalidad)
hard_stop(anyDuplicated(e12b_cf[, CLAVES]) == 0, "PATH_02_PANEL_TAX con claves duplicadas.")
e12b_n_univ <- nrow(univ)
univ <- univ %>%
  left_join(e12b_cf %>% mutate(e12b_en_02 = TRUE), by = CLAVES, relationship = "many-to-one") %>%
  mutate(e12b_bloque_predicho = bloque_predicho(condicion_formalidad))
hard_stop(nrow(univ) == e12b_n_univ,
          "e12b: la unión con condicion_formalidad cambió el n del universo")
rm(e12b_cf, e12b_n_univ); gc(verbose = FALSE)

# ── 2a. θ del Modelo A (réplica de e07f §1b-1c) ────────────────────────────────
modelo_hetero <- leer_rds(PATH_06_MODELO_HETERO)
hard_stop(!is.null(modelo_hetero$modelo_A$theta_data),
          "modelo_hetero$modelo_A$theta_data es NULL.")

theta_data_mA <- modelo_hetero$modelo_A$theta_data %>%
  rename(theta_A_mA = any_of(c("theta_A", "thetaA", "theta_a")),
         theta_B_mA = any_of(c("theta_B", "thetaB", "theta_b"))) %>%
  select(all_of(CLAVES), all_of(VARS_THETA_PROD))
rm(modelo_hetero); gc(verbose = FALSE)

univ <- univ %>%
  left_join(theta_data_mA, by = CLAVES, relationship = "many-to-one") %>%
  mutate(con_theta = !is.na(theta_A_mA) & !is.na(theta_B_mA))
rm(theta_data_mA)

# ── 2b. Y ─────────────────────────────────────────────────────────────────────
if (ES_FIDELIDAD) {
  spec_c3 <- character(0)
  # Categorías del filtro de producción (e07f:196)
  univ <- univ %>%
    mutate(y_bin = case_when(formalidad_empleo == "Formal oficial"   ~ 1L,
                             formalidad_empleo == "Informal oficial" ~ 0L,
                             TRUE                                    ~ NA_integer_))
} else {
  spec_c3 <- TARGETS_PLACEBO[[TARGET_RUN]]$c3
  col_y   <- paste0(PREFIJO_Y_PLACEBO, TARGET_RUN)
  targets <- leer_rds(PATH_E12A_TARGETS)
  hard_stop(all(c(CLAVES, col_y) %in% names(targets)),
            paste0("PATH_E12A_TARGETS no tiene las claves o la columna ", col_y))
  univ <- univ %>%
    left_join(targets %>% select(all_of(CLAVES), y_bin = all_of(col_y)),
              by = CLAVES, relationship = "many-to-one")
  rm(targets)
}

n_ocupados_overlap <- nrow(univ)

# Una sola regla de universo: con Y = formalidad coincide con el filtro de e07f
univ <- univ %>%
  filter(!is.na(y_bin)) %>%
  mutate(
    # Réplica literal de e07f:202-209
    lugar_nacimiento = case_when(
      lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
      lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
      lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
      TRUE ~ lugar_nacimiento
    )
  )

# D-100 (DD-10): las filas que calibran τ (ocupados con θ e Y válida) tienen su fila en el panel 02;
# sin ella condicion_formalidad sería NA y la fila entraría en silencio al bloque (como F-TAU-INSUMOS de e08b)
hard_stop(all(univ$e12b_en_02[univ$con_theta] %in% TRUE),
          sprintf("e12b: %d filas que calibran τ sin su fila en PATH_02_PANEL_TAX (entrarían al bloque por NA)",
                  sum(!univ$e12b_en_02[univ$con_theta] %in% TRUE)),
          id = NULL, valor = sum(!univ$e12b_en_02[univ$con_theta] %in% TRUE), umbral = 0,
          metrica = "filas que calibran τ sin condicion_formalidad del panel 02",
          universo = paste0("Ocupados con θ e Y válida (", TARGET_RUN, ")"), n = sum(univ$con_theta))
cat(sprintf("   Bloque no asalariado (condicion_formalidad fuera de %s): %s de las filas con θ e Y válida\n",
            paste(NIVELES_CF_OBSERVADA, collapse = " y "),
            fmt_n(sum(univ$con_theta & univ$e12b_bloque_predicho))))

# ── 2c. X*(Y*) = X efectivo de producción − C3(Y*) ────────────────────────────
x_nominal_ausentes <- setdiff(VARS_X_NOMINAL_PROD, names(univ))
x_vars <- setdiff(intersect(VARS_X_NOMINAL_PROD, names(univ)), spec_c3)

prev_universo_w <- weighted.mean(univ$y_bin, univ$pondera)

cat(sprintf("   Ocupados overlap: %s | con Y válida: %s | con θ: %s (%.1f%%)\n",
            fmt_n(n_ocupados_overlap), fmt_n(nrow(univ)),
            fmt_n(sum(univ$con_theta)), mean(univ$con_theta) * 100))
cat(sprintf("   X efectivo: %d variables | ausentes del panel: %s | C3: %s\n",
            length(x_vars),
            if (length(x_nominal_ausentes)) paste(x_nominal_ausentes, collapse = ", ") else "—",
            if (length(spec_c3)) paste(spec_c3, collapse = ", ") else "∅"))
cat(sprintf("   Prevalencia ponderada de Y: %.1f%%\n", prev_universo_w * 100))


# 🪫 3. Split 80/20 estratificado y folds por hogar (réplica e07f §2c y §4) -------
cat("\n── 3. Split y folds ────────────────────────────────────────────────\n")

# LASSO_PROP_ENTRENAMIENTO y el orden (1s, después 0s) replican e07f §2c;
# el orden de los sample() determina el split.
set.seed(SEED_GLOBAL)
idx_train <- c(
  sample(which(univ$y_bin == 1), floor(LASSO_PROP_ENTRENAMIENTO * sum(univ$y_bin == 1))),
  sample(which(univ$y_bin == 0), floor(LASSO_PROP_ENTRENAMIENTO * sum(univ$y_bin == 0)))
)

df_train <- univ[idx_train, ]
df_test  <- univ[-idx_train, ]

y_train <- df_train$y_bin
y_test  <- df_test$y_bin
w_train <- df_train$pondera / mean(df_train$pondera)
w_test  <- df_test$pondera  / mean(df_test$pondera)

set.seed(SEED_GLOBAL)
cluster_ids <- unique(df_train$codusu)
n_clusters  <- length(cluster_ids)
fold_asignacion <- tibble(
  codusu = cluster_ids,
  fold   = sample(rep(seq_len(N_FOLDS), length.out = n_clusters))
)
foldid_vec <- tibble(codusu = df_train$codusu) %>%
  left_join(fold_asignacion, by = "codusu") %>%
  pull(fold)
hard_stop(length(foldid_vec) == nrow(df_train) && !anyNA(foldid_vec),
          "foldid_vec inconsistente con df_train.")

cat(sprintf("   Train: %s | Test: %s | hogares (clusters): %s\n",
            fmt_n(nrow(df_train)), fmt_n(nrow(df_test)), fmt_n(n_clusters)))


# 🪫 4. Funciones del arnés ------------------------------------------------------

# Misma especificación que recipe_lasso_glm (e07f:264-305); solo cambia el nombre
# del outcome. `!!vars_prot` inyecta el valor para que el selector no dependa
# del entorno al momento del prep().
construir_recipe <- function(df_recipe, vars_prot) {
  recipe(y_bin ~ ., data = df_recipe) %>%
    step_mutate(across(all_nominal_predictors(),
                       ~ na_if(as.character(.), "Ns/Nr"))) %>%
    step_mutate(across(all_nominal_predictors(),
                       ~ na_if(as.character(.), "Ns/Nc"))) %>%
    step_mutate(across(all_nominal_predictors(),
                       ~ na_if(as.character(.), "No corresponde"))) %>%
    step_mutate(
      across(starts_with("vive_"),
             ~ if_else(as.character(.) %in% c("Ns/Nr", "Ns.Nr", "Ns/Nc", "Ns.Nc"),
                       NA_character_, as.character(.)))
    ) %>%
    step_mutate(
      alfabetizacion     = if_else(as.character(alfabetizacion)
                                   %in% c("Ns/Nr", "Ns.Nr"), NA_character_,
                                   as.character(alfabetizacion)),
      estado_civil       = if_else(as.character(estado_civil)
                                   %in% c("Ns/Nr", "Ns.Nr"), NA_character_,
                                   as.character(estado_civil)),
      tipo_escuela       = if_else(as.character(tipo_escuela)
                                   %in% c("Ns/Nr", "Ns.Nr"), NA_character_,
                                   as.character(tipo_escuela)),
      calificacion       = if_else(as.character(calificacion)
                                   %in% c("Ns/Nc", "Ns.Nc"), NA_character_,
                                   as.character(calificacion)),
      asistencia_escuela = if_else(as.character(asistencia_escuela)
                                   == "Nunca", NA_character_,
                                   as.character(asistencia_escuela))
    ) %>%
    step_string2factor(all_nominal_predictors()) %>%
    step_impute_mode(all_nominal_predictors()) %>%
    step_impute_median(all_numeric_predictors()) %>%
    step_normalize(all_numeric_predictors(), na_rm = TRUE) %>%
    step_dummy(all_nominal_predictors(), one_hot = FALSE) %>%
    step_zv(all_predictors()) %>%
    step_corr(all_numeric_predictors(),
              -any_of(!!vars_prot),
              threshold = LASSO_UMBRAL_CORR)   # como e07f (D-065)
}

bake_matrix <- function(rec, df) {
  bake(rec, new_data = df, composition = "matrix") %>%
    { .[, colnames(.) != "y_bin", drop = FALSE] }
}

# Umbral de calibración — regla de producción (e08b_backcasting_GLM.R:595-601):
# el umbral de la grilla que iguala la tasa predicha ponderada, mean_w(prob >= u),
# a la tasa observada ponderada, mean_w(y).
#   prob   : probabilidades predichas (cv_fit a λ.1se)
#   y      : 0/1 observado
#   w      : pondera
#   grilla : umbrales candidatos (GRILLA_UMBRAL_PLACEBO; desvío n.º 1)
# Devuelve list(umbral, tasa_obs, tasa_pred).
calibrar_umbral <- function(prob, y, w, grilla) {
  tasa_obs   <- weighted.mean(y, w)
  tasas_pred <- vapply(grilla, function(u) weighted.mean(as.integer(prob >= u), w),
                       numeric(1))
  i_opt <- which.min(abs(tasas_pred - tasa_obs))   # empate: el umbral más bajo, como producción
  list(umbral = grilla[i_opt], tasa_obs = tasa_obs, tasa_pred = tasas_pred[i_opt])
}
# (D-100: la regla es la de e08b_calibrar_tau(), e08b_backcasting_GLM.R §8e, desde la l. 694: misma
# búsqueda y mismo desempate; allá con GRILLA_UMBRAL_CALIBRACION, acá con la grilla que se le pase)

# Desvío n.º 4 (D-093, D-100 DD-10): un τ por universo de lectura, con la misma regla y la misma grilla.
#   vigente : las filas de TAU_POBLACION (con la regla del bloque, ocupados con θ del bloque no
#             asalariado; con la regla B, todos los ocupados con θ). Lecturas del bloque de e12c.
#   ocupados: todos los ocupados con θ (el τ de hasta D-099). Lectura `total` de e12c.
# Con la regla B las dos máscaras son la misma y los dos τ son el de hasta D-099. Recibe la
# probabilidad sobre las filas de univ para que el mismo cálculo sirva a otro ajuste (D-105, DP-13).
e12b_calibrar_tau_lecturas <- function(prob, grilla) {
  m_vig  <- univ$con_theta & (TAU_POBLACION != "bloque" | univ$e12b_bloque_predicho)
  m_ocup <- univ$con_theta
  hard_stop(sum(m_vig) > 0, sprintf("e12b: el universo del τ vigente ('%s') quedó vacío", E12B_UNIVERSO_TAU))
  list(vigente  = c(calibrar_umbral(prob[m_vig],  univ$y_bin[m_vig],  univ$pondera[m_vig],  grilla),
                    list(n = sum(m_vig))),
       ocupados = c(calibrar_umbral(prob[m_ocup], univ$y_bin[m_ocup], univ$pondera[m_ocup], grilla),
                    list(n = sum(m_ocup))))
}
e12b_en_borde <- function(u, grilla) u <= min(grilla) | u >= max(grilla)
e12b_universo_tau <- list(
  calibracion          = E12B_UNIVERSO_TAU,   # umbral_calibracion: lecturas del bloque (no_asal_*, pseudo_hibrida)
  calibracion_ocupados = "ocupados",          # umbral_calibracion_ocupados: lectura total
  trimestres           = ventana,
  regla_nivel          = REGLA_NIVEL,
  desvio               = "PROTOCOLO.md sección 10, desvío n.º 4 (umbral por universo de lectura)")

# Ajusta una variante completa: recipe → cv.glmnet → test → post-LASSO → umbrales.
# Usa df_train / df_test / univ / idx_train / foldid_vec del entorno global.
ajustar_variante <- function(variante) {
  cat(sprintf("\n   ▶ Variante %s\n", variante))

  x_vars_v  <- if (variante == "con_theta") x_vars else setdiff(x_vars, VARS_THETA_PROD)
  vars_prot <- intersect(VARS_PROT_PROD, x_vars_v)

  # ── Recipe y matrices (orden de columnas: el de VARS_MODELO_07a, outcome al final)
  df_recipe      <- df_train %>% select(all_of(x_vars_v), y_bin)
  df_test_recipe <- df_test  %>% select(all_of(x_vars_v), y_bin)
  # D-078: busqueda_formal no tiene varianza en la ventana, step_normalize avisa y step_zv la saca,
  # como en e07f (7 avisos en la corrida 5; la fidelidad contra c07a da 0). Se calla solo ese aviso.
  recipe_prepped <- silenciar_aviso(prep(construir_recipe(df_recipe, vars_prot), training = df_recipe),
                                    c("busqueda_formal", "variance cannot be calculated"))
  X_train <- bake_matrix(recipe_prepped, df_recipe)
  X_test  <- bake_matrix(recipe_prepped, df_test_recipe)
  rm(df_recipe, df_test_recipe)

  pf <- rep(1, ncol(X_train))
  pf[colnames(X_train) %in% VARS_THETA_PROD] <- 0
  hard_stop(sum(pf == 0) == length(intersect(VARS_THETA_PROD, x_vars_v)),
            "Las columnas θ no quedaron en X_train con penalty.factor = 0.")

  # ── cv.glmnet (réplica e07f:372-382; con foldid fijo es determinístico, así que
  #    paralelo y secuencial dan el mismo resultado). Fallback: si makeCluster falla
  #    (p. ej. otra corrida PSOCK concurrente), sigue en secuencial.
  cl <- if (SECUENCIAL) NULL else tryCatch(makeCluster(N_CORES), error = function(e) NULL)
  if (SECUENCIAL) {
    cat("     cv.glmnet secuencial (--secuencial; resultado idéntico)\n")
  } else if (is.null(cl)) {
    cat("     ⚠️ makeCluster falló: cv.glmnet secuencial (resultado idéntico)\n")
  } else {
    registerDoParallel(cl)
  }
  cv_fit <- cv.glmnet(
    x              = X_train,
    y              = y_train,
    weights        = w_train,
    alpha          = 1,
    family         = FAMILY_GLM,
    penalty.factor = pf,
    type.measure   = TYPE_MEASURE,
    foldid         = foldid_vec,
    parallel       = !is.null(cl)
  )
  if (!is.null(cl)) stopCluster(cl)

  lambda_1se <- cv_fit$lambda.1se
  coef_1se   <- coef(cv_fit, s = "lambda.1se")
  coef_min   <- coef(cv_fit, s = "lambda.min")
  vars_sel   <- setdiff(rownames(coef_1se)[as.vector(coef_1se) != 0], "(Intercept)")
  n_sel_min  <- sum(as.vector(coef_min) != 0 & rownames(coef_min) != "(Intercept)")

  # ── Evaluación en test (réplica e07f:422-444)
  pred_lasso <- function(X) {
    pmax(0, pmin(1, as.vector(predict(cv_fit, newx = X, s = "lambda.1se",
                                      type = "response"))))
  }
  pred_train <- pred_lasso(X_train)
  pred_test  <- pred_lasso(X_test)

  # Llamada literal de e07f:437 (incluye `weights`, que cae en `...`)
  roc_lasso <- roc(response = y_test, predictor = pred_test,
                   weights = w_test, quiet = TRUE)
  auc_test  <- as.numeric(auc(roc_lasso))
  # Diagnóstico: ¿pROC usa esos pesos? (si el AUC es idéntico, no pondera)
  auc_test_sin_arg_w <- as.numeric(auc(roc(response = y_test, predictor = pred_test,
                                           quiet = TRUE)))
  brier_test_w <- weighted.mean((pred_test - y_test)^2, w_test)

  # D-095: con el GLM, el bloque de siempre; con el LPM o el SLS, el posterior de su familia (rama `else`, abajo)
  e12b_post_detalle <- NULL
  if (FAMILIA == "GLM") {
  # ── Post-LASSO (réplica e07g §2 y §5): GLM sin ponderar → umbral Youden
  rhs     <- if (length(vars_sel)) paste(vars_sel, collapse = " + ") else "1"
  df_post <- as.data.frame(X_train[, vars_sel, drop = FALSE])
  df_post$y_bin <- y_train
  m_post <- glm(as.formula(paste("y_bin ~", rhs)), data = df_post,
                family = binomial(link = "logit"))
  # D-105 (DP-6, DP-13): con el posterior, las columnas aliasadas se sacan y se re-estima, como e07g y
  # e07b (D-061); vars_seleccionadas sigue siendo la selección del LASSO y las sacadas van aparte
  e12b_vars_aliasadas <- character(0)
  if (E12B_POST) {
    e12b_vars_aliasadas <- aliasadas_ajuste(m_post, vars_sel)
    if (length(e12b_vars_aliasadas)) {
      cat(sprintf("     [⚠️] %d coef(s) aliasados en el posterior: %s; se sacan y se re-estima\n",
                  length(e12b_vars_aliasadas), paste(e12b_vars_aliasadas, collapse = ", ")))
      e12b_vars_post <- setdiff(vars_sel, e12b_vars_aliasadas)
      rhs     <- if (length(e12b_vars_post)) paste(e12b_vars_post, collapse = " + ") else "1"
      df_post <- as.data.frame(X_train[, e12b_vars_post, drop = FALSE])
      df_post$y_bin <- y_train
      m_post <- glm(as.formula(paste("y_bin ~", rhs)), data = df_post,
                    family = binomial(link = "logit"))
      rm(e12b_vars_post)
    }
  }
  pred_post <- pmax(0, pmin(1, predict(m_post,
                                       newdata = as.data.frame(X_test[, vars_sel, drop = FALSE]),
                                       type = "response")))
  # D-105 (DP-7): con el posterior, la probabilidad sale del camino único de predicción, sobre
  # entrenamiento y prueba (un coeficiente NA del posterior puntual frena ahí, DP-11)
  e12b_post_train <- NULL
  if (E12B_POST) {
    pred_post       <- pmax(0, pmin(1, predecir_posterior(X_test,  coef(m_post), "binomial")))
    e12b_post_train <- pmax(0, pmin(1, predecir_posterior(X_train, coef(m_post), "binomial")))
  }
  roc_post <- roc(y_test, pred_post, levels = c(0, 1), direction = "<", quiet = TRUE)
  coords_post <- coords(roc_post, x = "best", best.method = "youden",
                        ret = c("threshold", "sensitivity", "specificity"),
                        transpose = FALSE)
  coef_post      <- coef(m_post)
  post_convergio <- isTRUE(m_post$converged)
  e12b_post_iter       <- m_post$iter                  # D-105 (DP-5): campos nuevos, en los dos modos
  e12b_post_n_coef_na  <- sum(is.na(coef(m_post)))
  rm(df_post, m_post)
  } else {
  # ── D-095: posterior del LPM (MCO sin pesos, e07b) o del SLS (recorte iterativo κ̂γ, e07l) sobre las columnas del
  #    LASSO en el orden de producción: |β| del LASSO decreciente, como vars_seleccionadas de e07a/e07k, que e07b y
  #    e07l recorren en ese orden. El orden no cambia las predicciones ni el recorte κ̂γ; fija cuál de un grupo de
  #    columnas colineales se declara aliasada, y así las aliasadas son las de e07b/e07l (lo exige la fidelidad del
  #    posterior). Columnas aliasadas fuera y re-estimación (D-061), como en producción; la probabilidad se recorta a
  #    [0, 1] como pred_clip de e07b/e07l y e08a/e08c.
  e12b_b1se      <- setNames(as.vector(coef_1se), rownames(coef_1se))
  e12b_vars_post <- vars_sel[order(-abs(e12b_b1se[vars_sel]))]
  e12b_pl        <- e12b_posterior_lineal(FAMILIA, X_train[, e12b_vars_post, drop = FALSE], y_train)
  e12b_vars_aliasadas <- e12b_pl$aliasadas
  coef_post      <- e12b_pl$coef[setdiff(names(e12b_pl$coef), e12b_pl$aliasadas)]
  pred_post       <- pmax(0, pmin(1, predecir_posterior(X_test,  coef_post, "gaussian")))
  e12b_post_train <- pmax(0, pmin(1, predecir_posterior(X_train, coef_post, "gaussian")))
  roc_post <- roc(y_test, pred_post, levels = c(0, 1), direction = "<", quiet = TRUE)
  coords_post <- coords(roc_post, x = "best", best.method = "youden",
                        ret = c("threshold", "sensitivity", "specificity"),
                        transpose = FALSE)
  post_convergio       <- isTRUE(e12b_pl$converged)
  e12b_post_iter       <- e12b_pl$n_iter
  e12b_post_n_coef_na  <- 0L   # como el GLM: después de sacar las aliasadas no queda ningún NA
  e12b_post_detalle    <- list(familia = FAMILIA, vars_orden = e12b_vars_post, aliasadas = e12b_pl$aliasadas,
                               converged = e12b_pl$converged, n_iter = e12b_pl$n_iter,
                               n_inicial = e12b_pl$n_inicial, n_final = e12b_pl$n_final)
  rm(e12b_b1se, e12b_vars_post, e12b_pl)
  }

  # ── Umbral de calibración (réplica e08b §8e): ocupados del overlap CON θ,
  #    train + test. Mismo conjunto en ambas variantes (comparación pareada).
  #    Desvío n.º 4 (D-100, DD-10): con la regla del bloque, el τ vigente se calibra sobre las
  #    filas con θ del bloque no asalariado y el de todos los ocupados va aparte.
  prob_univ <- numeric(nrow(univ))
  prob_univ[idx_train]  <- pred_train
  prob_univ[-idx_train] <- pred_test
  e12b_tau <- e12b_calibrar_tau_lecturas(prob_univ, GRILLA_UMBRAL_PLACEBO)
  # D-105 (DP-13): con el posterior, los dos τ del desvío n.º 4 se calibran con su probabilidad y los
  # del LASSO quedan como robustez (desvío n.º 5, punto 6). prob_univ pasa a ser la del posterior,
  # así que el cálculo sobre la grilla de producción del modo fidelidad también lo es
  e12b_tau_pen <- NULL
  if (E12B_POST) {
    e12b_tau_pen <- e12b_tau
    prob_univ[idx_train]  <- e12b_post_train
    prob_univ[-idx_train] <- pred_post
    e12b_tau <- e12b_calibrar_tau_lecturas(prob_univ, GRILLA_UMBRAL_PLACEBO)
  }
  cal      <- e12b_tau$vigente
  e12b_cal_ocup <- e12b_tau$ocupados
  # Modo fidelidad: el mismo cálculo sobre la grilla de producción, para el desempate de
  # F-PLACEBO-TAU-REGLA (DD-12: ante un empate cuenta el argmin de la grilla de producción)
  e12b_tau_grilla_prod <- if (ES_FIDELIDAD) e12b_calibrar_tau_lecturas(prob_univ, GRILLA_UMBRAL_CALIBRACION) else NULL

  cat(sprintf("     λ.1se %.6f | sel %d/%d | AUC test %.4f | post-LASSO AUC %.4f\n",
              lambda_1se, length(vars_sel), ncol(X_train), auc_test,
              as.numeric(auc(roc_post))))
  cat(sprintf("     Umbral Youden %.4f | calibración %.4f sobre '%s' (obs %.2f%% ≈ pred %.2f%%, n = %s)\n",
              coords_post$threshold[1], cal$umbral, E12B_UNIVERSO_TAU,
              cal$tasa_obs * 100, cal$tasa_pred * 100, fmt_n(cal$n)))
  cat(sprintf("     Calibración sobre todos los ocupados (lectura total, desvío n.º 4) %.4f (obs %.2f%% ≈ pred %.2f%%, n = %s)\n",
              e12b_cal_ocup$umbral, e12b_cal_ocup$tasa_obs * 100, e12b_cal_ocup$tasa_pred * 100, fmt_n(e12b_cal_ocup$n)))
  if (E12B_POST) {
    cat(sprintf("     Ajuste posterior (D-105): los τ de arriba son del posterior | LASSO (robustez): %.4f (%s), %.4f (ocupados) | posterior convergió: %s\n",
                e12b_tau_pen$vigente$umbral, E12B_UNIVERSO_TAU, e12b_tau_pen$ocupados$umbral,
                if (post_convergio) "sí" else "NO"))
  }

  e12b_res <- list(
    metricas = list(
      variante            = variante,
      x_vars              = x_vars_v,
      n_vars_candidatas   = ncol(X_train),
      lambda_1se          = lambda_1se,
      lambda_min          = cv_fit$lambda.min,
      auc_cv_1se          = cv_fit$cvm[cv_fit$lambda == lambda_1se],
      n_vars_sel_1se      = length(vars_sel),
      n_vars_sel_min      = n_sel_min,
      vars_seleccionadas  = vars_sel,
      theta_en_modelo     = intersect(VARS_THETA_PROD, vars_sel),
      auc_test            = auc_test,
      auc_test_sin_arg_w  = auc_test_sin_arg_w,
      brier_test_w        = brier_test_w,
      auc_post_test       = as.numeric(auc(roc_post)),
      post_convergio      = post_convergio,
      coef_post           = coef_post,
      umbral_youden       = coords_post$threshold[1],
      umbral_calibracion  = cal$umbral,
      tasa_obs_cal        = cal$tasa_obs,
      tasa_pred_cal       = cal$tasa_pred,
      n_cal               = cal$n,
      umbral_cal_fuera_grilla_prod = cal$umbral <= min(GRILLA_UMBRAL_CALIBRACION) |
                                     cal$umbral >= max(GRILLA_UMBRAL_CALIBRACION),
      # D-100 (DD-10, desvío n.º 4; campos nuevos): el τ de todos los ocupados (lectura total), el
      # universo de cada τ y si el τ cae en un extremo de la grilla del placebo (informativo: en
      # empleo_estatal el bloque casi no tiene prevalencia y su τ puede caer en el borde)
      umbral_calibracion_ocupados = e12b_cal_ocup$umbral,
      tasa_obs_cal_ocupados       = e12b_cal_ocup$tasa_obs,
      tasa_pred_cal_ocupados      = e12b_cal_ocup$tasa_pred,
      n_cal_ocupados              = e12b_cal_ocup$n,
      umbral_cal_ocup_fuera_grilla_prod = e12b_en_borde(e12b_cal_ocup$umbral, GRILLA_UMBRAL_CALIBRACION),
      umbral_cal_en_borde         = e12b_en_borde(cal$umbral, GRILLA_UMBRAL_PLACEBO),
      umbral_cal_ocup_en_borde    = e12b_en_borde(e12b_cal_ocup$umbral, GRILLA_UMBRAL_PLACEBO),
      universo_tau                = e12b_universo_tau,
      # D-105 (DP-5; campos nuevos, en los dos modos como en e07g): iteraciones y coeficientes NA del posterior
      post_iter                   = e12b_post_iter,
      post_n_coef_na              = e12b_post_n_coef_na
    ),
    modelo = list(
      target             = TARGET_RUN,
      variante           = variante,
      cv_fit             = cv_fit,
      recipe_prepped     = recipe_prepped,
      x_vars             = x_vars_v,
      umbral_youden      = coords_post$threshold[1],
      umbral_calibracion = cal$umbral,
      claves_test        = df_test[, CLAVES],  # e12c: separar in-sample de test en el overlap
      # D-100 (DD-10): τ de la lectura total (todos los ocupados) y universo de cada τ; e12c los exige
      umbral_calibracion_ocupados = e12b_cal_ocup$umbral,
      universo_tau                = e12b_universo_tau
    ),
    tau_grilla_prod = e12b_tau_grilla_prod,   # solo modo fidelidad (F-PLACEBO-TAU-REGLA)
    boot_inputs = if (HACER_BOOT && variante == VARIANTES_PLACEBO[1]) {
      list(X_train = X_train, X_test = X_test, pf = pf, lambda_1se = lambda_1se)
    } else NULL
  )
  # D-105 (DP-3, DP-6, DP-13): campos que solo existen con el posterior. umbral_calibracion y
  # umbral_calibracion_ocupados ya son los del posterior; los del LASSO van aparte, en las métricas y
  # en el modelo (e12c los usa en robustez_penalizado). El modelo lleva coef_post, con que predice e12c.
  if (E12B_POST) {
    e12b_res$metricas <- c(e12b_res$metricas, list(
      umbral_calibracion_penalizado          = e12b_tau_pen$vigente$umbral,
      umbral_calibracion_ocupados_penalizado = e12b_tau_pen$ocupados$umbral,
      tasa_pred_cal_penalizado               = e12b_tau_pen$vigente$tasa_pred,
      tasa_pred_cal_ocupados_penalizado      = e12b_tau_pen$ocupados$tasa_pred,
      brier_post_test_w                      = weighted.mean((pred_post - y_test)^2, w_test),
      vars_aliasadas                         = e12b_vars_aliasadas))
    e12b_res$modelo <- c(e12b_res$modelo, list(
      ajuste_proyeccion                      = AJUSTE_PROYECCION,
      coef_post                              = coef_post,
      post_convergio                         = post_convergio,
      umbral_calibracion_penalizado          = e12b_tau_pen$vigente$umbral,
      umbral_calibracion_ocupados_penalizado = e12b_tau_pen$ocupados$umbral))
    # Solo en fidelidad: la probabilidad del posterior en prueba, para emparejarla con pred_test de e07g (§6)
    e12b_res$pred_post_test <- if (ES_FIDELIDAD) pred_post else NULL
  }
  # D-095 (campos nuevos, solo en el LPM y el SLS): la familia y el detalle de su posterior. El LASSO de estas
  # familias valida con type.measure "mse" (el de e07a/e07k): el error de validación cruzada en λ.1se va en cvm_1se
  # con su medida, y auc_cv_1se (nombre heredado del GLM, que valida con el AUC) queda en NA para no guardar un ECM
  # bajo el nombre de un AUC. Con el GLM el campo no cambia.
  if (FAMILIA != "GLM") {
    e12b_res$metricas$cvm_1se          <- e12b_res$metricas$auc_cv_1se
    e12b_res$metricas$type_measure_cv  <- TYPE_MEASURE
    e12b_res$metricas$auc_cv_1se       <- NA_real_
    e12b_res$metricas$familia          <- FAMILIA
    e12b_res$metricas$posterior_lineal <- e12b_post_detalle
    e12b_res$modelo$familia            <- FAMILIA
  }
  e12b_res
}


# 🪫 5. Ajuste por variante -----------------------------------------------------
cat("\n── 5. LASSO por variante ───────────────────────────────────────────\n")

resultados <- setNames(lapply(VARIANTES, ajustar_variante), VARIANTES)

if (!ES_FIDELIDAD) {
  for (v in VARIANTES) saveRDS(resultados[[v]]$modelo, PATH_E12B_MODELO(TARGET_RUN, v, E12B_FAM$sufijo))
}

metricas <- lapply(resultados, `[[`, "metricas")
delta_auc_theta <- if (length(VARIANTES) == 2) {
  metricas[[VARIANTES[1]]]$auc_test - metricas[[VARIANTES[2]]]$auc_test
} else NA_real_
for (v in VARIANTES) {
  informe("I-PLACEBO-AUC", round(metricas[[v]]$auc_test, 4),
          paste0("AUC de prueba del LASSO placebo, ", TARGET_RUN, " / ", v, E12B_FAM$sfx),
          "muestra de prueba (20 % de la ventana)", n = nrow(df_test))
}
# D-105 (DP-13): un target cuyo posterior puntual no converge se informa, no frena, y se reporta igual
# (§7 del protocolo); en fidelidad frena por fidelidad$post. Solo con el posterior (DP-3)
if (E12B_POST) {
  for (v in VARIANTES) {
    informe("I-PLACEBO-POST-CONVERGE", as.integer(metricas[[v]]$post_convergio),
            paste0("convergencia del posterior puntual (1 = sí), ", TARGET_RUN, " / ", v, E12B_FAM$sfx),
            "muestra de entrenamiento (80 % de la ventana)", n = nrow(df_train))
  }
}
if (!is.na(delta_auc_theta)) {
  informe("I-PLACEBO-DELTA-AUC-THETA", round(delta_auc_theta, 4),
          paste0("AUC con theta - AUC sin theta, ", TARGET_RUN, E12B_FAM$sfx), "muestra de prueba", n = nrow(df_test))
}


# 🪫 6. Test de fidelidad (solo modo fidelidad) ---------------------------------
fidelidad <- NULL
if (ES_FIDELIDAD) {
  cat("\n── 6. Test de fidelidad contra producción ──────────────────────────\n")

  c07b <- leer_rds(E12B_FAM$path_07b)   # D-095: con el GLM, PATH_07B_CONTRATO_GLM y PATH_08_CONTRATO_GLM
  c08  <- leer_rds(E12B_FAM$path_08)
  # D-105 (DP-4): F-AJUSTE-COHERENTE (e07l no está en CONTRATOS_AJUSTE: el SLS proyecta siempre con su posterior)
  if (E12B_FAM$prod_07b %in% CONTRATOS_AJUSTE) verificar_ajuste(c07b, E12B_FAM$prod_07b)
  verificar_ajuste(c08,  E12B_FAM$prod_08)
  m    <- metricas[[VARIANTES[1]]]

  comparar <- function(campo, arnes, prod, tol = 0, relativa = FALSE, bloqueante = FALSE) {
    dif <- abs(as.numeric(arnes) - as.numeric(prod))
    if (relativa) dif <- dif / abs(as.numeric(prod))
    tibble(campo = campo, arnes = as.numeric(arnes), produccion = as.numeric(prod),
           ok = isTRUE(dif <= tol), bloqueante = bloqueante)
  }

  tabla_fid <- bind_rows(
    # Bloqueantes: los tres que fija el protocolo (4.1)
    comparar("lambda_1se",     m$lambda_1se,     campo_contrato(c07a, "lambda_1se"),
             tol = TOL_FID_LAMBDA_REL, relativa = TRUE, bloqueante = TRUE),
    comparar("n_vars_sel_1se", m$n_vars_sel_1se, campo_contrato(c07a, "n_vars_sel_1se"),
             bloqueante = TRUE),
    comparar("auc_test",       m$auc_test,       campo_contrato(c07a, E12B_FAM$campo_auc_07a),   # D-095: e07k lo llama auc_test_lasso
             tol = TOL_FID_AUC, bloqueante = TRUE),
    # Informativos
    comparar("n_train",           nrow(df_train),      campo_contrato(c07a, "n_train")),
    comparar("n_test",            nrow(df_test),       campo_contrato(c07a, "n_test")),
    comparar("n_vars_candidatas", m$n_vars_candidatas, campo_contrato(c07a, "n_vars_candidatas")),
    comparar("vars_sel_identicas",
             setequal(m$vars_seleccionadas, c07a$vars_seleccionadas), TRUE),
    comparar("umbral_youden_07b", m$umbral_youden, campo_contrato(c07b, "umbral_youden"),
             tol = TOL_FID_UMBRAL),
    comparar("umbral_calibracion_08", m$umbral_calibracion,
             campo_contrato(c08, "umbral_calibracion"), tol = TOL_FID_UMBRAL)
  )

  fidelidad <- list(
    tabla     = as.data.frame(tabla_fid),
    reproduce = all(tabla_fid$ok[tabla_fid$bloqueante])
  )

  # F-PLACEBO-TAU-REGLA (D-100, DD-12; desvío n.º 4): el τ vigente del placebo reproduce el
  # umbral_calibracion de e08b (con la regla del bloque, el del bloque). Solo con TAU_UNIVERSO
  # "ventana": con "observados" e08b calibra sobre más trimestres que la ventana y la fila de
  # arriba queda informativa, como hasta D-099. Los puntos comunes de las dos grillas pueden
  # diferir en punto flotante y un empate en p ≥ u resolverse distinto: decide el argmin de la
  # grilla de producción sobre las mismas probabilidades. Un τ del placebo fuera del rango de esa
  # grilla no es comparable y frena. La tabla y `reproduce` no cambian (el freno va aparte, al final).
  e12b_tgp    <- resultados[[VARIANTES[1]]]$tau_grilla_prod
  e12b_tau_08 <- campo_contrato(c08, "umbral_calibracion")
  fidelidad$tau_regla <- list(
    activo              = TAU_UNIVERSO == "ventana",
    universo_tau        = E12B_UNIVERSO_TAU,
    umbral_placebo      = m$umbral_calibracion,
    umbral_grilla_prod  = e12b_tgp$vigente$umbral,
    umbral_08           = e12b_tau_08,
    en_rango_grilla_prod = m$umbral_calibracion >= min(GRILLA_UMBRAL_CALIBRACION) &
                           m$umbral_calibracion <= max(GRILLA_UMBRAL_CALIBRACION),
    dif_placebo         = abs(m$umbral_calibracion - e12b_tau_08),
    dif_grilla_prod     = abs(e12b_tgp$vigente$umbral - e12b_tau_08),
    empate              = abs(m$umbral_calibracion - e12b_tgp$vigente$umbral) > TOL_FID_UMBRAL,
    tolerancia          = TOL_FID_UMBRAL
  )
  fidelidad$tau_regla$ok <- with(fidelidad$tau_regla, en_rango_grilla_prod && dif_grilla_prod <= tolerancia)
  cat(sprintf("   τ del placebo (%s) %.4f | en la grilla de producción %.4f | e08b %.4f | %s\n",
              E12B_UNIVERSO_TAU, m$umbral_calibracion, e12b_tgp$vigente$umbral, e12b_tau_08,
              if (!fidelidad$tau_regla$activo) "informativo (TAU_UNIVERSO no es 'ventana')"
              else if (fidelidad$tau_regla$ok) "reproduce" else "NO reproduce"))
  rm(e12b_tgp, e12b_tau_08)

  # D-105 (DP-13, desvío n.º 5 punto 4): fidelidad del posterior contra e07g, en un campo propio
  # (fidelidad$post), sin tocar la tabla de arriba. Bloquean el AUC de prueba (misma llamada a roc() que
  # e07g), los nombres de coef_post como conjunto, la convergencia en los dos y la probabilidad en prueba
  # fila por fila, emparejada por id_individuo_hist y periodo_id con claves_test de e07g. La diferencia
  # de coeficientes, emparejados por nombre, se informa sin frenar (e12b ordena las columnas distinto).
  if (E12B_POST) {
    if (FAMILIA == "GLM") {
    e12b_coef_07g <- campo_contrato(c07b, "coef_post")
    e12b_pred_07g <- campo_contrato(campo_contrato(c07b, "pred_test"), "raw")
    e12b_k07g     <- as.data.frame(campo_contrato(c07b, "claves_test"))
    e12b_conv_07g <- campo_contrato(c07b, "post_convergio")
    } else {
      # D-095: la probabilidad del arnés va recortada a [0, 1], así que se compara con pred_test$clip de e07b/e07l.
      # e07l no guarda coef_post ni claves_test: los coeficientes son los de su lm (tabla_ols) y las claves de prueba
      # las de e07b, que es la misma partición (particion_80_20 en los dos scripts; se verifica el n de prueba)
      e12b_pred_07g <- campo_contrato(campo_contrato(c07b, "pred_test"), "clip")
      if (FAMILIA == "LPM") {
        e12b_coef_07g <- campo_contrato(c07b, "coef_post")
        e12b_k07g     <- as.data.frame(campo_contrato(c07b, "claves_test"))
        e12b_conv_07g <- campo_contrato(c07b, "post_convergio")
      } else {
        e12b_tols     <- campo_contrato(c07b, "tabla_ols")
        e12b_coef_07g <- setNames(as.numeric(e12b_tols$estimate), as.character(e12b_tols$term))
        e12b_c07b_lpm <- leer_rds(PATH_07B_CONTRATO)
        hard_stop(identical(as.integer(campo_contrato(e12b_c07b_lpm, "n_test")), as.integer(campo_contrato(c07b, "n_test"))),
                  "e12b: e07b y e07l no tienen el mismo n de prueba (las claves de e07b no serían las de e07l)")
        e12b_k07g     <- as.data.frame(campo_contrato(e12b_c07b_lpm, "claves_test"))
        e12b_conv_07g <- campo_contrato(c07b, "converged")
        rm(e12b_tols, e12b_c07b_lpm)
      }
    }
    hard_stop(all(CLAVES %in% names(e12b_k07g)) && nrow(e12b_k07g) == length(e12b_pred_07g),
              "e12b: claves_test de e07g sin las claves o de otro largo que pred_test")
    e12b_k07g <- e12b_k07g[, CLAVES]
    e12b_k07g$p_07g <- unname(as.numeric(e12b_pred_07g))
    e12b_kar <- as.data.frame(df_test[, CLAVES])
    e12b_kar$p_arnes <- resultados[[VARIANTES[1]]]$pred_post_test
    hard_stop(anyDuplicated(e12b_k07g[, CLAVES]) == 0 && anyDuplicated(e12b_kar[, CLAVES]) == 0,
              "e12b: claves de prueba duplicadas (arnés o e07g)")
    e12b_kcmp <- inner_join(e12b_kar, e12b_k07g, by = CLAVES, relationship = "one-to-one")
    hard_stop(nrow(e12b_kcmp) == nrow(e12b_kar) && nrow(e12b_kcmp) == nrow(e12b_k07g),
              sprintf("e12b: las claves de prueba del arnés (%d) y las de e07g (%d) no coinciden (%d en común)",
                      nrow(e12b_kar), nrow(e12b_k07g), nrow(e12b_kcmp)))
    e12b_nm_comunes <- intersect(names(m$coef_post), names(e12b_coef_07g))
    e12b_tabla_post <- bind_rows(
      comparar("auc_post_test",        m$auc_post_test, campo_contrato(c07b, "auc_roc"),
               tol = TOL_FID_AUC, bloqueante = TRUE),
      comparar("coef_post_nombres",    setequal(names(m$coef_post), names(e12b_coef_07g)), TRUE,
               bloqueante = TRUE),
      comparar("post_convergio_arnes", m$post_convergio, TRUE, bloqueante = TRUE),
      comparar("post_convergio_07g",   e12b_conv_07g, TRUE, bloqueante = TRUE),   # D-095: con el GLM, post_convergio de e07g
      comparar("max_diff_prob_test",   max(abs(e12b_kcmp$p_arnes - e12b_kcmp$p_07g)), 0,
               tol = TOL_FID_PROB, bloqueante = TRUE)
    )
    fidelidad$post <- list(
      tabla        = as.data.frame(e12b_tabla_post),
      reproduce    = all(e12b_tabla_post$ok[e12b_tabla_post$bloqueante]),
      # Se informa sin veredicto, fuera de la tabla (DP-13): coeficientes emparejados por nombre, que coinciden
      # solo hasta el punto flotante; NA si no hay nombres en común
      max_diff_coef_post = if (length(e12b_nm_comunes))
                             max(abs(m$coef_post[e12b_nm_comunes] - e12b_coef_07g[e12b_nm_comunes]))
                           else NA_real_,
      n_test_emparejadas = nrow(e12b_kcmp),
      vars_aliasadas     = m$vars_aliasadas
    )
    cat(sprintf("   Posterior vs e07g: %s\n", if (fidelidad$post$reproduce) "reproduce" else "NO reproduce"))
    rm(e12b_coef_07g, e12b_pred_07g, e12b_k07g, e12b_kar, e12b_kcmp, e12b_nm_comunes, e12b_tabla_post)
  }
  rm(c07b, c08)
}


# 🪫 7. Bootstrap (solo target principal; réplica e07f §6) -----------------------
boot <- NULL
if (HACER_BOOT) {
  cat("\n── 7. Bootstrap ────────────────────────────────────────────────────\n")

  bi         <- resultados[[VARIANTES_PLACEBO[1]]]$boot_inputs
  X_train    <- bi$X_train
  X_test     <- bi$X_test
  pf         <- bi$pf
  lambda_1se <- bi$lambda_1se
  rm(bi)

  # Plan D-045, ítem 4: bootstrap por conglomerado de hogar (codusu), como declara
  # el paper (§5.4) y como replica e07f. Cada réplica remuestrea hogares con
  # reposición y toma todas sus filas; λ sigue fija en lambda.1se. Hasta el
  # 24/10/2026 se remuestreaban personas (sample(nrow(X_train))), lo que trata
  # como independientes a los miembros de un mismo hogar.
  idx_hogar_boot <- split(seq_len(nrow(X_train)), df_train$codusu)
  hard_stop(sum(lengths(idx_hogar_boot)) == nrow(X_train),
            "Bootstrap por hogar: codusu con NA o desalineado con X_train.")
  cat(sprintf("   Bootstrap por hogar: %s conglomerados (codusu) | %s filas\n",
              format(length(idx_hogar_boot), big.mark = ","),
              format(nrow(X_train), big.mark = ",")))

  # D-105 (DP-10, DP-11, DP-13): con el posterior, cada réplica estima además el posterior sin pesos
  # sobre el soporte de su LASSO (coeficiente distinto de cero en λ.1se fijo), con glm.fit y POST_MAXIT,
  # sobre las mismas filas idx_b y sin otro sorteo. Va en tryCatch: con .errorhandling = "remove" un error
  # suyo se llevaría la fila del penalizado; la réplica con error devuelve su fila marcada (post_error).
  e12b_boot_post <- E12B_POST
  e12b_cols_diag_post <- c("post_convergio", "post_iter", "post_n_coef_na", "post_beta_max", "post_error")
  if (SECUENCIAL) {
    registerDoSEQ()   # %dopar% corre secuencial; set.seed(i) por iteración → mismo resultado
  } else {
    cl_boot <- makeCluster(N_CORES)
    registerDoParallel(cl_boot)
    clusterExport(cl_boot,
                  c("X_train", "idx_hogar_boot", "y_train", "w_train", "pf", "lambda_1se",
                    "X_test", "y_test", "w_test", "FAMILY_GLM"),
                  envir = environment())
    # El cuerpo del foreach lee e12b_boot_post en los dos modos; POST_MAXIT solo con el posterior
    clusterExport(cl_boot, "e12b_boot_post", envir = environment())
    if (E12B_POST) clusterExport(cl_boot, "POST_MAXIT", envir = environment())
  }

  # D-095: con el GLM, el bucle de siempre; con el LPM o el SLS, el de la rama `else` (abajo)
  if (FAMILIA == "GLM") {
  boot_results <- foreach(
    i              = seq_len(N_BOOT_PLACEBO),
    .packages      = c("glmnet", "pROC"),
    .combine       = "rbind",
    .errorhandling = "remove"
  ) %dopar% {
    set.seed(i)
    idx_b <- unlist(idx_hogar_boot[sample(length(idx_hogar_boot), replace = TRUE)],
                    use.names = FALSE)
    fit_b <- glmnet(X_train[idx_b, ], y_train[idx_b], weights = w_train[idx_b],
                    alpha = 1, family = FAMILY_GLM,
                    penalty.factor = pf, lambda = lambda_1se)
    coef_b <- as.vector(coef(fit_b, s = lambda_1se))
    names(coef_b) <- rownames(coef(fit_b))
    pred_b <- as.vector(predict(fit_b, newx = X_test, s = lambda_1se, type = "response"))
    auc_b  <- tryCatch(
      as.numeric(auc(roc(y_test, pred_b, weights = w_test, quiet = TRUE))),
      error = function(e) NA_real_
    )
    e12b_fila_post <- NULL
    if (e12b_boot_post) {
      e12b_fila_post <- tryCatch({
        e12b_sop <- setdiff(names(coef_b)[coef_b != 0], "(Intercept)")
        e12b_fb  <- glm.fit(cbind("(Intercept)" = 1, X_train[idx_b, e12b_sop, drop = FALSE]), y_train[idx_b],
                            family = binomial(), control = glm.control(maxit = POST_MAXIT))
        e12b_cf  <- e12b_fb$coefficients
        e12b_nna <- sum(is.na(e12b_cf))
        e12b_cf[is.na(e12b_cf)] <- 0                     # DP-11: el NA de una réplica vale cero y se cuenta
        e12b_bb  <- setNames(numeric(length(coef_b)), names(coef_b))   # cero fuera del soporte
        e12b_bb[names(e12b_cf)] <- e12b_cf
        c(setNames(e12b_bb, paste0("post:", names(e12b_bb))),
          post_convergio = as.numeric(isTRUE(e12b_fb$converged)), post_iter = e12b_fb$iter,
          post_n_coef_na = e12b_nna,
          post_beta_max  = if (length(e12b_sop)) max(abs(e12b_cf[e12b_sop])) else NA_real_,
          post_error     = 0)
      }, error = function(e) {
        c(setNames(rep(NA_real_, length(coef_b)), paste0("post:", names(coef_b))),
          post_convergio = 0, post_iter = NA_real_, post_n_coef_na = NA_real_, post_beta_max = NA_real_,
          post_error = 1)
      })
    }
    c(coef_b, auc_boot = auc_b, e12b_fila_post)
  }
  } else {
  # D-095 (desvío n.º 3 con la regla del desvío n.º 5): el mismo bucle, con el posterior de la familia sobre el soporte
  # del LASSO de cada réplica (lpm_ajustar o sls_ajustar, lib/posterior_lineal.R) y las mismas filas idx_b. El AUC de
  # la réplica, con la predicción recortada como en e07a/e07k §6. post_convergio: el MCO siempre; el SLS si el
  # recorte converge en SLS_MAX_ITER ajustes (si no, e12c excluye la réplica de las bandas y la cuenta, DP-11).
  # post_iter: ajustes del SLS (NA en el LPM; max_iter + 1 si no convergió, como e07l). Columnas aliasadas: valen cero
  # y se cuentan en post_n_coef_na. El soporte va en el orden de la matriz: el orden de las columnas no cambia las
  # predicciones ni el recorte (lib/posterior_lineal.R), solo cuál columna colineal se declara aliasada.
  if (!SECUENCIAL) clusterExport(cl_boot, c("FAMILIA", "SLS_MAX_ITER", "lpm_ajustar", "sls_ajustar", ".matriz_posterior"),
                                 envir = environment())
  boot_results <- foreach(
    i              = seq_len(N_BOOT_PLACEBO),
    .packages      = c("glmnet", "pROC"),
    .combine       = "rbind",
    .errorhandling = "remove"
  ) %dopar% {
    set.seed(i)
    idx_b <- unlist(idx_hogar_boot[sample(length(idx_hogar_boot), replace = TRUE)],
                    use.names = FALSE)
    fit_b <- glmnet(X_train[idx_b, ], y_train[idx_b], weights = w_train[idx_b],
                    alpha = 1, family = FAMILY_GLM,
                    penalty.factor = pf, lambda = lambda_1se)
    coef_b <- as.vector(coef(fit_b, s = lambda_1se))
    names(coef_b) <- rownames(coef(fit_b))
    pred_b <- pmax(0, pmin(1, as.vector(predict(fit_b, newx = X_test, s = lambda_1se, type = "response"))))
    auc_b  <- tryCatch(
      as.numeric(auc(roc(y_test, pred_b, weights = w_test, quiet = TRUE))),
      error = function(e) NA_real_
    )
    e12b_fila_post <- tryCatch({
      e12b_sop <- setdiff(names(coef_b)[coef_b != 0], "(Intercept)")
      e12b_fl  <- if (FAMILIA == "LPM") lpm_ajustar(X_train[idx_b, e12b_sop, drop = FALSE], y_train[idx_b]) else
        sls_ajustar(X_train[idx_b, e12b_sop, drop = FALSE], y_train[idx_b], SLS_MAX_ITER)
      e12b_bb  <- setNames(numeric(length(coef_b)), names(coef_b))   # cero fuera del soporte
      e12b_bb[names(e12b_fl$coef)] <- e12b_fl$coef
      c(setNames(e12b_bb, paste0("post:", names(e12b_bb))),
        post_convergio = as.numeric(isTRUE(e12b_fl$converged)), post_iter = as.numeric(e12b_fl$n_iter),
        post_n_coef_na = e12b_fl$n_coef_na,
        post_beta_max  = if (length(e12b_sop)) max(abs(e12b_fl$coef[e12b_sop])) else NA_real_,
        post_error     = 0)
    }, error = function(e) {
      c(setNames(rep(NA_real_, length(coef_b)), paste0("post:", names(coef_b))),
        post_convergio = 0, post_iter = NA_real_, post_n_coef_na = NA_real_, post_beta_max = NA_real_,
        post_error = 1)
    })
    c(coef_b, auc_boot = auc_b, e12b_fila_post)
  }
  }
  if (!SECUENCIAL) stopCluster(cl_boot)

  # D-105 (DP-11): freno de completitud, sin id y en los dos modos (no cambia nada si están todas):
  # con .errorhandling = "remove" una réplica que falla desaparece y la fila i dejaría de ser la réplica i
  hard_stop(NROW(boot_results) == N_BOOT_PLACEBO,
            sprintf("e12b: el bootstrap del placebo completó %d de %d réplicas", NROW(boot_results), N_BOOT_PLACEBO))

  # D-105 (DP-10, DP-11): con el posterior, sus columnas se separan antes de armar coef_boot del LASSO
  if (E12B_POST) {
    e12b_es_coef_post <- startsWith(colnames(boot_results), "post:")
    hard_stop(all(e12b_cols_diag_post %in% colnames(boot_results)),
              "e12b: el bootstrap no devolvió las columnas del posterior")
    e12b_coef_boot_post <- boot_results[, e12b_es_coef_post, drop = FALSE]
    colnames(e12b_coef_boot_post) <- sub("^post:", "", colnames(e12b_coef_boot_post))
    e12b_diag_post <- boot_results[, e12b_cols_diag_post, drop = FALSE]
    boot_results   <- boot_results[, !(e12b_es_coef_post | colnames(boot_results) %in% e12b_cols_diag_post),
                                   drop = FALSE]
    rm(e12b_es_coef_post)
  }

  auc_boot_vec <- boot_results[, "auc_boot"]
  coef_boot    <- boot_results[, colnames(boot_results) != "auc_boot", drop = FALSE]
  e12b_boot_rds <- list(target = TARGET_RUN, variante = VARIANTES_PLACEBO[1],
                        lambda_1se = lambda_1se, coef_boot = coef_boot)
  # D-105 (DP-3, DP-10, DP-11): con el posterior el archivo suma sus coeficientes por réplica (cero fuera
  # del soporte y en los NA, NA en toda la fila si la réplica dio error) y su diagnóstico; e12c filtra
  # por post_convergio antes de armar las bandas. Con el penalizado el archivo queda como estaba.
  if (E12B_POST) {
    hard_stop(identical(colnames(e12b_coef_boot_post), colnames(coef_boot)),
              "e12b: las columnas del posterior de las réplicas no son las del LASSO de las réplicas")
    e12b_boot_rds <- c(e12b_boot_rds, list(
      coef_boot_post = e12b_coef_boot_post,
      post_convergio = e12b_diag_post[, "post_convergio"] == 1,
      post_iter      = e12b_diag_post[, "post_iter"],
      post_n_coef_na = e12b_diag_post[, "post_n_coef_na"],
      post_beta_max  = e12b_diag_post[, "post_beta_max"],
      post_error     = e12b_diag_post[, "post_error"] == 1,
      post_maxit     = POST_MAXIT,
      ajuste_proyeccion = AJUSTE_PROYECCION))
  }
  saveRDS(e12b_boot_rds, PATH_E12B_COEF_BOOT(TARGET_RUN, E12B_FAM$sufijo))

  boot <- list(
    n_boot        = N_BOOT_PLACEBO,
    n_completadas = nrow(boot_results),
    auc_boot      = c(media = mean(auc_boot_vec, na.rm = TRUE),
                      quantile(auc_boot_vec, c(0.025, 0.975), na.rm = TRUE)),
    seleccion_pct = colMeans(coef_boot[, colnames(coef_boot) != "(Intercept)",
                                       drop = FALSE] != 0) * 100
  )
  cat(sprintf("   Iteraciones completadas: %d / %d\n", boot$n_completadas, N_BOOT_PLACEBO))
  # D-105 (DP-11; campo nuevo, solo con el posterior): conteos del posterior de las réplicas. El aviso y
  # el freno por encima de POST_BOOT_MAX_NO_CONV van en e12c, que es donde se excluyen (como e09d)
  if (E12B_POST) {
    boot$post <- list(
      n_convergio          = sum(e12b_diag_post[, "post_convergio"] == 1),
      n_no_convergio       = sum(e12b_diag_post[, "post_convergio"] != 1),
      n_error              = sum(e12b_diag_post[, "post_error"] == 1),
      n_replicas_coef_na   = sum(e12b_diag_post[, "post_n_coef_na"] > 0, na.rm = TRUE),
      n_coef_na_total      = sum(e12b_diag_post[, "post_n_coef_na"], na.rm = TRUE),
      beta_max             = max(e12b_diag_post[, "post_beta_max"], na.rm = TRUE),
      maxit                = POST_MAXIT)
    cat(sprintf("   Posterior de las réplicas: convergieron %d / %d | con error %d | réplicas con coeficientes NA %d\n",
                boot$post$n_convergio, N_BOOT_PLACEBO, boot$post$n_error, boot$post$n_replicas_coef_na))
    rm(e12b_coef_boot_post, e12b_diag_post)
  }
  rm(e12b_boot_rds)
  rm(X_train, X_test, pf, boot_results, coef_boot, auc_boot_vec)
}


# 🪫 8. Contrato -----------------------------------------------------------------
cat("\n── 8. Contrato ─────────────────────────────────────────────────────\n")

# Versión del protocolo bajo la que se corrió (último commit que lo tocó)
protocolo_commit <- tryCatch(
  system2("git", c("log", "-n", "1", "--format=%h", "--", shQuote(PATH_PLACEBO_PROTOCOLO)),
          stdout = TRUE, stderr = FALSE)[1],
  error = function(e) NA_character_
)

contrato_e12b <- list(
  script             = "e12b_placebo_lasso.R",
  fecha              = Sys.time(),
  protocolo_commit   = protocolo_commit,
  sufijo_modelo      = E12B_FAM$sufijo,   # D-095: con el GLM, SUFIJO_MODELO_GLM
  target             = TARGET_RUN,
  rol                = if (ES_FIDELIDAD) MODO_FIDELIDAD_PLACEBO else TARGETS_PLACEBO[[TARGET_RUN]]$rol,
  modo_fidelidad     = ES_FIDELIDAD,
  seed               = SEED_GLOBAL,
  n_folds            = N_FOLDS,
  family             = FAMILY_GLM,
  type_measure       = TYPE_MEASURE,
  cv_paralelo        = !SECUENCIAL,
  # X*(Y*)
  x_vars_efectivo    = x_vars,
  n_x_vars           = length(x_vars),
  x_nominal_ausentes = x_nominal_ausentes,
  c3                 = spec_c3,
  # Universo
  n_ocupados_overlap = n_ocupados_overlap,
  n_universo         = nrow(univ),
  n_train            = nrow(df_train),
  n_test             = nrow(df_test),
  n_clusters_train   = n_clusters,
  n_con_theta        = sum(univ$con_theta),
  prev_universo_w    = prev_universo_w,
  prev_train         = mean(y_train),
  # Modelos
  variantes          = metricas,
  delta_auc_theta    = delta_auc_theta,   # con θ − sin θ (AUC test)
  grilla_umbral      = list(prod    = range(GRILLA_UMBRAL_CALIBRACION),
                            placebo = range(GRILLA_UMBRAL_PLACEBO),
                            desvio  = "PROTOCOLO.md sección 10, desvío n.º 1"),
  fidelidad          = fidelidad,
  boot               = boot,
  # D-100 (DD-10, desvío n.º 4; campos nuevos): universo de cada τ y tamaño del bloque que calibra
  regla_nivel        = REGLA_NIVEL,
  universo_tau       = e12b_universo_tau,
  n_bloque_con_theta = sum(univ$con_theta & univ$e12b_bloque_predicho),
  # D-105 (DP-3, DP-4, DP-13; campos nuevos, en los dos modos): el ajuste que proyecta y las claves de
  # la muestra de prueba (en fidelidad el modelo no se guarda: el emparejamiento con e07g va por acá)
  ajuste_proyeccion  = AJUSTE_PROYECCION,
  claves_test        = as.data.frame(df_test[, CLAVES])
)
if (FAMILIA != "GLM") contrato_e12b$familia <- FAMILIA   # D-095 (campo nuevo, solo LPM y SLS)
saveRDS(contrato_e12b, PATH_E12B_CONTRATO(TARGET_RUN, E12B_FAM$sufijo))


# 📑 Checklist -----------------------------------------------------------------
cat("\n═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  📋 RESUMEN SCRIPT e12b — %s (protocolo %s)\n", TARGET_RUN, protocolo_commit))
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  Universo: %s | train %s / test %s | prevalencia %.1f%% | X: %d vars\n",
            fmt_n(nrow(univ)), fmt_n(nrow(df_train)), fmt_n(nrow(df_test)),
            prev_universo_w * 100, length(x_vars)))
for (v in VARIANTES) {
  m <- metricas[[v]]
  cat(sprintf("  · %-9s λ.1se %.6f | sel %d/%d | AUC %.4f | Brier %.4f\n",
              v, m$lambda_1se, m$n_vars_sel_1se, m$n_vars_candidatas,
              m$auc_test, m$brier_test_w))
  cat(sprintf("              Youden %.4f | calibración %.4f (%s)%s%s | post-LASSO convergió: %s\n",
              m$umbral_youden, m$umbral_calibracion, E12B_UNIVERSO_TAU,
              if (m$umbral_cal_fuera_grilla_prod) " (fuera de grilla prod.)" else "",
              if (m$umbral_cal_en_borde) " (en el borde de la grilla del placebo)" else "",
              if (m$post_convergio) "sí" else "NO"))
  cat(sprintf("              calibración sobre todos los ocupados (lectura total, desvío n.º 4) %.4f%s\n",
              m$umbral_calibracion_ocupados,
              if (m$umbral_cal_ocup_en_borde) " (en el borde de la grilla del placebo)" else ""))
  if (E12B_POST) {
    cat(sprintf("              (D-105) τ del posterior arriba | LASSO, robustez: %.4f y %.4f (ocupados) | AUC posterior %.4f\n",
                m$umbral_calibracion_penalizado, m$umbral_calibracion_ocupados_penalizado, m$auc_post_test))
  }
}
if (!is.na(delta_auc_theta)) {
  cat(sprintf("  ΔAUC test (con θ − sin θ): %+.4f\n", delta_auc_theta))
}
if (!is.null(boot)) {
  cat(sprintf("  Bootstrap: %d/%d | AUC %.4f [%.4f – %.4f]\n",
              boot$n_completadas, boot$n_boot,
              boot$auc_boot[1], boot$auc_boot[2], boot$auc_boot[3]))
}
if (ES_FIDELIDAD) {
  cat("\n  Fidelidad (arnés vs producción):\n")
  for (i in seq_len(nrow(fidelidad$tabla))) {
    r <- fidelidad$tabla[i, ]
    cat(sprintf("  [%s] %-22s %14.6f | %14.6f %s\n",
                if (r$ok) "✅" else "❌", r$campo, r$arnes, r$produccion,
                if (r$bloqueante) "(bloqueante)" else ""))
  }
  cat(sprintf("  [%s] F-PLACEBO-TAU-REGLA: τ %.4f (grilla de producción %.4f) | e08b %.4f%s\n",
              if (fidelidad$tau_regla$ok) "✅" else "❌", fidelidad$tau_regla$umbral_placebo,
              fidelidad$tau_regla$umbral_grilla_prod, fidelidad$tau_regla$umbral_08,
              if (fidelidad$tau_regla$activo) " (freno)" else " (informativo: TAU_UNIVERSO no es 'ventana')"))
  if (E12B_POST) {
    cat("\n  Fidelidad del posterior (arnés vs e07g, D-105):\n")
    for (i in seq_len(nrow(fidelidad$post$tabla))) {
      r <- fidelidad$post$tabla[i, ]
      cat(sprintf("  [%s] %-22s %14.8f | %14.8f %s\n",
                  if (r$ok) "✅" else "❌", r$campo, r$arnes, r$produccion,
                  if (r$bloqueante) "(bloqueante)" else "(informativo)"))
    }
    cat(sprintf("  [i] %-22s %14.3e (informativo, sin veredicto)\n",
                "max_diff_coef_post", fidelidad$post$max_diff_coef_post))
  }
}

cat("\n  📑 CHECKLIST DE SALIDAS:\n")
cat(sprintf("  [%s] Contrato: %s\n",
            if (file.exists(PATH_E12B_CONTRATO(TARGET_RUN, E12B_FAM$sufijo))) "✅" else "❌",
            basename(PATH_E12B_CONTRATO(TARGET_RUN, E12B_FAM$sufijo))))
if (!ES_FIDELIDAD) {
  for (v in VARIANTES) {
    cat(sprintf("  [%s] Modelo:   %s\n",
                if (file.exists(PATH_E12B_MODELO(TARGET_RUN, v, E12B_FAM$sufijo))) "✅" else "❌",
                basename(PATH_E12B_MODELO(TARGET_RUN, v, E12B_FAM$sufijo))))
  }
}
if (HACER_BOOT) {
  cat(sprintf("  [%s] Boot:     %s\n",
              if (file.exists(PATH_E12B_COEF_BOOT(TARGET_RUN, E12B_FAM$sufijo))) "✅" else "❌",
              basename(PATH_E12B_COEF_BOOT(TARGET_RUN, E12B_FAM$sufijo))))
}
cat("═══════════════════════════════════════════════════════════════════\n")

reproduce <- if (ES_FIDELIDAD) fidelidad$reproduce else TRUE
n_bloq_fallidos <- if (ES_FIDELIDAD) sum(!fidelidad$tabla$ok[fidelidad$tabla$bloqueante]) else 0L
e12b_tau_regla  <- if (ES_FIDELIDAD) fidelidad$tau_regla else NULL           # D-100: F-PLACEBO-TAU-REGLA
e12b_n_cal_fid  <- if (ES_FIDELIDAD) metricas[[VARIANTES[1]]]$n_cal else NA_integer_
e12b_fid_post   <- if (ES_FIDELIDAD && E12B_POST) fidelidad$post else NULL   # D-105: F-PLACEBO-FIDELIDAD-POST

rm(univ, df_train, df_test, resultados, metricas, contrato_e12b)
invisible(gc(verbose = FALSE))

cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")

# El contrato ya quedó guardado con reproduce = FALSE: el freno deja registro.
hard_stop(reproduce,
          "TEST DE FIDELIDAD NO REPRODUCE el contrato de e07f. No correr ningún placebo (protocolo 4.1).",
          id = "F-PLACEBO-FIDELIDAD-LASSO", valor = n_bloq_fallidos, umbral = 0,
          metrica = paste0("campos bloqueantes del test de fidelidad (lambda.1se, n variables, AUC) que no reproducen ",
                           E12B_FAM$prod_07a, E12B_FAM$sfx),
          universo = "ocupados de la ventana con formalidad observada")

# F-PLACEBO-TAU-REGLA (D-100, DD-12): después de guardar el contrato, que deja fidelidad$tau_regla
if (ES_FIDELIDAD && e12b_tau_regla$activo) {
  hard_stop(e12b_tau_regla$ok,
            if (!e12b_tau_regla$en_rango_grilla_prod)
              sprintf("τ del placebo %.4f fuera del rango de GRILLA_UMBRAL_CALIBRACION: no comparable con e08b (%.4f)",
                      e12b_tau_regla$umbral_placebo, e12b_tau_regla$umbral_08)
            else sprintf("τ del placebo (%s) %.4f, en la grilla de producción %.4f, no reproduce el de e08b %.4f",
                         e12b_tau_regla$universo_tau, e12b_tau_regla$umbral_placebo,
                         e12b_tau_regla$umbral_grilla_prod, e12b_tau_regla$umbral_08),
            id = "F-PLACEBO-TAU-REGLA", valor = e12b_tau_regla$dif_grilla_prod, umbral = TOL_FID_UMBRAL,
            metrica = paste0("|τ de calibración del placebo (argmin en la grilla de producción) - umbral_calibracion de ",
                             E12B_FAM$prod_08, "|", E12B_FAM$sfx),
            universo = "ocupados con θ de la ventana, población del τ vigente", n = e12b_n_cal_fid)
}

# F-PLACEBO-FIDELIDAD-POST (D-105, DP-13): solo con el posterior y en la corrida de fidelidad, después de
# guardar el contrato, que deja fidelidad$post; sin ella aprobada la compuerta de §1 no deja correr targets
if (ES_FIDELIDAD && E12B_POST) {
  hard_stop(e12b_fid_post$reproduce,
            "TEST DE FIDELIDAD DEL POSTERIOR NO REPRODUCE e07g (AUC de prueba, nombres de coef_post, convergencia o probabilidad en prueba). No correr ningún placebo.",
            id = "F-PLACEBO-FIDELIDAD-POST",
            valor = sum(!e12b_fid_post$tabla$ok[e12b_fid_post$tabla$bloqueante]), umbral = 0,
            metrica = paste0("campos bloqueantes de la fidelidad del posterior (AUC, nombres de coef_post, convergencia, probabilidad fila por fila) que no reproducen ",
                             E12B_FAM$prod_07b, E12B_FAM$sfx),
            universo = paste0("muestra de prueba de la ventana (claves de ", E12B_FAM$prod_07b, ")"), n = e12b_fid_post$n_test_emparejadas)
}

cat(sprintf("\n✅ e12b completado (%s)\n", TARGET_RUN))
invisible(reproduce)
}


# 🪫 9. Corrida: fidelidad y después los targets ----------------------------------
# D-095: bucle interno por familia (FAMILIAS_PLACEBO, config §12; en la canónica solo el GLM). Cada familia
# corre su fidelidad primero (la compuerta de sus targets).
# D-111: con options(e12b.solo_funciones = TRUE), source() define las funciones y no corre nada (lo usa e13n).
if (!isTRUE(getOption("e12b.solo_funciones"))) {
for (e12b_fam in FAMILIAS_PLACEBO) {
for (tg in TARGETS_CORRIDA_PLACEBO) {
  cat(sprintf("\n%s\n  ▶ e12b | target %d/%d: %s%s\n%s\n", strrep("═", 67),
              match(tg, TARGETS_CORRIDA_PLACEBO), length(TARGETS_CORRIDA_PLACEBO), tg,
              if (e12b_fam == "GLM") "" else paste0(" | familia ", e12b_fam), strrep("═", 67)))
  correr_target_e12b(tg, e12b_fam)
  invisible(gc(verbose = FALSE))
}
}

cat("Tiempo total e12b:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
cat("\n✅ Script e12b completado exitosamente\n")
}
