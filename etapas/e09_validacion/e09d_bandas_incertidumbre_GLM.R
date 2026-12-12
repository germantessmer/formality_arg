# 🌟 e09d_bandas_incertidumbre_GLM.R 🌟 ####
# OBJETIVO: Generar bandas de incertidumbre (IC 95%) para la serie hibrida GLM
#   Usa la matriz completa de coeficientes bootstrap (coef_boot) guardada por
#   e07f_lasso_GLM.R. Para cada draw, re-predice el bloque predicho, reconstruye
#   la variable hibrida y agrega tasas trimestrales ponderadas.
#   D-092 (13/11/2026): la serie es la híbrida CANÓNICA (proxy legado de los asalariados +
#   clase calibrada para el resto, ocupados), la misma de e08k y del cap. 11.
#   D-100 (regla del nivel de D-093, 27/11/2026): la híbrida y su origen se leen del panel 08
#   (COL_HIBRIDA, COL_ORIGEN_HIBRIDA, escritas por e08b con lib/regla_hibrida.R), ya no se
#   rearman acá. Con la regla del bloque (REGLA_NIVEL "A") la clase del modelo usa el τ
#   calibrado sobre el bloque no asalariado y, desde PRIMER_TRIMESTRE_REDISENO, la serie es la
#   clasificación observada con la regla dual (fija entre réplicas); se re-predice solo el
#   origen "modelo". Con la regla de todos los ocupados ("B") la serie es la de D-092.
#   D-105 (DP-11, DP-12): con AJUSTE_PROYECCION "posterior" las réplicas son las del posterior de cada
#   réplica del bootstrap (e07f_coef_boot_post, DP-10), predichas con predecir_posterior() sobre una
#   matriz armada por el camino de e08b §5a a §5g (recodificación de lugar_nacimiento y LABELS_NO_APLICA);
#   se excluyen las que no convergen (aviso, y freno por encima de POST_BOOT_MAX_NO_CONV) y el punto se
#   verifica contra el panel 08 con coef_post de e07g. Con "penalizado" el camino es el de siempre, que
#   arma la matriz sin esas dos conversiones (defecto declarado en D-105).
# INPUTS:  rdos/modelos/e07f_coef_boot_{SUFIJO_MODELO_GLM}.rds (matriz bootstrap real)
#          rdos/modelos/e07f_coef_boot_post_{SUFIJO_MODELO_GLM}.rds (D-105, solo con el posterior)
#          rdos/contratos/e07f_contrato_lasso_ y e07g_contrato_postlasso_{SUFIJO_MODELO_GLM}.rds (solo con el posterior)
#          rdos/modelos/e07f_modelo_lasso_{SUFIJO_MODELO_GLM}.rds (cv_fit para lambda/intercept)
#          rdos/modelos/e07f_recipe_lasso_{SUFIJO_MODELO_GLM}.rds (recipe preprocesamiento)
#          rdos/datos/08_panel_formalidad_{SUFIJO_MODELO_GLM}.rds (panel con backcasting,
#            híbrida y origen de la híbrida; D-100: ya no se une 02_panel_con_taxonomia.rds)
#          rdos/contratos/e08b_contrato_backcasting_{SUFIJO_MODELO_GLM}.rds (umbral_calibracion)
# OUTPUTS: rdos/reportes/e09d_bandas_incertidumbre_GLM.csv
#          rdos/reportes/e09d_bandas_incertidumbre_GLM.html (reporte diagnostico)
#          rdos/contratos/e09d_contrato_ci_bootstrap.rds
# TIEMPO ESTIMADO: ~3-5 minutos (500 draws parametricos, sin re-LASSO)

# ⌛ Inicio contador de tiempo -------------------------------------------------

t_inicio <- proc.time()

# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(glmnet)
  library(recipes)
  library(Matrix)
})

# 🔧 Cargar configuración y funciones ------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "posterior.R"), encoding = "UTF-8")   # D-105: predecir_posterior(), verificar_ajuste()
source(here::here("lib", "regla_hibrida.R"), encoding = "UTF-8")   # D-113: bloque_predicho() para recalibrar τ (descomposición iv)

# Funciones defensivas (no exportadas por funciones_comunes.R)
safe_load <- function(path) {
  if (!file.exists(path)) stop("Archivo no encontrado: ", path)
  readRDS(path)
}
safe_get <- function(obj, ...) {
  keys <- c(...)
  result <- obj
  for (k in keys) {
    if (is.null(result) || !k %in% names(result)) return(NA_real_)
    result <- result[[k]]
  }
  result
}

# Directorio de figuras para este script
DIR_FIGURAS_10C <- file.path(DIR_FIGURAS, "e09d_bandas_incertidumbre")
dir.create(DIR_FIGURAS_10C, recursive = TRUE, showWarnings = FALSE)

cat("=" , rep("=", 69), "\n", sep = "")
cat("  Bandas de incertidumbre — Serie hibrida GLM (parametrico)\n")
cat("=" , rep("=", 69), "\n", sep = "")

set.seed(SEED_GLOBAL)

# 🪫 1. Cargar insumos -------------------------------------------------------

path_coef_boot <- file.path(DIR_MODELOS, paste0("e07f_coef_boot_", SUFIJO_MODELO_GLM, ".rds"))
coef_boot    <- safe_load(path_coef_boot)
cv_fit       <- safe_load(PATH_07_MODELO_GLM)
recipe_lasso <- safe_load(PATH_07_RECIPE_GLM)

# Panel con backcasting
path_panel_glm <- file.path(DIR_DATOS, paste0("08_panel_formalidad_", SUFIJO_MODELO_GLM, ".rds"))
panel <- safe_load(path_panel_glm)

N_DRAWS <- nrow(coef_boot)

cat("Panel cargado:", nrow(panel), "obs\n")
cat("Bootstrap matrix:", N_DRAWS, "draws x", ncol(coef_boot), "coefs\n")

# D-105 (DP-4, DP-10 a DP-12): con el posterior, el bootstrap del posterior de e07f y coef_post de e07g,
# de contratos hechos con el mismo ajuste. Frena si falta el archivo de DP-10, sin respaldo.
if (AJUSTE_PROYECCION == "posterior") {
  hard_stop(file.exists(PATH_07_CONTRATO_GLM), paste("e09d: falta el contrato de e07f:", PATH_07_CONTRATO_GLM))
  e09d_c07f <- readRDS(PATH_07_CONTRATO_GLM)
  verificar_ajuste(e09d_c07f, "e07f")
  path_coef_boot_post <- PATH_07F_COEF_BOOT_POST   # config §12 (D-106)
  hard_stop(file.exists(path_coef_boot_post),
            paste("e09d: falta el bootstrap del posterior de e07f (D-105, DP-10 y DP-12):", path_coef_boot_post))
  hard_stop(identical(e09d_c07f$boot_post, basename(path_coef_boot_post)),
            "e09d: el contrato de e07f no registra el bootstrap del posterior que se va a leer (D-105, DP-10)")
  e09d_boot_post <- readRDS(path_coef_boot_post)
  hard_stop(identical(e09d_boot_post$sufijo_modelo, SUFIJO_MODELO_GLM) &&
              is.matrix(e09d_boot_post$coef) && is.data.frame(e09d_boot_post$replicas) &&
              all(c("replica", "converged", "error", "n_coef_na") %in% names(e09d_boot_post$replicas)) &&
              nrow(e09d_boot_post$coef) == nrow(e09d_boot_post$replicas) &&
              nrow(e09d_boot_post$coef) == N_DRAWS &&
              identical(as.integer(e09d_boot_post$replicas$replica), seq_len(N_DRAWS)) &&
              identical(colnames(e09d_boot_post$coef), colnames(coef_boot)),
            "e09d: el bootstrap del posterior de e07f no tiene la estructura esperada o no corresponde a coef_boot")
  hard_stop(file.exists(PATH_07B_CONTRATO_GLM), paste("e09d: falta el contrato de e07g:", PATH_07B_CONTRATO_GLM))
  e09d_c07g <- readRDS(PATH_07B_CONTRATO_GLM)
  verificar_ajuste(e09d_c07g, "e07g")
  hard_stop(!is.null(e09d_c07g$coef_post) && isTRUE(e09d_c07g$post_convergio),
            "e09d: el contrato de e07g no trae coef_post de un posterior que convergió (D-105, DP-5)")
  cat("Bootstrap del posterior:", nrow(e09d_boot_post$coef), "réplicas x", ncol(e09d_boot_post$coef), "coefs\n")
}

# 🪫 2. Coeficientes punto del modelo final ----------------------------------

coef_punto <- as.vector(coef(cv_fit, s = "lambda.1se"))
nombres_coef <- rownames(coef(cv_fit, s = "lambda.1se"))

cat("Coeficientes del modelo:", length(coef_punto), "(incl. intercept)\n")

# Verificar que coef_boot tiene las mismas columnas que el modelo
cat("Columnas coef_boot:", ncol(coef_boot), "| Modelo (sin intercept):", length(coef_punto) - 1, "\n")

# 🪫 3. Preparar matriz de prediccion ----------------------------------------

# D-092 (13/11/2026): las bandas rodean la serie híbrida CANÓNICA, la que publican la tesis
# (caps. 1, 8 y 11) y el paper. Regla de composición y universo, los mismos de e08k §3 y de
# e11a/e11c (si esa regla cambia, cambia acá también):
#   - el proxy legado (condicion_formalidad: los asalariados, en todo el panel) manda donde
#     existe, y queda fijo entre réplicas;
#   - en su ausencia entra la clase calibrada del modelo, que es lo que cada réplica vuelve a
#     predecir, también en la ventana rediseñada;
#   - universo: ocupados con alguna probabilidad estimada.
# Hasta D-092 la serie era otra (oficial de doble vía en el rediseño y predicción para todos
# los ocupados, asalariados incluidos, en el histórico), y el rótulo decía «serie híbrida».
# D-100 (DD-2, DD-7): la regla vive en un solo lugar (lib/regla_hibrida.R) y e08b la escribe en el
# panel para todas las filas; acá se lee. Con la regla B el valor es el de la reconstrucción de
# hasta D-099 (V4 lo prueba fila por fila). Con la regla A se suma, desde el rediseño, el origen
# "observado_dual" (clasificación oficial con la regla dual), que queda fijo como la medida vieja.
# La taxonomía del panel 02 ya no se une: se usaba solo para la híbrida y el bloque predicho.
cols_d092 <- c("periodo_id", "condicion_actividad", "pondera",
               COL_HIBRIDA, COL_ORIGEN_HIBRIDA, COL_PROB, COL_PROB_EDAD)
hard_stop(all(cols_d092 %in% names(panel)),
          paste0("e09d: faltan columnas en el panel de e08b: ",
                 paste(setdiff(cols_d092, names(panel)), collapse = ", ")))
hard_stop(!"condicion_formalidad" %in% names(panel),
          "e09d: el panel de e08b ya trae condicion_formalidad; revisar el join con la taxonomía (misma premisa que e11a)")

cat("Columna híbrida:", COL_HIBRIDA, "| origen:", COL_ORIGEN_HIBRIDA, "| regla:", REGLA_NIVEL, "\n")

panel <- panel %>%
  mutate(
    hibrida     = as.character(.data[[COL_HIBRIDA]]),
    # Bloque predicho: la clase del modelo (origen "modelo"), lo único que cada réplica re-predice
    es_predicho = .data[[COL_ORIGEN_HIBRIDA]] %in% "modelo"
  )

# Universo de la serie publicada: ocupados con alguna probabilidad estimada y híbrida definida
panel_elegible <- panel %>%
  filter(condicion_actividad == "Ocupado",
         !is.na(.data[[COL_PROB]]) | !is.na(.data[[COL_PROB_EDAD]]),
         hibrida %in% c("Formal", "Informal"),
         !is.na(pondera))

cat("Universo elegible (ocupados con híbrida canónica):", nrow(panel_elegible), "obs\n")

# Distinguir observados (proxy legado, fijos) vs predichos (se re-predicen en cada réplica)
es_observado <- !panel_elegible$es_predicho
n_bloque_fijo     <- sum(es_observado)
n_bloque_predicho <- sum(!es_observado)

cat("  Fijo (medida vieja", if (SERIE_OBSERVADA_REDISENO) "y observado dual" else NULL, "):", n_bloque_fijo,
    "| Predicho (re-predicho por réplica):", n_bloque_predicho, "\n")
hard_stop(n_bloque_fijo > 0 && n_bloque_predicho > 0,
          "e09d: la híbrida canónica necesita los dos bloques (fijo y predicho) y uno quedó vacío")
# D-100 (DD-8): el modelo entra en la serie en TRIMESTRES_SERIE_MODELO (con la regla B, todos; con la
# A, los anteriores al rediseño). Desde el rediseño, con A, el bloque predicho es mínimo (ocupados que
# no son "Observado") y no se exige.
e09d_trims_modelo <- unique(panel_elegible$periodo_id)
e09d_trims_modelo <- e09d_trims_modelo[e09d_trims_modelo %in% TRIMESTRES_SERIE_MODELO]
hard_stop(all(e09d_trims_modelo %in% unique(panel_elegible$periodo_id[!es_observado])),
          "e09d: hay trimestres de TRIMESTRES_SERIE_MODELO sin bloque predicho; la serie predice a los no asalariados en todos")
cat("  Por origen de la híbrida:",
    paste(names(table(panel_elegible[[COL_ORIGEN_HIBRIDA]])), table(panel_elegible[[COL_ORIGEN_HIBRIDA]]),
          sep = " = ", collapse = " | "), "\n")

# D-113 (T3-02 del paper, 4/12/2026): el conteo por origen abierto por tramo (los trimestres anteriores
# al rediseño y desde PRIMER_TRIMESTRE_REDISENO) y por categoría ocupacional, sin ponderar y ponderado,
# sobre el universo de la serie. Dice qué categorías llegan al modelo. Informativo: no entra en las bandas.
hard_stop("categoria_ocupacional" %in% names(panel_elegible),
          "e09d: el panel de e08b no trae categoria_ocupacional (T3-02)")
e09d_origen_cat <- panel_elegible %>%
  mutate(origen    = as.character(.data[[COL_ORIGEN_HIBRIDA]]),
         tramo     = if_else(periodo_id < PRIMER_TRIMESTRE_REDISENO, "antes_rediseno", "desde_rediseno"),
         categoria = coalesce(as.character(categoria_ocupacional), "sin_dato")) %>%
  group_by(origen, tramo, categoria) %>%
  summarise(n = n(), n_ponderado = sum(pondera), .groups = "drop") %>%
  as.data.frame()
hard_stop(sum(e09d_origen_cat$n) == nrow(panel_elegible),
          "e09d: el cruce origen × tramo × categoría no suma el universo de la serie")
cat("  Origen «modelo» por tramo y categoría (n):\n")
print(e09d_origen_cat[e09d_origen_cat$origen == "modelo", c("tramo", "categoria", "n")], row.names = FALSE)

# Preparar features para prediccion (solo los backcasting necesitan re-prediccion)
# Renombrar theta columns para compatibilidad con recipe (07a usa theta_A_mA/theta_B_mA)
if ("theta_A" %in% names(panel_elegible) && !"theta_A_mA" %in% names(panel_elegible)) {
  panel_elegible <- panel_elegible %>%
    rename(theta_A_mA = theta_A, theta_B_mA = theta_B)
  cat("  Renombrado theta_A -> theta_A_mA, theta_B -> theta_B_mA\n")
}

panel_pred <- panel_elegible %>% filter(es_predicho)

hard_stop(nrow(panel_pred) == n_bloque_predicho, "e09d: el bloque predicho no coincide con su conteo")

# Aplicar recipe al bloque predicho
vars_recipe <- recipe_lasso$var_info$variable[recipe_lasso$var_info$role == "predictor"]
vars_disponibles <- intersect(vars_recipe, names(panel_pred))

X_pred <- tryCatch({
  bake(recipe_lasso, new_data = panel_pred %>% select(any_of(c(vars_recipe)))) %>%
    as.matrix()
}, error = function(e) {
  cat("Error en bake:", e$message, "\n")
  cat("Intentando con variables disponibles...\n")
  bake(recipe_lasso, new_data = panel_pred) %>%
    select(-any_of(c("formalidad_bin"))) %>%
    as.matrix()
})

cat("Matriz de prediccion:", nrow(X_pred), "x", ncol(X_pred), "\n")
hard_stop(nrow(X_pred) == n_bloque_predicho && !anyNA(X_pred),
          "e09d: la matriz de predicción del bloque predicho tiene faltantes o no tiene sus filas")

# 🪫 4. Cargar umbral de calibracion -----------------------------------------

c08 <- safe_load(file.path(DIR_CONTRATOS,
                           paste0("e08b_contrato_backcasting_", SUFIJO_MODELO_GLM, ".rds")))
verificar_ajuste(c08, "e08b")   # D-105 (DP-4): el panel 08 y su τ, hechos con el mismo ajuste que este script

# D-065: el umbral de calibración se lee del contrato de e08b, que es donde se calcula;
# si falta, la etapa frena (D-046). Hasta D-065 caía al Youden de e07g y, si tampoco
# estaba, a 0,51 escrito a mano.
# D-100 (DD-3, DD-4): umbral_calibracion es el τ de la regla vigente, el mismo con que e08b escribió
# la clase del modelo de la híbrida (con A, el calibrado sobre el bloque no asalariado; con B, sobre
# todos los ocupados). Queda fijo entre réplicas, como hasta ahora.
umbral_cal <- c08$umbral_calibracion
hard_stop(!is.null(umbral_cal) && !is.na(umbral_cal) && umbral_cal > 0 && umbral_cal < 1,
          "e09d: el contrato de e08b no trae umbral_calibracion")
cat("Umbral de calibracion:", round(umbral_cal, 4), "(regla", REGLA_NIVEL, ", población", TAU_POBLACION, ")\n")

# D-105 (DP-12): con el posterior, la matriz del bloque predicho se arma por el camino de e08b §5a a §5g
# (las mismas conversiones que vieron las probabilidades del panel 08), y la probabilidad del posterior
# puntual (coef_post de e07g) tiene que reproducir COL_PROB del panel fila por fila con TOL_FID_PROB.
# El bake es fila por fila (receta ya entrenada), así que armar solo el bloque predicho da las mismas filas
# que e08b sobre la unión. §5b (excluir lo que no es predictor) queda contenido en §5f.
if (AJUSTE_PROYECCION == "posterior") {
  e09d_feat <- panel_pred
  # 5a. Recodificar lugar_nacimiento (misma lógica que e07f y e08b)
  if ("lugar_nacimiento" %in% names(e09d_feat)) {
    e09d_feat <- e09d_feat %>%
      mutate(lugar_nacimiento = case_when(
        lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
        lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
        lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
        TRUE ~ lugar_nacimiento
      ))
  }
  # 5c. theta_A/theta_B → theta_A_mA/theta_B_mA: ya hecho arriba sobre panel_elegible
  hard_stop(all(c("theta_A_mA", "theta_B_mA") %in% names(e09d_feat)),
            "e09d: el bloque predicho no trae theta_A_mA y theta_B_mA para la receta")
  # 5d. Etiquetas «No aplica» → NA para la imputación de la receta (constante única, DP-8)
  e09d_n_no_aplica <- sum(vapply(e09d_feat, function(x) if (is.character(x)) sum(x %in% LABELS_NO_APLICA) else 0L,
                                 integer(1)))
  e09d_feat <- e09d_feat %>%
    mutate(across(where(is.character), ~ if_else(.x %in% LABELS_NO_APLICA, NA_character_, .x)))
  cat("  Posterior: etiquetas 'No aplica' convertidas a NA:", format(e09d_n_no_aplica, big.mark = ","), "\n")
  # 5e. formalidad_bin = NA (resultado vacío para la receta)
  e09d_feat <- e09d_feat %>% mutate(formalidad_bin = NA_real_)
  # 5f. Variables de la receta (todas deben estar: sin ellas el bake no es el de e08b)
  e09d_vars_receta <- recipe_lasso$var_info$variable
  e09d_faltan_receta <- setdiff(e09d_vars_receta, names(e09d_feat))
  hard_stop(!length(e09d_faltan_receta),
            paste("e09d: variables de la receta ausentes del bloque predicho:", paste(e09d_faltan_receta, collapse = ", ")))
  e09d_feat <- e09d_feat %>% select(all_of(e09d_vars_receta))
  # 5g. Bake
  e09d_X_post <- bake(recipe_lasso, new_data = e09d_feat)
  e09d_X_post <- as.matrix(e09d_X_post[, setdiff(names(e09d_X_post), "formalidad_bin"), drop = FALSE])
  rm(e09d_feat)
  hard_stop(nrow(e09d_X_post) == n_bloque_predicho && !anyNA(e09d_X_post),
            "e09d: la matriz del posterior del bloque predicho tiene faltantes o no tiene sus filas (D-105, DP-12)")
  cat("Matriz del posterior (camino de e08b):", nrow(e09d_X_post), "x", ncol(e09d_X_post), "\n")
  # La matriz del camino penalizado no se usa con el posterior
  X_pred <- NULL
  invisible(gc(verbose = FALSE))

  # Freno de fidelidad del punto (DP-12)
  e09d_prob_panel <- panel_pred[[COL_PROB]]
  hard_stop(!anyNA(e09d_prob_panel),
            paste("e09d: hay filas del bloque predicho sin", COL_PROB, "en el panel 08"))
  e09d_prob_punto <- predecir_posterior(e09d_X_post, e09d_c07g$coef_post, "binomial")
  e09d_dif_fid <- max(abs(e09d_prob_punto - e09d_prob_panel))
  cat(sprintf("  Fidelidad del posterior puntual contra %s: diferencia máxima %.3g (TOL_FID_PROB %.3g)\n",
              COL_PROB, e09d_dif_fid, TOL_FID_PROB))
  hard_stop(e09d_dif_fid <= TOL_FID_PROB,
            sprintf(paste("e09d: el posterior puntual de e07g no reproduce %s del panel 08 en el bloque predicho",
                          "(diferencia máxima %.3g > TOL_FID_PROB %.3g; D-105, DP-12)"),
                    COL_PROB, e09d_dif_fid, TOL_FID_PROB))
  rm(e09d_prob_panel, e09d_prob_punto)
}

# 🪫 5. Generar draws parametricos -------------------------------------------

cat("\nGenerando predicciones con", N_DRAWS, "draws bootstrap reales...\n")

# Pre-computar estructura
draws_tasas <- matrix(NA_real_, nrow = length(unique(panel_elegible$periodo_id)), ncol = N_DRAWS)
periodos <- sort(unique(panel_elegible$periodo_id))
rownames(draws_tasas) <- periodos

pesos_elegible   <- panel_elegible$pondera
periodo_elegible <- panel_elegible$periodo_id

# Formalidad hibrida punto (el bloque del proxy legado no cambia entre draws)
formal_obs <- as.integer(panel_elegible$hibrida == "Formal")
cat("  Tasa formal punto (ponderada):", round(weighted.mean(formal_obs, pesos_elegible) * 100, 2), "%\n")

# Indices del bloque predicho dentro de panel_elegible
idx_pred_en_elegible <- which(!es_observado)

# coef_boot tiene columnas = nombres de coefs (incl. intercept)
# Verificar si intercept esta incluido
tiene_intercept <- "(Intercept)" %in% colnames(coef_boot)
cat("  coef_boot incluye intercept:", tiene_intercept, "\n")

if (AJUSTE_PROYECCION == "posterior") {
  # D-105 (DP-11, DP-12): réplicas del posterior por el camino único (predecir_posterior). Las que no
  # convergen (y las que dieron error en e07f, que no tienen coeficientes) se excluyen de las bandas y se
  # cuentan; n_draws cuenta solo las usadas. Se predicen todas las que tienen coeficientes, para guardar
  # también la banda con todas si alguna se excluye. Los NA de cada réplica ya vienen en cero (e07f).
  e09d_rep_post   <- e09d_boot_post$replicas
  e09d_con_coef   <- which(!e09d_rep_post$error)
  e09d_convergio  <- e09d_rep_post$converged %in% TRUE
  n_no_convergio  <- sum(!e09d_convergio)
  e09d_n_error    <- sum(e09d_rep_post$error)
  cat("  Réplicas del posterior:", nrow(e09d_rep_post), "| no convergieron:", n_no_convergio,
      "(con error:", e09d_n_error, ") | con coeficientes NA puestos en cero:",
      sum(e09d_rep_post$n_coef_na > 0, na.rm = TRUE), "\n")
  control("A-POST-BOOT-NO-CONV", n_no_convergio, 0, "<=",
          "réplicas del posterior que no convergen o dieron error (se excluyen de las bandas)",
          "bootstrap del posterior de e07f", n = nrow(e09d_rep_post))
  hard_stop(n_no_convergio <= POST_BOOT_MAX_NO_CONV,
            sprintf(paste("e09d: %d réplicas del posterior no convergen (más que POST_BOOT_MAX_NO_CONV = %d);",
                          "la solución se busca dentro del posterior y se registra antes de seguir (D-105, DP-11)"),
                    n_no_convergio, POST_BOOT_MAX_NO_CONV))

  e09d_draws_todas <- matrix(NA_real_, nrow = length(periodos), ncol = length(e09d_con_coef))
  rownames(e09d_draws_todas) <- periodos
  for (k in seq_along(e09d_con_coef)) {
    d <- e09d_con_coef[k]
    if (k %% 50 == 0) cat("  Réplica", k, "/", length(e09d_con_coef), "\n")
    prob_d  <- predecir_posterior(e09d_X_post, e09d_boot_post$coef[d, ], "binomial")
    clase_d <- as.integer(prob_d >= umbral_cal)
    formal_draw <- formal_obs
    formal_draw[idx_pred_en_elegible] <- clase_d
    for (p_idx in seq_along(periodos)) {
      mask_p <- periodo_elegible == periodos[p_idx]
      if (sum(mask_p) > 0) {
        e09d_draws_todas[p_idx, k] <- weighted.mean(formal_draw[mask_p], pesos_elegible[mask_p])
      }
    }
  }
  # Las bandas, con las réplicas que convergieron
  draws_tasas <- e09d_draws_todas[, e09d_convergio[e09d_con_coef], drop = FALSE]
} else {
for (d in seq_len(N_DRAWS)) {
  if (d %% 50 == 0) cat("  Draw", d, "/", N_DRAWS, "\n")

  # Extraer vector de coeficientes del draw d
  beta_d <- coef_boot[d, ]

  if (tiene_intercept) {
    intercept_d <- beta_d["(Intercept)"]
    coefs_d     <- beta_d[names(beta_d) != "(Intercept)"]
  } else {
    intercept_d <- coef_punto[1]  # usar intercept punto si no esta en boot
    coefs_d     <- beta_d
  }

  # Alinear coefs con columnas de X_pred
  coefs_aligned <- rep(0, ncol(X_pred))
  names(coefs_aligned) <- colnames(X_pred)
  shared <- intersect(names(coefs_d), colnames(X_pred))
  coefs_aligned[shared] <- coefs_d[shared]

  # Prediccion: logit inverso
  eta_d  <- X_pred %*% coefs_aligned + intercept_d
  prob_d <- as.vector(1 / (1 + exp(-eta_d)))

  # Clasificar con umbral
  clase_d <- as.integer(prob_d >= umbral_cal)

  # Construir hibrido: observado donde hay, predicho donde no
  formal_draw <- formal_obs
  formal_draw[idx_pred_en_elegible] <- clase_d

  # Agregar tasas por periodo
  for (p_idx in seq_along(periodos)) {
    mask_p <- periodo_elegible == periodos[p_idx]
    if (sum(mask_p) > 0) {
      draws_tasas[p_idx, d] <- weighted.mean(formal_draw[mask_p], pesos_elegible[mask_p])
    }
  }
}
}

cat("Draws completados.\n")

# 🪫 5b. D-113 (n.º 50): descomposición del corrimiento y del ancho --------------
# Germán (en Paper 19, 4/12): las bandas se ensancharon y la media de las réplicas quedó por encima de la
# serie puntual desde 1b9d451 (29/11), que cambió tres cosas juntas: réplicas con el posterior (DP-10), τ
# de la regla A sobre el bloque y clasificación observada fija desde el rediseño. Nada de esto toca las
# bandas publicadas (df_bandas, serie del contrato): se guarda aparte, en contrato$descomposicion.
#   (i)   bandas con las réplicas penalizadas (coef_boot de e07f) al τ y la regla vigentes;
#   (ii)  dispersión de las probabilidades del bloque predicho, puntual contra réplicas, y proporción ≥ τ;
#   (iii) intervalos básico (reflejado) y corregido por sesgo sobre las mismas réplicas del posterior;
#   (iv)  τ recalibrado en cada réplica con la lógica de e08b_calibrar_tau (misma grilla, mismo universo).
# Todo sobre TRIMESTRES_SERIE_MODELO (donde el bloque entra en la serie); por trimestre, en todos.
e09d_desc <- NULL
e09d_id_var <- "id_individuo_hist"   # el mismo ID_VAR de e08b (l. 75), que es local de ese script
if (AJUSTE_PROYECCION == "posterior") {
  cat("\n── D-113: descomposición de las bandas (informativa) ──\n")
  e09d_idx_p <- split(seq_along(periodo_elegible), factor(periodo_elegible, levels = periodos))
  e09d_serie_de <- function(clase_bloque) {
    f <- formal_obs
    f[idx_pred_en_elegible] <- clase_bloque
    vapply(e09d_idx_p, function(i) sum(f[i] * pesos_elegible[i]) / sum(pesos_elegible[i]), numeric(1))
  }
  e09d_resumen_bandas <- function(punto, dr, nombre) {   # punto: vector por período; dr: períodos × réplicas
    data.frame(periodo_id = periodos, variante = nombre,
               tasa_punto = round(punto * 100, 2),
               tasa_media = round(rowMeans(dr, na.rm = TRUE) * 100, 2),
               ic_025     = round(apply(dr, 1, quantile, probs = 0.025, na.rm = TRUE) * 100, 2),
               ic_975     = round(apply(dr, 1, quantile, probs = 0.975, na.rm = TRUE) * 100, 2),
               stringsAsFactors = FALSE)
  }
  e09d_m28    <- periodos %in% TRIMESTRES_SERIE_MODELO
  e09d_w_bl   <- pesos_elegible[idx_pred_en_elegible]
  e09d_m_bl28 <- periodo_elegible[idx_pred_en_elegible] %in% TRIMESTRES_SERIE_MODELO
  e09d_disp <- function(p, tau) {   # sobre el bloque predicho en los trimestres del modelo
    w <- e09d_w_bl[e09d_m_bl28]; x <- p[e09d_m_bl28]
    mu <- sum(w * x) / sum(w)
    c(media_p = mu, sd_p = sqrt(sum(w * (x - mu)^2) / sum(w)),
      prop_sobre_tau = sum(w * (x >= tau)) / sum(w))
  }
  e09d_usadas <- e09d_con_coef[e09d_convergio[e09d_con_coef]]
  e09d_punto  <- e09d_serie_de(as.integer(predecir_posterior(e09d_X_post, e09d_c07g$coef_post, "binomial") >= umbral_cal))
  hard_stop(max(abs(e09d_punto - e09d_serie_de(formal_obs[idx_pred_en_elegible]))) < 1e-12,
            "e09d (D-113): la serie puntual rearmada con el posterior no reproduce la publicada")

  # (i) réplicas penalizadas, alineadas por nombre a las columnas de e09d_X_post (mismo bake que e08b)
  e09d_nom_pen <- rownames(coef(cv_fit, s = "lambda.1se"))
  e09d_prob_pen <- function(beta, nombres) {
    names(beta) <- nombres
    b0 <- if ("(Intercept)" %in% nombres) beta[["(Intercept)"]] else coef_punto[1]
    b  <- setNames(rep(0, ncol(e09d_X_post)), colnames(e09d_X_post))
    comunes <- intersect(setdiff(nombres, "(Intercept)"), colnames(e09d_X_post))
    b[comunes] <- beta[comunes]
    as.vector(plogis(e09d_X_post %*% b + b0))
  }
  e09d_pen_fuera <- setdiff(setdiff(e09d_nom_pen, "(Intercept)"), colnames(e09d_X_post))
  informe("I-E09D-PEN-FUERA", length(e09d_pen_fuera),
          "coeficientes del penalizado sin columna en la matriz del bloque (D-113, descomposición i)", "bloque predicho")
  e09d_p_pen_punto <- e09d_prob_pen(coef_punto, e09d_nom_pen)
  e09d_dr_pen  <- matrix(NA_real_, length(periodos), N_DRAWS)
  e09d_disp_rep <- vector("list", 2 * length(e09d_usadas) + N_DRAWS)
  e09d_k <- 0L
  for (d in seq_len(N_DRAWS)) {
    p_d <- e09d_prob_pen(coef_boot[d, ], colnames(coef_boot))
    e09d_dr_pen[, d] <- e09d_serie_de(as.integer(p_d >= umbral_cal))
    e09d_k <- e09d_k + 1L
    e09d_disp_rep[[e09d_k]] <- c(ajuste = 2, replica = d, e09d_disp(p_d, umbral_cal))
  }
  e09d_bandas_pen <- e09d_resumen_bandas(e09d_serie_de(as.integer(e09d_p_pen_punto >= umbral_cal)),
                                         e09d_dr_pen, "penalizado_tau_vigente")

  # (ii) y (iv): réplicas del posterior; τ recalibrado en cada una sobre la muestra de e08b_calibrar_tau
  # (ocupados "Observado" de TRIMESTRES_TAU; con TAU_POBLACION "bloque", los del bloque no asalariado).
  e09d_hornear <- function(df) {   # copia de §5a-§5g; el freno de abajo la ata al camino del bloque
    if ("lugar_nacimiento" %in% names(df)) {
      df <- df %>% mutate(lugar_nacimiento = case_when(
        lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
        lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
        lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
        TRUE ~ lugar_nacimiento))
    }
    if ("theta_A" %in% names(df) && !"theta_A_mA" %in% names(df)) df <- df %>% rename(theta_A_mA = theta_A, theta_B_mA = theta_B)
    df <- df %>% mutate(across(where(is.character), ~ if_else(.x %in% LABELS_NO_APLICA, NA_character_, .x)),
                        formalidad_bin = NA_real_) %>%
      select(all_of(recipe_lasso$var_info$variable))
    X <- bake(recipe_lasso, new_data = df)
    as.matrix(X[, setdiff(names(X), "formalidad_bin"), drop = FALSE])
  }
  hard_stop(isTRUE(all.equal(e09d_hornear(panel_pred), e09d_X_post, check.attributes = FALSE)),
            "e09d (D-113): el horneado de la descomposición no reproduce la matriz del bloque predicho")
  hard_stop(all(c(e09d_id_var, "tipo_estimacion_pea", "formalidad_valida") %in% names(panel)),
            "e09d (D-113): el panel 08 no trae ID, tipo_estimacion_pea o formalidad_valida para recalibrar τ")
  e09d_cal <- panel %>% filter(periodo_id %in% TRIMESTRES_TAU, tipo_estimacion_pea == "Observado")
  if (identical(TAU_POBLACION, "bloque")) {
    e09d_cf <- readRDS(PATH_02_PANEL_TAX)[, c(e09d_id_var, "periodo_id", "condicion_formalidad")]
    e09d_cal <- e09d_cal %>% left_join(e09d_cf, by = c(e09d_id_var, "periodo_id"), relationship = "many-to-one") %>%
      filter(bloque_predicho(condicion_formalidad))
    rm(e09d_cf); invisible(gc(verbose = FALSE))
  }
  e09d_cal_y <- as.integer(e09d_cal$formalidad_valida == "Formal oficial")
  e09d_cal_w <- e09d_cal$pondera
  e09d_cal_X <- e09d_hornear(e09d_cal)
  e09d_tau_de <- function(p) {   # la lógica de e08b_calibrar_tau
    tasa_obs <- weighted.mean(e09d_cal_y, e09d_cal_w)
    tasas    <- sapply(GRILLA_UMBRAL_CALIBRACION, function(u) weighted.mean(as.integer(p >= u), e09d_cal_w))
    GRILLA_UMBRAL_CALIBRACION[which.min(abs(tasas - tasa_obs))]
  }
  e09d_p_cal_punto <- predecir_posterior(e09d_cal_X, e09d_c07g$coef_post, "binomial")
  hard_stop(max(abs(e09d_p_cal_punto - e09d_cal[[COL_PROB]])) <= TOL_FID_PROB,
            "e09d (D-113): el posterior puntual no reproduce COL_PROB en la muestra de calibración de τ")
  hard_stop(isTRUE(all.equal(e09d_tau_de(e09d_p_cal_punto), umbral_cal)),
            "e09d (D-113): τ recalibrado con el posterior puntual no reproduce umbral_calibracion de e08b")
  e09d_dr_tau <- matrix(NA_real_, length(periodos), length(e09d_usadas))
  e09d_tau_rep <- numeric(length(e09d_usadas))
  for (k in seq_along(e09d_usadas)) {
    d <- e09d_usadas[k]
    p_d <- predecir_posterior(e09d_X_post, e09d_boot_post$coef[d, ], "binomial")
    e09d_tau_rep[k] <- e09d_tau_de(predecir_posterior(e09d_cal_X, e09d_boot_post$coef[d, ], "binomial"))
    e09d_dr_tau[, k] <- e09d_serie_de(as.integer(p_d >= e09d_tau_rep[k]))
    e09d_disp_rep[[e09d_k + k]] <- c(ajuste = 1, replica = d, e09d_disp(p_d, umbral_cal))
  }
  e09d_bandas_tau <- e09d_resumen_bandas(e09d_punto, e09d_dr_tau, "posterior_tau_por_replica")
  e09d_disp_tab <- as.data.frame(do.call(rbind, e09d_disp_rep[seq_len(e09d_k + length(e09d_usadas))]))
  e09d_disp_tab$ajuste <- c("penalizado", "posterior")[3 - e09d_disp_tab$ajuste]
  e09d_disp_punto <- rbind(
    data.frame(ajuste = "posterior",  replica = 0, t(e09d_disp(predecir_posterior(e09d_X_post, e09d_c07g$coef_post, "binomial"), umbral_cal))),
    data.frame(ajuste = "penalizado", replica = 0, t(e09d_disp(e09d_p_pen_punto, umbral_cal))))

  # (iii) básico y corregido por sesgo, sobre draws_tasas (las réplicas del posterior que convergieron)
  e09d_q025 <- apply(draws_tasas, 1, quantile, probs = 0.025, na.rm = TRUE)
  e09d_q975 <- apply(draws_tasas, 1, quantile, probs = 0.975, na.rm = TRUE)
  e09d_bc <- t(vapply(seq_along(periodos), function(i) {
    x  <- draws_tasas[i, ]; x <- x[!is.na(x)]
    pr <- mean(x < e09d_punto[i])
    if (pr <= 0 || pr >= 1) return(c(NA_real_, NA_real_))
    z0 <- qnorm(pr)
    quantile(x, probs = pnorm(2 * z0 + qnorm(c(0.025, 0.975))), names = FALSE)
  }, numeric(2)))
  e09d_alternativos <- data.frame(
    periodo_id = periodos, tasa_punto = round(e09d_punto * 100, 2),
    basico_025 = round((2 * e09d_punto - e09d_q975) * 100, 2), basico_975 = round((2 * e09d_punto - e09d_q025) * 100, 2),
    bc_025 = round(e09d_bc[, 1] * 100, 2), bc_975 = round(e09d_bc[, 2] * 100, 2),
    prop_replicas_bajo_punto = round(apply(draws_tasas < e09d_punto, 1, mean, na.rm = TRUE), 4),
    stringsAsFactors = FALSE)

  e09d_publ <- e09d_resumen_bandas(e09d_punto, draws_tasas, "publicada")
  e09d_res28 <- function(df, lo, hi) c(ancho_medio_pp = round(mean(df[[hi]][e09d_m28] - df[[lo]][e09d_m28]), 3),
                                       ancho_max_pp   = round(max(df[[hi]][e09d_m28] - df[[lo]][e09d_m28]), 3))
  e09d_desc <- list(
    nota = paste("D-113 (n.º 50): informativa; las bandas publicadas son serie/df_bandas.",
                 "Resúmenes sobre trimestres_serie_modelo; corrimiento = media de réplicas − serie puntual (pp)."),
    trimestres = TRIMESTRES_SERIE_MODELO,
    bandas = rbind(e09d_publ, e09d_bandas_pen, e09d_bandas_tau),
    resumen = rbind(
      data.frame(variante = "publicada", t(e09d_res28(e09d_publ, "ic_025", "ic_975")),
                 corrimiento_medio_pp = round(mean(e09d_publ$tasa_media[e09d_m28] - e09d_publ$tasa_punto[e09d_m28]), 3)),
      data.frame(variante = "penalizado_tau_vigente", t(e09d_res28(e09d_bandas_pen, "ic_025", "ic_975")),
                 corrimiento_medio_pp = round(mean(e09d_bandas_pen$tasa_media[e09d_m28] - e09d_bandas_pen$tasa_punto[e09d_m28]), 3)),
      data.frame(variante = "posterior_tau_por_replica", t(e09d_res28(e09d_bandas_tau, "ic_025", "ic_975")),
                 corrimiento_medio_pp = round(mean(e09d_bandas_tau$tasa_media[e09d_m28] - e09d_bandas_tau$tasa_punto[e09d_m28]), 3)),
      data.frame(variante = "basico", t(e09d_res28(e09d_alternativos, "basico_025", "basico_975")), corrimiento_medio_pp = NA_real_),
      data.frame(variante = "corregido_por_sesgo", t(e09d_res28(e09d_alternativos, "bc_025", "bc_975")), corrimiento_medio_pp = NA_real_)),
    alternativos   = e09d_alternativos,
    dispersion_punto = e09d_disp_punto,
    dispersion_replicas = e09d_disp_tab,
    tau_por_replica = c(media = mean(e09d_tau_rep), p025 = unname(quantile(e09d_tau_rep, 0.025)),
                        p975 = unname(quantile(e09d_tau_rep, 0.975)), vigente = umbral_cal,
                        n_cal = length(e09d_cal_y)),
    pen_coef_sin_columna = length(e09d_pen_fuera)
  )
  print(e09d_desc$resumen)
  rm(e09d_cal, e09d_cal_X, e09d_dr_pen, e09d_dr_tau, e09d_disp_rep); invisible(gc(verbose = FALSE))
}

# 🪫 6. Calcular bandas -----------------------------------------------------

df_bandas <- tibble(
  periodo_id  = periodos,
  tasa_punto  = NA_real_,
  tasa_media  = apply(draws_tasas, 1, mean, na.rm = TRUE),
  tasa_sd     = apply(draws_tasas, 1, sd,   na.rm = TRUE),
  ic_025      = apply(draws_tasas, 1, quantile, probs = 0.025, na.rm = TRUE),
  ic_975      = apply(draws_tasas, 1, quantile, probs = 0.975, na.rm = TRUE),
  ic_050      = apply(draws_tasas, 1, quantile, probs = 0.050, na.rm = TRUE),
  ic_950      = apply(draws_tasas, 1, quantile, probs = 0.950, na.rm = TRUE)
)

# Tasa punto (del hibrido original, no perturbado)
for (p_idx in seq_along(periodos)) {
  mask_p <- periodo_elegible == periodos[p_idx]
  if (sum(mask_p) > 0) {
    df_bandas$tasa_punto[p_idx] <- weighted.mean(formal_obs[mask_p], pesos_elegible[mask_p])
  }
}

# Convertir a porcentaje
df_bandas <- df_bandas %>%
  mutate(across(tasa_punto:ic_950, ~ round(. * 100, 2)))

# D-105 (DP-11): si alguna réplica del posterior se excluye, también la banda con todas las que tienen
# coeficientes (las que no convergieron incluidas; las que dieron error en e07f no tienen predicción)
if (AJUSTE_PROYECCION == "posterior" && n_no_convergio > 0) {
  e09d_bandas_todas <- tibble(
    periodo_id = periodos,
    tasa_punto = df_bandas$tasa_punto,
    ic_025     = round(apply(e09d_draws_todas, 1, quantile, probs = 0.025, na.rm = TRUE) * 100, 2),
    ic_975     = round(apply(e09d_draws_todas, 1, quantile, probs = 0.975, na.rm = TRUE) * 100, 2),
    ic_050     = round(apply(e09d_draws_todas, 1, quantile, probs = 0.050, na.rm = TRUE) * 100, 2),
    ic_950     = round(apply(e09d_draws_todas, 1, quantile, probs = 0.950, na.rm = TRUE) * 100, 2)
  )
}

cat("\n", rep("=", 60), "\n")
cat("  RESULTADOS — Bandas de incertidumbre (GLM hibrida)\n")
cat(rep("=", 60), "\n\n")

print(df_bandas %>% select(periodo_id, tasa_punto, ic_025, ic_975), n = 40)

# D-100 (DD-8): los anchos que se citan van sobre TRIMESTRES_SERIE_MODELO (con la regla B son todos
# los trimestres, como hasta ahora); sobre todos los trimestres se informan aparte (campos *_todos).
hard_stop(all(TRIMESTRES_SERIE_MODELO %in% df_bandas$periodo_id),
          "e09d: faltan en las bandas trimestres de TRIMESTRES_SERIE_MODELO",
          id = NULL, valor = sum(!TRIMESTRES_SERIE_MODELO %in% df_bandas$periodo_id), umbral = 0,
          metrica = "trimestres de TRIMESTRES_SERIE_MODELO sin banda", universo = "bandas e09d")
e09d_m_serie <- df_bandas$periodo_id %in% TRIMESTRES_SERIE_MODELO
e09d_bandas_serie <- df_bandas[e09d_m_serie, ]

cat("\nAncho medio IC 95% (", sum(e09d_m_serie), " trimestres en que la serie usa el modelo):",
    round(mean(e09d_bandas_serie$ic_975 - e09d_bandas_serie$ic_025), 2), "pp\n", sep = "")
cat("Ancho maximo IC 95%:", round(max(e09d_bandas_serie$ic_975 - e09d_bandas_serie$ic_025), 2), "pp\n")
cat("Ancho medio IC 95% (", nrow(df_bandas), " trimestres, informativo):",
    round(mean(df_bandas$ic_975 - df_bandas$ic_025), 2), "pp\n", sep = "")

# 🪫 7. Guardar CSV ----------------------------------------------------------

path_csv  <- file.path(DIR_REPORTES, "e09d_bandas_incertidumbre_GLM.csv")
path_html <- file.path(DIR_REPORTES, "e09d_bandas_incertidumbre_GLM.html")

write_csv(df_bandas, path_csv)
cat("CSV guardado:", path_csv, "\n")

# 🪫 8. Generar reporte HTML -------------------------------------------------

cat("-- Construyendo reporte HTML ------------------------------------------\n")

rmd_temp <- tempfile(fileext = ".Rmd")
con      <- file(rmd_temp, open = "wt", encoding = "UTF-8")

writeLines('---
title: "Bandas de Incertidumbre -- Serie Hibrida GLM"
subtitle: "Diagnostico auxiliar -- Review 1, Observacion A2"
date: "Generado: `r format(Sys.time(), \'%d/%m/%Y %H:%M\')`"
output:
  html_document:
    theme: flatly
    toc: true
    toc_float:
      collapsed: false
    toc_depth: 3
    number_sections: true
    df_print: kable
---', con)

writeLines('
```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,
                      fig.width = 10, fig.height = 5.5, dpi = 150)
library(tidyverse); library(knitr); library(kableExtra); library(scales)
source(here::here("lib", "funciones_comunes.R"))
```
', con)

# ── Seccion 1: Proposito ──
# D-100: el texto de la regla sale de la regla vigente y de los trimestres (nada escrito a mano)
e09d_txt_regla <- if (SERIE_OBSERVADA_REDISENO) {
  sprintf(paste0('Para cada draw, se re-predicen las probabilidades del **bloque predicho**: los ocupados ',
                 'no asalariados (sin medida vieja) en los %d trimestres anteriores al rediseno (%s a %s), ',
                 'y desde %s solo los ocupados sin clasificacion observada. Quedan fijos la medida vieja ',
                 '(asalariados) y, desde %s, la clasificacion observada con la regla dual. ',
                 'Es la regla del bloque (D-093, regla A de D-100)'),
          length(TRIMESTRES_SERIE_MODELO), per_corto(min(TRIMESTRES_SERIE_MODELO)),
          per_corto(max(TRIMESTRES_SERIE_MODELO)), per_corto(PRIMER_TRIMESTRE_REDISENO),
          per_corto(PRIMER_TRIMESTRE_REDISENO))
} else {
  sprintf(paste0('Para cada draw, se re-predicen las probabilidades del **bloque predicho** (los ocupados ',
                 'sin proxy legado, en los %d trimestres); el bloque del proxy legado (asalariados) permanece fijo. ',
                 'Es la regla de la serie hibrida canonica (D-092), la de todos los ocupados (regla B de D-100)'),
          length(periodos))
}
e09d_txt_umbral <- if (TAU_POBLACION == "bloque")
  "calibrado sobre el bloque no asalariado en la ventana" else "calibrado sobre todos los ocupados"
# D-105 (DP-11): con el posterior, cómo se estima cada réplica y cuántas se excluyen (con el penalizado, el texto de siempre)
e09d_txt_draws <- if (AJUSTE_PROYECCION == "posterior") {
  sprintf(paste0('(cada uno es un re-muestreo con reemplazo\n   de hogares del training set: el LASSO binomial ',
                 'fija las columnas y el modelo sin penalizar (posterior, D-105) se re-estima sobre ellas; ',
                 '%d de %d no convergieron y se excluyen)'),
          n_no_convergio, nrow(e09d_rep_post))
} else {
  '(cada uno es un re-muestreo con reemplazo\n   del training set, re-estimado con LASSO binomial)'
}
writeLines(sprintf('
# Proposito y contexto

Este reporte responde a la observacion **A2** del Review 1:

> *"Uncertainty quantification for the bridged series is limited; confidence bands
> incorporating survey design and prediction uncertainty are not reported."*

## Metodo

Se genera un **IC 95%%** para la tasa de formalidad hibrida trimestral usando los
**%d vectores de coeficientes bootstrap reales** estimados en e07f_lasso_GLM.R:

1. Se cargan los %d draws de coeficientes %s
2. %s
3. Se clasifican con el umbral de calibracion (%.4f, %s) y se reconstruye la variable hibrida
4. Se agregan tasas trimestrales ponderadas (PONDERA)
5. Se calculan percentiles 2.5%% y 97.5%% sobre los %d draws

**Ventaja vs. metodo parametrico:** Los draws reales capturan las correlaciones entre
coeficientes (multicolinealidad), produciendo bandas mas estrechas y realistas.

## Donde incorporar estos resultados en el paper

| Resultado | Seccion LaTeX | Uso |
|-----------|---------------|-----|
| Grafico de serie con bandas | Seccion 5 (Empirical Illustration), nueva figura o panel en Fig. 5 | Evidencia visual de incertidumbre |
| Ancho medio del IC | Seccion 5.2 (Substantive differences), parrafo sobre uncertainty | Cuantificar la incertidumbre de prediccion |
| Tabla trimestral con IC | Appendix I (Hybrid Variable), nueva tabla | Detalle numerico |
| Nota metodologica | Seccion 4.4 o nota al pie | Documentar metodo parametrico |

', N_DRAWS, N_DRAWS, e09d_txt_draws, e09d_txt_regla, umbral_cal, e09d_txt_umbral, ncol(draws_tasas)), con)

# ── Seccion 2: Serie con bandas ──
writeLines(sprintf('
# Serie hibrida con bandas de incertidumbre

```{r serie-bandas, fig.height=6, fig.width=10}
df <- read.csv("%s")

# Ordenar por periodo
df <- df %%>%%
  mutate(periodo_id = factor(periodo_id, levels = periodo_id))

ggplot(df, aes(x = periodo_id)) +
  geom_ribbon(aes(ymin = ic_025, ymax = ic_975, group = 1),
              fill = COL_BANDA, alpha = 0.35) +
  geom_ribbon(aes(ymin = ic_050, ymax = ic_950, group = 1),
              fill = COL_BANDA, alpha = 0.50) +
  geom_line(aes(y = tasa_punto, group = 1), color = COL_GLM, linewidth = 1) +
  geom_point(aes(y = tasa_punto), color = COL_GLM, size = 1.5) +
  labs(title = "Tasa de formalidad hibrida (GLM) con bandas de incertidumbre",
       subtitle = "Banda clara: IC 95%% | Banda oscura: IC 90%% | Linea: estimacion puntual",
       x = NULL, y = "Tasa de formalidad (%%%%)") +
  scale_y_continuous(labels = function(x) paste0(x, "%%%%")) +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
```
', gsub("\\\\", "/", path_csv)), con)

# ── Seccion 3: Tabla ──
writeLines(sprintf('
# Tabla de resultados trimestrales

```{r tabla-bandas}
df <- read.csv("%s")
df %%>%%
  select(periodo_id, tasa_punto, ic_025, ic_975, tasa_sd) %%>%%
  mutate(ancho_ic = ic_975 - ic_025) %%>%%
  kable(col.names = c("Periodo", "Tasa puntual (%%%%)", "IC 2.5%%%%", "IC 97.5%%%%",
                       "SD", "Ancho IC (pp)"),
        digits = 2, align = "lccccc",
        caption = "Tasa de formalidad hibrida GLM con IC 95%%%% parametrico") %%>%%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, font_size = 11) %%>%%
  row_spec(0, bold = TRUE)
```
', gsub("\\\\", "/", path_csv)), con)

# ── Seccion 4: Diagnostico ──
writeLines(sprintf('
# Diagnostico de las bandas

```{r diagnostico}
df_todos <- read.csv("%s")
# D-100 (DD-8): los anchos que se citan, sobre los trimestres en que la serie usa el modelo
trims_modelo <- %s
df <- df_todos[df_todos$periodo_id %%in%% trims_modelo, ]
ancho_medio <- mean(df$ic_975 - df$ic_025)
ancho_max   <- max(df$ic_975 - df$ic_025)
ancho_min   <- min(df$ic_975 - df$ic_025)

cat(sprintf("Trimestres en que la serie usa el modelo: %%d de %%d\\n", nrow(df), nrow(df_todos)))
cat(sprintf("Ancho medio IC 95%%%%:  %%.2f pp\\n", ancho_medio))
cat(sprintf("Ancho minimo IC 95%%%%: %%.2f pp\\n", ancho_min))
cat(sprintf("Ancho maximo IC 95%%%%: %%.2f pp\\n", ancho_max))
cat(sprintf("SD media:             %%.2f pp\\n", mean(df$tasa_sd)))
cat(sprintf("Ancho medio IC 95%%%% en todos los trimestres (informativo): %%.2f pp\\n",
            mean(df_todos$ic_975 - df_todos$ic_025)))
```

## Interpretacion

- Si el ancho medio del IC es **< 2 pp**, la incertidumbre de prediccion es modesta
  y la serie puntual es altamente informativa
- Si el ancho es **> 5 pp**, la incertidumbre es sustantiva y debe reportarse
  prominentemente
- Bandas mas anchas en trimestres con mayor proporcion de bloque predicho
  son esperables y coherentes con el diseno hibrido

## Limitaciones

- Los draws usan lambda fijo (lambda.1se del modelo completo); no capturan
  la incertidumbre de *seleccion del penalizador*
- No incorporan incertidumbre del diseno muestral (PSU/estratos)
- El umbral de clasificacion es fijo (el de calibracion de e08b, %s); no se perturba entre draws,
  asi que las bandas dejan fuera la incertidumbre del umbral

', gsub("\\\\", "/", path_csv),
   paste0("c(", paste0("\"", TRIMESTRES_SERIE_MODELO, "\"", collapse = ", "), ")"),
   e09d_txt_umbral), con)

close(con)
cat("   [OK] Rmd escrito:", rmd_temp, "\n")

# Render
rmarkdown::render(
  input       = rmd_temp,
  output_file = path_html,
  quiet       = TRUE,
  envir       = new.env(parent = globalenv())
)
unlink(rmd_temp)
cat("   [OK] HTML generado:", path_html, "\n")

# 📦 Contrato ----------------------------------------------------------------

# D-100 (DD-8): los anchos citados, sobre TRIMESTRES_SERIE_MODELO (con la regla B, todos los
# trimestres: los mismos valores de hasta D-099); sobre todos los trimestres, aparte (*_todos)
ancho_95 <- e09d_bandas_serie$ic_975 - e09d_bandas_serie$ic_025
max_quarter_idx <- which.max(ancho_95)
e09d_ancho_95_todos <- df_bandas$ic_975 - df_bandas$ic_025
e09d_ancho_90_todos <- df_bandas$ic_950 - df_bandas$ic_050

contrato_10c <- list(
  script             = "e09d_bandas_incertidumbre_GLM.R",
  fecha              = Sys.time(),
  n_quarters         = nrow(df_bandas),
  n_draws            = ncol(draws_tasas),
  avg_ci95_width_pp  = round(mean(ancho_95), 1),
  max_ci95_width_pp  = round(max(ancho_95), 1),
  max_ci95_quarter   = e09d_bandas_serie$periodo_id[max_quarter_idx],
  min_ci95_width_pp  = round(min(ancho_95), 1),
  avg_ci90_width_pp  = round(mean(e09d_bandas_serie$ic_950 - e09d_bandas_serie$ic_050), 1),
  max_ci90_width_pp  = round(max(e09d_bandas_serie$ic_950 - e09d_bandas_serie$ic_050), 1),
  # D-092: la regla de la serie y la serie puntual con sus bandas, para que quien cite los
  # anchos pueda comprobar que rodean la serie publicada (premisa en generar_variables.R)
  # D-100: con la regla del bloque (A) la serie es la de D-093
  regla_serie        = if (REGLA_NIVEL == "A") "regla_A_D093" else "hibrida_canonica_D092",
  n_bloque_fijo      = n_bloque_fijo,
  n_bloque_predicho  = n_bloque_predicho,
  serie              = as.data.frame(df_bandas[, c("periodo_id", "tasa_punto", "tasa_media", "ic_025", "ic_975")]),   # D-113: + tasa_media
  # D-100 (campos nuevos): la regla, el τ con que se clasificó el bloque predicho, los trimestres de los
  # anchos citados, los anchos sobre todos los trimestres (informativos) y el conteo por origen
  regla_nivel                = REGLA_NIVEL,
  umbral_calibracion         = umbral_cal,
  poblacion_tau              = TAU_POBLACION,
  trimestres_serie_modelo    = TRIMESTRES_SERIE_MODELO,
  n_quarters_serie_modelo    = nrow(e09d_bandas_serie),
  avg_ci95_width_pp_todos    = round(mean(e09d_ancho_95_todos), 1),
  max_ci95_width_pp_todos    = round(max(e09d_ancho_95_todos), 1),
  max_ci95_quarter_todos     = df_bandas$periodo_id[which.max(e09d_ancho_95_todos)],
  min_ci95_width_pp_todos    = round(min(e09d_ancho_95_todos), 1),
  avg_ci90_width_pp_todos    = round(mean(e09d_ancho_90_todos), 1),
  max_ci90_width_pp_todos    = round(max(e09d_ancho_90_todos), 1),
  n_por_origen               = as.data.frame(table(origen = panel_elegible[[COL_ORIGEN_HIBRIDA]]),
                                             stringsAsFactors = FALSE),
  # D-113 (T3-02): origen × tramo × categoría ocupacional (n y n_ponderado con pondera); n_por_origen no cambia
  n_por_origen_categoria     = e09d_origen_cat,
  # D-105 (DP-4): rastro del ajuste, en los dos modos
  ajuste_proyeccion          = AJUSTE_PROYECCION
)
# D-105 (DP-3, DP-11, DP-12): campos que solo tienen sentido con el posterior. n_draws (arriba) cuenta
# solo las réplicas usadas; si alguna se excluye, va también la banda con todas las que tienen coeficientes.
if (AJUSTE_PROYECCION == "posterior") {
  contrato_10c$n_no_convergio          <- n_no_convergio
  contrato_10c$n_boot_post             <- nrow(e09d_rep_post)
  contrato_10c$n_boot_post_error       <- e09d_n_error
  contrato_10c$n_boot_post_con_coef_na <- sum(e09d_rep_post$n_coef_na > 0, na.rm = TRUE)
  contrato_10c$boot_post               <- basename(path_coef_boot_post)
  contrato_10c$fidelidad_post_dif_max  <- e09d_dif_fid
  contrato_10c$descomposicion          <- e09d_desc   # D-113 (n.º 50), informativa
  if (n_no_convergio > 0) {
    contrato_10c$n_draws_todas <- ncol(e09d_draws_todas)
    contrato_10c$serie_todas   <- as.data.frame(e09d_bandas_todas)
  }
}

path_contrato_10c <- file.path(DIR_CONTRATOS, "e09d_contrato_ci_bootstrap.rds")
saveRDS(contrato_10c, path_contrato_10c)
cat("\n📦 Contrato:", path_contrato_10c, "\n")

# 📑 9. Checklist y timer ----------------------------------------------------

cat("\nChecklist de outputs:\n")
cat("  CSV:     ", ifelse(file.exists(path_csv),  "OK", "FALTA"), "\n")
cat("  HTML:    ", ifelse(file.exists(path_html), "OK", "FALTA"), "\n")
cat("  Contrato:", ifelse(file.exists(path_contrato_10c), "OK", "FALTA"), "\n")

rm(panel, panel_elegible, panel_pred, X_pred, draws_tasas, c07a, cv_fit, c08, contrato_10c)
gc(verbose = FALSE)

cat("\nTiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
