# 🌟 e07f_lasso_GLM.R 🌟 ####
# OBJETIVO:
#    Selección de variables mediante LASSO (GLM binomial) para predecir
#    formalidad laboral. Incluye θ_A y θ_B del Modelo A (heterofactor) con
#    penalty.factor = 0 (nunca regularizados). Bootstrap Nivel B para
#    estabilidad de selección e IC del AUC.
#
# INPUTS:
#    - PATH_06_THETA         → rdos/datos/06_theta_predichos.rds       (1,795,386 × 77)
#    - PATH_06_MODELO_HETERO → rdos/modelos/e06c_modelo_heterofactor.rds (θ Modelo A)
#
# OUTPUTS:
#    - PATH_07_MODELO_GLM    → rdos/modelos/e07f_modelo_lasso_GLM3T.rds
#    - PATH_07_RECIPE_GLM    → rdos/modelos/e07f_recipe_lasso_GLM3T.rds
#    - e07f_vars_sel_GLM3T.csv → rdos/reportes/
#    - PATH_07_CONTRATO_GLM  → rdos/contratos/e07f_contrato_lasso_GLM3T.rds
#    - PATH_07_PARTICION_GLM → rdos/modelos/e07f_particion_GLM4T.rds (D-052; lo
#                              leen e07r y e09o)
#    - e07f_coef_boot_post_GLM4T.rds → rdos/modelos/ (D-105, DP-10: solo con
#                              AJUSTE_PROYECCION "posterior" y en la corrida principal; lo lee e09d)
#
# DECISIONES DE DISENO:
#    - θ del Modelo A (parsimonioso, 6/8 criterios); renombrados theta_A_mA / theta_B_mA
#    - ingreso_real_capita_familiar EXCLUIDO (Opción A de 06d: θ_A capta esa dimensión)
#    - horas_trabajadas INCLUIDA (KB_04)
#    - emparejamiento_selectivo (nombre real del panel, ≡ assortative_mating del LEGACY)
#    - CV por cluster codusu (10 folds, anti-leakage intra-hogar)
#    - family = "binomial" (GLM logístico), type.measure = "auc"
#    - Predicciones naturalmente en [0,1] — sin necesidad de clipear
#
# REFERENCIA LPM (para comparar):
#    AUC test: 0.8627 | Vars sel (λ.1se): 81 | % fuera [0,1]: 6.18%
#
# TIEMPO ESTIMADO: ~25–35 minutos (bootstrap 200 iter, paralelo)

# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(pROC)
  library(doParallel)
  library(foreach)
  library(tictoc)
  library(recipes)
})

# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e07f completo")
start_time <- Sys.time()

cat("═══════════════════════════════════════════════════════════════════\n")
cat("  🚀 SCRIPT 07a — LASSO GLM\n")
cat(sprintf("  Sufijo de modelo: %s | N_TRIMESTRES_TRAINING: %d\n",
            SUFIJO_MODELO_GLM, N_TRIMESTRES_TRAINING))
cat(sprintf("  Inicio: %s\n", format(start_time, "%Y-%m-%d %H:%M:%S")))
cat("═══════════════════════════════════════════════════════════════════\n\n")

set.seed(SEED_GLOBAL)


# 🪫 1. Carga del panel y extracción de θ del Modelo A -------------------------

cat("── 1. Carga de datos ───────────────────────────────────────────────\n")

# ── 1a. Panel con observables (θ del Modelo B viven aquí — NO se usan) ────────
hard_stop(file.exists(PATH_06_THETA),
          paste0("No existe PATH_06_THETA: ", PATH_06_THETA))

tic("Carga panel")
panel <- readRDS(PATH_06_THETA)
toc()
cat(sprintf("   Panel cargado: %s obs × %s vars\n",
            format(nrow(panel), big.mark = ","), ncol(panel)))

# ── 1b. Extracción de θ del Modelo A ──────────────────────────────────────────
hard_stop(file.exists(PATH_06_MODELO_HETERO),
          paste0("No existe PATH_06_MODELO_HETERO: ", PATH_06_MODELO_HETERO))

modelo_hetero <- readRDS(PATH_06_MODELO_HETERO)

# D-046: el modelo cuyos θ entran al LASSO lo fija MODELO_HETEROFACTOR
# (config/parametros.R): "A" en la corrida canónica (D-007); "B" solo en la
# subcorrida 01_subcorrida_B.R, que produce la comparación A/B del cap. 6 con el
# sufijo "4TB". Los nombres de columna theta_*_mA se conservan por compatibilidad
# con las etapas posteriores: significan "los θ del modelo elegido".
.modelo_sel <- paste0("modelo_", MODELO_HETEROFACTOR)
hard_stop(!is.null(modelo_hetero[[.modelo_sel]]),
          paste0("modelo_hetero$", .modelo_sel, " es NULL. Verificar estructura del .rds."))
hard_stop(!is.null(modelo_hetero[[.modelo_sel]]$theta_data),
          paste0("modelo_hetero$", .modelo_sel, "$theta_data es NULL."))

theta_data_mA <- modelo_hetero[[.modelo_sel]]$theta_data

# Validar columnas esperadas
hard_stop("id_individuo_hist" %in% names(theta_data_mA),
          "theta_data_mA no tiene columna id_individuo_hist")
hard_stop("periodo_id" %in% names(theta_data_mA),
          "theta_data_mA no tiene columna periodo_id")
hard_stop(any(c("theta_A", "thetaA", "theta_a") %in% names(theta_data_mA)),
          "theta_data_mA no tiene columna theta_A (ni variantes)")

# Renombrar: theta_A_mA / theta_B_mA para distinguir del Modelo B
theta_data_mA <- theta_data_mA %>%
  rename(
    theta_A_mA = any_of(c("theta_A", "thetaA", "theta_a")),
    theta_B_mA = any_of(c("theta_B", "thetaB", "theta_b"))
  ) %>%
  select(id_individuo_hist, periodo_id, theta_A_mA, theta_B_mA)

cat(sprintf("   theta_data_mA: %s obs × 4 cols\n",
            format(nrow(theta_data_mA), big.mark = ",")))
cat(sprintf("   Columnas θ: theta_A_mA (media=%.4f, SD=%.4f) | theta_B_mA (media=%.4f, SD=%.4f)\n",
            mean(theta_data_mA$theta_A_mA, na.rm = TRUE),
            sd(theta_data_mA$theta_A_mA,   na.rm = TRUE),
            mean(theta_data_mA$theta_B_mA, na.rm = TRUE),
            sd(theta_data_mA$theta_B_mA,   na.rm = TRUE)))

# ── 1c. Join al panel — CRÍTICO: por ambas columnas para evitar inflación ─────
# Lección 15: joinear solo por id_individuo_hist multiplica filas silenciosamente.
# Siempre usar c("id_individuo_hist", "periodo_id") con relationship = "many-to-one"
panel <- panel %>%
  left_join(theta_data_mA,
            by           = c("id_individuo_hist", "periodo_id"),
            relationship = "many-to-one")

n_con_tA <- sum(!is.na(panel$theta_A_mA))
pct_tA   <- n_con_tA / nrow(panel) * 100

cat(sprintf("   Panel post-join: %s obs × %s vars\n",
            format(nrow(panel), big.mark = ","), ncol(panel)))
cat(sprintf("   Cobertura theta_A_mA: %s (%.1f%%)\n",
            format(n_con_tA, big.mark = ","), pct_tA))
# D-068: la cobertura de θ la juzga e06c sobre los ocupados (A-COB-THETA); acá se informa
informe("I-COB-JOIN", pct_tA, "cobertura de theta_A_mA tras el join (%)", "panel entero", n = nrow(panel))

rm(modelo_hetero, theta_data_mA)
gc(verbose = FALSE)


# 🪫 2. Preparación del universo de entrenamiento ------------------------------

cat("\n── 2. Universo de entrenamiento ────────────────────────────────────\n")

# ── 2a. Variables del modelo ──────────────────────────────────────────────────
# Lista extendida (LEGACY + horas_trabajadas de KB_04)
# ingreso_real_capita_familiar EXCLUIDO (Opción A de 06d)
# D-097: las candidatas salen de VARS_CANDIDATAS_07F (§12), que es VARS_MODELO_LASSO tal cual salvo en la
# subcorrida SE (REPRO_CANDIDATAS=sin_entropia), donde le falta VARS_EXCLUIDAS_SE. Condición previa sin id
# (no deja fila): la lista derivada tiene que ser la base vigente menos las excluidas.
hard_stop(identical(VARS_CANDIDATAS_07F, setdiff(VARS_MODELO_LASSO, VARS_EXCLUIDAS_07F)),
          "e07f: VARS_CANDIDATAS_07F no es VARS_MODELO_LASSO menos VARS_EXCLUIDAS_07F (¿se redefinió la base después de derivarla? D-097)")
VARS_MODELO_07a <- c(VARS_META_LASSO, VARS_CANDIDATAS_07F)   # D-065: lista central (config/parametros.R)

# D-065: de la lista solo pueden faltar los nombres inexistentes documentados (T0 del
# recorrido); cualquier otro ausente frena (hasta D-065 se descartaba en silencio).
vars_faltantes <- setdiff(VARS_MODELO_07a, names(panel))
hard_stop(all(vars_faltantes %in% VARS_MODELO_NOMBRES_INEXISTENTES),
          paste("Variables de la lista del modelo ausentes del panel:",
                paste(setdiff(vars_faltantes, VARS_MODELO_NOMBRES_INEXISTENTES), collapse = ", ")),
          id = "F-NOMBRES", valor = length(vars_faltantes), metrica = "nombres de la lista ausentes del panel",
          universo = "lista del modelo")
if (length(vars_faltantes) > 0) {
  cat("   Nombres inexistentes, registrados por e07q (T0):", paste(vars_faltantes, collapse = ", "), "\n")
  VARS_MODELO_07a <- setdiff(VARS_MODELO_07a, vars_faltantes)
} else {
  cat(sprintf("   [✅] Las %d variables del listado están en el panel\n",
              length(VARS_MODELO_07a)))
}

# ── 2b. Filtro training universe ──────────────────────────────────────────────
# D-052: las claves (id_individuo_hist, periodo_id) viajan con cada fila para el
# artefacto de partición; no entran a la receta (se quitan en la sección 3).
train_raw <- panel %>%
  filter(
    condicion_actividad == "Ocupado",
    formalidad_empleo %in% c("Formal oficial", "Informal oficial"),
    periodo_id %in% TRIMESTRES_FORMALIDAD
  ) %>%
  select(id_individuo_hist, periodo_id, all_of(VARS_MODELO_07a)) %>%
  mutate(
    formalidad_bin = as.integer(formalidad_empleo == "Formal oficial"),
    lugar_nacimiento = if ("lugar_nacimiento" %in% names(.)) {
      case_when(
        lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
        lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
        lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
        TRUE ~ lugar_nacimiento
      )
    } else { NA_character_ }
  )

n_train_universe <- nrow(train_raw)
hard_stop(n_train_universe > LASSO_N_MIN_TRAIN,
          sprintf("N training universe muy bajo: %d. Verificar filtros.", n_train_universe),
          id = "F-N-TRAIN", valor = n_train_universe, umbral = LASSO_N_MIN_TRAIN,
          metrica = "universo de entrenamiento", universo = "ocupados con formalidad observada en la ventana")

cat(sprintf("   N training universe: %s\n",
            format(n_train_universe, big.mark = ",")))
if (THETA_EN_MODELO)   # D-094: en la subcorrida N train_raw no trae θ (saldría «0 (NaN%)» y un aviso)
  cat(sprintf("   Cobertura θ_A_mA en training: %s (%.1f%%)\n",
              format(sum(!is.na(train_raw$theta_A_mA)), big.mark = ","),
              mean(!is.na(train_raw$theta_A_mA)) * 100))
cat(sprintf("   Balance: %s formales / %s informales (%.1f%% formal)\n",
            format(sum(train_raw$formalidad_bin == 1), big.mark = ","),
            format(sum(train_raw$formalidad_bin == 0), big.mark = ","),
            mean(train_raw$formalidad_bin) * 100))

rm(panel)
gc(verbose = FALSE)

# ── 2c. Split 80/20 estratificado ────────────────────────────────────────────
# D-082: el sorteo vive en particion_80_20() (lib/particion.R). Por observación es el texto
# que estaba acá, literal (mismos índices y mismo estado del generador); por hogar
# (codusu) lo usa solo la subcorrida del test de partición, 01_subcorrida_H.R.
idx_train <- particion_80_20(train_raw$formalidad_bin, train_raw$codusu,
                             unidad = PARTICION_UNIDAD, prop = LASSO_PROP_ENTRENAMIENTO,
                             semilla = SEED_GLOBAL, huella_esperada = PARTICION_H_HUELLA,
                             n_test_esperado = PARTICION_H_N_TEST)

df_train <- train_raw[idx_train, ]
df_test  <- train_raw[-idx_train, ]

cat(sprintf("\n   Split 80/20 estratificado:\n"))
cat(sprintf("   Train: %s obs | %.1f%% formal\n",
            format(nrow(df_train), big.mark = ","),
            mean(df_train$formalidad_bin) * 100))
cat(sprintf("   Test:  %s obs | %.1f%% formal\n",
            format(nrow(df_test), big.mark = ","),
            mean(df_test$formalidad_bin) * 100))

rm(train_raw, idx_train)
gc(verbose = FALSE)


# 🪫 3. Recipe y matrices X / y ------------------------------------------------

cat("\n── 3. Recipe LASSO ─────────────────────────────────────────────────\n")

VARS_META     <- c("formalidad_empleo", "pondera", "codusu", "formalidad_bin")
VARS_PROT     <- intersect(c("theta_A_mA", "theta_B_mA", "edad", "edad_cuadrado"),
                           setdiff(VARS_MODELO_07a, VARS_META))

VARS_CLAVE     <- c("id_individuo_hist", "periodo_id")   # D-052: solo para el artefacto
df_recipe      <- df_train %>% select(-pondera, -formalidad_empleo, -codusu, -all_of(VARS_CLAVE))
df_test_recipe <- df_test  %>% select(-pondera, -formalidad_empleo, -codusu, -all_of(VARS_CLAVE))

recipe_lasso_glm <- recipe(formalidad_bin ~ ., data = df_recipe) %>%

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
  step_impute_median(all_numeric_predictors(), -formalidad_bin) %>%
  step_normalize(all_numeric_predictors(), -formalidad_bin, na_rm = TRUE) %>%
  step_dummy(all_nominal_predictors(), one_hot = FALSE) %>%
  step_zv(all_predictors()) %>%
  step_corr(all_numeric_predictors(),
            -any_of(VARS_PROT),
            threshold = LASSO_UMBRAL_CORR)

cat("   Preparando recipe...\n")
tic("prep recipe")
recipe_prepped <- prep(recipe_lasso_glm, training = df_recipe)
toc()
cat("   [✅] Recipe preparado\n")

bake_matrix <- function(recipe, df) {
  bake(recipe, new_data = df, composition = "matrix") %>%
    { .[, colnames(.) != "formalidad_bin", drop = FALSE] }
}

X_train <- bake_matrix(recipe_prepped, df_recipe)
y_train <- df_train$formalidad_bin
w_train <- df_train$pondera / mean(df_train$pondera)

X_test  <- bake_matrix(recipe_prepped, df_test_recipe)
y_test  <- df_test$formalidad_bin
w_test  <- df_test$pondera / mean(df_test$pondera)

cat(sprintf("   X_train: %s × %s | X_test: %s × %s\n",
            format(nrow(X_train), big.mark = ","), ncol(X_train),
            format(nrow(X_test),  big.mark = ","), ncol(X_test)))

pf <- rep(1, ncol(X_train))
theta_cols <- colnames(X_train) %in% c("theta_A_mA", "theta_B_mA")
pf[theta_cols] <- 0

cat(sprintf("   penalty.factor=0: %s\n",
            paste(colnames(X_train)[theta_cols], collapse = ", ")))
if (THETA_EN_MODELO) {
  if (sum(theta_cols) == 0) {
    warning("⚠️  theta_A_mA / theta_B_mA NO encontradas en X_train. Verificar recipe.")
  }
} else {
  # D-094 (subcorrida N): sin factores latentes, ningún θ puede llegar a la matriz del LASSO
  e07f_n_theta_X <- sum(grepl("^theta_", colnames(X_train)))
  hard_stop(e07f_n_theta_X == 0L,
            "e07f: con REPRO_SIN_FACTORES=1 llegó una columna θ a X_train (D-094)",
            id = "F-SIN-THETA", valor = e07f_n_theta_X, umbral = 0L,
            metrica = "columnas theta_* en X_train del modelo sin factores", universo = "matriz de entrenamiento del LASSO",
            n = ncol(X_train))
}

rm(df_recipe, df_test_recipe)
gc(verbose = FALSE)


# 🪫 4. LASSO con cross-validation (folds por cluster codusu) ------------------

cat("\n── 4. LASSO CV (folds por hogar) ───────────────────────────────────\n")

set.seed(SEED_GLOBAL)
cluster_ids     <- unique(df_train$codusu)
n_clusters      <- length(cluster_ids)

fold_asignacion <- tibble(
  codusu = cluster_ids,
  fold   = sample(rep(seq_len(LASSO_N_FOLDS), length.out = n_clusters))
)
foldid_vec <- tibble(codusu = df_train$codusu) %>%
  left_join(fold_asignacion, by = "codusu") %>%
  pull(fold)

hard_stop(length(foldid_vec) == nrow(X_train),
          "foldid_vec y X_train tienen distinto número de filas.")

cat(sprintf("   Clusters únicos: %s | Tamaño medio: %.2f obs\n",
            format(n_clusters, big.mark = ","), nrow(df_train) / n_clusters))
cat(sprintf("   Cores: %d\n", N_CORES))

cl <- makeCluster(N_CORES)
registerDoParallel(cl)
cat("   Cluster activado. Corriendo cv.glmnet (binomial)...\n")

tic("cv.glmnet")
cv_fit <- cv.glmnet(
  x              = X_train,
  y              = y_train,
  weights        = w_train,
  alpha          = 1,
  family         = "binomial",
  penalty.factor = pf,
  type.measure   = "auc",
  foldid         = foldid_vec,
  parallel       = TRUE
)
stopCluster(cl)
toc()

lambda_1se <- cv_fit$lambda.1se
lambda_min <- cv_fit$lambda.min

cat(sprintf("   λ.min:  %.6f | AUC CV: %.4f\n",
            lambda_min, max(cv_fit$cvm)))
cat(sprintf("   λ.1se:  %.6f | AUC CV: %.4f\n",
            lambda_1se, cv_fit$cvm[cv_fit$lambda == lambda_1se]))

coef_1se <- coef(cv_fit, s = "lambda.1se")
vars_sel  <- data.frame(
  variable    = rownames(coef_1se),
  coeficiente = as.vector(coef_1se)
) %>%
  filter(variable != "(Intercept)", coeficiente != 0) %>%
  arrange(desc(abs(coeficiente)))

coef_min <- coef(cv_fit, s = "lambda.min")
vars_sel_min <- data.frame(
  variable    = rownames(coef_min),
  coeficiente = as.vector(coef_min)
) %>%
  filter(variable != "(Intercept)", coeficiente != 0) %>%
  arrange(desc(abs(coeficiente)))

cat(sprintf("\n   Variables seleccionadas (λ.1se): %d\n", nrow(vars_sel)))
cat(sprintf("   Variables seleccionadas (λ.min): %d\n",   nrow(vars_sel_min)))
cat(sprintf("   theta_A_mA: %s | theta_B_mA: %s\n",
            if ("theta_A_mA" %in% vars_sel$variable) "[✅] SÍ" else "[❌] NO",
            if ("theta_B_mA" %in% vars_sel$variable) "[✅] SÍ" else "[❌] NO"))


# 🪫 5. Evaluación en test set -------------------------------------------------

cat("\n── 5. Evaluación en test ────────────────────────────────────────────\n")

# GLM binomial: predict con type = "response" entrega probabilidades en [0,1]
pred_raw  <- as.vector(predict(cv_fit, newx = X_test, s = "lambda.1se",
                               type = "response"))
pred_clip <- pmax(0, pmin(1, pred_raw))   # por construcción debería ser innecesario
pct_fuera <- mean(pred_raw < 0 | pred_raw > 1) * 100

informe("I-FUERA-01", pct_fuera, "predicciones del GLM fuera de [0,1] (%; 0 por construcción)", "muestra de prueba", n = length(pred_raw))

# Referencia LPM: 6.18% fuera de [0,1] → GLM debería ser ~0%
cat(sprintf("   GLM: %.2f%% fuera de [0,1]\n", pct_fuera))

# pROC::roc() no tiene argumento weights: lo ignora, y el AUC es sin ponderar (D-084).
roc_obj <- roc(response  = y_test,
               predictor = pred_clip,
               weights   = w_test,
               quiet     = TRUE)
auc_val  <- as.numeric(auc(roc_obj))

youden <- coords(roc_obj, "best", best.method = "youden", ret = "all")
umbral  <- youden$threshold[1]

cat(sprintf("   AUC (test, sin ponderar): %.4f\n", auc_val))
cat(sprintf("   Umbral Youden:         %.4f\n", umbral))

control("A-AUC", auc_val, AUC_MINIMO_ACEPTACION, ">=", "AUC-ROC de prueba (sin ponderar)", "muestra de prueba", n = length(y_test))

pred_clase <- as.integer(pred_clip >= umbral)
cm   <- table(Real = y_test, Predicho = pred_clase)
acc  <- sum(diag(cm)) / sum(cm)
sens <- if (nrow(cm) >= 2 && ncol(cm) >= 2) cm[2, 2] / sum(cm[2, ]) else NA_real_
esp  <- if (nrow(cm) >= 2 && ncol(cm) >= 2) cm[1, 1] / sum(cm[1, ]) else NA_real_

cat("\n   Matriz de confusión:\n")
print(cm)
cat(sprintf("   Accuracy:              %.4f\n", acc))
cat(sprintf("   Sensibilidad (formal): %.4f\n", sens))
cat(sprintf("   Especificidad:         %.4f\n", esp))


# 🪫 6. Bootstrap Nivel B (200 iteraciones) ------------------------------------

cat("\n── 6. Bootstrap Nivel B (200 iter) ─────────────────────────────────\n")

N_BOOT       <- LASSO_N_BOOT
N_CORES_BOOT <- min(N_CORES, 15L)
cat(sprintf("   Cores para bootstrap: %d\n", N_CORES_BOOT))

# D-045: bootstrap por conglomerado de hogar (codusu), como declara el cap. 9.
# Cada réplica remuestrea hogares con reposición y toma todas sus filas; λ sigue
# fija en lambda.1se. Hasta D-045 se remuestreaban personas (sample(nrow(X_train))),
# lo que trata como independientes a los miembros de un mismo hogar.
idx_hogar_boot <- split(seq_len(nrow(X_train)), df_train$codusu)
hard_stop(sum(lengths(idx_hogar_boot)) == nrow(X_train),
          "Bootstrap por hogar: codusu con NA o desalineado con X_train.")
cat(sprintf("   Bootstrap por hogar: %s conglomerados (codusu) | %s filas\n",
            format(length(idx_hogar_boot), big.mark = ","),
            format(nrow(X_train), big.mark = ",")))

cl_boot <- makeCluster(N_CORES_BOOT)
registerDoParallel(cl_boot)
clusterExport(cl_boot,
              c("X_train", "y_train", "w_train", "pf", "idx_hogar_boot",
                "lambda_1se", "X_test", "y_test", "w_test"),
              envir = environment())

tic("Bootstrap")
boot_results <- foreach(
  i              = seq_len(N_BOOT),
  .packages      = c("glmnet", "pROC"),
  .combine       = "rbind",
  .errorhandling = "remove"
) %dopar% {
  set.seed(i)
  idx_b  <- unlist(idx_hogar_boot[sample(length(idx_hogar_boot), replace = TRUE)],
                   use.names = FALSE)
  X_b    <- X_train[idx_b, ]
  y_b    <- y_train[idx_b]
  w_b    <- w_train[idx_b]

  fit_b  <- glmnet(X_b, y_b, weights = w_b,
                   alpha = 1, family = "binomial",
                   penalty.factor = pf, lambda = lambda_1se)

  coef_b <- as.vector(coef(fit_b, s = lambda_1se))
  names(coef_b) <- rownames(coef(fit_b))

  # GLM binomial: predict type = "response" ya en [0,1]
  pred_b <- as.vector(predict(fit_b, newx = X_test, s = lambda_1se,
                              type = "response"))
  auc_b  <- tryCatch(
    as.numeric(auc(roc(y_test, pred_b, weights = w_test, quiet = TRUE))),
    error = function(e) NA_real_
  )

  c(coef_b, auc_boot = auc_b)
}
stopCluster(cl_boot)
toc()

cat(sprintf("   Iteraciones completadas: %d / %d\n", nrow(boot_results), N_BOOT))
hard_stop(nrow(boot_results) == N_BOOT && !anyNA(boot_results[, "auc_boot"]),
          "D-066: bootstrap incompleto o con réplicas fallidas (ninguna se descarta en silencio)")

auc_boot_vec <- boot_results[, "auc_boot"]
coef_boot    <- boot_results[, colnames(boot_results) != "auc_boot", drop = FALSE]

boot_summary <- data.frame(
  variable          = colnames(coef_boot),
  seleccion_pct     = apply(coef_boot, 2, function(x) mean(x != 0) * 100),
  coef_media_global = apply(coef_boot, 2, mean),
  coef_media_cond   = apply(coef_boot, 2, function(x) {
    x_nz <- x[x != 0]; if (length(x_nz) == 0) NA_real_ else mean(x_nz)
  }),
  coef_sd      = apply(coef_boot, 2, sd),
  coef_ic_low  = apply(coef_boot, 2, quantile, probs = 0.025),
  coef_ic_high = apply(coef_boot, 2, quantile, probs = 0.975),
  row.names    = NULL
) %>%
  filter(variable != "(Intercept)") %>%
  arrange(desc(seleccion_pct))

auc_boot_summ <- list(
  media   = mean(auc_boot_vec, na.rm = TRUE),
  sd      = sd(auc_boot_vec,   na.rm = TRUE),
  ic_low  = quantile(auc_boot_vec, 0.025, na.rm = TRUE),
  ic_high = quantile(auc_boot_vec, 0.975, na.rm = TRUE)
)

vars_estables <- boot_summary %>% filter(seleccion_pct >= LASSO_PCT_ESTABLE)

cat(sprintf("   AUC bootstrap: %.4f [IC95: %.4f – %.4f]\n",
            auc_boot_summ$media, auc_boot_summ$ic_low, auc_boot_summ$ic_high))
cat(sprintf("   Variables estables (≥80%%): %d\n", nrow(vars_estables)))

for (th in c("theta_A_mA", "theta_B_mA")) {
  fila <- boot_summary %>% filter(variable == th)
  if (nrow(fila) > 0) {
    cat(sprintf("   %s: %.1f%% bootstraps | β medio cond=%.4f\n",
                th, fila$seleccion_pct, fila$coef_media_cond))
  }
}

# ── 6b. Bootstrap del posterior (D-105, DP-10 y DP-11) ──────────────────────────
# Con AJUSTE_PROYECCION "posterior" y solo en la corrida principal (la que lee e09d; las subcorridas
# B, T5, H y de ventana no corren e09d): en cada réplica, el posterior (glm binomial sin pesos) sobre
# el soporte del LASSO de esa réplica, las columnas con coeficiente distinto de cero en coef_boot[i, ]
# (λ 1se fijo), igual que el estimador puntual de e07g. Bucle aparte con su propio cluster: el del
# penalizado y coef_boot no se tocan. Los índices se regeneran con el mismo idx_hogar_boot, set.seed(i)
# y el mismo sample(), sin otro sorteo antes; el freno de completitud de arriba asegura que la fila i
# de coef_boot es la réplica i. La réplica 1 vuelve a ajustar además el glmnet, que tiene que
# reproducir coef_boot[1, ] (prueba de que los índices son los mismos).
# Un coeficiente NA (columna constante o colineal en ese remuestreo) se guarda como cero, como lo trata
# predict.glm, con su cantidad aparte (DP-11). Una réplica cuyo ajuste da error devuelve una fila
# marcada (coeficientes NA, converged FALSE), no desaparece; e09d la cuenta entre las que no convergen.
e07f_boot_post <- AJUSTE_PROYECCION == "posterior" && CORRIDA_PRINCIPAL
if (e07f_boot_post) {
  cat("\n── 6b. Bootstrap del posterior (D-105, DP-10) ──────────────────────\n")
  cl_post <- makeCluster(N_CORES_BOOT)
  registerDoParallel(cl_post)
  clusterExport(cl_post,
                c("X_train", "y_train", "w_train", "pf", "idx_hogar_boot",
                  "lambda_1se", "coef_boot", "POST_MAXIT"),
                envir = environment())

  tic("Bootstrap posterior")
  e07f_res_post <- foreach(
    i         = seq_len(N_BOOT),
    .packages = "glmnet"
  ) %dopar% {
    set.seed(i)
    idx_b  <- unlist(idx_hogar_boot[sample(length(idx_hogar_boot), replace = TRUE)],
                     use.names = FALSE)

    # Réplica 1: el glmnet del bucle penalizado, con los mismos índices, para el freno de DP-10
    coef_glmnet_b <- NULL
    if (i == 1L) {
      X_b    <- X_train[idx_b, ]
      y_b    <- y_train[idx_b]
      w_b    <- w_train[idx_b]
      fit_b  <- glmnet(X_b, y_b, weights = w_b,
                       alpha = 1, family = "binomial",
                       penalty.factor = pf, lambda = lambda_1se)
      coef_glmnet_b <- as.vector(coef(fit_b, s = lambda_1se))
      names(coef_glmnet_b) <- rownames(coef(fit_b))
      rm(X_b, y_b, w_b, fit_b)
    }

    beta_lasso_b <- coef_boot[i, ]
    soporte_b    <- setdiff(names(beta_lasso_b)[beta_lasso_b != 0], "(Intercept)")
    coef_post_b  <- rep(NA_real_, length(beta_lasso_b))
    names(coef_post_b) <- names(beta_lasso_b)

    # El error del ajuste queda en la fila (no se descarta en silencio, DP-10)
    fit_post_b <- tryCatch(
      glm.fit(x = cbind("(Intercept)" = 1, X_train[idx_b, soporte_b, drop = FALSE]),
              y = y_train[idx_b], family = binomial(),
              control = glm.control(maxit = POST_MAXIT)),
      error = function(e) e
    )
    if (inherits(fit_post_b, "error")) {
      return(list(replica = i, coef = coef_post_b, converged = FALSE, iter = NA_integer_,
                  n_coef_na = NA_integer_, beta_max_abs = NA_real_, error = TRUE,
                  mensaje_error = conditionMessage(fit_post_b), coef_glmnet = coef_glmnet_b))
    }
    est_b <- fit_post_b$coefficients
    coef_post_b[] <- 0
    coef_post_b[names(est_b)] <- ifelse(is.na(est_b), 0, est_b)
    list(replica      = i,
         coef         = coef_post_b,
         converged    = isTRUE(fit_post_b$converged),
         iter         = as.integer(fit_post_b$iter),
         n_coef_na    = sum(is.na(est_b)),
         beta_max_abs = max(abs(coef_post_b[names(coef_post_b) != "(Intercept)"])),
         error        = FALSE,
         mensaje_error = NA_character_,
         coef_glmnet  = coef_glmnet_b)
  }
  stopCluster(cl_post)
  toc()

  hard_stop(length(e07f_res_post) == N_BOOT &&
              identical(vapply(e07f_res_post, `[[`, integer(1), "replica"), seq_len(N_BOOT)),
            "e07f: el bootstrap del posterior no devolvió todas las réplicas en orden (D-105, DP-10)")

  # Freno de DP-10: la réplica 1 regenerada reproduce coef_boot[1, ] con glmnet
  e07f_glmnet_r1 <- e07f_res_post[[1]]$coef_glmnet
  hard_stop(!is.null(e07f_glmnet_r1) && setequal(names(e07f_glmnet_r1), colnames(coef_boot)),
            "e07f: la réplica 1 del bootstrap del posterior no trae los coeficientes del glmnet con los nombres de coef_boot")
  e07f_dif_r1 <- max(abs(e07f_glmnet_r1[colnames(coef_boot)] - coef_boot[1, ]))
  cat(sprintf("   Réplica 1 regenerada: diferencia máxima con coef_boot[1, ] = %.3g (tolerancia %.3g)\n",
              e07f_dif_r1, TOL_POST_BOOT_REPLICA))
  hard_stop(e07f_dif_r1 <= TOL_POST_BOOT_REPLICA,
            sprintf(paste("e07f: la réplica 1 regenerada no reproduce coef_boot[1, ] (diferencia %.3g > %.3g):",
                          "los índices del bootstrap del posterior no son los del penalizado (D-105, DP-10)"),
                    e07f_dif_r1, TOL_POST_BOOT_REPLICA))

  e07f_coef_post_boot <- do.call(rbind, lapply(e07f_res_post, `[[`, "coef"))
  colnames(e07f_coef_post_boot) <- colnames(coef_boot)
  e07f_replicas_post <- data.frame(
    replica       = vapply(e07f_res_post, `[[`, integer(1),   "replica"),
    converged     = vapply(e07f_res_post, `[[`, logical(1),   "converged"),
    iter          = vapply(e07f_res_post, `[[`, integer(1),   "iter"),
    n_coef_na     = vapply(e07f_res_post, `[[`, integer(1),   "n_coef_na"),
    beta_max_abs  = vapply(e07f_res_post, `[[`, numeric(1),   "beta_max_abs"),
    error         = vapply(e07f_res_post, `[[`, logical(1),   "error"),
    mensaje_error = vapply(e07f_res_post, `[[`, character(1), "mensaje_error"),
    stringsAsFactors = FALSE
  )
  hard_stop(!anyNA(e07f_coef_post_boot[!e07f_replicas_post$error, , drop = FALSE]),
            "e07f: hay réplicas del posterior sin error con coeficientes NA después de ponerlos en cero")
  rm(e07f_res_post)

  cat(sprintf("   Réplicas del posterior: %d | no convergieron: %d | con error: %d | con coeficientes NA: %d\n",
              N_BOOT, sum(!e07f_replicas_post$converged), sum(e07f_replicas_post$error),
              sum(e07f_replicas_post$n_coef_na > 0, na.rm = TRUE)))
}


# 🪫 7. Outputs ----------------------------------------------------------------

cat("\n── 7. Guardando outputs ─────────────────────────────────────────────\n")

# Matriz completa de coeficientes bootstrap (para bandas de incertidumbre A2)
path_coef_boot <- file.path(DIR_MODELOS, paste0("e07f_coef_boot_", SUFIJO_MODELO_GLM, ".rds"))
saveRDS(coef_boot, path_coef_boot)
cat(sprintf("   [✅] %s (%d draws × %d coefs)\n",
            basename(path_coef_boot), nrow(coef_boot), ncol(coef_boot)))

# D-105 (DP-10): el bootstrap del posterior, archivo nuevo, solo cuando se calculó (DP-3)
if (e07f_boot_post) {
  path_coef_boot_post <- PATH_07F_COEF_BOOT_POST   # config §12 (D-106)
  saveRDS(list(
    script        = "e07f_lasso_GLM.R",
    sufijo_modelo = SUFIJO_MODELO_GLM,
    ajuste        = "posterior: glm.fit binomial sin pesos sobre el soporte del LASSO de cada réplica (D-105, DP-10)",
    lambda_1se    = lambda_1se,
    maxit         = POST_MAXIT,
    n_boot        = N_BOOT,
    coef          = e07f_coef_post_boot,      # réplicas × coeficientes; cero fuera del soporte y en los NA; NA en las filas con error
    replicas      = e07f_replicas_post,       # converged, iter, n_coef_na, beta_max_abs, error y su mensaje, por réplica
    dif_replica_1 = e07f_dif_r1               # glmnet de la réplica 1 regenerada contra coef_boot[1, ]
  ), path_coef_boot_post)
  cat(sprintf("   [✅] %s (%d réplicas × %d coefs)\n",
              basename(path_coef_boot_post), nrow(e07f_coef_post_boot), ncol(e07f_coef_post_boot)))
}

saveRDS(cv_fit,        PATH_07_MODELO_GLM)
cat(sprintf("   [✅] %s\n", basename(PATH_07_MODELO_GLM)))

saveRDS(recipe_prepped, PATH_07_RECIPE_GLM)
cat(sprintf("   [✅] %s\n", basename(PATH_07_RECIPE_GLM)))

# D-052: artefacto de partición, compartido por la etapa de selección de θ (e07r,
# que compara el GLM con los θ de A y de B sobre las mismas observaciones de
# prueba) y el contraste con random forest (e09o, que entrena sobre la misma
# muestra y las mismas columnas). Claves, hogar y período de cada fila, las
# matrices ya pasadas por la receta, la variable de resultado, los pesos y la
# predicción de prueba del modelo de producción (lambda.1se). Misma estructura
# que el 07a_particion_GLM4T.rds del paper.
particion_glm <- list(
  script        = "e07f_lasso_GLM.R",
  sufijo_modelo = SUFIJO_MODELO_GLM,
  modelo_theta  = MODELO_HETEROFACTOR,
  semilla       = SEED_GLOBAL,
  claves_train  = df_train %>% select(id_individuo_hist, periodo_id, codusu),
  claves_test   = df_test  %>% select(id_individuo_hist, periodo_id, codusu),
  X_train       = X_train,
  X_test        = X_test,
  y_train       = y_train,
  y_test        = y_test,
  w_train       = w_train,
  w_test        = w_test,
  pondera_train = df_train$pondera,
  pondera_test  = df_test$pondera,
  periodo_train = df_train$periodo_id,
  periodo_test  = df_test$periodo_id,
  lambda_1se    = lambda_1se,
  pred_test     = pred_clip,
  auc_test      = auc_val
)
saveRDS(particion_glm, PATH_07_PARTICION_GLM)
cat(sprintf("   [✅] %s (train %s | test %s | %d columnas)\n", basename(PATH_07_PARTICION_GLM),
            format(nrow(X_train), big.mark = ","), format(nrow(X_test), big.mark = ","),
            ncol(X_train)))
rm(particion_glm)

path_vars_csv <- file.path(DIR_REPORTES, paste0("e07f_vars_sel_", SUFIJO_MODELO_GLM, ".csv"))
vars_sel_export <- vars_sel %>%
  left_join(
    boot_summary %>%
      select(variable, seleccion_pct, coef_media_cond, coef_ic_low, coef_ic_high),
    by = "variable"
  ) %>%
  arrange(desc(abs(coeficiente)))
write_csv(vars_sel_export, path_vars_csv)
cat(sprintf("   [✅] %s\n", basename(path_vars_csv)))

contrato_07a <- list(
  script        = "e07f_lasso_GLM.R",
  sufijo_modelo = SUFIJO_MODELO_GLM,
  fecha         = Sys.time(),
  input_panel   = basename(PATH_06_THETA),
  input_hetero  = basename(PATH_06_MODELO_HETERO),
  # Universo
  n_train             = nrow(df_train),
  n_test              = nrow(df_test),
  pct_formal_train    = mean(df_train$formalidad_bin),
  n_clusters_train    = n_clusters,
  tam_medio_cluster   = nrow(df_train) / n_clusters,
  cobertura_theta_pct = pct_tA,
  # Modelo
  lambda_1se          = lambda_1se,
  lambda_min          = lambda_min,
  n_vars_candidatas   = ncol(X_train),
  n_vars_sel_1se      = nrow(vars_sel),
  n_vars_sel_min      = nrow(vars_sel_min),
  # θ
  theta_A_mA_seleccionado = "theta_A_mA" %in% vars_sel$variable,
  theta_B_mA_seleccionado = "theta_B_mA" %in% vars_sel$variable,
  penalty_factor_theta    = if (THETA_EN_MODELO) 0 else NA_real_,   # D-094: sin θ no hay penalty.factor de θ
  # Performance
  auc_test          = auc_val,
  umbral_youden     = umbral,
  accuracy          = acc,
  sensibilidad      = sens,
  especificidad     = esp,
  pct_pred_fuera_01 = pct_fuera,
  # Bootstrap
  n_boot             = nrow(boot_results),
  auc_boot           = auc_boot_summ,
  n_vars_estables_80 = nrow(vars_estables),
  boot_summary       = boot_summary,
  # CV
  cv_foldid_por_cluster = TRUE,
  n_folds               = LASSO_N_FOLDS,
  type_measure          = "auc",
  family                = "binomial",
  # Decisiones de diseño
  ingreso_excluido      = TRUE,
  horas_trabajadas_incl = "horas_trabajadas" %in% VARS_MODELO_07a,
  emparejamiento_var    = "emparejamiento_selectivo",
  vars_seleccionadas    = vars_sel$variable,
  # D-052: artefacto de partición (rdos/modelos), que leen e07r y e09o
  particion             = basename(PATH_07_PARTICION_GLM),
  # D-105 (DP-4): rastro del ajuste, en los dos modos
  ajuste_proyeccion     = AJUSTE_PROYECCION
)
# D-105 (DP-3, DP-10): campos que solo tienen sentido con el bootstrap del posterior
if (e07f_boot_post) {
  contrato_07a$boot_post                 <- basename(path_coef_boot_post)
  contrato_07a$n_boot_post               <- nrow(e07f_replicas_post)
  contrato_07a$n_boot_post_no_convergio  <- sum(!e07f_replicas_post$converged)
  contrato_07a$n_boot_post_error         <- sum(e07f_replicas_post$error)
  contrato_07a$n_boot_post_con_coef_na   <- sum(e07f_replicas_post$n_coef_na > 0, na.rm = TRUE)
  contrato_07a$boot_post_dif_replica_1   <- e07f_dif_r1
}
if (!THETA_EN_MODELO) contrato_07a$theta_en_modelo <- FALSE   # D-094: solo en la subcorrida N (la canónica no cambia)
# D-097: solo en la variante sin una candidata (subcorrida SE), las listas con que se seleccionó
if (length(VARS_EXCLUIDAS_07F)) {
  contrato_07a$candidatas           <- setdiff(VARS_MODELO_07a, VARS_META_LASSO)   # nombres que entraron a la receta
  contrato_07a$candidatas_excluidas <- VARS_EXCLUIDAS_07F
}
saveRDS(contrato_07a, PATH_07_CONTRATO_GLM)
cat(sprintf("   [✅] %s\n", basename(PATH_07_CONTRATO_GLM)))


# 📑 Checklist -----------------------------------------------------------------

end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "mins"))

cat("\n═══════════════════════════════════════════════════════════════════\n")
cat("  📋 RESUMEN SCRIPT 07a — LASSO GLM\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  Sufijo modelo:        %s\n",   SUFIJO_MODELO_GLM))
cat(sprintf("  N training:           %s\n",   format(nrow(df_train), big.mark = ",")))
cat(sprintf("  N test:               %s\n",   format(nrow(df_test),  big.mark = ",")))
cat(sprintf("  Variables candidatas: %d\n",   ncol(X_train)))
cat(sprintf("  Vars sel (λ.1se):     %d\n",   nrow(vars_sel)))
cat(sprintf("  Vars sel (λ.min):     %d\n",   nrow(vars_sel_min)))
cat(sprintf("  Vars estables (≥80%%): %d\n",  nrow(vars_estables)))
cat(sprintf("  AUC test:             %.4f\n", auc_val))
cat(sprintf("  AUC boot [IC95]:      %.4f [%.4f – %.4f]\n",
            auc_boot_summ$media, auc_boot_summ$ic_low, auc_boot_summ$ic_high))
cat(sprintf("  λ.1se:                %.6f\n", lambda_1se))
cat(sprintf("  θ_A_mA:               %s\n",
            if ("theta_A_mA" %in% vars_sel$variable) "[✅] SÍ" else "[❌] NO"))
cat(sprintf("  θ_B_mA:               %s\n",
            if ("theta_B_mA" %in% vars_sel$variable) "[✅] SÍ" else "[❌] NO"))
cat(sprintf("  Pred. fuera [0,1]:    %.2f%% (binomial: 0%% por construcción)\n", pct_fuera))
cat(sprintf("  Bootstrap:            %d/%d iter\n", nrow(boot_results), N_BOOT))
cat(sprintf("  Tiempo total:         %.1f minutos\n", elapsed))
cat("\n  Top 10 variables por |coeficiente| (log-odds):\n")
print(head(vars_sel %>% select(variable, coeficiente), 10), row.names = FALSE)
cat("\n  📑 CHECKLIST DE SALIDAS:\n")
cat(sprintf("  [%s] Modelo LASSO:  %s\n",
            if (file.exists(PATH_07_MODELO_GLM)) "✅" else "❌",
            basename(PATH_07_MODELO_GLM)))
cat(sprintf("  [%s] Recipe:        %s\n",
            if (file.exists(PATH_07_RECIPE_GLM)) "✅" else "❌",
            basename(PATH_07_RECIPE_GLM)))
cat(sprintf("  [%s] CSV vars sel:  %s\n",
            if (file.exists(path_vars_csv)) "✅" else "❌",
            basename(path_vars_csv)))
cat(sprintf("  [%s] Contrato 07a:  %s\n",
            if (file.exists(PATH_07_CONTRATO_GLM)) "✅" else "❌",
            basename(PATH_07_CONTRATO_GLM)))
if (e07f_boot_post) {   # D-105 (DP-10)
  cat(sprintf("  [%s] Boot posterior: %s\n",
              if (file.exists(path_coef_boot_post)) "✅" else "❌",
              basename(path_coef_boot_post)))
}
cat("═══════════════════════════════════════════════════════════════════\n")

rm(df_train, df_test, X_train, X_test, y_train, y_test,
   w_train, w_test, coef_boot, boot_results)
gc(verbose = FALSE)

toc()
cat("\n✅ e07f GLM completado exitosamente\n")
