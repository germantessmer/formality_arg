# 🌟 e07m_lasso_tiempo_SLS.R 🌟 ####
# CAPA 4 — MODELADO SLS | Test de neutralidad temporal
#
# OBJETIVO: Demostrar que los efectos temporales son neutros sobre formalidad
#           una vez controladas las covariables estructurales del modelo base.
#           Se testean dos formas de temporalidad residual:
#             - periodo_num (numérico): tendencia lineal
#             - anio (factor):          efectos fijos anuales
#           NOTA: trimestre ya está en el modelo base (07a) como regresor
#           estacional — no se testea aquí para evitar redundancia.
#           Todas con penalty.factor = 1 (el LASSO decide libremente).
#           Si quedan en 0 o con selección bootstrap < 10% → neutralidad temporal.
#
# DISEÑO:   Script auxiliar de robustez. NO reemplaza al modelo base (07b).
#           Justifica la ausencia de dummies de período en 07b.
#
#           NOTA SLS: El test temporal se realiza sobre df_train COMPLETO
#           (no sobre κ̂γ). Esto es correcto porque el objetivo es evaluar
#           si el modelo LASSO gaussian seleccionaría variables temporales
#           antes del recorte iterativo. El κ̂γ se define con el modelo base
#           sin interacciones temporales.
#
# INPUT:    PATH_06_THETA, PATH_06_MODELO_HETERO,
#           PATH_07A_CONTRATO_SLS (n_train/n_test),
#           PATH_07B_CONTRATO_SLS (auc_roc base para delta_auc)
# OUTPUTS:  PATH_07C_CONTRATO_SLS (.rds)
#           rdos/reportes/e07m_tabla_temporal_SLS3T.csv
#
# LECCIONES APLICADAS:
#   25 — train_raw canónico con los 3 filtros exactos de 07a
#   26 — MCC con as.numeric() (no aplica en 07c, no hay OLS)
#   27 — col.names = FALSE en write.table con append
#   67 — SLS = Sequential Least Squares; recipe LPM reutilizable
#   68 — AUC base SLS viene de c07b$auc_roc (= 0.8651)
#   71 — PATH_07A_CONTRATO_SLS es alias de PATH_07_CONTRATO_SLS en parametros.R
#
# AUTOR: Proyecto EPH Formalidad | FECHA: 2026-03-07

# 📚 Librerias -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(recipes)
  library(glmnet)
  library(pROC)
  library(doParallel)
  library(foreach)
  library(tictoc)
})

# 🔧 Cargar configuracion y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e07m SLS completo")
start_time <- Sys.time()

cat("═══════════════════════════════════════════════════════════════════\n")
cat("  🌟 SCRIPT 07c — TEST DE NEUTRALIDAD TEMPORAL (SLS)\n")
cat("  Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("═══════════════════════════════════════════════════════════════════\n\n")
cat("  DISEÑO: modelo base SLS 07b + periodo_num / anio (trimestre ya en base)\n")
cat("          penalty.factor = 1 para vars temporales\n")
cat("          penalty.factor = 0 para theta_A_mA / theta_B_mA\n")
cat("          Test sobre df_train completo (no sobre κ̂γ)\n\n")

set.seed(SEED_GLOBAL)

# 🪫 1. Carga de datos y θ (patron canonico) -----------------------------------
cat("── FASE 1: Carga de datos ──────────────────────────────────────────\n")

# Cargar θ (patrón canónico — igual en todos los scripts downstream)
modelo_hetero <- readRDS(PATH_06_MODELO_HETERO)
# D-046: el modelo cuyos θ se usan lo fija MODELO_HETEROFACTOR (parametros.R):
# "A" en la corrida canónica, "B" en la subcorrida 01_subcorrida_B.R.
theta_data_mA <- modelo_hetero[[paste0("modelo_", MODELO_HETEROFACTOR)]]$theta_data %>%
  rename(theta_A_mA = theta_A, theta_B_mA = theta_B) %>%
  select(id_individuo_hist, periodo_id, theta_A_mA, theta_B_mA)

panel <- readRDS(PATH_06_THETA) %>%
  left_join(theta_data_mA,
            by = c("id_individuo_hist", "periodo_id"),
            relationship = "many-to-one")

cat("Panel cargado:", format(nrow(panel), big.mark = ","), "obs ×",
    ncol(panel), "vars\n")
cat("Cobertura theta_A_mA:",
    format(sum(!is.na(panel$theta_A_mA)), big.mark = ","),
    sprintf("(%.1f%%)\n\n", mean(!is.na(panel$theta_A_mA)) * 100))

# Verificar que las variables temporales existen
# trimestre ya está en modelo base 07a como regresor estacional — no redundar aquí
vars_temp_raw <- c("periodo_num", "anio")
vars_faltantes_temp <- setdiff(vars_temp_raw, names(panel))
if (length(vars_faltantes_temp) > 0) {
  stop("Variables temporales faltantes en el panel: ",
       paste(vars_faltantes_temp, collapse = ", "))
}
cat("  [✅] Variables temporales encontradas:",
    paste(vars_temp_raw, collapse = ", "), "\n\n")

# Cargar contrato_07a SLS para verificación del split (lección 71)
contrato_07a_sls <- readRDS(PATH_07A_CONTRATO_SLS)
cat("  Contrato 07a SLS cargado | n_train:",
    format(contrato_07a_sls$n_train, big.mark = ","),
    "| n_test:", format(contrato_07a_sls$n_test, big.mark = ","), "\n")

# Cargar contrato_07b SLS para referencia AUC base (lección 68)
contrato_07b_sls <- readRDS(PATH_07B_CONTRATO_SLS)
auc_base_07b     <- contrato_07b_sls$auc_roc   # 0.8651
cat("  Contrato 07b SLS cargado | AUC base (κ̂γ):",
    round(auc_base_07b, 4), "\n\n")

# 🪫 2. train_raw canonico (leccion 25) + split 80/20 --------------------------
cat("── FASE 2: train_raw canónico + split 80/20 ────────────────────────\n")

# VARS_BASE: idéntico al modelo SLS 07a/07b
VARS_BASE <- c(VARS_META_LASSO, VARS_MODELO_TIEMPO)   # D-065: lista central (config/parametros.R)

# Variables temporales adicionales (se agregan sobre VARS_BASE)
VARS_MODELO <- c(VARS_BASE, vars_temp_raw)

vars_faltantes <- setdiff(VARS_MODELO, names(panel))
if (length(vars_faltantes) > 0) {
  stop("Variables faltantes en el panel: ",
       paste(vars_faltantes, collapse = ", "))
}
cat("  [✅] Todas las variables del modelo encontradas en el panel\n")

# train_raw canónico — 3 filtros exactos de 07a (lección 25)
train_raw <- panel %>%
  filter(
    condicion_actividad == "Ocupado",
    formalidad_empleo %in% c("Formal oficial", "Informal oficial"),
    periodo_id %in% TRIMESTRES_FORMALIDAD
  ) %>%
  mutate(
    formalidad_bin = as.integer(formalidad_empleo == "Formal oficial"),
    lugar_nacimiento = if ("lugar_nacimiento" %in% names(.)) {
      case_when(
        lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
        lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
        lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
        TRUE ~ lugar_nacimiento
      )
    } else { NA_character_ },
    # Vars temporales: anio como factor, periodo_num permanece numérico
    # trimestre ya viene como factor desde el panel (parte de VARS_BASE)
    anio      = factor(anio),
    trimestre = factor(trimestre)  # asegurar factor
  ) %>%
  select(all_of(c(VARS_MODELO, "formalidad_bin")))

cat("\n  Distribución temporal del universo de entrenamiento:\n")
print(train_raw %>% count(anio, trimestre) %>% arrange(anio, trimestre))

cat("\n  N universo:", format(nrow(train_raw), big.mark = ","), "\n")
cat("  Balance formalidad:",
    format(sum(train_raw$formalidad_bin), big.mark = ","), "formales /",
    format(sum(train_raw$formalidad_bin == 0), big.mark = ","), "informales\n")

# Split 80/20 estratificado — misma seed y lógica que SLS 07a
set.seed(SEED_GLOBAL)
idx_train <- c(
  sample(which(train_raw$formalidad_bin == 1),
         floor(LASSO_PROP_ENTRENAMIENTO * sum(train_raw$formalidad_bin == 1))),
  sample(which(train_raw$formalidad_bin == 0),
         floor(LASSO_PROP_ENTRENAMIENTO * sum(train_raw$formalidad_bin == 0)))
)
df_train <- train_raw[idx_train, ]
df_test  <- train_raw[-idx_train, ]

# Verificar consistencia con 07a SLS (lección 25)
stopifnot(
  "Split inconsistente con contrato_07a_sls" =
    nrow(df_train) == contrato_07a_sls$n_train &&
    nrow(df_test)  == contrato_07a_sls$n_test
)
cat("\n  [✅] Split verificado vs contrato_07a SLS:",
    format(nrow(df_train), big.mark = ","), "train /",
    format(nrow(df_test),  big.mark = ","), "test\n")

# 🪫 3. Recipe (base SLS 07a + vars temporales) --------------------------------
cat("\n── FASE 3: Recipe ──────────────────────────────────────────────────\n")

# NOTA: se construye un recipe propio (no se reutiliza PATH_07_RECIPE_SLS)
# porque ese recipe no contiene las variables temporales.

recipe_07c <- recipe(
    formalidad_bin ~ .,
    data = df_train %>% select(-pondera, -formalidad_empleo, -codusu)
  ) %>%

  # ── Limpieza de Ns/Nr y valores no informativos ─────────────────────────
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

  # ── Conversión, imputación, normalización ──────────────────────────────
  step_string2factor(all_nominal_predictors()) %>%
  step_impute_mode(all_nominal_predictors()) %>%
  step_impute_median(all_numeric_predictors(), -formalidad_bin) %>%
  step_normalize(all_numeric_predictors(), -formalidad_bin) %>%

  # ── Dummies ────────────────────────────────────────────────────────────
  step_dummy(all_nominal_predictors(), one_hot = FALSE) %>%

  # ── Eliminar varianza cero y colineales ────────────────────────────────
  # Proteger θ, temporales y edad/edad_cuadrado de step_corr
  step_zv(all_predictors()) %>%
  step_corr(
    all_numeric_predictors(),
    -any_of(c("theta_A_mA", "theta_B_mA",
              "edad", "edad_cuadrado",
              "periodo_num")),
    threshold = LASSO_UMBRAL_CORR
  )

cat("  Preparando recipe...")
recipe_prepped <- prep(
  recipe_07c,
  training = df_train %>% select(-pondera, -formalidad_empleo, -codusu)
)
cat(" listo\n")

# Matrices
X_train <- bake(recipe_prepped,
                new_data = df_train %>% select(-pondera, -formalidad_empleo, -codusu),
                composition = "matrix")
X_train <- X_train[, colnames(X_train) != "formalidad_bin"]

X_test  <- bake(recipe_prepped,
                new_data = df_test %>% select(-pondera, -formalidad_empleo, -codusu),
                composition = "matrix")
X_test  <- X_test[, colnames(X_test) != "formalidad_bin"]

y_train <- df_train$formalidad_bin
w_train <- df_train$pondera / mean(df_train$pondera)
y_test  <- df_test$formalidad_bin
w_test  <- df_test$pondera  / mean(df_test$pondera)

cat("  Dimensiones X_train:", nrow(X_train), "×", ncol(X_train), "\n")
cat("  Dimensiones X_test: ", nrow(X_test),  "×", ncol(X_test),  "\n")

# Identificar columnas temporales en X_train (después del recipe)
cols_temporales <- colnames(X_train)[
  grepl("^periodo_num$|^anio_", colnames(X_train))
]
cat("\n  Variables temporales en X_train (", length(cols_temporales), "):",
    paste(cols_temporales, collapse = ", "), "\n")

if (length(cols_temporales) == 0) {
  warning("Ninguna variable temporal sobrevivió al recipe (step_zv o step_corr las eliminó).",
          "\n  Esto puede ocurrir porque con solo 3 períodos hay colinealidad perfecta.",
          "\n  Se documentará neutralidad técnica en el contrato.")
}

# ── penalty.factor: 0 para θ, 1 para todo lo demás (incluye temporales) ────
pf <- rep(1, ncol(X_train))
theta_cols_idx <- colnames(X_train) %in% c("theta_A_mA", "theta_B_mA")
pf[theta_cols_idx] <- 0
cat("\n  penalty.factor = 0 para:",
    paste(colnames(X_train)[theta_cols_idx], collapse = ", "), "\n")
cat("  penalty.factor = 1 para vars temporales (regularización normal)\n")

# ── Folds CV por cluster (codusu) ─────────────────────────────────────────
cat("\n  Construyendo foldid por cluster (codusu)...\n")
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
cat(sprintf("  Clusters únicos: %s | Tamaño medio: %.1f obs/cluster\n",
            format(n_clusters, big.mark = ","), nrow(df_train) / n_clusters))
stopifnot(length(foldid_vec) == nrow(X_train))

# 🪫 4. LASSO CV (family = "gaussian" — igual que SLS 07a) ---------------------
cat("\n── FASE 4: LASSO CV (gaussian) ─────────────────────────────────────\n")

cl <- makeCluster(N_CORES)
registerDoParallel(cl)
cat("  Cluster activado:", N_CORES, "cores\n")

tic("cv.glmnet 07c SLS")
cv_fit_07c <- cv.glmnet(
  x              = X_train,
  y              = y_train,
  weights        = w_train,
  alpha          = 1,
  family         = "gaussian",      # SLS: OLS lineal, no binomial
  penalty.factor = pf,
  type.measure   = "mse",
  foldid         = foldid_vec,
  parallel       = TRUE
)
stopCluster(cl)
toc()

lambda_1se_07c <- cv_fit_07c$lambda.1se
lambda_min_07c <- cv_fit_07c$lambda.min

cat("\n  λ.min:", round(lambda_min_07c, 6),
    "| MSE CV:", round(min(cv_fit_07c$cvm), 4), "\n")
cat("  λ.1se:", round(lambda_1se_07c, 6),
    "| MSE CV:", round(cv_fit_07c$cvm[cv_fit_07c$lambda == lambda_1se_07c], 4), "\n")

# Coeficientes λ.1se
coef_1se_07c <- coef(cv_fit_07c, s = "lambda.1se")
vars_sel_07c <- data.frame(
  variable    = rownames(coef_1se_07c),
  coeficiente = as.vector(coef_1se_07c)
) %>%
  filter(variable != "(Intercept)", coeficiente != 0) %>%
  arrange(desc(abs(coeficiente)))

cat("\n  Variables seleccionadas (λ.1se):", nrow(vars_sel_07c), "\n")

# Coeficientes de las vars temporales en λ.1se
coef_temp_1se <- data.frame(
  variable    = rownames(coef_1se_07c),
  coeficiente = as.vector(coef_1se_07c)
) %>%
  filter(variable %in% cols_temporales) %>%
  arrange(variable)

cat("\n  Coeficientes temporales (λ.1se):\n")
if (nrow(coef_temp_1se) > 0) {
  print(coef_temp_1se)
} else {
  cat("  (ninguna variable temporal seleccionada en λ.1se)\n")
}

n_vars_temp_sel_1se <- sum(vars_sel_07c$variable %in% cols_temporales)
cat(sprintf("\n  Temporales seleccionadas en λ.1se: %d / %d\n",
            n_vars_temp_sel_1se, length(cols_temporales)))

# 🪫 5. Evaluacion en test -----------------------------------------------------
cat("\n── FASE 5: Evaluación en test ──────────────────────────────────────\n")

pred_raw_07c  <- as.vector(predict(cv_fit_07c, newx = X_test, s = "lambda.1se"))
pred_clip_07c <- pmax(0, pmin(1, pred_raw_07c))

pct_fuera_07c <- mean(pred_raw_07c < 0 | pred_raw_07c > 1) * 100
cat(sprintf("  Predicciones fuera de [0,1]: %.2f%%\n", pct_fuera_07c))
cat("  (NOTA SLS: predicciones OOS pueden exceder [0,1] — ver L73)\n")

roc_obj_07c <- roc(response  = y_test,
                   predictor = pred_clip_07c,
                   weights   = w_test,
                   quiet     = TRUE)
auc_val_07c <- as.numeric(auc(roc_obj_07c))

# Comparación con referencia SLS 07b (lección 68: leer de contrato)
delta_auc <- auc_val_07c - auc_base_07b

cat(sprintf("  AUC (test, sin ponderar):      %.4f\n",  auc_val_07c))
cat(sprintf("  AUC modelo base SLS (07b):  %.4f\n",  auc_base_07b))
cat(sprintf("  Δ AUC vs SLS 07b:           %+.4f\n", delta_auc))

# PLAN_regla_A §3.13 (Q5): diferencia de AUC contra el LASSO base de e07k (auc_test_lasso, antes
# del recorte κ̂γ), que es el modelo al que se le agregan las variables temporales.
# delta_auc_vs_07b (post-LASSO con recorte, otro modelo) queda igual.
e07m_auc_base_lasso <- contrato_07a_sls$auc_test_lasso
hard_stop(is.numeric(e07m_auc_base_lasso) && length(e07m_auc_base_lasso) == 1 &&
            !is.na(e07m_auc_base_lasso),
          "e07m: el contrato de e07k no trae auc_test_lasso (PLAN_regla_A §3.13, Q5)")
e07m_delta_auc_vs_lasso <- auc_val_07c - e07m_auc_base_lasso
cat(sprintf("  AUC LASSO base SLS (07k):   %.4f\n",  e07m_auc_base_lasso))
cat(sprintf("  Δ AUC vs LASSO SLS 07k:     %+.4f\n", e07m_delta_auc_vs_lasso))

# 🪫 6. Bootstrap (200 iter — estabilidad de seleccion temporal) ---------------
cat("\n── FASE 6: Bootstrap 200 iteraciones ──────────────────────────────\n")

N_BOOT_07c    <- LASSO_N_BOOT
N_CORES_BOOT  <- min(parallel::detectCores(logical = FALSE) - 1L, 15L)
cat("  Cores para bootstrap:", N_CORES_BOOT, "\n")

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
                "lambda_1se_07c", "X_test", "y_test", "w_test"),
              envir = environment())

tic("Bootstrap 07c SLS")
boot_results_07c <- foreach(
  i              = seq_len(N_BOOT_07c),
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
                   alpha = 1, family = "gaussian",   # SLS: gaussian
                   penalty.factor = pf,
                   lambda = lambda_1se_07c)
  coef_b        <- as.vector(coef(fit_b, s = lambda_1se_07c))
  names(coef_b) <- rownames(coef(fit_b))
  pred_b  <- pmax(0, pmin(1, as.vector(predict(fit_b, newx = X_test,
                                                s = lambda_1se_07c))))
  auc_b   <- tryCatch(
    as.numeric(auc(roc(y_test, pred_b, weights = w_test, quiet = TRUE))),
    error = function(e) NA_real_
  )
  c(coef_b, auc_boot = auc_b)
}
stopCluster(cl_boot)
toc()

cat("  Iteraciones completadas:", nrow(boot_results_07c), "/", N_BOOT_07c, "\n")
hard_stop(nrow(boot_results_07c) == N_BOOT_07c && !anyNA(boot_results_07c[, "auc_boot"]),
          "D-066: bootstrap incompleto o con réplicas fallidas (ninguna se descarta en silencio)")

# ── Resumen bootstrap ─────────────────────────────────────────────────────
auc_boot_vec_07c <- boot_results_07c[, "auc_boot"]
coef_boot_07c    <- boot_results_07c[, colnames(boot_results_07c) != "auc_boot"]

boot_summary_07c <- data.frame(
  variable          = colnames(coef_boot_07c),
  seleccion_pct     = apply(coef_boot_07c, 2, function(x) mean(x != 0) * 100),
  coef_media_global = apply(coef_boot_07c, 2, mean),
  coef_media_cond   = apply(coef_boot_07c, 2, function(x) {
    x_nz <- x[x != 0]; if (length(x_nz) == 0) NA_real_ else mean(x_nz)
  }),
  coef_sd       = apply(coef_boot_07c, 2, sd),
  coef_ic_low   = apply(coef_boot_07c, 2, quantile, probs = 0.025),
  coef_ic_high  = apply(coef_boot_07c, 2, quantile, probs = 0.975),
  row.names     = NULL
) %>%
  filter(variable != "(Intercept)") %>%
  arrange(desc(seleccion_pct))

auc_boot_summary_07c <- list(
  media   = mean(auc_boot_vec_07c, na.rm = TRUE),
  sd      = sd(auc_boot_vec_07c,   na.rm = TRUE),
  ic_low  = quantile(auc_boot_vec_07c, 0.025, na.rm = TRUE),
  ic_high = quantile(auc_boot_vec_07c, 0.975, na.rm = TRUE)
)

cat(sprintf("\n  AUC bootstrap: %.4f [IC95: %.4f – %.4f]\n",
            auc_boot_summary_07c$media,
            auc_boot_summary_07c$ic_low,
            auc_boot_summary_07c$ic_high))

# ── Variables temporales en bootstrap ─────────────────────────────────────
boot_temporal_07c <- boot_summary_07c %>%
  filter(variable %in% cols_temporales) %>%
  arrange(variable)

cat("\n═══════════════════════════════════════════════════════════════════\n")
cat("  RESULTADO CENTRAL — Variables temporales en bootstrap (SLS):\n")
cat("═══════════════════════════════════════════════════════════════════\n")
if (nrow(boot_temporal_07c) > 0) {
  print(boot_temporal_07c %>%
          select(variable, seleccion_pct, coef_media_cond,
                 coef_ic_low, coef_ic_high),
        digits = 4)
} else {
  cat("  (ninguna variable temporal sobrevivió al recipe)\n")
}

# Interpretación automática
n_temporal_sel <- sum(boot_temporal_07c$seleccion_pct >= LASSO_PCT_SELECCIONADA, na.rm = TRUE)

if (length(cols_temporales) == 0) {
  cat("\n  ✅ NEUTRALIDAD TÉCNICA: vars temporales eliminadas por step_zv/step_corr.\n")
  cat("     Con pocos períodos en la ventana de entrenamiento existe colinealidad\n")
  cat("     entre periodo_num y anio. El recipe las eliminó,\n")
  cat("     confirmando que no aportan información independiente.\n")
  cat("     (trimestre ya controlado en modelo base 07a)\n")
  neutralidad_confirmada <- TRUE
} else if (n_temporal_sel == 0) {
  cat("\n  ✅ NEUTRALIDAD TEMPORAL CONFIRMADA (SLS):\n")
  cat("     Ninguna variable temporal supera 10% de selección en bootstrap.\n")
  cat("     El modelo SLS de backcasting no requiere efectos temporales autónomos.\n")
  neutralidad_confirmada <- TRUE
} else {
  cat(sprintf("\n  %d variable(s) temporal(es) con selección bootstrap ≥ %s%%.\n",
              n_temporal_sel, LASSO_PCT_SELECCIONADA))
  cat("     Revisar antes de avanzar al backcasting SLS.\n")
  print(boot_temporal_07c %>% filter(seleccion_pct >= LASSO_PCT_SELECCIONADA))
  neutralidad_confirmada <- FALSE
}

# 🪫 7. Tabla temporal para el paper -------------------------------------------
cat("\n── FASE 7: Tabla temporal ──────────────────────────────────────────\n")

if (nrow(boot_temporal_07c) > 0 && nrow(coef_temp_1se) > 0) {
  tabla_temporal_07c <- boot_temporal_07c %>%
    left_join(
      coef_temp_1se %>% rename(coef_lasso_1se = coeficiente),
      by = "variable"
    ) %>%
    mutate(
      tipo = case_when(
        grepl("^periodo_num$", variable) ~ "Tendencia lineal",
        grepl("^anio_",        variable) ~ "Efecto fijo anual",
        TRUE ~ "Otro"
      ),
      interpretacion = case_when(
        seleccion_pct < LASSO_PCT_SELECCIONADA ~ "✅ No seleccionada — efecto nulo",
        seleccion_pct < LASSO_PCT_SELECCION_MODERADA ~ "⚠️ Selección baja — efecto marginal",
        seleccion_pct < LASSO_PCT_ESTABLE            ~ "⚠️ Selección moderada — investigar",
        TRUE                ~ "❌ Efecto temporal significativo"
      )
    ) %>%
    select(tipo, variable, coef_lasso_1se, seleccion_pct,
           coef_media_cond, coef_ic_low, coef_ic_high, interpretacion) %>%
    arrange(tipo, variable)
} else {
  # Sin variables temporales en el recipe: tabla vacía documentada
  tabla_temporal_07c <- tibble(
    tipo            = character(0),
    variable        = character(0),
    coef_lasso_1se  = numeric(0),
    seleccion_pct   = numeric(0),
    coef_media_cond = numeric(0),
    coef_ic_low     = numeric(0),
    coef_ic_high    = numeric(0),
    interpretacion  = character(0)
  )
}

# Guardar CSV — lección 27: usar write_csv (encabezado automático)
path_csv_07c <- file.path(DIR_REPORTES,
                          paste0("e07m_tabla_temporal_", SUFIJO_MODELO_SLS, ".csv"))
write_csv(tabla_temporal_07c, path_csv_07c)
cat("  [✅] e07m_tabla_temporal_", SUFIJO_MODELO_SLS, ".csv guardado\n",
    sep = "")

# 🪫 8. Contrato 07c SLS -------------------------------------------------------
cat("\n── FASE 8: Contrato ────────────────────────────────────────────────\n")

contrato_07c <- list(
  # ── Identificación ───────────────────────────────────────────────────────
  script      = "e07m_lasso_tiempo_SLS.R",
  sufijo      = SUFIJO_MODELO_SLS,
  fecha       = Sys.time(),
  version_tag = "v1_neutralidad_temporal_SLS",

  # ── Universo ─────────────────────────────────────────────────────────────
  n_train = nrow(df_train),
  n_test  = nrow(df_test),

  # ── Variables temporales ─────────────────────────────────────────────────
  cols_temporales_raw      = vars_temp_raw,
  cols_temporales_recipe   = cols_temporales,   # las que sobreviven al recipe
  n_vars_temp_raw          = length(vars_temp_raw),
  n_vars_temp_recipe       = length(cols_temporales),
  n_vars_temp_sel_1se      = n_vars_temp_sel_1se,
  n_vars_sel_total         = nrow(vars_sel_07c),

  # ── Modelo ───────────────────────────────────────────────────────────────
  lambda_1se            = lambda_1se_07c,
  lambda_min            = lambda_min_07c,
  family                = "gaussian",        # SLS
  cv_foldid_por_cluster = TRUE,
  n_clusters_train      = n_clusters,

  # ── Performance ──────────────────────────────────────────────────────────
  auc_test             = auc_val_07c,
  auc_base_07b         = auc_base_07b,        # lección 68: leído de contrato
  delta_auc_vs_07b     = delta_auc,
  pct_pred_fuera_01    = pct_fuera_07c,
  auc_boot             = auc_boot_summary_07c,
  # PLAN_regla_A §3.13 (Q5): AUC del LASSO base (e07k) y diferencia contra él
  auc_base_lasso       = e07m_auc_base_lasso,
  delta_auc_vs_lasso   = e07m_delta_auc_vs_lasso,
  # PLAN_regla_A §3.13 (Q5): umbral de selección bootstrap con que se cuentan las temporales
  umbrales             = list(seleccion_pct = LASSO_PCT_SELECCIONADA),

  # ── Resultado central ─────────────────────────────────────────────────────
  boot_temporal          = boot_temporal_07c,
  tabla_temporal         = tabla_temporal_07c,
  neutralidad_confirmada = neutralidad_confirmada,
  n_temp_sel_boot10      = n_temporal_sel,

  # ── Bootstrap completo ───────────────────────────────────────────────────
  n_boot       = nrow(boot_results_07c),
  boot_summary = boot_summary_07c,

  # ── Fila plana para bind_rows() en 07e SLS y 09a ─────────────────────────
  resumen_comparacion = tibble(
    script  = "e07m_lasso_tiempo_SLS.R",
    metrica = c("auc_test", "delta_auc_vs_07b",
                "n_vars_temp_sel_1se", "n_temp_sel_boot10",
                "neutralidad_confirmada"),
    valor   = c(
      round(auc_val_07c,    4),
      round(delta_auc,      4),
      n_vars_temp_sel_1se,
      n_temporal_sel,
      as.integer(neutralidad_confirmada)
    )
  )
)

saveRDS(contrato_07c, PATH_07C_CONTRATO_SLS)
cat("  [✅] Contrato guardado:", basename(PATH_07C_CONTRATO_SLS), "\n")

# 📑 Resumen final -------------------------------------------------------------
end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "secs"))

cat("\n═══════════════════════════════════════════════════════════════════\n")
cat("  📑 RESUMEN SCRIPT 07c — TEST TEMPORAL SLS\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  Vars temporales raw:              %d\n",   length(vars_temp_raw)))
cat(sprintf("  Vars temporales en recipe:        %d\n",   length(cols_temporales)))
cat(sprintf("  Temporales seleccionadas (λ.1se): %d\n",   n_vars_temp_sel_1se))
cat(sprintf("  Temporales con boot ≥ 10%%:        %d\n",   n_temporal_sel))
cat(sprintf("\n  AUC test:  %.4f  (base SLS 07b: %.4f, Δ=%+.4f)\n",
            auc_val_07c, auc_base_07b, delta_auc))
cat(sprintf("  AUC boot:  %.4f [IC95: %.4f – %.4f]\n",
            auc_boot_summary_07c$media,
            auc_boot_summary_07c$ic_low,
            auc_boot_summary_07c$ic_high))
cat(sprintf("  Pred. fuera [0,1] test: %.2f%%\n", pct_fuera_07c))
informe("I-ROBUSTEZ-TIEMPO", n_temporal_sel,
        paste0("variables temporales con selección bootstrap >= ", LASSO_PCT_SELECCIONADA, " % (0 = neutralidad temporal)"),
        "muestra de entrenamiento")
cat(sprintf("\n  CONCLUSIÓN: %s\n",
            if (neutralidad_confirmada)
              "Neutralidad temporal confirmada (SLS)."
            else
              "Efectos temporales presentes."))
cat("───────────────────────────────────────────────────────────────────\n")
cat("  CHECKLIST 07c SLS:\n")
cat(sprintf("  [✅] train_raw canónico (lección 25): %s obs\n",
            format(nrow(train_raw), big.mark = ",")))
cat("  [✅] Split verificado vs contrato_07a SLS\n")
cat("  [✅] LASSO family = gaussian (SLS, no binomial)\n")
cat("  [✅] penalty.factor = 0 para theta_A_mA / theta_B_mA\n")
cat("  [✅] AUC base leído de contrato_07b_sls$auc_roc (lección 68)\n")
cat("  [✅] Bootstrap 200 iter completado\n")
cat(sprintf("  [✅] Contrato guardado: %s\n", basename(PATH_07C_CONTRATO_SLS)))
cat(sprintf("  [✅] CSV guardado: e07m_tabla_temporal_%s.csv\n", SUFIJO_MODELO_SLS))
cat("  [ ] NO genera HTML — todo el HTML va en 07e SLS\n")
cat("───────────────────────────────────────────────────────────────────\n")
cat(sprintf("  ⏱️  Tiempo total: %.1f segundos\n\n", elapsed))

toc()
cat("✅ e07m SLS completado\n")
