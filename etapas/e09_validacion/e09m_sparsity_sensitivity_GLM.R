# 🌟 e09m_sparsity_sensitivity_GLM.R 🌟 ####
# OBJETIVO: Sparsity sensitivity (R4-Q8)
#   Compara 3 especificaciones GLM: (A) lambda.1se (baseline, ~94 vars),
#   (B) lambda.min (~108 vars), (C) pruned (top vars con bootstrap stability >=80%).
#   Re-predice la serie backcasted bajo cada especificación y compara.
# INPUTS:  rdos/modelos/e07f_modelo_lasso_{SUFIJO_MODELO_GLM}.rds (cv_fit original)
#          rdos/modelos/e07f_recipe_lasso_{SUFIJO_MODELO_GLM}.rds (recipe prepped)
#          rdos/datos/08_panel_formalidad_{SUFIJO_MODELO_GLM}.rds (panel con predicciones)
#          rdos/contratos/e07f_contrato_lasso_{SUFIJO_MODELO_GLM}.rds (boot_summary)
# OUTPUTS: rdos/reportes/e09m_sparsity_sensitivity.csv
#          rdos/reportes/e09m_sparsity_sensitivity.html
#          rdos/figuras/e09m_sparsity_sensitivity/e09m_sparsity_sensitivity_series_01.pdf
#          rdos/reportes/e09m_sparsity_notas.txt
# TIEMPO ESTIMADO: ~10-15 minutos

options(renv.config.auto.snapshot = FALSE)

# ⌛ Inicio contador de tiempo -------------------------------------------------

t_inicio <- proc.time()

# 📚 Librerias -----------------------------------------------------------------

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(glmnet)
  library(pROC)
  library(recipes)
  library(doParallel)
  library(foreach)
  library(kableExtra)
})

# 🔧 Cargar configuracion y funciones ------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

safe_load <- function(path) {
  if (!file.exists(path)) stop("Archivo no encontrado: ", path)
  readRDS(path)
}

cat("=", rep("=", 69), "\n", sep = "")
cat("  Sparsity Sensitivity — GLM (R4-Q8)\n")
cat("=", rep("=", 69), "\n", sep = "")

# 🪫 1. Cargar modelo, recipe y contrato --------------------------------------

cv_fit  <- safe_load(PATH_07_MODELO_GLM)
recipe_prepped <- safe_load(PATH_07_RECIPE_GLM)
c07a    <- safe_load(PATH_07_CONTRATO_GLM)

lambda_1se <- c07a$lambda_1se
lambda_min <- c07a$lambda_min

cat("lambda.1se:", lambda_1se, "\n")
cat("lambda.min:", lambda_min, "\n")

# Bootstrap summary para pruning
boot_summary <- c07a$boot_summary
cat("Bootstrap summary:", nrow(boot_summary), "variables\n")

# Variables con stability >= 80%
vars_stable <- boot_summary %>%
  filter(seleccion_pct >= LASSO_PCT_ESTABLE) %>%
  pull(variable)
cat("Variables con bootstrap stability >= 80%:", length(vars_stable), "\n")
cat("Variables:", paste(head(vars_stable, 10), collapse = ", "), "...\n")

# 🪫 2. Cargar panel y preparar ------------------------------------------------

path_panel_08 <- file.path(DIR_DATOS,
                           paste0("08_panel_formalidad_", SUFIJO_MODELO_GLM, ".rds"))
panel <- safe_load(path_panel_08)

if ("theta_A" %in% names(panel) && !"theta_A_mA" %in% names(panel)) {
  panel <- panel %>% rename(theta_A_mA = theta_A, theta_B_mA = theta_B)
}

# Filtrar ocupados con formalidad para test set (overlap)
VARS_MODELO <- c(VARS_META_LASSO, "periodo_id", VARS_MODELO_SPARSIDAD)   # D-065: lista central (config/parametros.R)
hard_stop(all(VARS_MODELO %in% names(panel)),   # D-065: nada se descarta en silencio
          paste("Variables de la lista ausentes del panel:", paste(setdiff(VARS_MODELO, names(panel)), collapse = ", ")))
cat("Variables del modelo:", length(VARS_MODELO), "\n")

# Universo overlap (para test metrics)
overlap <- panel %>%
  filter(
    condicion_actividad == "Ocupado",
    formalidad_empleo %in% c("Formal oficial", "Informal oficial"),
    periodo_id %in% TRIMESTRES_FORMALIDAD
  ) %>%
  select(all_of(VARS_MODELO)) %>%
  mutate(
    formalidad_bin = as.integer(formalidad_empleo == "Formal oficial"),
    lugar_nacimiento = case_when(
      lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
      lugar_nacimiento == "Pais limitrofe" ~ "Pais_Limitrofe",
      lugar_nacimiento == "Otro pais"      ~ "Otro_Pais",
      TRUE ~ as.character(lugar_nacimiento)
    )
  )

# Universo historico completo (ocupados, para backcast)
historico <- panel %>%
  filter(condicion_actividad == "Ocupado") %>%
  mutate(
    lugar_nacimiento = case_when(
      lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
      lugar_nacimiento == "Pais limitrofe" ~ "Pais_Limitrofe",
      lugar_nacimiento == "Otro pais"      ~ "Otro_Pais",
      TRUE ~ as.character(lugar_nacimiento)
    )
  )

rm(panel); gc(verbose = FALSE)

cat("Overlap:", nrow(overlap), "obs\n")
cat("Historico (ocupados):", nrow(historico), "obs\n")

# 🪫 3. Bake matrices ----------------------------------------------------------

# Preparar recipe data (sin meta vars)
bake_for_glmnet <- function(recipe, df) {
  df_rec <- df %>% select(-any_of(c("pondera", "formalidad_empleo", "codusu",
                                     "periodo_id", "formalidad_bin",
                                     "condicion_actividad")))
  mat <- bake(recipe, new_data = df_rec, composition = "matrix")
  mat <- mat[, colnames(mat) != "formalidad_bin", drop = FALSE]
  mat
}

X_overlap   <- bake_for_glmnet(recipe_prepped, overlap)
X_historico <- bake_for_glmnet(recipe_prepped, historico)

cat("X_overlap:", nrow(X_overlap), "x", ncol(X_overlap), "\n")
cat("X_historico:", nrow(X_historico), "x", ncol(X_historico), "\n")

# 🪫 4. Tres especificaciones --------------------------------------------------

# Umbrales (Youden) — usar el mismo para comparabilidad
umbral_baseline <- c07a$umbral_youden

resultados_spec <- list()

specs <- list(
  list(name = "lambda.1se (baseline)", s = "lambda.1se"),
  list(name = "lambda.min", s = "lambda.min")
)

for (sp in specs) {
  cat("\n--- Spec:", sp$name, "---\n")

  # Coeficientes
  coef_vec <- coef(cv_fit, s = sp$s)
  n_sel <- sum(as.vector(coef_vec)[-1] != 0)
  cat("  Vars seleccionadas:", n_sel, "\n")

  # Predicciones overlap
  pred_overlap <- as.vector(
    predict(cv_fit, newx = X_overlap, s = sp$s, type = "response")
  )

  # AUC overlap
  roc_obj <- roc(response = overlap$formalidad_bin, predictor = pred_overlap,
                 levels = c(0, 1), quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))

  # Brier
  brier <- mean((pred_overlap - overlap$formalidad_bin)^2)

  # Calibracion
  w <- overlap$pondera / mean(overlap$pondera)
  tasa_obs  <- weighted.mean(overlap$formalidad_bin, w)
  tasa_pred <- weighted.mean(pred_overlap, w)
  cal_delta <- abs(tasa_obs - tasa_pred)

  cat(sprintf("  AUC = %.4f | Brier = %.4f | Cal delta = %.2f pp\n",
              auc_val, brier, cal_delta * 100))

  # Predicciones historicas
  pred_hist <- as.vector(
    predict(cv_fit, newx = X_historico, s = sp$s, type = "response")
  )

  # Serie trimestral
  serie <- historico %>%
    mutate(pred_prob = pred_hist,
           pred_clase = as.integer(pred_prob >= umbral_baseline)) %>%
    group_by(periodo_id) %>%
    summarise(
      tasa_formal = weighted.mean(pred_clase, pondera),
      mean_prob   = weighted.mean(pred_prob, pondera),
      n           = n(),
      .groups = "drop"
    ) %>%
    mutate(spec = sp$name)

  resultados_spec[[sp$name]] <- list(
    n_vars = n_sel, auc = auc_val, brier = brier,
    cal_delta_pp = cal_delta * 100, serie = serie
  )
}

# Spec C: Pruned (solo vars con bootstrap stability >= 80%)
cat("\n--- Spec: Pruned (stability >= 80%) ---\n")

# Identificar columnas en X que corresponden a vars estables
# Las vars estables son nombres pre-dummy; necesito mapear a nombres post-dummy
coef_1se <- coef(cv_fit, s = "lambda.1se")
coef_names_all <- rownames(coef_1se)[-1]  # sin intercept

# Mapear: una variable "estable" produce multiples dummies
# Patron: variable original es prefijo del nombre dummy
cols_to_keep <- c()
for (v in vars_stable) {
  # Match exacto o prefijo con _
  matches <- coef_names_all[startsWith(coef_names_all, v)]
  # Refinar: solo match exacto o con separador _ despues
  matches <- matches[matches == v | substr(matches, nchar(v) + 1, nchar(v) + 1) == "_"]
  if (length(matches) == 0) {
    if (v %in% coef_names_all) matches <- v
  }
  cols_to_keep <- c(cols_to_keep, matches)
}
cols_to_keep <- unique(cols_to_keep)
cols_to_keep <- intersect(cols_to_keep, colnames(X_overlap))
cat("  Columnas retenidas (post-dummy):", length(cols_to_keep), "\n")

# Re-estimar GLM sin regularizacion sobre subset de columnas
X_pruned_overlap <- X_overlap[, cols_to_keep, drop = FALSE]
X_pruned_hist    <- X_historico[, cols_to_keep, drop = FALSE]

# Usar glmnet con lambda muy bajo (~ no regularizacion) en vez de glm() para consistencia
# D-112: sin cluster (con foldid fijo el resultado es el mismo y se evitan 7 workers de ~2,5 GB)

# Cluster folds
cluster_ids <- unique(overlap$codusu)
set.seed(SEED_GLOBAL)
fold_asignacion <- tibble(
  codusu = cluster_ids,
  fold   = sample(rep(seq_len(LASSO_N_FOLDS), length.out = length(cluster_ids)))
)
foldid_vec <- tibble(codusu = overlap$codusu) %>%
  left_join(fold_asignacion, by = "codusu") %>%
  pull(fold)

w_overlap <- overlap$pondera / mean(overlap$pondera)

# theta cols en pruned
theta_cols_pruned <- intersect(c("theta_A_mA", "theta_B_mA"), cols_to_keep)
pf_pruned <- rep(1, ncol(X_pruned_overlap))
theta_idx_p <- which(colnames(X_pruned_overlap) %in% theta_cols_pruned)
if (length(theta_idx_p) > 0) pf_pruned[theta_idx_p] <- 0

cv_pruned <- cv.glmnet(
  x = X_pruned_overlap, y = overlap$formalidad_bin, weights = w_overlap,
  alpha = 1, family = "binomial", penalty.factor = pf_pruned,
  type.measure = "auc", foldid = foldid_vec, parallel = FALSE
)

# Usar lambda.1se del modelo pruned
pred_pruned_ov <- as.vector(
  predict(cv_pruned, newx = X_pruned_overlap, s = "lambda.1se", type = "response")
)
n_sel_pruned <- sum(as.vector(coef(cv_pruned, s = "lambda.1se"))[-1] != 0)

roc_pruned <- roc(response = overlap$formalidad_bin, predictor = pred_pruned_ov,
                  levels = c(0, 1), quiet = TRUE)
auc_pruned <- as.numeric(auc(roc_pruned))
brier_pruned <- mean((pred_pruned_ov - overlap$formalidad_bin)^2)
cal_delta_pruned <- abs(weighted.mean(overlap$formalidad_bin, w_overlap) -
                        weighted.mean(pred_pruned_ov, w_overlap))

cat(sprintf("  Vars sel: %d | AUC = %.4f | Brier = %.4f | Cal delta = %.2f pp\n",
            n_sel_pruned, auc_pruned, brier_pruned, cal_delta_pruned * 100))

pred_pruned_hist <- as.vector(
  predict(cv_pruned, newx = X_pruned_hist, s = "lambda.1se", type = "response")
)

serie_pruned <- historico %>%
  mutate(pred_prob = pred_pruned_hist,
         pred_clase = as.integer(pred_prob >= umbral_baseline)) %>%
  group_by(periodo_id) %>%
  summarise(
    tasa_formal = weighted.mean(pred_clase, pondera),
    mean_prob   = weighted.mean(pred_prob, pondera),
    n           = n(),
    .groups = "drop"
  ) %>%
  mutate(spec = "Pruned (stability >= 80%)")

resultados_spec[["pruned"]] <- list(
  n_vars = n_sel_pruned, auc = auc_pruned, brier = brier_pruned,
  cal_delta_pp = cal_delta_pruned * 100, serie = serie_pruned
)

# 🪫 5. Consolidar series ------------------------------------------------------

series_all <- bind_rows(
  resultados_spec[["lambda.1se (baseline)"]]$serie,
  resultados_spec[["lambda.min"]]$serie,
  resultados_spec[["pruned"]]$serie
)

# Tabla resumen de metricas
metricas <- tibble(
  specification = c("lambda.1se (baseline)", "lambda.min", "Pruned (>=80%)"),
  n_vars = c(resultados_spec[["lambda.1se (baseline)"]]$n_vars,
             resultados_spec[["lambda.min"]]$n_vars,
             resultados_spec[["pruned"]]$n_vars),
  auc_roc = c(resultados_spec[["lambda.1se (baseline)"]]$auc,
              resultados_spec[["lambda.min"]]$auc,
              resultados_spec[["pruned"]]$auc),
  brier = c(resultados_spec[["lambda.1se (baseline)"]]$brier,
            resultados_spec[["lambda.min"]]$brier,
            resultados_spec[["pruned"]]$brier),
  cal_delta_pp = c(resultados_spec[["lambda.1se (baseline)"]]$cal_delta_pp,
                   resultados_spec[["lambda.min"]]$cal_delta_pp,
                   resultados_spec[["pruned"]]$cal_delta_pp)
)

# Correlaciones entre series
s1 <- resultados_spec[["lambda.1se (baseline)"]]$serie$tasa_formal
s2 <- resultados_spec[["lambda.min"]]$serie$tasa_formal
s3 <- resultados_spec[["pruned"]]$serie$tasa_formal

cor_1se_min <- cor(s1, s2)
cor_1se_pru <- cor(s1, s3)
cor_min_pru <- cor(s2, s3)

delta_1se_min <- max(abs(s1 - s2)) * 100
delta_1se_pru <- max(abs(s1 - s3)) * 100
delta_min_pru <- max(abs(s2 - s3)) * 100

cat("\n=== METRICAS ===\n")
print(metricas)
cat(sprintf("\nCorrelaciones de series trimestrales:\n"))
cat(sprintf("  1se vs min:    r = %.4f | max delta = %.2f pp\n", cor_1se_min, delta_1se_min))
cat(sprintf("  1se vs pruned: r = %.4f | max delta = %.2f pp\n", cor_1se_pru, delta_1se_pru))
cat(sprintf("  min vs pruned: r = %.4f | max delta = %.2f pp\n", cor_min_pru, delta_min_pru))

# 🪫 5b. D-112: las tres especificaciones sobre la serie publicada ---------------
# Hasta acá, la construcción anterior: retropredicción pura del LASSO penalizado sobre todos los ocupados,
# clasificada con el Youden de e07f. Queda como `previo`, para decir cuánto cambia. La comparación que vale
# (D-112) se hace sobre la serie publicada: lo observado donde la encuesta lo da y, en las filas de origen
# «modelo», el posterior del GLM con el τ del bloque. Cada especificación aplica el procedimiento de la
# publicada a su propio soporte: (1) soporte (base: el del posterior de e07g; λ.min: los coeficientes no
# nulos de cv_fit en lambda.min; podada: los no nulos de cv_pruned en lambda.1se); (2) posterior sin pesos
# sobre la partición de entrenamiento de e07f, con aliasadas_ajuste() (camino de e07g); (3) τ del bloque
# recalibrado en TRIMESTRES_TAU con la lógica de e08b_calibrar_tau; (4) se reemplaza la clase solo en las
# filas de origen «modelo» (como e09d). Así lo único que cambia entre especificaciones es el soporte.
cat("\n--- 5b. D-112: serie publicada ---\n")
source(here::here("lib", "posterior.R"), encoding = "UTF-8")
source(here::here("lib", "regla_hibrida.R"))

e09m_previo <- list(
  n_vars_baseline  = metricas$n_vars[1], n_vars_min = metricas$n_vars[2], n_vars_pruned = metricas$n_vars[3],
  r_1se_pruned     = cor_1se_pru, r_1se_min = cor_1se_min,
  delta_1se_pruned = delta_1se_pru, delta_1se_min = delta_1se_min,
  r_min_pruned     = cor_min_pru, delta_min_pruned = delta_min_pru,
  sparsity_table   = metricas, series = series_all
)
hard_stop(AJUSTE_PROYECCION == "posterior",
          "e09m (D-112): la serie publicada se proyecta con el posterior; con el penalizado la sección 5b no aplica")

e09m_part <- safe_load(PATH_07_PARTICION_GLM)
e09m_c07g <- safe_load(PATH_07B_CONTRATO_GLM)
e09m_c08  <- safe_load(PATH_08_CONTRATO_GLM)
verificar_ajuste(e09m_c07g, "e07g")
verificar_ajuste(e09m_c08, "e08b")
e09m_tau_pub <- e09m_c08$umbral_calibracion
hard_stop(is.numeric(e09m_tau_pub) && length(e09m_tau_pub) == 1 && e09m_tau_pub > 0 && e09m_tau_pub < 1,
          "e09m: el contrato de e08b no trae umbral_calibracion")

# (1) Soportes
e09m_no_nulos <- function(cf) rownames(cf)[-1][as.vector(cf)[-1] != 0]
e09m_soportes <- list(
  base   = setdiff(names(e09m_c07g$coef_post), "(Intercept)"),
  min    = e09m_no_nulos(coef(cv_fit, s = "lambda.min")),
  pruned = e09m_no_nulos(coef(cv_pruned, s = "lambda.1se"))
)

# (2) Posterior sin pesos sobre la partición de entrenamiento de e07f (glm con fórmula, como e07g)
e09m_Xtr <- as.data.frame(e09m_part$X_train)
e09m_posterior <- function(vars) {
  falta <- setdiff(vars, names(e09m_Xtr))
  hard_stop(!length(falta), paste("e09m: variables del soporte ausentes de la partición de e07f:", paste(falta, collapse = ", ")))
  ajustar <- function(v) glm(as.formula(paste("formalidad_bin ~", paste(v, collapse = " + "))),
                             data = cbind(e09m_Xtr[, v, drop = FALSE], formalidad_bin = e09m_part$y_train),
                             family = binomial(link = "logit"))
  m  <- ajustar(vars)
  al <- aliasadas_ajuste(m, vars)
  if (length(al)) { vars <- setdiff(vars, al); m <- ajustar(vars) }
  list(coef = coef(m), convergio = isTRUE(m$converged), n_aliasadas = length(al), n_vars = length(vars))
}
e09m_post <- lapply(e09m_soportes, e09m_posterior)
rm(e09m_Xtr); invisible(gc(verbose = FALSE))
hard_stop(all(vapply(e09m_post, function(p) p$convergio && !anyNA(p$coef), logical(1))),
          "e09m (D-112): algún posterior no convergió o tiene coeficientes NA",
          id = "F-09M-CONVERGE", metrica = "posteriores de base, λ.min y podada que convergen sin NA",
          valor = sum(vapply(e09m_post, function(p) p$convergio && !anyNA(p$coef), logical(1))), umbral = 3,
          universo = "partición de entrenamiento de e07f")
e09m_dif_coef <- max(abs(e09m_post$base$coef[names(e09m_c07g$coef_post)] - e09m_c07g$coef_post))
hard_stop(identical(sort(names(e09m_post$base$coef)), sort(names(e09m_c07g$coef_post))) && e09m_dif_coef <= TOL_FID_PROB,
          sprintf("e09m (D-112): el posterior base rehecho no reproduce coef_post de e07g (diferencia máxima %.3g)", e09m_dif_coef),
          id = "F-09M-FIEL-COEF", valor = e09m_dif_coef, umbral = TOL_FID_PROB,
          metrica = "max |coeficiente del posterior base rehecho − coef_post de e07g|", universo = "partición de entrenamiento de e07f")

# Métricas en la muestra de prueba de la partición, con el posterior de cada especificación
e09m_prueba <- function(beta) {
  p <- predecir_posterior(e09m_part$X_test, beta, "binomial")
  y <- e09m_part$y_test
  w <- e09m_part$pondera_test / mean(e09m_part$pondera_test)
  c(auc   = as.numeric(pROC::auc(pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE))),
    brier = mean((p - y)^2),
    cal   = abs(weighted.mean(y, w) - weighted.mean(p, w)) * 100)
}
e09m_met <- lapply(e09m_post, function(p) e09m_prueba(p$coef))
hard_stop(abs(e09m_met$base[["auc"]] - e09m_c07g$auc_roc) <= 1e-9,
          sprintf("e09m (D-112): el AUC de prueba del posterior base (%.6f) no es el de e07g (%.6f)",
                  e09m_met$base[["auc"]], e09m_c07g$auc_roc),
          id = "F-09M-FIEL-AUC", valor = abs(e09m_met$base[["auc"]] - e09m_c07g$auc_roc), umbral = 1e-9,
          metrica = "|AUC de prueba del posterior base − auc_roc de e07g|", universo = "muestra de prueba de e07f")

# (3) y (4) Panel: ocupados con clase híbrida; matriz por el camino de e08b §5a-5g solo para las filas que la
# necesitan (origen «modelo», que se re-clasifican, y Observado del bloque en TRIMESTRES_TAU, que calibran τ)
e09m_pan <- safe_load(path_panel_08)
if ("theta_A" %in% names(e09m_pan) && !"theta_A_mA" %in% names(e09m_pan))
  e09m_pan <- e09m_pan %>% rename(theta_A_mA = theta_A, theta_B_mA = theta_B)
hard_stop(all(c(COL_HIBRIDA, COL_ORIGEN_HIBRIDA, COL_PROB, COL_PROB_EDAD) %in% names(e09m_pan)),
          "e09m (D-112): el panel 08 no trae la híbrida, su origen o la probabilidad del GLM")
# universo de la serie publicada (e11a l. 144, e09d): ocupados con alguna probabilidad estimada y clase híbrida
e09m_pan <- e09m_pan %>% filter(condicion_actividad == "Ocupado", .data[[COL_HIBRIDA]] %in% c("Formal", "Informal"),
                                !is.na(.data[[COL_PROB]]) | !is.na(.data[[COL_PROB_EDAD]]))
e09m_cf  <- readRDS(PATH_02_PANEL_TAX)[, c("id_individuo_hist", "periodo_id", "condicion_formalidad")]
e09m_pan$condicion_formalidad <- dplyr::left_join(e09m_pan[, c("id_individuo_hist", "periodo_id")], e09m_cf,
                                                  by = c("id_individuo_hist", "periodo_id"),
                                                  relationship = "many-to-one")$condicion_formalidad
rm(e09m_cf); invisible(gc(verbose = FALSE))
e09m_pan <- e09m_pan %>%
  mutate(e09m_formal = as.integer(.data[[COL_HIBRIDA]] == "Formal"),
         e09m_modelo = .data[[COL_ORIGEN_HIBRIDA]] %in% "modelo",
         e09m_bloque = bloque_predicho(condicion_formalidad),
         e09m_tau    = tipo_estimacion_pea %in% "Observado" & periodo_id %in% TRIMESTRES_TAU & e09m_bloque)
# La clase «modelo» de los ocupados usa el τ vigente (lib/regla_hibrida.R l. 70), sea o no del bloque

e09m_feat <- e09m_pan[e09m_pan$e09m_modelo | e09m_pan$e09m_tau, ]
if ("lugar_nacimiento" %in% names(e09m_feat))   # 5a (misma lógica que e07f y e08b)
  e09m_feat <- e09m_feat %>%
    mutate(lugar_nacimiento = case_when(
      lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
      lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
      lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
      TRUE ~ lugar_nacimiento))
e09m_y_tau  <- as.integer(e09m_feat$formalidad_valida == "Formal oficial")
e09m_w_feat <- e09m_feat$pondera
e09m_es_tau <- e09m_feat$e09m_tau
e09m_es_mod <- e09m_feat$e09m_modelo
e09m_prob_panel <- e09m_feat[[COL_PROB]]
e09m_feat <- e09m_feat %>%
  mutate(across(where(is.character), ~ if_else(.x %in% LABELS_NO_APLICA, NA_character_, .x)),   # 5d
         formalidad_bin = NA_real_)                                                              # 5e
e09m_vars_receta <- recipe_prepped$var_info$variable                                            # 5f
hard_stop(all(e09m_vars_receta %in% names(e09m_feat)),
          paste("e09m (D-112): variables de la receta ausentes del panel:",
                paste(setdiff(e09m_vars_receta, names(e09m_feat)), collapse = ", ")))
e09m_X <- bake(recipe_prepped, new_data = e09m_feat %>% select(all_of(e09m_vars_receta)))      # 5g
e09m_X <- as.matrix(e09m_X[, setdiff(names(e09m_X), "formalidad_bin"), drop = FALSE])
rm(e09m_feat); invisible(gc(verbose = FALSE))
hard_stop(!anyNA(e09m_X), "e09m (D-112): la matriz de las filas del modelo y de calibración tiene faltantes")

# Fidelidad: el posterior de e07g reproduce la probabilidad del panel en esas filas
e09m_dif_prob <- max(abs(predecir_posterior(e09m_X, e09m_c07g$coef_post, "binomial") - e09m_prob_panel), na.rm = TRUE)
hard_stop(!anyNA(e09m_prob_panel) && e09m_dif_prob <= TOL_FID_PROB,
          sprintf("e09m (D-112): el posterior de e07g no reproduce %s del panel 08 (diferencia máxima %.3g)", COL_PROB, e09m_dif_prob),
          id = "F-09M-FIEL-PROB", valor = e09m_dif_prob, umbral = TOL_FID_PROB,
          metrica = "max |probabilidad del posterior de e07g − probabilidad del panel 08|",
          universo = "ocupados de origen «modelo» y Observado del bloque en TRIMESTRES_TAU")

e09m_calibrar <- function(p) {   # lógica de e08b_calibrar_tau, población «bloque»
  y <- e09m_y_tau[e09m_es_tau]; pp <- p[e09m_es_tau]; w <- e09m_w_feat[e09m_es_tau]
  tasa_obs <- weighted.mean(y, w)
  tasas    <- sapply(GRILLA_UMBRAL_CALIBRACION, function(u) weighted.mean(as.integer(pp >= u), w))
  k        <- which.min(abs(tasas - tasa_obs))
  list(umbral = GRILLA_UMBRAL_CALIBRACION[k], en_borde = k %in% c(1L, length(GRILLA_UMBRAL_CALIBRACION)))
}

e09m_idx_mod <- which(e09m_pan$e09m_modelo)
e09m_series <- list(); e09m_tau_k <- list()
for (k in names(e09m_post)) {
  p   <- predecir_posterior(e09m_X, e09m_post[[k]]$coef, "binomial")
  tau <- e09m_calibrar(p)
  hard_stop(!tau$en_borde, sprintf("e09m (D-112): el τ del bloque de la especificación %s cae en el borde de la grilla", k))
  f <- e09m_pan$e09m_formal
  f[e09m_idx_mod] <- as.integer(p[e09m_es_mod] >= tau$umbral)
  if (k == "base")
    hard_stop(tau$umbral == e09m_tau_pub && identical(f, e09m_pan$e09m_formal),
              sprintf("e09m (D-112): la base rehecha no reproduce la híbrida publicada (τ %.3f contra %.3f)", tau$umbral, e09m_tau_pub),
              id = "F-09M-BASE", valor = sum(f != e09m_pan$e09m_formal), umbral = 0,
              metrica = "filas de ocupados cuya clase rehecha difiere de la híbrida publicada (con el mismo τ)",
              universo = "ocupados con clase híbrida")
  e09m_tau_k[[k]] <- tau$umbral
  e09m_series[[k]] <- data.frame(periodo_id = e09m_pan$periodo_id, f = f, w = e09m_pan$pondera, b = e09m_pan$e09m_bloque) %>%
    group_by(periodo_id) %>%
    summarise(tasa_formal = weighted.mean(f, w), tasa_bloque = weighted.mean(f[b], w[b]), n = n(), .groups = "drop") %>%
    arrange(periodo_id)
}

# Freno: la base es la serie titular (e11i, redondeada por e11d)
e09m_sn  <- as.data.frame(campo_contrato(readRDS(PATH_CONTRATO_E11), "serie_nacional", "e11i"))
e09m_dif <- max(abs(100 * e09m_series$base$tasa_formal -
                      100 * e09m_sn$estimada_hibrida[match(e09m_series$base$periodo_id, e09m_sn$periodo_id)]))
hard_stop(is.finite(e09m_dif) && e09m_dif <= TOL_13D_SERIE,
          sprintf("e09m (D-112): la serie base difiere de 100 · estimada_hibrida de e11i en %.4f pp", e09m_dif),
          id = "F-09M-SERIE", valor = e09m_dif, umbral = TOL_13D_SERIE,
          metrica = "max |serie base de e09m − 100 · estimada_hibrida de serie_nacional de e11i| (pp)",
          universo = "ocupados con clase híbrida", n = nrow(e09m_series$base))
rm(e09m_sn, e09m_pan, e09m_X, e09m_part); invisible(gc(verbose = FALSE))

# Medidas en los trimestres del modelo (TRIMESTRES_SERIE_MODELO): total y solo el bloque predicho
e09m_ventana <- sort(intersect(e09m_series$base$periodo_id, TRIMESTRES_SERIE_MODELO))
e09m_par <- function(a, b, col) {
  x <- e09m_series[[a]][[col]][match(e09m_ventana, e09m_series[[a]]$periodo_id)]
  y <- e09m_series[[b]][[col]][match(e09m_ventana, e09m_series[[b]]$periodo_id)]
  c(r = cor(x, y), delta = max(abs(x - y)) * 100)
}
e09m_medidas <- function(col) {
  m1 <- e09m_par("base", "min", col); m2 <- e09m_par("base", "pruned", col); m3 <- e09m_par("min", "pruned", col)
  list(r_1se_pruned = m2[["r"]], r_1se_min = m1[["r"]], delta_1se_pruned = m2[["delta"]], delta_1se_min = m1[["delta"]],
       r_min_pruned = m3[["r"]], delta_min_pruned = m3[["delta"]])
}
e09m_tot <- e09m_medidas("tasa_formal")
e09m_blq <- e09m_medidas("tasa_bloque")

# Los nombres que lee el resto del script (CSV, figura, notas, HTML, contrato) pasan a la serie publicada
cor_1se_min <- e09m_tot$r_1se_min;    delta_1se_min <- e09m_tot$delta_1se_min
cor_1se_pru <- e09m_tot$r_1se_pruned; delta_1se_pru <- e09m_tot$delta_1se_pruned
cor_min_pru <- e09m_tot$r_min_pruned; delta_min_pru <- e09m_tot$delta_min_pruned
metricas <- tibble(
  specification = c("lambda.1se (baseline)", "lambda.min", "Pruned (>=80%)"),
  n_vars        = vapply(e09m_post, function(p) p$n_vars, integer(1)),
  auc_roc       = vapply(e09m_met, function(m) m[["auc"]], numeric(1)),
  brier         = vapply(e09m_met, function(m) m[["brier"]], numeric(1)),
  cal_delta_pp  = vapply(e09m_met, function(m) m[["cal"]], numeric(1)),
  tau_bloque    = unlist(e09m_tau_k),
  n_aliasadas   = vapply(e09m_post, function(p) p$n_aliasadas, integer(1))
)
e09m_spec_nombre <- c(base = "lambda.1se (baseline)", min = "lambda.min", pruned = "Pruned (stability >= 80%)")
series_all <- bind_rows(lapply(names(e09m_series), function(k)
  e09m_series[[k]] %>% transmute(periodo_id, tasa_formal, tasa_bloque, n, spec = e09m_spec_nombre[[k]])))

cat("\n=== D-112: METRICAS (posterior, muestra de prueba) ===\n")
print(metricas)
cat(sprintf("Ventana de las medidas: %s a %s (%d trimestres)\n", e09m_ventana[1], e09m_ventana[length(e09m_ventana)], length(e09m_ventana)))
cat(sprintf("  1se vs min:    r = %.4f | max delta = %.2f pp | bloque: r = %.4f, %.2f pp\n", cor_1se_min, delta_1se_min, e09m_blq$r_1se_min, e09m_blq$delta_1se_min))
cat(sprintf("  1se vs pruned: r = %.4f | max delta = %.2f pp | bloque: r = %.4f, %.2f pp\n", cor_1se_pru, delta_1se_pru, e09m_blq$r_1se_pruned, e09m_blq$delta_1se_pruned))
cat(sprintf("  min vs pruned: r = %.4f | max delta = %.2f pp | bloque: r = %.4f, %.2f pp\n", cor_min_pru, delta_min_pru, e09m_blq$r_min_pruned, e09m_blq$delta_min_pruned))

# 🪫 6. Guardar CSV ------------------------------------------------------------

path_csv <- file.path(DIR_REPORTES, "e09m_sparsity_sensitivity.csv")
write_csv(series_all, path_csv)

path_metricas <- file.path(DIR_REPORTES, "e09m_sparsity_metricas.csv")
write_csv(metricas, path_metricas)
cat("\nCSV series:", path_csv, "\n")
cat("CSV metricas:", path_metricas, "\n")

# 🪫 7. Figuras ----------------------------------------------------------------

dir_fig <- file.path(DIR_FIGURAS, "e09m_sparsity_sensitivity")
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)

# fig. 9.9 de la tesis — estándar canónico D-019/D-022 (portado del redibujo
# definitivo 13_redibujar_figuras_audit.R): eje temporal en años continuos,
# sin título interno (la leyenda va en el caption de Quarto).
# Etiquetas de display en español (los nombres internos de spec alimentan el
# contrato y NO se tocan — solo se recodifican para la figura)
# D-105 (DP-2, DP-3): con el posterior, la serie principal es la de e08a/e08b
# (coef_post) y esta figura sigue con el LASSO penalizado; el rotulo lo dice.
# Con el penalizado, el rotulo de siempre (bit a bit).
SPEC_ES <- c("lambda.1se (baseline)"      = if (AJUSTE_PROYECCION == "posterior")
                                              "lambda.1se (serie publicada)" else
                                              "lambda.1se (principal)",
             "lambda.min"                 = "lambda.min",
             "Pruned (stability >= 80%)"  = "Podada (estabilidad ≥ 80%)")
fig_series <- series_all %>%
  mutate(fecha = periodo_a_fecha(periodo_id),
         spec_es = factor(SPEC_ES[spec], levels = unname(SPEC_ES))) %>%
  ggplot(aes(x = fecha, y = tasa_formal * 100, color = spec_es)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.1) +
  scale_color_manual(values = setNames(c(COL_GLM, COL_LPM, COL_SLS), unname(SPEC_ES))) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  labs(x = NULL, y = "Tasa de formalidad", color = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom")

guardar_figura(fig_series, dir_fig, "series", 1, width = ANCHO_CANON, height = 3.3)
cat("Fig: series comparison saved\n")

# 🪫 8. Notas para el paper ----------------------------------------------------

path_notas <- file.path(DIR_REPORTES, "e09m_sparsity_notas.txt")
con_notas  <- file(path_notas, open = "wt", encoding = "UTF-8")

writeLines(c(
  "=== NOTAS PARA EL PAPER — R4-Q8 Sparsity Sensitivity ===",
  sprintf("Generado: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "",
  "--- Appendix G (nueva subseccion) ---",
  "",
  "Three GLM specifications were compared to assess sensitivity to predictor",
  "set size: the baseline (lambda.1se), a richer specification (lambda.min),",
  "and a pruned specification retaining only variables with bootstrap selection",
  "stability >= 80%.",
  "",
  sprintf("Specification  | N vars | AUC    | Brier  | Cal delta"),
  sprintf("lambda.1se     | %d     | %.4f | %.4f | %.1f pp",
          metricas$n_vars[1], metricas$auc_roc[1], metricas$brier[1], metricas$cal_delta_pp[1]),
  sprintf("lambda.min     | %d    | %.4f | %.4f | %.1f pp",
          metricas$n_vars[2], metricas$auc_roc[2], metricas$brier[2], metricas$cal_delta_pp[2]),
  sprintf("Pruned (>=80%%) | %d     | %.4f | %.4f | %.1f pp",
          metricas$n_vars[3], metricas$auc_roc[3], metricas$brier[3], metricas$cal_delta_pp[3]),
  "",
  sprintf("Series correlations: 1se-min r=%.4f | 1se-pruned r=%.4f", cor_1se_min, cor_1se_pru),
  sprintf("Max delta: 1se-min %.1f pp | 1se-pruned %.1f pp", delta_1se_min, delta_1se_pru),
  "",
  "Main levels and dynamics persist across all three specifications."
), con_notas)

close(con_notas)
cat("Notas:", path_notas, "\n")

# 🪫 9. Reporte HTML -----------------------------------------------------------

path_html <- file.path(DIR_REPORTES, "e09m_sparsity_sensitivity.html")
rmd_temp  <- tempfile(fileext = ".Rmd")
con       <- file(rmd_temp, open = "wt", encoding = "UTF-8")

writeLines('---
title: "Sparsity Sensitivity -- GLM"
subtitle: "R4-Q8: lambda.1se vs lambda.min vs pruned"
date: "Generado: `r format(Sys.time(), \'%d/%m/%Y %H:%M\')`"
output:
  html_document:
    theme: flatly
    toc: true
    toc_float: { collapsed: false }
    number_sections: true
    df_print: kable
---', con)

writeLines(sprintf('
```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,
                      fig.width = 11, fig.height = 6, dpi = 150)
library(tidyverse); library(knitr); library(kableExtra)
```

# Metrics comparison

```{r metricas}
m <- read.csv("%s")
m %%>%% kable(digits = 4) %%>%% kable_styling(font_size = 12)
```

# Series comparison

```{r series, fig.width=11, fig.height=6}
s <- read.csv("%s")
s %%>%%
  mutate(q = as.numeric(factor(periodo_id, levels = sort(unique(periodo_id))))) %%>%%
  ggplot(aes(x = q, y = tasa_formal*100, color = spec)) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.2) +
  labs(x = "Quarter", y = "Formality (%%)", color = "Spec") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
```

# Correlations

- 1se vs min: r = %.4f | max delta = %.1f pp
- 1se vs pruned: r = %.4f | max delta = %.1f pp
- min vs pruned: r = %.4f | max delta = %.1f pp
', gsub("\\\\", "/", path_metricas), gsub("\\\\", "/", path_csv),
   cor_1se_min, delta_1se_min, cor_1se_pru, delta_1se_pru,
   cor_min_pru, delta_min_pru), con)

close(con)
rmarkdown::render(input = rmd_temp, output_file = path_html,
                  quiet = TRUE, envir = new.env(parent = globalenv()))
unlink(rmd_temp)
cat("HTML:", path_html, "\n")

# 📦 Contrato -----------------------------------------------------------------

path_contrato_10m <- file.path(DIR_CONTRATOS, "e09m_contrato_sparsity.rds")

contrato_10m <- list(
  script          = "e09m_sparsity_sensitivity_GLM.R",
  fecha           = format(Sys.time(), "%Y-%m-%d %H:%M"),
  n_vars_baseline = metricas$n_vars[1],
  n_vars_min      = metricas$n_vars[2],
  n_vars_pruned   = metricas$n_vars[3],
  r_1se_pruned    = cor_1se_pru,
  r_1se_min       = cor_1se_min,
  delta_1se_pruned = delta_1se_pru,
  delta_1se_min    = delta_1se_min,
  r_min_pruned     = cor_min_pru,
  delta_min_pruned = delta_min_pru,
  sparsity_table   = metricas,
  # D-112: ventana de las medidas (TRIMESTRES_SERIE_MODELO), las mismas medidas solo en el bloque predicho, el τ del
  # bloque de cada especificación, y los valores de la construcción anterior (penalizado, Youden, todos los ocupados)
  ventana_ini      = e09m_ventana[1],
  ventana_fin      = e09m_ventana[length(e09m_ventana)],
  ventana_n        = length(e09m_ventana),
  bloque           = e09m_blq,
  tau_bloque       = unlist(e09m_tau_k),
  previo           = e09m_previo
)

saveRDS(contrato_10m, path_contrato_10m)
cat("\n📦 Contrato:", path_contrato_10m, "\n")

# 📑 Checklist y timer ---------------------------------------------------------

cat("\nChecklist:\n")
cat("  CSV series:  ", ifelse(file.exists(path_csv), "OK", "FALTA"), "\n")
cat("  CSV metrics: ", ifelse(file.exists(path_metricas), "OK", "FALTA"), "\n")
cat("  Figure:      ", ifelse(length(list.files(dir_fig, pattern = "\\.pdf$")) > 0, "OK", "FALTA"), "\n")
cat("  Notas:       ", ifelse(file.exists(path_notas), "OK", "FALTA"), "\n")
cat("  HTML:        ", ifelse(file.exists(path_html), "OK", "FALTA"), "\n")
cat("  Contrato:    ", ifelse(file.exists(path_contrato_10m), "OK", "FALTA"), "\n")

rm(overlap, X_overlap, series_all, cv_fit, recipe_prepped, contrato_10m)
gc(verbose = FALSE)

cat("\nTiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
