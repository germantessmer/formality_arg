# 🌟 e09k_coef_stability_GLM.R 🌟 ####
# OBJETIVO: Coefficient stability across LOCO quarter folds (R4-Q2)
#   Re-entrena GLM en cada fold LOCO (un fold por trimestre de TRIMESTRES_FORMALIDAD:
#   train en los demás, test en ese) y compara vectores de coeficientes de TODOS los
#   folds. Reporta correlaciones de todos los pares, top estables/inestables,
#   scatter plots.
# INPUTS:  rdos/datos/08_panel_formalidad_{SUFIJO_MODELO_GLM}.rds
# OUTPUTS: rdos/reportes/e09k_coef_stability_GLM.csv
#          rdos/reportes/e09k_coef_stability_GLM.html
#          rdos/figuras/e09k_coef_stability/e09k_coef_stability_scatter_NN.pdf
#            (un archivo por par de pliegues: choose(K, 2), K = length(TRIMESTRES_FORMALIDAD))
#          rdos/figuras/e09k_coef_stability/e09k_coef_stability_barras_01.pdf
#          rdos/reportes/e09k_coef_stability_notas.txt
# TIEMPO ESTIMADO: un LASSO por fold, un fold por trimestre de la ventana

# ⌛ Inicio contador de tiempo -------------------------------------------------

options(renv.config.auto.snapshot = FALSE)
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
cat("  Coefficient Stability — LOCO Quarter GLM\n")
cat("  Responde a R4-Q2\n")
cat("=", rep("=", 69), "\n", sep = "")

# 🪫 1. Cargar panel y preparar ------------------------------------------------

path_panel_08 <- file.path(DIR_DATOS,
                           paste0("08_panel_formalidad_", SUFIJO_MODELO_GLM, ".rds"))
panel <- safe_load(path_panel_08)

if ("theta_A" %in% names(panel) && !"theta_A_mA" %in% names(panel)) {
  panel <- panel %>% rename(theta_A_mA = theta_A, theta_B_mA = theta_B)
}

VARS_MODELO <- c(VARS_META_LASSO, "periodo_id", VARS_MODELO_LOCO)   # D-065: lista central (config/parametros.R)
hard_stop(all(VARS_MODELO %in% names(panel)),   # D-065: nada se descarta en silencio
          paste("Variables de la lista ausentes del panel:", paste(setdiff(VARS_MODELO, names(panel)), collapse = ", ")))
cat("Variables del modelo:", length(VARS_MODELO), "\n")

train_raw <- panel %>%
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

rm(panel); gc(verbose = FALSE)
cat("Overlap total:", nrow(train_raw), "obs\n")

theta_cols <- c("theta_A_mA", "theta_B_mA")
quarters <- TRIMESTRES_FORMALIDAD
# r_12, r_13 y r_23 del contrato piden al menos tres pliegues: premisa de la ventana, antes de estimar
hard_stop(length(quarters) >= 3,
          sprintf("e09k: la ventana tiene %d trimestres; la comparación pide al menos 3 pliegues",
                  length(quarters)))
e09k_qt<- function(p) sub("(\\d{4})_T([1-4])", "\\1T\\2", p)   # rótulos de texto: "2024_T4" -> "2024T4" (D-098)

# 🪫 2. LOCO loop — extraer coeficientes --------------------------------------

coef_list <- list()

cl <- makeCluster(min(N_CORES, 7))
registerDoParallel(cl)

for (q_idx in seq_along(quarters)) {

  q_test  <- quarters[q_idx]
  q_train <- setdiff(quarters, q_test)

  cat("\n--- Fold", q_idx, ": test =", q_test, "---\n")

  df_train <- train_raw %>% filter(periodo_id %in% q_train)

  df_rec_train <- df_train %>% select(-pondera, -formalidad_empleo, -codusu, -periodo_id)

  rec <- recipe(formalidad_bin ~ ., data = df_rec_train) %>%
    step_mutate(across(all_nominal_predictors(), ~ na_if(as.character(.), "Ns/Nr"))) %>%
    step_mutate(across(all_nominal_predictors(), ~ na_if(as.character(.), "Ns/Nc"))) %>%
    step_novel(all_nominal_predictors()) %>%
    step_unknown(all_nominal_predictors()) %>%
    step_dummy(all_nominal_predictors(), one_hot = FALSE) %>%
    step_zv(all_predictors()) %>%
    step_impute_median(all_numeric_predictors()) %>%
    prep(training = df_rec_train)

  X_train <- bake(rec, new_data = df_rec_train, composition = "matrix")
  X_train <- X_train[, colnames(X_train) != "formalidad_bin", drop = FALSE]
  y_train <- df_train$formalidad_bin
  w_train <- df_train$pondera / mean(df_train$pondera)

  pf <- rep(1, ncol(X_train))
  theta_idx <- which(colnames(X_train) %in% theta_cols)
  if (length(theta_idx) > 0) pf[theta_idx] <- 0

  cluster_ids <- unique(df_train$codusu)
  set.seed(SEED_GLOBAL + q_idx)
  fold_asignacion <- tibble(
    codusu = cluster_ids,
    fold   = sample(rep(seq_len(LASSO_N_FOLDS), length.out = length(cluster_ids)))
  )
  foldid_vec <- tibble(codusu = df_train$codusu) %>%
    left_join(fold_asignacion, by = "codusu") %>%
    pull(fold)

  cv_fit <- cv.glmnet(
    x = X_train, y = y_train, weights = w_train,
    alpha = 1, family = "binomial", penalty.factor = pf,
    type.measure = "auc", foldid = foldid_vec, parallel = TRUE
  )

  coef_vec <- as.vector(coef(cv_fit, s = "lambda.1se"))
  coef_names <- c("(Intercept)", colnames(X_train))

  coef_list[[q_idx]] <- tibble(
    variable = coef_names,
    coef     = coef_vec,
    fold     = q_idx,
    test_q   = q_test
  )

  n_sel <- sum(coef_vec[-1] != 0)
  cat("  lambda.1se =", round(cv_fit$lambda.1se, 6), "| vars sel =", n_sel, "\n")
}

stopCluster(cl)

# 🪫 3. Comparar coeficientes -------------------------------------------------

# Alinear por nombre: tomar union de variables, rellenar con 0 las ausentes
all_vars <- sort(unique(unlist(lapply(coef_list, function(x) x$variable))))

# Crear matriz alineada: una columna fold_k por pliegue estimado (§3.13 B: antes ncol = 3
# fijo, y los pliegues 4 y 5 se estimaban y se descartaban en silencio)
hard_stop(length(coef_list) == length(quarters),
          sprintf("e09k: el bucle LOCO devolvió %d pliegues y la ventana tiene %d trimestres",
                  length(coef_list), length(quarters)))
# Trimestre de prueba de cada pliegue, leído de lo que devolvió el bucle
e09k_test_q_por_fold <- vapply(coef_list, function(x) as.character(x$test_q[1]), character(1))
e09k_n_folds   <- length(quarters)
e09k_fold_cols <- paste0("fold_", seq_len(e09k_n_folds))

coef_mat <- matrix(0, nrow = length(all_vars), ncol = e09k_n_folds,
                   dimnames = list(all_vars, e09k_fold_cols))
for (q_idx in seq_len(e09k_n_folds)) {
  cl_df <- coef_list[[q_idx]]
  matched <- match(cl_df$variable, all_vars)
  coef_mat[matched, q_idx] <- cl_df$coef
}
# Una columna por trimestre de la ventana, y la columna k es el pliegue cuyo trimestre de
# prueba es quarters[k] (lo que devolvió el bucle, no solo la cantidad)
hard_stop(ncol(coef_mat) == length(quarters) && identical(e09k_test_q_por_fold, quarters),
          sprintf("e09k: coef_mat tiene %d columnas con trimestres de prueba [%s] y la ventana es [%s]",
                  ncol(coef_mat), paste(e09k_test_q_por_fold, collapse = ", "),
                  paste(quarters, collapse = ", ")))

df_coefs <- as_tibble(coef_mat, rownames = "variable") %>%
  mutate(across(all_of(e09k_fold_cols), as.numeric))

# Excluir intercept para correlaciones
df_coefs_noicpt <- df_coefs %>% filter(variable != "(Intercept)")
hard_stop(nrow(df_coefs_noicpt) > 0,
          "e09k: la tabla de términos está vacía (ningún pliegue devolvió coeficientes fuera del intercepto)")

# Correlaciones par-a-par, todos los pares. Orden: primero (1,2), (1,3), (2,3), que conservan
# el sentido de r_12, r_13, r_23 y de los scatter 01-03; después el resto en orden de combn.
e09k_pares_todos <- combn(e09k_n_folds, 2, simplify = FALSE)
e09k_pares_base  <- list(c(1L, 2L), c(1L, 3L), c(2L, 3L))
e09k_pares <- c(e09k_pares_base,
                Filter(function(p) !any(vapply(e09k_pares_base, identical, logical(1),
                                               as.integer(p))),
                       lapply(e09k_pares_todos, as.integer)))
hard_stop(length(e09k_pares) == length(e09k_pares_todos),
          "e09k: la lista de pares de pliegues no cubre todos los pares")

e09k_tabla_pares <- tibble(
  fold_i = vapply(e09k_pares, `[`, integer(1), 1),
  fold_j = vapply(e09k_pares, `[`, integer(1), 2)
) %>%
  mutate(
    test_quarter_i = quarters[fold_i],
    test_quarter_j = quarters[fold_j],
    r = map2_dbl(fold_i, fold_j,
                 ~ cor(df_coefs_noicpt[[e09k_fold_cols[.x]]],
                       df_coefs_noicpt[[e09k_fold_cols[.y]]]))
  )

cor_12 <- e09k_tabla_pares$r[e09k_tabla_pares$fold_i == 1 & e09k_tabla_pares$fold_j == 2]
cor_13 <- e09k_tabla_pares$r[e09k_tabla_pares$fold_i == 1 & e09k_tabla_pares$fold_j == 3]
cor_23 <- e09k_tabla_pares$r[e09k_tabla_pares$fold_i == 2 & e09k_tabla_pares$fold_j == 3]
e09k_r_mean <- mean(e09k_tabla_pares$r)
e09k_r_min  <- min(e09k_tabla_pares$r)   # rango sobre TODOS los pares (campos nuevos r_min, r_max)
e09k_r_max  <- max(e09k_tabla_pares$r)

cat("\n=== Correlaciones de vectores de coeficientes ===\n")
for (p_idx in seq_len(nrow(e09k_tabla_pares))) {
  cat(sprintf("Fold %d vs %d: r = %.4f\n", e09k_tabla_pares$fold_i[p_idx],
              e09k_tabla_pares$fold_j[p_idx], e09k_tabla_pares$r[p_idx]))
}
cat(sprintf("Media (%d pares): r = %.4f\n", nrow(e09k_tabla_pares), e09k_r_mean))

# Variables con mayor variabilidad (sobre todos los folds)
e09k_M <- as.matrix(df_coefs_noicpt[, e09k_fold_cols])
e09k_S <- sign(e09k_M)
df_coefs_noicpt <- df_coefs_noicpt %>%
  mutate(
    mean_coef = rowMeans(e09k_M),
    sd_coef   = apply(e09k_M, 1, sd),
    cv_coef   = ifelse(abs(mean_coef) > 0.001, sd_coef / abs(mean_coef), NA_real_),
    # Signo consistente? (el mismo signo en todos los folds; sign(0) cuenta como signo)
    sign_consistent = rowSums(e09k_S == e09k_S[, 1]) == e09k_n_folds,
    any_nonzero     = rowSums(e09k_M != 0) > 0,
    n_sel           = as.integer(rowSums(e09k_M != 0))   # en cuántos folds se seleccionó
  )
rm(e09k_M, e09k_S)

# Solo variables seleccionadas en al menos 1 fold
df_selected <- df_coefs_noicpt %>% filter(any_nonzero)

cat("\n=== Estabilidad de seleccion ===\n")
for (k in rev(seq_len(e09k_n_folds))) {
  cat(sprintf("Variables seleccionadas en %d/%d folds:", k, e09k_n_folds),
      sum(df_selected$n_sel == k), "\n")
}
cat(sprintf("Signo consistente (entre seleccionadas %d/%d):", e09k_n_folds, e09k_n_folds),
    sum(df_selected$sign_consistent & df_selected$n_sel == e09k_n_folds), "\n")

# Top 20 mas estables (por sd) entre seleccionadas en todos los folds
e09k_sel_todos <- df_selected %>%
  filter(n_sel == e09k_n_folds) %>%
  arrange(sd_coef)

cat("\n=== Top 20 variables MAS ESTABLES (menor sd entre folds) ===\n")
print(e09k_sel_todos %>% select(variable, all_of(e09k_fold_cols), mean_coef, sd_coef) %>%
        head(20), n = 20)

cat("\n=== Top 20 variables MENOS ESTABLES (mayor sd entre folds) ===\n")
print(e09k_sel_todos %>% arrange(desc(sd_coef)) %>%
        select(variable, all_of(e09k_fold_cols), mean_coef, sd_coef) %>%
        head(20), n = 20)

# 🪫 4. Guardar CSV ------------------------------------------------------------

path_csv <- file.path(DIR_REPORTES, "e09k_coef_stability_GLM.csv")
write_csv(df_coefs_noicpt, path_csv)
cat("\nCSV:", path_csv, "\n")

# 🪫 5. Figuras ----------------------------------------------------------------

dir_fig <- file.path(DIR_FIGURAS, "e09k_coef_stability")
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)

# Scatter plots fold-i vs fold-j: todos los pares, en el orden de e09k_tabla_pares
# (scatter 01-03 = pares 1-2, 1-3, 2-3, como antes; los pares nuevos siguen desde el 04)
pairs_list <- Map(c, e09k_tabla_pares$fold_i, e09k_tabla_pares$fold_j)
pair_cors  <- e09k_tabla_pares$r

# Estética canónica (D-018 → default; código del redibujo 04_redibujar_figuras_es.R)
q_corto <- per_corto(quarters)   # estilo 4T2024
for (p_idx in seq_along(pairs_list)) {
  fi <- pairs_list[[p_idx]][1]
  fj <- pairs_list[[p_idx]][2]
  col_i <- paste0("fold_", fi)
  col_j <- paste0("fold_", fj)

  fig <- df_selected %>%
    ggplot(aes(x = .data[[col_i]], y = .data[[col_j]])) +
    geom_point(alpha = 0.5, size = 1.5, color = COL_GLM) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = COL_OBSERVADO) +
    labs(
      title = sprintf("Estabilidad de coeficientes: fold %d vs fold %d", fi, fj),
      subtitle = sprintf("r de Pearson = %.4f | Trimestres de prueba: %s vs %s",
                         pair_cors[p_idx], q_corto[fi], q_corto[fj]),
      x = sprintf("Coeficientes (fold %d: prueba = %s)", fi, q_corto[fi]),
      y = sprintf("Coeficientes (fold %d: prueba = %s)", fj, q_corto[fj])
    ) +
    scale_x_continuous(labels = lbl_coma(1)) +
    scale_y_continuous(labels = lbl_coma(1)) +
    theme_paper() +
    coord_fixed()

  guardar_figura(fig, dir_fig, "scatter", p_idx, width = 7, height = 7)
  cat("  Scatter", fi, "vs", fj, "\n")
}

# Consistencia de la selección entre folds
n_folds_selected <- df_selected %>%
  count(n_sel) %>%
  mutate(label = factor(paste0(n_sel, "/", e09k_n_folds, " folds"),
                        levels = paste0(seq_len(e09k_n_folds), "/", e09k_n_folds, " folds")))

fig_sel <- n_folds_selected %>%
  ggplot(aes(x = label, y = n)) +
  geom_col(fill = COL_GLM, width = 0.5) +
  geom_text(aes(label = n), vjust = -0.3) +
  labs(title = "Consistencia de la selección de variables entre folds LOCO",
       x = "Seleccionada en N folds", y = "Cantidad de variables") +
  theme_paper()

guardar_figura(fig_sel, dir_fig, "barras", 1, width = 6, height = 5)
cat("  Selection consistency saved\n")

# 🪫 6. Notas para el paper ----------------------------------------------------

path_notas <- file.path(DIR_REPORTES, "e09k_coef_stability_notas.txt")
con_notas  <- file(path_notas, open = "wt", encoding = "UTF-8")

writeLines(c(
  "=== NOTAS PARA EL PAPER — R4-Q2 Coefficient Stability ===",
  sprintf("Generado: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "",
  "--- Appendix G (Predictive Models, nueva subseccion) ---",
  "",
  "To assess the stability of the estimated coefficients across the short",
  sprintf("overlap window, we compare the LASSO coefficient vectors from the %d", e09k_n_folds),
  "leave-one-quarter-out folds.",
  "",
  sprintf("Pairwise Pearson correlations of coefficient vectors:"),
  sprintf("  Fold %d vs %d (test %s vs %s): r = %.4f",
          e09k_tabla_pares$fold_i, e09k_tabla_pares$fold_j,
          e09k_qt(e09k_tabla_pares$test_quarter_i), e09k_qt(e09k_tabla_pares$test_quarter_j),
          e09k_tabla_pares$r),
  sprintf("  Mean (%d pairs): r = %.4f", nrow(e09k_tabla_pares), e09k_r_mean),
  "",
  sprintf("Variables selected in %d/%d folds: %d", e09k_n_folds, e09k_n_folds,
          sum(df_selected$n_sel == e09k_n_folds)),
  sprintf("Of those, sign-consistent: %d",
          sum(df_selected$sign_consistent & df_selected$n_sel == e09k_n_folds)),
  "",
  "The high pairwise correlations and near-complete sign consistency confirm",
  "that the prediction rule is not driven by quarter-specific artifacts.",
  "",
  "--- Cuerpo (Sec 4.3, una oracion) ---",
  "",
  sprintf("Coefficient vectors from the %d LOCO folds are highly correlated", e09k_n_folds),
  sprintf("(mean pairwise r = %.3f), with [N] of [M] selected variables",
          e09k_r_mean),
  "retaining consistent signs across all folds (Appendix [X])."
), con_notas)

close(con_notas)
cat("\nNotas:", path_notas, "\n")

# 🪫 7. Reporte HTML -----------------------------------------------------------

path_html <- file.path(DIR_REPORTES, "e09k_coef_stability_GLM.html")
rmd_temp  <- tempfile(fileext = ".Rmd")
con       <- file(rmd_temp, open = "wt", encoding = "UTF-8")

writeLines('---
title: "Coefficient Stability -- LOCO Quarter GLM"
subtitle: "R4-Q2: Formal stability diagnostics"
date: "Generado: `r format(Sys.time(), \'%d/%m/%Y %H:%M\')`"
output:
  html_document:
    theme: flatly
    toc: true
    toc_float: { collapsed: false }
    number_sections: true
    df_print: kable
---', con)

# Filas de la tabla de pares (todos los pares de folds), armadas fuera de la plantilla
e09k_filas_pares <- paste(sprintf("| Fold %d vs %d | %.4f |",
                                  e09k_tabla_pares$fold_i, e09k_tabla_pares$fold_j,
                                  e09k_tabla_pares$r),
                          collapse = "\n")

writeLines(sprintf('
```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,
                      fig.width = 8, fig.height = 7, dpi = 150)
library(tidyverse); library(knitr); library(kableExtra)
```

# Coefficient correlations

Pairwise Pearson correlations of LASSO coefficient vectors (excluding intercept), %d folds:

| Pair | r |
|------|---|
%s
| **Mean** | **%.4f** |

# Variable selection consistency

```{r sel-table}
df <- read.csv("%s")
fc <- grep("^fold_[0-9]+$", names(df), value = TRUE)
K  <- length(fc)
df_sel <- df %%>%% filter(any_nonzero)
for (k in rev(seq_len(K))) {
  cat(sprintf("Variables selected in %%d/%%d:", k, K), sum(df_sel$n_sel == k), "\\n")
}

df_all <- df_sel %%>%% filter(n_sel == K)
cat(sprintf("Sign-consistent (%%d/%%d):", K, K), sum(df_all$sign_consistent), "\\n")
```

# Top stable and unstable variables

```{r top-vars}
cat("\\n--- Most stable (lowest sd) ---\\n")
df_all %%>%% arrange(sd_coef) %%>%%
  select(variable, all_of(fc), mean_coef, sd_coef) %%>%%
  head(20) %%>%% kable(digits = 4) %%>%% kable_styling(font_size = 11)
```

```{r unstable}
cat("\\n--- Least stable (highest sd) ---\\n")
df_all %%>%% arrange(desc(sd_coef)) %%>%%
  select(variable, all_of(fc), mean_coef, sd_coef) %%>%%
  head(20) %%>%% kable(digits = 4) %%>%% kable_styling(font_size = 11)
```
', e09k_n_folds, e09k_filas_pares, e09k_r_mean,
   gsub("\\\\", "/", path_csv)), con)

close(con)

rmarkdown::render(input = rmd_temp, output_file = path_html,
                  quiet = TRUE, envir = new.env(parent = globalenv()))
unlink(rmd_temp)
cat("HTML:", path_html, "\n")

# 📦 Contrato -----------------------------------------------------------------

path_contrato_10k <- file.path(DIR_CONTRATOS, "e09k_contrato_coef_stability.rds")

# §3.13 B: n_vars_all3 conserva el nombre (DD-21) y cuenta los términos seleccionados en
# TODOS los folds (length(quarters)), no solo en los 3 primeros
n_vars_all3 <- sum(e09k_sel_todos$n_sel == e09k_n_folds)
n_sign_consistent <- sum(e09k_sel_todos$sign_consistent &
                         e09k_sel_todos$n_sel == e09k_n_folds)

# §3.13 B, efecto_con_B (cambian de VALOR por el defecto corregido; los nombres no cambian, DD-21):
#   r_mean             media de las correlaciones de TODOS los pares (antes: 3 pares, folds 1-3)
#   n_vars_all3        términos seleccionados en los K folds (antes: en los folds 1-3)
#   n_sign_consistent  de esos, con signo consistente en los K folds (antes: en los folds 1-3)
#   .csv               columnas fold_4 (y fold_5 en T5) y n_sel nuevas; mean_coef, sd_coef,
#                      cv_coef, sign_consistent y any_nonzero calculados sobre las K columnas
#   figuras            scatter_04..06 (4T) o 04..10 (T5) nuevos; barras_01 rotula k/K folds
#   r_12, r_13, r_23   sin cambio de nombre ni de sentido (pares 1-2, 1-3, 2-3)
#   Consumidores: tesis/generar_variables.R (coef_r_min/coef_r_max desde r_12/r_13/r_23, que
#   ahora deben leer r_min/r_max; coef_n_comunes y coef_n_signo cambian de valor; cap. 9) y
#   paper/_common.R de C:\formalidad_rev (coefRmean, coefNallThree cambian de valor).
#   K = length(TRIMESTRES_FORMALIDAD): 4 en la canónica, 5 en T5.

contrato_10k <- list(
  script              = "e09k_coef_stability_GLM.R",
  fecha               = format(Sys.time(), "%Y-%m-%d %H:%M"),
  r_12                = cor_12,
  r_13                = cor_13,
  r_23                = cor_23,
  # §3.13 B: r_mean y n_vars_all3 conservan el nombre (DD-21) y pasan a todos los pliegues:
  # r_mean es la media de las correlaciones de TODOS los pares; n_vars_all3 y
  # n_sign_consistent cuentan los términos seleccionados en todos los pliegues.
  r_mean              = e09k_r_mean,
  n_vars_all3         = n_vars_all3,
  n_sign_consistent   = n_sign_consistent,
  # §3.13 A5 (DD-19): por término, coeficiente por pliegue (fold_k, uno por trimestre de la
  # ventana), media, sd, CV, consistencia de signo y n_sel (en cuántos pliegues se
  # seleccionó): la misma tabla que va al .csv. test_quarter_by_fold dice qué trimestre de
  # prueba corresponde a cada columna fold_k de la tabla.
  # sign_consistent es TRUE también en los términos que ningún pliegue seleccionó
  # (sign(0) == sign(0)): filtrar any_nonzero antes de leerlo.
  tabla_terminos      = as.data.frame(df_coefs_noicpt),
  test_quarter_by_fold = setNames(e09k_test_q_por_fold, colnames(coef_mat)),
  n_pliegues_estimados = length(coef_list),
  n_pliegues_tabla     = ncol(coef_mat),
  # §3.13 B (nuevo): correlación de cada par de pliegues (fold_i < fold_j) con sus trimestres
  # de prueba; las tres primeras filas son r_12, r_13 y r_23
  tabla_pares_pliegues = as.data.frame(e09k_tabla_pares),
  # §3.13 B (nuevo): mínimo y máximo de las correlaciones de TODOS los pares de pliegues
  # (min/max de r_12, r_13, r_23 omite los pares con el fold 4 y el 5)
  r_min                = e09k_r_min,
  r_max                = e09k_r_max
)

saveRDS(contrato_10k, path_contrato_10k)
cat("\n📦 Contrato:", path_contrato_10k, "\n")

# 📑 Checklist y timer ---------------------------------------------------------

cat("\nChecklist:\n")
cat("  CSV:  ", ifelse(file.exists(path_csv),  "OK", "FALTA"), "\n")
cat("  HTML: ", ifelse(file.exists(path_html), "OK", "FALTA"), "\n")
cat("  Notas:", ifelse(file.exists(path_notas),"OK", "FALTA"), "\n")
cat("  Contrato:", ifelse(file.exists(path_contrato_10k), "OK", "FALTA"), "\n")

rm(train_raw, df_coefs, df_coefs_noicpt, coef_list, contrato_10k)
gc(verbose = FALSE)

cat("\nTiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
