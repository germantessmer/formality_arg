# 🌟 e07o_lasso_reporte_SLS.R 🌟 ####
# OBJETIVO:
#    Reporte HTML exhaustivo Capa 4 SLS para el paper.
#    Consolida resultados de 07a-07d SLS.
#    Incluye tabla comparativa LPM vs GLM vs SLS (tabla central del paper).
#
# INPUTS SLS:
#    - PATH_07A_CONTRATO_SLS  (c07a)
#    - PATH_07_MODELO_SLS     (cv_fit)
#    - PATH_07B_CONTRATO_SLS  (c07b)
#    - PATH_07C_CONTRATO_SLS  (c07c)
#    - PATH_07D_CONTRATO_SLS  (c07d)
#
# INPUTS COMPARATIVOS (para tabla LPM vs GLM vs SLS):
#    - PATH_07B_CONTRATO      (c07b_lpm)
#    - PATH_07B_CONTRATO_GLM  (c07b_glm)
#
# OUTPUTS:
#    - PATH_07E_HTML_SLS   (rdos/reportes/e07o_reporte_SLS_SLS3T.html)
#    - rdos/reportes/e07o_notas_paper_SLS3T.txt
#
# NOMBRES REALES DE COLUMNAS SLS (verificados en ejecución):
#    c07b$metricas_clf: $f1 | $mcc | $umbral | $accuracy | $sensibilidad
#                       $especificidad | $precision | $kappa
#    c07b$roc_df:       fpr|tpr  (o especificidad|sensibilidad)
#    c07b$pr_df:        recall|precision
#    c07b$hl_df:        grupo|n|obs_mean|pred_mean
#    c07b$vif_tabla:    variable|GVIF|df|GVIF_adj  (SLS — no vif_comparable)
#    c07b$tabla_ols:    term|estimate|std.error|statistic|p.value|significancia|GVIF_adj
#    c07b$comp_coefs:   variable|coef_lasso|coef_ols|se_ols|p_ols|sig_ols|seleccion_pct
#    c07b$historial_n:  vector numérico (N por iteración κ̂γ)
#    c07d$boot_interact: variable|seleccion_pct|coef_media_global|coef_media_cond|
#                        coef_sd|coef_ic_low|coef_ic_high
#    c07d$metricas_clf: Metrica|Valor_07d|Valor_07b|Delta  (LONG)
#
# SECCIONES NUEVAS vs LPM/GLM (SLS-específicas):
#    §3  Algoritmo κ̂γ (recorte iterativo): historial, pérdida muestral
#    §8  Tabla comparativa LPM vs GLM vs SLS (tabla central del paper)
#    §9  Calibración SLS: H-L de referencia; pred. fuera [0,1] por muestra
#
# LECCIONES APLICADAS:
#    D-054 — cada número y cada frase que depende de un número salen de los
#            contratos (campo_contrato); sin valores de respaldo escritos a mano
#    65 — gsub("\\\\.", ...) dentro de cat() que genera Rmd
#    67 — SLS = gaussian; metricas_clf puede ser list o tibble wide
#    72 — R² SLS sobre κ̂γ, no comparable con LPM
#    73 — Pred. fuera [0,1] test SLS: OOS no garantizado
#
# AUTOR: Proyecto EPH Formalidad | FECHA: 2026-03-07

# 📚 Librerias -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(knitr)
  library(kableExtra)
  library(ggplot2)
  library(patchwork)
  library(glmnet)
  library(rmarkdown)
  library(tictoc)
})

# 🔧 Cargar configuracion y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))


# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e07o SLS - Reporte")
start_time <- Sys.time()
cat("===================================================================\n")
cat("SCRIPT 07e - REPORTE SLS EXHAUSTIVO + TABLA COMPARATIVA\n")
cat("Inicio:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

# 🪫 1. Carga de contratos -----------------------------------------------------
cat("-- 1. Carga de contratos ------------------------------------------\n")

c07a   <- readRDS(PATH_07A_CONTRATO_SLS)
cat("   [OK] c07a:", basename(PATH_07A_CONTRATO_SLS), "\n")

cv_fit <- readRDS(PATH_07_MODELO_SLS)
cat("   [OK] cv_fit:", basename(PATH_07_MODELO_SLS), "\n")

c07b   <- readRDS(PATH_07B_CONTRATO_SLS)
cat("   [OK] c07b:", basename(PATH_07B_CONTRATO_SLS), "\n")

c07c   <- readRDS(PATH_07C_CONTRATO_SLS)
cat("   [OK] c07c:", basename(PATH_07C_CONTRATO_SLS), "\n")

c07d   <- readRDS(PATH_07D_CONTRATO_SLS)
cat("   [OK] c07d:", basename(PATH_07D_CONTRATO_SLS), "\n")

# Contratos comparativos (LPM y GLM). D-054: son obligatorios; sin ellos el
# comparativo no se puede armar y el reporte frena.
hard_stop(file.exists(PATH_07B_CONTRATO) && file.exists(PATH_07B_CONTRATO_GLM),
          "e07o: faltan los contratos post-LASSO del LPM (e07b) o del GLM (e07g)")
c07b_lpm <- readRDS(PATH_07B_CONTRATO)
c07b_glm <- readRDS(PATH_07B_CONTRATO_GLM)
cat("   [OK] c07b_lpm:", basename(PATH_07B_CONTRATO), "\n")
cat("   [OK] c07b_glm:", basename(PATH_07B_CONTRATO_GLM), "\n")

# 🪫 2. Helpers y extraccion de valores ----------------------------------------
cat("-- 2. Helpers y extraccion de valores -----------------------------\n")

fmt_n <- function(x) format(x, big.mark = ",")

# MSE desde cv_fit
mse_1se <- cv_fit$cvm[cv_fit$lambda == cv_fit$lambda.1se]
mse_min <- min(cv_fit$cvm)

# ── c07b$metricas_clf: puede ser list named o tibble wide (lección 67) ────────
# D-046: SIN valores de respaldo. Hasta D-046 cada campo tenía un número escrito
# a mano "por si faltaba", y uno faltaba de verdad: `pct_pred_fuera_01` no existe
# en el contrato 07l (el campo es `pct_fuera_01_test`), así que el reporte venía
# imprimiendo 21,17 de una corrida vieja. Si falta un campo, se frena.
mc <- c07b$metricas_clf
req_mc <- function(campo) {
  v <- tryCatch(mc[[campo]], error = function(e) NULL)
  hard_stop(!is.null(v) && length(v) > 0,
            paste0("e07o: falta metricas_clf$", campo, " en el contrato 07l SLS"))
  v[1]
}
req <- function(campo) {
  v <- c07b[[campo]]
  hard_stop(!is.null(v) && length(v) > 0,
            paste0("e07o: falta ", campo, " en el contrato 07l SLS"))
  v[1]
}

val_f1       <- req_mc("f1")
val_mcc      <- req_mc("mcc")
val_kappa    <- req_mc("kappa")
val_accuracy <- req_mc("accuracy")
val_sens     <- req_mc("sensibilidad")
val_spec     <- req_mc("especificidad")
val_ppv      <- req_mc("precision")
val_umbral   <- req_mc("umbral")

SLS_AUC_TEST   <- req("auc_roc")
SLS_AUC_PR     <- req("auc_pr")
SLS_R2         <- req("ols_r2")
SLS_R2_ADJ     <- req("ols_r2_adj")
SLS_N_KAPPA    <- req("n_final")
SLS_N_INICIAL  <- req("n_inicial")
SLS_PCT_LOSS   <- req("pct_loss")
SLS_N_ITERS    <- req("n_iteraciones")
SLS_FUERA_TRAIN <- req("pct_fuera_01_train")   # cero por construcción de κ̂γ; se lee igual
SLS_FUERA_TEST  <- req("pct_fuera_01_test")
SLS_HL_PVAL     <- req("hl_pval")               # referencia: H-L no aplica formalmente a un modelo lineal
SLS_UMBRAL_LOSS <- req("umbral_pct_loss")

# ── Valores comparativos LPM / GLM, de sus contratos (D-054) ──────────────────
# Hasta el 24/10/2026 se leían con funciones que devolvían NA en silencio y había
# constantes escritas a mano, una falsa: "el LPM lineal no tiene H-L" (el contrato
# e07b trae hl_pval). Ahora todo sale del contrato o el reporte frena.
# Ceros por construcción, no datos: el LPM y el GLM no recortan la muestra.
LPM_PCT_LOSS <- 0
GLM_PCT_LOSS <- 0
mc_de <- function(obj, origen, col) {
  mc2 <- campo_contrato(obj, "metricas_clf", origen)
  hard_stop(col %in% names(mc2), paste0("e07o: falta metricas_clf$", col, " en ", origen))
  mc2[[col]][1]
}

# ── LPM (e07b) ─────────────────────────────────────────────────────────────────
LPM_AUC_TEST   <- campo_contrato(c07b_lpm, "auc_roc", "e07b")
LPM_AUC_PR     <- campo_contrato(c07b_lpm, "auc_pr", "e07b")
LPM_R2         <- campo_contrato(c07b_lpm, "ols_r2", "e07b")
LPM_F1         <- mc_de(c07b_lpm, "e07b", "f1")
LPM_MCC        <- mc_de(c07b_lpm, "e07b", "mcc")
LPM_FUERA_TEST <- campo_contrato(c07b_lpm, "pct_fuera_01", "e07b")
LPM_UMBRAL     <- campo_contrato(c07b_lpm, "umbral_youden", "e07b")
LPM_HL_PVAL    <- campo_contrato(c07b_lpm, "hl_pval", "e07b")
LPM_BP_PVAL    <- campo_contrato(c07b_lpm, "bp_pval", "e07b")
LPM_ACCURACY   <- mc_de(c07b_lpm, "e07b", "accuracy")
LPM_SENS       <- mc_de(c07b_lpm, "e07b", "sensibilidad")
LPM_SPEC       <- mc_de(c07b_lpm, "e07b", "especificidad")
LPM_PPV        <- mc_de(c07b_lpm, "e07b", "precision")
LPM_KAPPA      <- mc_de(c07b_lpm, "e07b", "kappa")

# ── GLM (e07g) ─────────────────────────────────────────────────────────────────
GLM_AUC_TEST   <- campo_contrato(c07b_glm, "auc_roc", "e07g")
GLM_AUC_PR     <- campo_contrato(c07b_glm, "auc_pr", "e07g")
GLM_R2_PSEUDO  <- campo_contrato(c07b_glm, "glm_pseudo_r2", "e07g")   # McFadden
GLM_F1         <- mc_de(c07b_glm, "e07g", "f1")
GLM_MCC        <- mc_de(c07b_glm, "e07g", "mcc")
GLM_HL_PVAL    <- campo_contrato(c07b_glm, "hl_pval", "e07g")
GLM_UMBRAL     <- campo_contrato(c07b_glm, "umbral_youden", "e07g")
GLM_FUERA_TEST <- campo_contrato(c07b_glm, "pct_fuera_01", "e07g")
GLM_ACCURACY   <- mc_de(c07b_glm, "e07g", "accuracy")
GLM_SENS       <- mc_de(c07b_glm, "e07g", "sensibilidad")
GLM_SPEC       <- mc_de(c07b_glm, "e07g", "especificidad")
GLM_PPV        <- mc_de(c07b_glm, "e07g", "precision")
GLM_KAPPA      <- mc_de(c07b_glm, "e07g", "kappa")

# ── Frases que dependen de un número (D-054) ─────────────────────────────────
fmt_p <- function(p) if (p < 2e-16) "p < 2e-16" else sprintf("p = %.3g", p)
PERIODO_PANEL_TXT <- paste0(TRIM_INI, "T", ANIO_INI, "-", TRIM_FIN, "T", ANIO_FIN)
PERIODO_TEST_TXT  <- paste0(sub("^(\\d{4})_T(\\d)$", "\\2T\\1", TRIMESTRES_FORMALIDAD[1]), "-",
                            sub("^(\\d{4})_T(\\d)$", "\\2T\\1", tail(TRIMESTRES_FORMALIDAD, 1)))
SLS_N_TEST <- req("n_test")

txt_umbral_loss <- sprintf("La pérdida de %.2f%% %s el umbral de referencia del %s%%.",
                           SLS_PCT_LOSS, if (isTRUE(req("alerta_pct_loss"))) "supera" else "no supera",
                           SLS_UMBRAL_LOSS)

tab_ols_07l <- campo_contrato(c07b, "tabla_ols", "e07l")
describir_theta <- function(term_theta, nombre) {
  f <- tab_ols_07l[tab_ols_07l$term == term_theta, ]
  hard_stop(nrow(f) == 1, paste0("tabla_ols de e07l sin la fila ", term_theta))
  sprintf("%s: coeficiente %+.4f (EE agrupado %.4f; %s), %s al 5%%",
          nombre, f$estimate, f$std.error, fmt_p(f$p.value),
          if (f$p.value < 0.05) "significativo" else "no significativo")
}
txt_theta_A <- describir_theta("theta_A_mA", "theta_A (factor cognitivo)")
txt_theta_B <- describir_theta("theta_B_mA", "theta_B (factor socioemocional)")

txt_calibracion <- sprintf(paste0("Hosmer-Lemeshow: GLM %s (%s al 5%%); LPM %s y SLS %s, ",
                                  "como referencia (no aplica formalmente a modelos lineales)."),
                           fmt_p(GLM_HL_PVAL), if (GLM_HL_PVAL < 0.05) "rechaza" else "no rechaza",
                           fmt_p(LPM_HL_PVAL), fmt_p(SLS_HL_PVAL))

# c07d$boot_interact: derivar columna 'estable' si no existe
if (!is.null(c07d$boot_interact) && nrow(c07d$boot_interact) > 0) {
  if (!"estable" %in% names(c07d$boot_interact)) {
    c07d$boot_interact$estable <- c07d$boot_interact$seleccion_pct >= 80
  }
}

# Neutralidad temporal (e07m) e interacciones (e07n), de sus contratos (D-054)
tab_temp_07c   <- campo_contrato(c07c, "tabla_temporal", "e07m")
efecto_temp_pp <- if (nrow(tab_temp_07c) > 0)
  100 * max(abs(c(tab_temp_07c$coef_ic_low, tab_temp_07c$coef_ic_high))) else NA_real_
txt_efecto_temp <- if (is.finite(efecto_temp_pp))
  sprintf("efecto máximo (IC 95%% bootstrap) %.2f pp", efecto_temp_pp) else
  "ninguna variable temporal pasa la receta"
n_temp_boot10 <- campo_contrato(c07c, "n_temp_sel_boot10", "e07m")
txt_neutralidad <- sprintf(paste0("%s: %s de %s variables temporales seleccionadas en lambda.1se ",
                                  "(%s con bootstrap >= 10%%); %s; Delta AUC %+.4f"),
                           if (isTRUE(campo_contrato(c07c, "neutralidad_confirmada", "e07m")))
                             "Neutralidad temporal confirmada" else "Neutralidad temporal NO confirmada",
                           campo_contrato(c07c, "n_vars_temp_sel_1se", "e07m"),
                           campo_contrato(c07c, "n_vars_temp_recipe", "e07m"),
                           n_temp_boot10, txt_efecto_temp,
                           campo_contrato(c07c, "delta_auc_vs_07b", "e07m"))

n_interact_est_07d <- campo_contrato(c07d, "n_interact_estable", "e07n")
delta_auc_07d      <- campo_contrato(c07d, "delta_auc_vs_07b", "e07n")
txt_interacciones <- sprintf(paste0("Con las interacciones quedan %d estables (bootstrap >= 80%%) y el AUC ",
                                    "de prueba cambia en %+.4f (%s). El pipeline sigue con el modelo base (07b)."),
                             n_interact_est_07d, delta_auc_07d,
                             if (delta_auc_07d > 0) "mejora" else "no mejora")

# Historial κ̂γ para gráfico
historial_kappa <- tryCatch(c07b$historial_n, error = function(e) NULL)

cat("   [OK] Valores extraídos\n")
cat(sprintf("   SLS AUC=%.4f | R²(κ̂γ)=%.4f | N κ̂γ=%s | Pérdida=%.1f%%\n",
            SLS_AUC_TEST, SLS_R2, fmt_n(SLS_N_KAPPA), SLS_PCT_LOSS))
cat(sprintf("   LPM AUC=%.4f | GLM AUC=%.4f\n", LPM_AUC_TEST, GLM_AUC_TEST))

# 🪫 3. Paths de output --------------------------------------------------------
PATH_TXT_07E <- file.path(DIR_REPORTES, paste0("e07o_notas_paper_", SUFIJO_MODELO_SLS, ".txt"))

cat("   HTML ->", PATH_07E_HTML_SLS, "\n")
cat("   TXT  ->", PATH_TXT_07E, "\n\n")

# 🪫 4. Construir Rmd por secciones --------------------------------------------
cat("-- 3. Construyendo Rmd por secciones ------------------------------\n")

rmd_temp <- tempfile(fileext = ".Rmd")
con <- file(rmd_temp, open = "wt", encoding = "UTF-8")

# ---- YAML + SETUP ----
cat('---
title: "Modelo SLS -- Reporte Exhaustivo Capa 4"
subtitle: "Proyecto EPH Argentina - Formalidad Laboral `r PERIODO_PANEL_TXT`"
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

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE,
                      fig.width = 10, fig.height = 6, dpi = 150)
library(tidyverse)
library(knitr)
library(kableExtra)
library(ggplot2)
library(patchwork)
```

# Resumen Ejecutivo {.unnumbered}

```{r resumen_ejecutivo}
kpi <- tibble(
  Indicador = c(
    "N entrenamiento (total)", "N test",
    "N submuestra kappa (kgamma)", "Perdida muestral kappa",
    "Iteraciones convergencia", "Variables candidatas LASSO",
    "Variables seleccionadas (lambda.1se)", "Variables OLS post-LASSO",
    "lambda.1se", "lambda.min", "MSE CV (lambda.1se)", "MSE CV (lambda.min)",
    "R2 (sobre kappa)", "R2 ajustado (sobre kappa)",
    "AUC-ROC test", "AUC-PR", "F1-Score", "MCC",
    "Pred. fuera [0,1] -- train (kappa)", "Pred. fuera [0,1] -- test",
    "Umbral Youden"
  ),
  Valor = c(
    fmt_n(c07a$n_train), fmt_n(c07a$n_test),
    fmt_n(SLS_N_KAPPA), paste0(sprintf("%.2f", SLS_PCT_LOSS), "% (umbral: ", SLS_UMBRAL_LOSS, "%)"),
    as.character(SLS_N_ITERS),
    as.character(c07a$n_vars_candidatas),
    as.character(c07a$n_vars_sel_1se),
    as.character(c07b$vars_ols %>% length()),
    sprintf("%.6f", cv_fit$lambda.1se),
    sprintf("%.6f", cv_fit$lambda.min),
    sprintf("%.6f", mse_1se),
    sprintf("%.6f", mse_min),
    paste0(sprintf("%.4f", SLS_R2), " (**)"),
    sprintf("%.4f", SLS_R2_ADJ),
    sprintf("%.4f", SLS_AUC_TEST),
    sprintf("%.4f", SLS_AUC_PR),
    sprintf("%.4f", val_f1),
    sprintf("%.4f", val_mcc),
    paste0(sprintf("%.2f", SLS_FUERA_TRAIN), "% (por construccion)"),
    paste0(sprintf("%.2f", SLS_FUERA_TEST), "% (**)"),
    sprintf("%.4f", val_umbral)
  )
)

kable(kpi, format = "html", align = c("l", "r"),
      caption = "Indicadores clave del modelo SLS -- Capa 4") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "center") %>%
  row_spec(c(15, 17, 18), bold = TRUE, background = "#d4edda") %>%
  row_spec(c(3,4,5,19,20), background = "#fff3cd") %>%
  column_spec(1, width = "22em")
```

> (**) R2 calculado sobre submuestra convergida kappa (N = `r fmt_n(SLS_N_KAPPA)`), NO sobre el train completo. Ver seccion algoritmo de recorte.
> (**) Pred. fuera [0,1] en test refleja que el modelo SLS no garantiza acotamiento out-of-sample; requiere clipping en backcasting.

---

', file = con)

# ---- METODOLOGIA ----
cat('# Metodologia

## Especificacion del modelo SLS

El **Sequential Least Squares (SLS)** combina seleccion LASSO con OLS sobre una submuestra convergida:

$$P(\\text{Formal}_i = 1 | X_i) = X_i \\beta, \\quad i \\in \\hat{\\kappa}_{\\gamma}$$

donde $\\hat{\\kappa}_{\\gamma}$ es la submuestra convergida (ver seccion Algoritmo de Recorte).

**Procedimiento de tres etapas:**

1. **Seleccion LASSO** (e07k): `cv.glmnet(family="gaussian")` con 10-fold CV por cluster. $\\theta_A$ y $\\theta_B$ con `penalty.factor = 0` (siempre incluidos).
2. **Recorte iterativo** (e07l): Algoritmo $\\hat{\\kappa}_{\\gamma}$ que elimina observaciones con predicciones OLS fuera de $[0,1]$. Convergencia en `r SLS_N_ITERS` iteraciones. Perdia muestral: `r sprintf("%.2f", SLS_PCT_LOSS)`%.
3. **OLS post-LASSO sobre** $\\hat{\\kappa}_{\\gamma}$ (e07l): Regresion OLS sobre las variables seleccionadas, restringida a la submuestra convergida. SE clusterizados por `codusu`.

**Ventana de entrenamiento:** ', sprintf("Ultimos %d trimestres (%s)", N_TRIMESTRES_TRAINING, paste(gsub("_", "", TRIMESTRES_FORMALIDAD), collapse = ", ")), '. Universo: ocupados con formalidad_empleo en {Formal oficial, Informal oficial}.

---

', file = con)

# ---- ALGORITMO KAPPA ----
cat('# Algoritmo de Recorte Iterativo (kappa)

Esta seccion es exclusiva del modelo SLS. El algoritmo define la submuestra $\\hat{\\kappa}_{\\gamma}$ sobre la que se estima el OLS final.

## Estadisticas del recorte

```{r kappa_stats}
tibble(
  Estadistico = c(
    "N inicial (train completo)",
    "N final (kappa convergida)",
    "Observaciones recortadas",
    "Perdida muestral",
    "Umbral perdida (referencia)",
    "Iteraciones hasta convergencia",
    "Convergencia lograda",
    "Variable aliasada eliminada"
  ),
  Valor = c(
    fmt_n(SLS_N_INICIAL),
    fmt_n(SLS_N_KAPPA),
    fmt_n(SLS_N_INICIAL - SLS_N_KAPPA),
    paste0(sprintf("%.2f", SLS_PCT_LOSS), "%"),
    paste0(SLS_UMBRAL_LOSS, "% (alerta metodologica)"),
    as.character(SLS_N_ITERS),
    if (isTRUE(req("converged"))) "SI" else "NO",
    local({
      hard_stop("vars_aliasadas" %in% names(c07b), "e07o: falta vars_aliasadas en el contrato 07l SLS")
      if (length(c07b$vars_aliasadas) == 0) "ninguna" else paste(c07b$vars_aliasadas, collapse = ", ")
    })
  )
) %>%
  kable(format = "html", align = c("l", "r"),
        caption = "Estadisticas del algoritmo de recorte iterativo kappa") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(4, background = "#fff3cd") %>%
  row_spec(2, bold = TRUE, background = "#d4edda")
```

> **Nota metodologica:** `r txt_umbral_loss` Las observaciones recortadas corresponden a trabajadores con caracteristicas que generan predicciones OLS fuera de $[0,1]$ -- tipicamente informalidad extrema o formalidad estructural perfecta. El R2 = `r sprintf("%.4f", SLS_R2)` se calcula **exclusivamente sobre** $\\hat{\\kappa}_{\\gamma}$ y no es comparable con el R2 del LPM (`r LPM_R2`) que se calcula sobre el train completo.

## Historial de convergencia

```{r kappa_historial, fig.height=4}
if (!is.null(historial_kappa) && length(historial_kappa) > 1) {
  # fig. 7.1c de la tesis — estándar canónico D-019/D-022 (portado del redibujo definitivo)
  hist_df <- tibble(
    iteracion = seq_along(historial_kappa),
    n_obs     = historial_kappa
  )
  p_kappa <- ggplot(hist_df, aes(x = iteracion, y = n_obs)) +
    geom_line(color = COL_OBSERVADO, linewidth = 0.8) +
    geom_point(size = 2.6, color = PAL_DESCRIPTIVO[2]) +
    geom_hline(yintercept = SLS_N_KAPPA, linetype = "dashed",
               color = PAL_DESCRIPTIVO[4], linewidth = 0.6) +
    annotate("text", x = max(hist_df$iteracion) * 0.7,
             y = SLS_N_KAPPA * 0.994,
             label = paste0("N final = ", miles(SLS_N_KAPPA)),
             color = PAL_DESCRIPTIVO[4], size = 3.1, vjust = 1) +
    scale_x_continuous(breaks = seq_len(max(hist_df$iteracion))) +
    scale_y_continuous(labels = miles) +
    labs(x = "Iteración", y = "N de observaciones en kappa") +
    theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
    # título/subtítulo solo para el HTML inline (guardar_figura los quita del PDF)
    tr_labs(title = "Convergencia del algoritmo de recorte iterativo",
            subtitle = paste0(tr("Convergencia en"), " ", SLS_N_ITERS,
                              " ", tr("iteraciones"), " | ", tr("Perdida final"), ": ",
                              sprintf("%.2f", SLS_PCT_LOSS), "%")) +
    theme(plot.title = element_text(face = "bold"))
  guardar_figura(p_kappa, DIR_FIGURAS_07E_SLS, "kappa", 1,
                 width = ANCHO_CANON_MEDIO, height = 3.7)
  p_kappa
} else {
  cat("Historial de convergencia no disponible en el contrato.\n")
}
```

---

', file = con)

# ---- TABLA COMPARATIVA LPM vs GLM vs SLS ----
cat('# Tabla Comparativa LPM vs GLM vs SLS

Esta es la **tabla central del paper**. Compara los tres modelos de la Capa 4 sobre el mismo test set.

```{r tabla_comparativa_modelos}
comp_df <- tibble(
  Metrica = c(
    "AUC-ROC test",
    "AUC-PR",
    "R2 (o pseudo-R2)",
    "F1-Score (Youden)",
    "MCC",
    "H-L p-valor",
    "Pred. fuera [0,1] -- test",
    "Pred. fuera [0,1] -- train",
    "Perdida muestral",
    "Umbral Youden"
  ),
  LPM = c(
    sprintf("%.4f", LPM_AUC_TEST),
    sprintf("%.4f", LPM_AUC_PR),
    sprintf("%.4f", LPM_R2),
    sprintf("%.4f", LPM_F1),
    sprintf("%.4f", LPM_MCC),
    paste0(fmt_p(LPM_HL_PVAL), " §"),
    paste0(sprintf("%.2f", LPM_FUERA_TEST), "%"),
    "no calculado",
    paste0(sprintf("%.0f", LPM_PCT_LOSS), "% (sin recorte)"),
    sprintf("%.4f", LPM_UMBRAL)
  ),
  GLM = c(
    sprintf("%.4f", GLM_AUC_TEST),
    sprintf("%.4f", GLM_AUC_PR),
    paste0(sprintf("%.4f", GLM_R2_PSEUDO), " †"),
    sprintf("%.4f", GLM_F1),
    sprintf("%.4f", GLM_MCC),
    fmt_p(GLM_HL_PVAL),
    paste0(sprintf("%.2f", GLM_FUERA_TEST), "%"),
    "0.00% (por construccion)",
    paste0(sprintf("%.0f", GLM_PCT_LOSS), "% (sin recorte)"),
    sprintf("%.4f", GLM_UMBRAL)
  ),
  SLS = c(
    sprintf("%.4f", SLS_AUC_TEST),
    sprintf("%.4f", SLS_AUC_PR),
    paste0(sprintf("%.4f", SLS_R2), " ‡"),
    sprintf("%.4f", val_f1),
    sprintf("%.4f", val_mcc),
    paste0(fmt_p(SLS_HL_PVAL), " §"),
    paste0(sprintf("%.2f", SLS_FUERA_TEST), "%"),
    paste0(sprintf("%.2f", SLS_FUERA_TRAIN), "% (por construccion)"),
    paste0(sprintf("%.2f", SLS_PCT_LOSS), "%"),
    sprintf("%.4f", val_umbral)
  )
)

kable(comp_df, format = "html",
      align = c("l", "r", "r", "r"),
      caption = paste0("Comparacion LPM vs GLM vs SLS -- Test set ", PERIODO_TEST_TXT)) %>%
  kable_styling(bootstrap_options = c("striped", "hover"), full_width = TRUE) %>%
  row_spec(c(1, 3, 6), bold = TRUE) %>%
  column_spec(1, bold = TRUE, width = "18em") %>%
  footnote(
    general = c(
      "† GLM R2 = pseudo-R2 McFadden (no comparable con R2 OLS).",
      paste0("‡ SLS R2 calculado sobre submuestra convergida kappa (N = ", fmt_n(SLS_N_KAPPA),
             "), NO sobre train completo."),
      "§ Hosmer-Lemeshow no aplica formalmente a modelos lineales: valor de referencia.",
      paste0("Todos los AUC calculados sobre el test set, sin ponderar (N = ", fmt_n(SLS_N_TEST), ")."),
      "MCC y F1 calculados con umbral Youden especifico de cada modelo."
    ),
    general_title = "Notas:"
  )
```

## Interpretacion del comparativo

```{r interp_comparativa}
tibble(
  Dimension = c(
    "Discriminacion (AUC)",
    "Calibracion",
    "Acotamiento predicciones",
    "Eficiencia muestral",
    "Interpretabilidad",
    "Recomendacion backcasting"
  ),
  # D-054: hechos calculados de los contratos; la interpretación es del texto de la tesis
  Resultado = c(
    sprintf("AUC de prueba: GLM %.4f, LPM %.4f, SLS %.4f (diferencia máxima %.4f).",
            GLM_AUC_TEST, LPM_AUC_TEST, SLS_AUC_TEST,
            diff(range(c(GLM_AUC_TEST, LPM_AUC_TEST, SLS_AUC_TEST)))),
    txt_calibracion,
    sprintf("Predicciones de prueba fuera de [0, 1]: GLM %.2f%%, LPM %.2f%%, SLS %.2f%%.",
            GLM_FUERA_TEST, LPM_FUERA_TEST, SLS_FUERA_TEST),
    paste0("SLS pierde ", sprintf("%.1f", SLS_PCT_LOSS), "% del train por recorte kappa. LPM/GLM usan train completo."),
    "LPM y SLS: coeficientes como efectos marginales directos. GLM: efectos marginales no constantes.",
    "El backcasting usa las tres familias; la serie que reporta la tesis es la del GLM (cap. 8)."
  )
) %>%
  kable(format = "html", align = c("l", "l"),
        caption = "Sintesis de la comparacion LPM vs GLM vs SLS") %>%
  kable_styling(bootstrap_options = c("striped", "hover"), full_width = TRUE) %>%
  column_spec(1, bold = TRUE, width = "15em")
```

---

', file = con)

# ---- SELECCION LASSO ----
cat('# Seleccion LASSO (07a)

## Curva CV

```{r p1_curva_cv, fig.height=5}
cv_df <- tibble(
  log_lambda = log(cv_fit$lambda),
  mse        = cv_fit$cvm,
  mse_lo     = cv_fit$cvm - cv_fit$cvsd,
  mse_hi     = cv_fit$cvm + cv_fit$cvsd,
  nzero      = cv_fit$nzero
)
p1 <- ggplot(cv_df, aes(x = log_lambda, y = mse)) +
  geom_ribbon(aes(ymin = mse_lo, ymax = mse_hi), fill = COL_SLS, alpha = 0.2) +
  geom_line(color = COL_OBSERVADO, linewidth = 0.8) +
  geom_vline(xintercept = log(cv_fit$lambda.1se), linetype = "dashed",
             color = PAL_DESCRIPTIVO[2], linewidth = 0.7) +
  geom_vline(xintercept = log(cv_fit$lambda.min), linetype = "dashed",
             color = PAL_DESCRIPTIVO[4], linewidth = 0.7) +
  annotate("text", x = log(cv_fit$lambda.1se), y = max(cv_df$mse) * 0.95,
           label = paste0("lambda.1se = ", sprintf("%.6f", cv_fit$lambda.1se)),
           hjust = -0.1, color = PAL_DESCRIPTIVO[2], size = 3.0) +
  annotate("text", x = log(cv_fit$lambda.min), y = max(cv_df$mse) * 0.90,
           label = paste0("lambda.min = ", sprintf("%.6f", cv_fit$lambda.min)),
           hjust = -0.1, color = PAL_DESCRIPTIVO[4], size = 3.0) +
  tr_labs(title = "Validacion cruzada LASSO SLS -- MSE vs log(lambda)",
         subtitle = paste0("10-fold CV por cluster (codusu) | ",
                           c07a$n_vars_candidatas, " variables candidatas | family=gaussian"),
         x = "log(lambda)", y = "Mean Squared Error (CV)") +
  theme_paper() +
  theme(plot.title = element_text(face = "bold"))
guardar_figura(p1, DIR_FIGURAS_07E_SLS, "lasso_path", 2)
p1
```

## Comparacion lambda

```{r lambda_comp}
tibble(
  Criterio = c("lambda.1se (parsimonioso)", "lambda.min (minimo MSE)"),
  Lambda = c(sprintf("%.6f", cv_fit$lambda.1se), sprintf("%.6f", cv_fit$lambda.min)),
  MSE = c(sprintf("%.6f", mse_1se), sprintf("%.6f", mse_min)),
  N_vars_sel = c(c07a$n_vars_sel_1se, c07a$n_vars_sel_min),
  Delta_MSE = c("ref.", sprintf("%.6f", mse_1se - mse_min))
) %>%
  kable(format = "html", align = c("l", "r", "r", "r", "r"),
        caption = "Comparacion lambda.1se vs lambda.min (SLS)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(1, bold = TRUE, background = "#d4edda")
```

## Dispersion LASSO vs OLS

```{r p3_scatter, fig.height=6}
if (!is.null(c07b$comp_coefs) && nrow(c07b$comp_coefs) > 0) {
  # Adaptar columnas al formato SLS (coef_lasso / coef_ols)
  cc <- c07b$comp_coefs
  col_lasso <- intersect(c("coef_lasso", "coeficiente"), names(cc))[1]
  col_ols   <- intersect(c("coef_ols", "estimate"), names(cc))[1]
  if (!is.na(col_lasso) && !is.na(col_ols)) {
    scatter_df <- cc %>%
      rename(coef_lasso_plot = !!col_lasso, coef_ols_plot = !!col_ols) %>%
      mutate(es_theta = grepl("theta", variable, ignore.case = TRUE))
    p3 <- ggplot(scatter_df, aes(x = coef_lasso_plot, y = coef_ols_plot)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
      geom_hline(yintercept = 0, color = "grey80") +
      geom_vline(xintercept = 0, color = "grey80") +
      geom_point(aes(color = es_theta, size = es_theta), alpha = 0.6) +
      scale_color_manual(values = c("FALSE" = COL_SLS, "TRUE" = PAL_DESCRIPTIVO[2]),
                         labels = c(tr("Otras variables"), tr("theta (factor latente)"))) +
      scale_size_manual(values = c("FALSE" = 2, "TRUE" = 4)) +
      geom_text(data = scatter_df %>% filter(es_theta),
                aes(label = gsub("_mA", "", variable)),
                nudge_x = 0.003, nudge_y = 0.003,
                size = 3.0, color = COL_OBSERVADO, fontface = "bold") +
      tr_labs(title = "Coeficientes LASSO vs OLS post-LASSO (SLS, sobre kappa)",
              x = "Coeficiente LASSO (regularizado)", y = "Coeficiente OLS (kappa)",
              color = "", size = "") +
      theme_paper() +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold")) +
      guides(size = "none")
    guardar_figura(p3, DIR_FIGURAS_07E_SLS, "scatter", 3)
    p3
  }
}
```

---

', file = con)

# ---- OLS POST-LASSO ----
cat('# OLS post-LASSO (sobre kappa)

> **Recordatorio:** Todos los estadisticos de esta seccion se calculan sobre la submuestra $\\hat{\\kappa}_{\\gamma}$ (N = `r fmt_n(SLS_N_KAPPA)`), no sobre el train completo.

## Bondad de ajuste

```{r bondad_ajuste}
tibble(
  Estadistico = c("R2 (sobre kappa)", "R2 ajustado (sobre kappa)",
                  "F-statistic", "p(F)",
                  "N observaciones (kappa)", "N train completo",
                  "Perdida muestral",
                  "Breusch-Pagan chi2", "p(BP)",
                  "Ramsey RESET F", "p(RESET)",
                  "N vars VIF_adj > 3.16"),
  Valor = c(
    paste0(sprintf("%.4f", SLS_R2), " (**)"),
    sprintf("%.4f", SLS_R2_ADJ),
    sprintf("%.2f", req("ols_f_stat")),
    sprintf("%.2e", req("ols_f_pval")),
    fmt_n(SLS_N_KAPPA),
    fmt_n(SLS_N_INICIAL),
    paste0(sprintf("%.2f", SLS_PCT_LOSS), "%"),
    sprintf("%.2f", req("bp_stat")),
    sprintf("%.2e", req("bp_pval")),
    sprintf("%.2f", req("reset_stat")),
    sprintf("%.2e", req("reset_pval")),
    as.character(req("n_vif_alto"))
  )
) %>%
  kable(format = "html", align = c("l", "r"),
        caption = "Diagnosticos OLS post-LASSO SLS (kappa)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(c(1, 2), bold = TRUE, background = "#d4edda") %>%
  row_spec(7, background = "#fff3cd")
```

> (**) R2 = `r sprintf("%.4f", SLS_R2)` calculado sobre kappa (N = `r fmt_n(SLS_N_KAPPA)`). El LPM obtiene R2 = `r LPM_R2` sobre el train completo (N = `r fmt_n(SLS_N_INICIAL)`). Los valores NO son comparables directamente.

## Tabla completa de coeficientes

```{r tabla_ols_completa}
if (!is.null(c07b$tabla_ols)) {
  n_ols_vars <- tryCatch(length(c07b$vars_ols), error = function(e) 80L)
  c07b$tabla_ols %>%
    mutate(
      estimate  = sprintf("%.4f", estimate),
      std.error = sprintf("%.4f", std.error),
      statistic = sprintf("%.2f", statistic),
      p.value   = ifelse(p.value < 2e-16, "<2e-16", sprintf("%.4f", p.value))
    ) %>%
    select(term, estimate, std.error, statistic, p.value, significancia) %>%
    kable(format = "html", align = c("l", rep("r", 5)),
          caption = paste0("Coeficientes OLS post-LASSO SLS (", n_ols_vars,
                           " variables + intercepto) -- SE clusterizados por codusu -- kappa")) %>%
    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                  full_width = TRUE, font_size = 11)
}
```

## Top 30 coeficientes

```{r p2_top30, fig.height=8}
if (!is.null(c07b$comp_coefs) && nrow(c07b$comp_coefs) > 0) {
  cc <- c07b$comp_coefs
  col_ols <- intersect(c("coef_ols", "estimate"), names(cc))[1]
  col_se  <- intersect(c("se_ols", "se_ols_cl", "std.error"), names(cc))[1]
  if (!is.na(col_ols)) {
    top30 <- cc %>%
      filter(!grepl("Intercept", variable, ignore.case = TRUE)) %>%
      rename(coef_ols_v = !!col_ols) %>%
      arrange(desc(abs(coef_ols_v))) %>%
      slice_head(n = 30) %>%
      mutate(
        variable_label = gsub("_mA$", "", variable),
        variable_label = factor(variable_label, levels = rev(variable_label)),
        es_theta = grepl("theta", variable, ignore.case = TRUE)
      )
    # SE para IC
    if (!is.na(col_se)) top30 <- top30 %>% rename(se_v = !!col_se)
    top30 <- top30 %>%
      mutate(color_barra = if_else(coef_ols_v > 0, COL_SLS, PAL_DESCRIPTIVO[2]))
    p2 <- ggplot(top30, aes(x = coef_ols_v, y = variable_label)) +
      geom_vline(xintercept = 0, color = "grey70") +
      { if (!is.na(col_se) && "se_v" %in% names(top30))
          geom_errorbarh(aes(xmin = coef_ols_v - 1.96 * se_v,
                             xmax = coef_ols_v + 1.96 * se_v),
                         height = 0.3, color = COL_BANDA, linewidth = 0.5) } +
      geom_col(aes(fill = color_barra), width = 0.6, alpha = 0.8) +
      geom_point(data = top30 %>% filter(es_theta),
                 shape = 18, size = 4, color = PAL_DESCRIPTIVO[2]) +
      scale_fill_identity(guide = "none") +
      tr_labs(title = "Top 30 coeficientes OLS post-LASSO SLS (IC 95% clusterizado, sobre kappa)",
              subtitle = "Diamante = factores latentes theta",
              x = "Coeficiente OLS (SE clusterizado)", y = NULL) +
      theme_paper() +
      theme(plot.title = element_text(face = "bold"))
    guardar_figura(p2, DIR_FIGURAS_07E_SLS, "coefplot", 4, height = 7)
    p2
  }
}
```

## VIF

```{r vif_tabla}
if (!is.null(c07b$vif_tabla) && nrow(c07b$vif_tabla) > 0) {
  # Detectar columna VIF comparable (SLS usa GVIF_adj, LPM usa vif_comparable)
  vif_col <- intersect(c("GVIF_adj", "vif_comparable"), names(c07b$vif_tabla))[1]
  if (!is.na(vif_col)) {
    vif_altos <- c07b$vif_tabla %>%
      rename(vif_adj_plot = !!vif_col) %>%
      filter(vif_adj_plot > 2) %>%
      arrange(desc(vif_adj_plot)) %>%
      mutate(across(where(is.numeric), ~ sprintf("%.3f", .)))
    if (nrow(vif_altos) > 0) {
      kable(vif_altos, format = "html",
            caption = paste0("Variables con VIF_adj > 2 (", nrow(vif_altos),
                             " de ", nrow(c07b$vif_tabla), ") -- modelo SLS kappa")) %>%
        kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                      full_width = FALSE)
    } else {
      cat("Ninguna variable con VIF_adj > 2.\n")
    }
  }
}
```

---

', file = con)

# ---- FACTOR THETA ----
cat('# Factor latente theta

```{r theta_tabla}
theta_rows <- c07b$tabla_ols %>%
  filter(grepl("theta", term, ignore.case = TRUE))

if (nrow(theta_rows) > 0) {
  theta_show <- theta_rows %>%
    mutate(
      Factor    = gsub("_mA$", "", term),
      beta_OLS  = sprintf("%.4f", estimate),
      SE_CL     = sprintf("%.4f", std.error),
      t_stat    = sprintf("%.2f", statistic),
      p         = ifelse(p.value < 2e-16, "<2e-16", sprintf("%.4f", p.value)),
      Sig       = significancia
    ) %>%
    select(Factor, beta_OLS, SE_CL, t_stat, p, Sig)

  kable(theta_show, format = "html", align = c("l", rep("r", 5)),
        caption = "Factores latentes theta en el modelo OLS SLS (kappa)") %>%
    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                  full_width = FALSE, position = "center") %>%
    row_spec(1, bold = TRUE, background = "#d4edda")
}
```

**Los factores en el modelo OLS sobre kappa** (los dos entran con penalty.factor = 0):

- `r txt_theta_A`.
- `r txt_theta_B`.

---

', file = con)

# ---- CLASIFICACION ----
cat('# Clasificacion

## ROC + PR combinados

```{r p4p5_roc_pr, fig.height=5}
# roc_df puede tener columnas fpr|tpr o especificidad|sensibilidad
roc_data <- c07b$roc_df
if (!is.null(roc_data) && nrow(roc_data) > 0) {
  if ("fpr" %in% names(roc_data)) {
    roc_plot_df <- roc_data %>% rename(x_roc = fpr, y_roc = tpr)
  } else if ("especificidad" %in% names(roc_data)) {
    roc_plot_df <- roc_data %>%
      mutate(x_roc = 1 - especificidad, y_roc = sensibilidad)
  } else {
    roc_plot_df <- NULL
  }
} else {
  roc_plot_df <- NULL
}

pr_data <- c07b$pr_df

if (!is.null(roc_plot_df)) {
  p_roc <- ggplot(roc_plot_df, aes(x = x_roc, y = y_roc)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey70") +
    geom_line(color = COL_SLS, linewidth = 0.8) +
    annotate("text", x = 0.6, y = 0.3,
             label = paste0("AUC = ", sprintf("%.4f", SLS_AUC_TEST)),
             size = 3.5, color = PAL_DESCRIPTIVO[2], fontface = "bold") +
    tr_labs(title = "Curva ROC (SLS)", x = "1 - Especificidad (FPR)", y = "Sensibilidad (TPR)") +
    theme_paper() +
    theme(plot.title = element_text(face = "bold"))

  p_pr <- if (!is.null(pr_data) && nrow(pr_data) > 0) {
    ggplot(pr_data, aes(x = recall, y = precision)) +
      geom_line(color = COL_SLS, linewidth = 0.8) +
      annotate("text", x = 0.4, y = 0.7,
               label = paste0("AUC-PR = ", sprintf("%.4f", SLS_AUC_PR)),
               size = 3.5, color = PAL_DESCRIPTIVO[2], fontface = "bold") +
      tr_labs(title = "Curva Precision-Recall (SLS)", x = "Recall", y = "Precision") +
      theme_paper() +
      theme(plot.title = element_text(face = "bold"))
  } else {
    ggplot() + tr_labs(title = "PR no disponible") + theme_void()
  }

  p_clf <- p_roc + p_pr +
    plot_annotation(title = tr("Clasificacion -- Modelo SLS post-LASSO"),
                    subtitle = paste0(tr("Umbral Youden"), " = ", sprintf("%.4f", val_umbral),
                                      " | N test = ", fmt_n(c07a$n_test)),
                    theme = theme(plot.title = element_text(face = "bold", size = 13)))
  guardar_figura(p_clf, DIR_FIGURAS_07E_SLS, "roc_pr", 5)
  p_clf
} else {
  cat("Curvas ROC/PR no disponibles en el contrato.\n")
}
```

## Metricas de clasificacion

```{r metricas_clf}
met_long <- tibble(
  Metrica = c("AUC-ROC", "AUC-PR", "Umbral Youden",
              "Accuracy", "Sensibilidad", "Especificidad",
              "Precision (PPV)", "F1-Score", "MCC", "Cohen Kappa"),
  Valor_SLS = c(
    sprintf("%.4f", SLS_AUC_TEST),
    sprintf("%.4f", SLS_AUC_PR),
    sprintf("%.4f", val_umbral),
    ifelse(is.na(val_accuracy), "N/D", sprintf("%.4f", val_accuracy)),
    ifelse(is.na(val_sens),     "N/D", sprintf("%.4f", val_sens)),
    ifelse(is.na(val_spec),     "N/D", sprintf("%.4f", val_spec)),
    ifelse(is.na(val_ppv),      "N/D", sprintf("%.4f", val_ppv)),
    sprintf("%.4f", val_f1),
    sprintf("%.4f", val_mcc),
    sprintf("%.4f", val_kappa)
  ),
  Valor_LPM = c(
    sprintf("%.4f", LPM_AUC_TEST), sprintf("%.4f", LPM_AUC_PR),
    sprintf("%.4f", LPM_UMBRAL),
    ifelse(is.na(LPM_ACCURACY), "—", sprintf("%.4f", LPM_ACCURACY)),
    ifelse(is.na(LPM_SENS),     "—", sprintf("%.4f", LPM_SENS)),
    ifelse(is.na(LPM_SPEC),     "—", sprintf("%.4f", LPM_SPEC)),
    ifelse(is.na(LPM_PPV),      "—", sprintf("%.4f", LPM_PPV)),
    sprintf("%.4f", LPM_F1), sprintf("%.4f", LPM_MCC),
    ifelse(is.na(LPM_KAPPA),    "—", sprintf("%.4f", LPM_KAPPA))
  ),
  Valor_GLM = c(
    sprintf("%.4f", GLM_AUC_TEST), sprintf("%.4f", GLM_AUC_PR),
    sprintf("%.4f", GLM_UMBRAL),
    ifelse(is.na(GLM_ACCURACY), "—", sprintf("%.4f", GLM_ACCURACY)),
    ifelse(is.na(GLM_SENS),     "—", sprintf("%.4f", GLM_SENS)),
    ifelse(is.na(GLM_SPEC),     "—", sprintf("%.4f", GLM_SPEC)),
    ifelse(is.na(GLM_PPV),      "—", sprintf("%.4f", GLM_PPV)),
    sprintf("%.4f", GLM_F1), sprintf("%.4f", GLM_MCC),
    ifelse(is.na(GLM_KAPPA),    "—", sprintf("%.4f", GLM_KAPPA))
  )
) %>%
  mutate(Delta_vs_LPM = case_when(
    Metrica == "AUC-ROC"         ~ sprintf("%+.4f", SLS_AUC_TEST - LPM_AUC_TEST),
    Metrica == "AUC-PR"          ~ sprintf("%+.4f", SLS_AUC_PR   - LPM_AUC_PR),
    Metrica == "Umbral Youden"   ~ sprintf("%+.4f", val_umbral    - LPM_UMBRAL),
    Metrica == "F1-Score"        ~ sprintf("%+.4f", val_f1        - LPM_F1),
    Metrica == "MCC"             ~ sprintf("%+.4f", val_mcc       - LPM_MCC),
    Metrica == "Accuracy"        ~ ifelse(!is.na(val_accuracy) & !is.na(LPM_ACCURACY),
                                          sprintf("%+.4f", val_accuracy - LPM_ACCURACY), "—"),
    Metrica == "Sensibilidad"    ~ ifelse(!is.na(val_sens) & !is.na(LPM_SENS),
                                          sprintf("%+.4f", val_sens - LPM_SENS), "—"),
    Metrica == "Especificidad"   ~ ifelse(!is.na(val_spec) & !is.na(LPM_SPEC),
                                          sprintf("%+.4f", val_spec - LPM_SPEC), "—"),
    Metrica == "Precision (PPV)" ~ ifelse(!is.na(val_ppv) & !is.na(LPM_PPV),
                                          sprintf("%+.4f", val_ppv - LPM_PPV), "—"),
    Metrica == "Cohen Kappa"     ~ ifelse(!is.na(val_kappa) & !is.na(LPM_KAPPA),
                                          sprintf("%+.4f", val_kappa - LPM_KAPPA), "—"),
    TRUE ~ "—"
  ))

kable(met_long, format = "html", align = c("l", "r", "r", "r", "r"),
      caption = "Metricas de clasificacion -- SLS vs LPM vs GLM (Test set, sin ponderar)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(which(met_long$Metrica %in% c("AUC-ROC", "F1-Score", "MCC")),
           bold = TRUE, background = "#d4edda")
```

---

', file = con)

# ---- CALIBRACION SLS ----
cat('# Calibracion SLS

> **Nota metodologica:** El test de Hosmer-Lemeshow no aplica formalmente a modelos lineales de probabilidad. Se reporta a titulo de referencia tecnica. La "calibracion" del SLS se evalua por el porcentaje de predicciones fuera de [0, 1].

## Predicciones fuera de [0, 1]

```{r pred_fuera_01}
tibble(
  Muestra = c("Train (kappa convergida)", "Test (out-of-sample)"),
  Pct_fuera = c(
    paste0(sprintf("%.2f", SLS_FUERA_TRAIN), "% ✅ (por construccion)"),
    paste0(sprintf("%.2f", SLS_FUERA_TEST), "% ❌ (requiere clipping)")
  ),
  Nota = c(
    "kappa excluye obs con pred fuera de [0,1] por diseno",
    "Obs fuera de la region de kappa. Requieren clip en backcasting."
  )
) %>%
  kable(format = "html", align = c("l", "r", "l"),
        caption = "Predicciones fuera de [0,1] -- modelo SLS") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(2, background = "#fff3cd")
```

## Calibracion por decil (referencia)

```{r p6_calibracion, fig.height=5}
hl_data <- c07b$hl_df
if (!is.null(hl_data) && nrow(hl_data) > 0) {
  # Detectar columnas: obs_formal|pred_media o obs_mean|pred_mean
  col_obs  <- intersect(c("obs_formal", "obs_mean"), names(hl_data))[1]
  col_pred <- intersect(c("pred_media", "pred_mean"), names(hl_data))[1]
  if (!is.na(col_obs) && !is.na(col_pred)) {
    hl_plot <- hl_data %>%
      rename(obs_v = !!col_obs, pred_v = !!col_pred) %>%
      filter(pred_v > 0 & pred_v < 1)
    if (nrow(hl_plot) >= 2) {
      p_cal <- ggplot(hl_plot, aes(x = pred_v, y = obs_v)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
        geom_point(aes(size = n), color = COL_SLS, alpha = 0.7) +
        geom_line(color = COL_OBSERVADO, linewidth = 0.5) +
        scale_size_continuous(range = c(3, 10), name = tr("N obs por decil")) +
        annotate("text", x = 0.2, y = 0.9,
                 label = "H-L: N/A\n(modelo lineal)",
                 size = 3.0, color = PAL_DESCRIPTIVO[2]) +
        tr_labs(title = "Calibracion por decil -- SLS (referencia tecnica)",
                subtitle = "H-L no aplica a modelos lineales. Ver nota metodologica.",
                x = "Probabilidad predicha (media por decil)",
                y = "Proporcion observada (formal)") +
        coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
        theme_paper() +
        theme(plot.title = element_text(face = "bold"))
      guardar_figura(p_cal, DIR_FIGURAS_07E_SLS, "cal", 6)
      p_cal
    }
  }
} else {
  cat("Datos H-L no disponibles en el contrato 07b SLS.\n")
}
```

> Dentro de $\\hat{\\kappa}_{\\gamma}$ el SLS no predice fuera de [0,1] (`r sprintf("%.2f", SLS_FUERA_TRAIN)`% por construccion); en la muestra de prueba, `r sprintf("%.2f", SLS_FUERA_TEST)`%. `r txt_calibracion`

---

', file = con)

# ---- ROBUSTEZ ----
cat('# Robustez

## 07c -- Neutralidad temporal

```{r robustez_07c}
tibble(
  Indicador = c(
    "AUC modelo temporal (SLS)", "AUC modelo base SLS (07b)",
    "Delta AUC", "Variables temporales candidatas",
    "Variables temporales en recipe", "Variables temporales sel. lambda.1se",
    "Variables temporales con boot >= 10%",
    "Neutralidad (flag tecnico)", "Neutralidad (sustantiva)"
  ),
  Valor = c(
    sprintf("%.4f", c07c$auc_test),
    sprintf("%.4f", campo_contrato(c07c, "auc_base_07b", "e07m")),
    sprintf("%+.4f", c07c$delta_auc_vs_07b),
    as.character(c07c$n_vars_temp_raw),
    as.character(c07c$n_vars_temp_recipe),
    as.character(c07c$n_vars_temp_sel_1se),
    as.character(n_temp_boot10),
    ifelse(c07c$neutralidad_confirmada, "TRUE (tecnico)", "FALSE (ver nota)"),
    txt_efecto_temp
  )
) %>%
  kable(format = "html", align = c("l", "r"),
        caption = "Test de neutralidad temporal SLS (e07m)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(9, bold = TRUE, background = "#d4edda") %>%
  row_spec(3, background = "#ffeeba")
```

> **Resultado 07c SLS:** `r txt_neutralidad`.

```{r p9_boot_temporal, fig.height=4}
if (!is.null(c07c$boot_temporal) && nrow(c07c$boot_temporal) > 0) {
  bt <- c07c$boot_temporal %>%
    mutate(variable = factor(variable, levels = rev(variable)))
  p_boot_t <- ggplot(bt, aes(x = coef_media_cond, y = variable)) +
    geom_vline(xintercept = 0, color = "grey70", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = coef_ic_low, xmax = coef_ic_high),
                   height = 0.3, color = COL_BANDA) +
    geom_point(size = 3, color = COL_SLS) +
    tr_labs(title = "Variables temporales SLS -- bootstrap (07c)",
            subtitle = paste0(tr("Seleccionadas (boot >=10%)"), ": ", n_temp_boot10,
                              " | ", txt_efecto_temp),
            x = "Coeficiente (media condicional)", y = NULL) +
    theme_paper() +
    theme(plot.title = element_text(face = "bold"))
  guardar_figura(p_boot_t, DIR_FIGURAS_07E_SLS, "boot_temporal", 7)
  p_boot_t
} else {
  cat("No se seleccionaron variables temporales en recipe.\n")
}
```

## 07d -- Interacciones seccion x categoria

```{r robustez_07d}
n_interact_est <- sum(c07d$boot_interact$estable, na.rm = TRUE)
tibble(
  Indicador = c(
    "Interacciones candidatas", "Interacciones sel. lambda.1se",
    "Interacciones estables (>= 80% boot)",
    "Interacciones con boot >= 10%",
    "Variables totales sel. lambda.1se",
    "Variables OLS (sobre df_train)", "R2 (df_train -- NO comparable con kappa)",
    "AUC test", "AUC base SLS (07b)", "Delta AUC"
  ),
  Valor = c(
    as.character(c07d$n_interact_candidatas),
    as.character(c07d$n_interact_sel_1se),
    as.character(n_interact_est),
    as.character(campo_contrato(c07d, "n_interact_sel_boot10", "e07n")),
    as.character(c07d$n_vars_sel_1se),
    as.character(c07d$ols_n_vars),
    sprintf("%.4f", c07d$ols_r2),
    sprintf("%.4f", c07d$auc_test),
    sprintf("%.4f", c07d$auc_base_07b),
    sprintf("%+.4f", c07d$delta_auc_vs_07b)
  )
) %>%
  kable(format = "html", align = c("l", "r"),
        caption = "Interacciones seccion x categoria ocupacional SLS (e07n)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(3, bold = TRUE, background = "#fff3cd") %>%
  row_spec(10, background = "#ffeeba")
```

```{r p10_interact, fig.height=8}
if (!is.null(c07d$boot_interact) && nrow(c07d$boot_interact) > 0) {
  interact_estables <- c07d$boot_interact %>%
    filter(estable) %>%
    arrange(desc(abs(coef_media_cond))) %>%
    mutate(
      variable_clean = gsub("_x_", " x ", gsub("\\\\.", " ", variable)),
      variable_clean = factor(variable_clean, levels = rev(variable_clean))
    )
  if (nrow(interact_estables) > 0) {
    interact_estables <- interact_estables %>%
      mutate(color_punto = if_else(coef_media_cond > 0, COL_SLS, PAL_DESCRIPTIVO[2]))
    p_inter <- ggplot(interact_estables, aes(x = coef_media_cond, y = variable_clean)) +
      geom_vline(xintercept = 0, color = "grey70") +
      geom_errorbarh(aes(xmin = coef_ic_low, xmax = coef_ic_high),
                     height = 0.3, color = COL_BANDA) +
      geom_point(aes(color = color_punto), size = 3) +
      scale_color_identity(guide = "none") +
      tr_labs(title = paste0(tr("Interacciones estables SLS (>= 80% boot)"), ": ",
                             nrow(interact_estables), " ", tr("de"), " ", c07d$n_interact_candidatas),
              subtitle = "Coeficiente medio condicional + IC 95% bootstrap -- df_train completo",
              x = "Coeficiente", y = NULL) +
      theme_paper() +
      theme(plot.title = element_text(face = "bold"),
            strip.text = element_text(size = 7, lineheight = 0.9))
    guardar_figura(p_inter, DIR_FIGURAS_07E_SLS, "interacciones", 8, height = 7)
    p_inter
  }
}
```

> **Resultado 07d SLS:** `r txt_interacciones`

---

', file = con)

# ---- LIMITACIONES SLS ----
cat('# Limitaciones SLS

```{r limitaciones_sls}
tibble(
  ID = paste0("L", 1:5),
  Limitacion = c(
    "Predicciones fuera de [0,1] en test",
    "Perdida muestral por recorte kappa",
    "R2 no comparable entre modelos",
    "Heterocedasticidad (Breusch-Pagan)",
    "Interacciones no incorporadas"
  ),
  Evidencia = c(
    paste0(sprintf("%.2f", SLS_FUERA_TEST), "% de pred. test fuera de [0,1]"),
    paste0(sprintf("%.2f", SLS_PCT_LOSS), "% de obs. train excluidas de kappa"),
    paste0("R2 SLS = ", sprintf("%.4f", SLS_R2), " sobre kappa (N=",
           fmt_n(SLS_N_KAPPA), ") vs LPM R2 = ", sprintf("%.4f", LPM_R2), " sobre train completo"),
    paste0("SLS ", fmt_p(req("bp_pval")), "; LPM ", fmt_p(LPM_BP_PVAL)),
    paste0(n_interact_est_07d, " interacciones estables en 07d -- no adoptadas")
  ),
  Tratamiento = c(
    "Clipping pmax(0, pmin(1, pred)) en backcasting (e08i). Ref: SLS design",
    "Documentado. Sesgo potencial si obs. recortadas sistematicamente distintas.",
    "Reportar con nota explicita en paper. No usar delta R2 para comparacion.",
    "SE clusterizados por codusu (vcovCL, HC1). Cameron & Miller (2015)",
    "Resultado exploratorio documentado. Adopcion requiere re-definicion de kappa."
  )
) %>%
  kable(format = "html", align = c("c", "l", "l", "l"),
        caption = "Limitaciones conocidas del SLS y tratamientos aplicados") %>%
  kable_styling(bootstrap_options = c("striped", "hover"), full_width = TRUE) %>%
  column_spec(1, bold = TRUE, width = "3em") %>%
  column_spec(4, width = "22em")
```

---

# Notas tecnicas

```{r notas_tecnicas}
tibble(
  Parametro = c(
    "Entorno R", "LASSO engine", "CV folds", "CV clustering",
    "SE clusterizados", "Penalty factor theta", "Penalty factor base",
    "Familia LASSO (SLS)", "Algoritmo recorte", "Tema HTML",
    "Tablas", "Graficos", "Seed global", "N cores"
  ),
  Valor = c(
    paste0("R ", R.version$major, ".", R.version$minor),
    "glmnet",
    "10-fold",
    "foldid por codusu",
    "vcovCL (HC1) por codusu",
    "0 (siempre incluidos)",
    "1 (regularizados)",
    "gaussian (OLS lineal -- no binomial)",
    paste0("Iterativo | conv. en ", SLS_N_ITERS, " iter | kappa N=", fmt_n(SLS_N_KAPPA)),
    "flatly (rmarkdown)",
    "knitr::kable + kableExtra",
    "ggplot2 + patchwork",
    as.character(SEED_GLOBAL),
    as.character(N_CORES)
  )
) %>%
  kable(format = "html", align = c("l", "l"),
        caption = "Configuracion tecnica del pipeline SLS") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE)
```

---

# Conclusion {.unnumbered}

El modelo SLS post-LASSO con factores latentes theta demuestra capacidad predictiva solida (AUC = `r sprintf("%.4f", SLS_AUC_TEST)`, F1 = `r sprintf("%.4f", val_f1)`) sobre un test set de `r fmt_n(c07a$n_test)` observaciones. La seleccion LASSO gaussian reduce `r c07a$n_vars_candidatas` variables candidatas a `r c07a$n_vars_sel_1se` (criterio lambda.1se).

El algoritmo de recorte iterativo `r if (isTRUE(req("converged"))) "converge" else "no converge"` en `r SLS_N_ITERS` iteraciones con una submuestra de `r fmt_n(SLS_N_KAPPA)` observaciones. `r txt_umbral_loss`

Factores latentes: `r txt_theta_A`; `r txt_theta_B`.

Comparativo: AUC de prueba GLM `r sprintf("%.4f", GLM_AUC_TEST)`, LPM `r sprintf("%.4f", LPM_AUC_TEST)`, SLS `r sprintf("%.4f", SLS_AUC_TEST)`; predicciones de prueba fuera de [0,1]: GLM `r sprintf("%.2f", GLM_FUERA_TEST)`%, SLS `r sprintf("%.2f", SLS_FUERA_TEST)`%. `r txt_calibracion`

Robustez: (1) `r txt_neutralidad`; (2) `r txt_interacciones`

**Siguiente paso:** e08c -- Backcasting SLS al panel completo `r PERIODO_PANEL_TXT` (con clipping para pred. fuera de [0,1]).
', file = con)

close(con)
cat("   [OK] Rmd temporal escrito:", rmd_temp, "\n\n")

# 🪫 5. Render HTML ------------------------------------------------------------
cat("-- 4. Renderizando HTML -------------------------------------------\n")

rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_07E_HTML_SLS,
  quiet       = TRUE,
  envir       = environment()
)
unlink(rmd_temp)
cat("   [OK] HTML generado:", PATH_07E_HTML_SLS, "\n\n")

# 🪫 6. Generar TXT para el paper ----------------------------------------------
cat("-- 5. Generando TXT para el paper --------------------------------\n")

theta_rows_txt <- c07b$tabla_ols %>%
  filter(grepl("theta", term, ignore.case = TRUE))

txt_lines <- c(
  "# =================================================================",
  "# NOTAS PARA EL PAPER -- Modelo SLS (Sequential Least Squares)",
  paste0("# Generado: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "# Script:   e07o_lasso_reporte_SLS.R (Capa 4)",
  "# =================================================================",
  "",
  "## MODELO BASE SLS (07b)",
  paste0("N train:               ", fmt_n(c07a$n_train)),
  paste0("N kappa (convergida):  ", fmt_n(SLS_N_KAPPA)),
  paste0("N test:                ", fmt_n(c07a$n_test)),
  paste0("Perdida muestral:      ", sprintf("%.2f", SLS_PCT_LOSS), "% (umbral 20%)"),
  paste0("Iteraciones kappa:     ", SLS_N_ITERS),
  paste0("Vars candidatas:       ", c07a$n_vars_candidatas),
  paste0("Vars sel l.1se:        ", c07a$n_vars_sel_1se),
  paste0("Vars OLS:              ", length(c07b$vars_ols)),
  paste0("lambda.1se:            ", sprintf("%.6f", cv_fit$lambda.1se)),
  paste0("lambda.min:            ", sprintf("%.6f", cv_fit$lambda.min)),
  paste0("R2 (sobre kappa):      ", sprintf("%.4f", SLS_R2),
         " [NO comparable con LPM=", LPM_R2, "]"),
  paste0("R2 adj (sobre kappa):  ", sprintf("%.4f", SLS_R2_ADJ)),
  paste0("AUC-ROC:               ", sprintf("%.4f", SLS_AUC_TEST)),
  paste0("AUC-PR:                ", sprintf("%.4f", SLS_AUC_PR)),
  paste0("F1:                    ", sprintf("%.4f", val_f1)),
  paste0("MCC:                   ", sprintf("%.4f", val_mcc)),
  paste0("Kappa:                 ", sprintf("%.4f", val_kappa)),
  paste0("Umbral Youden:         ", sprintf("%.4f", val_umbral)),
  paste0("Pred fuera [0,1] train: ", sprintf("%.2f", SLS_FUERA_TRAIN), "% (por construccion kappa)"),
  paste0("Pred fuera [0,1] test:  ", sprintf("%.2f", SLS_FUERA_TEST), "%"),
  paste0("H-L (referencia):      ", fmt_p(SLS_HL_PVAL), " (no aplica formalmente a modelos lineales)"),
  paste0("BP:  chi2=", sprintf("%.2f", req("bp_stat")),
         ", p=", sprintf("%.2e", req("bp_pval"))),
  paste0("RESET: F=", sprintf("%.2f", req("reset_stat")),
         ", p=", sprintf("%.2e", req("reset_pval"))),
  paste0("VIF_adj > 3.16:        ", req("n_vif_alto"), " variables"),
  ""
)

# Factores latentes
txt_lines <- c(txt_lines, "## FACTORES LATENTES theta (SLS)")
for (i in seq_len(nrow(theta_rows_txt))) {
  r <- theta_rows_txt[i, ]
  txt_lines <- c(txt_lines,
    paste0("  ", r$term, ": beta=", sprintf("%.4f", r$estimate),
           ", SE=", sprintf("%.4f", r$std.error),
           ", t=", sprintf("%.2f", r$statistic),
           ", p=", ifelse(r$p.value < 2e-16, "<2e-16", sprintf("%.4f", r$p.value))))
}

# Tabla comparativa
txt_lines <- c(txt_lines, "",
  "## TABLA COMPARATIVA LPM vs GLM vs SLS",
  sprintf("  %-28s %8s %8s %8s", "Metrica", "LPM", "GLM", "SLS"),
  sprintf("  %s", strrep("-", 56)),
  sprintf("  %-28s %8.4f %8.4f %8.4f", "AUC-ROC test",
          LPM_AUC_TEST, GLM_AUC_TEST, SLS_AUC_TEST),
  sprintf("  %-28s %8.4f %8.4f %8.4f", "AUC-PR",
          LPM_AUC_PR, GLM_AUC_PR, SLS_AUC_PR),
  sprintf("  %-28s %8.4f %8s %8.4f", "R2 (comparacion limitada)",
          LPM_R2, sprintf("%.4f†", GLM_R2_PSEUDO), SLS_R2),
  sprintf("  %-28s %8.4f %8.4f %8.4f", "F1-Score (Youden)",
          LPM_F1, GLM_F1, val_f1),
  sprintf("  %-28s %8.4f %8.4f %8.4f", "MCC",
          LPM_MCC, GLM_MCC, val_mcc),
  sprintf("  %-28s %8.2e %8.2e %8.2e", "H-L p-valor (§)",
          LPM_HL_PVAL, GLM_HL_PVAL, SLS_HL_PVAL),
  sprintf("  %-28s %8.2f%% %8.2f%% %8.2f%%", "Pred fuera [0,1] test",
          LPM_FUERA_TEST, GLM_FUERA_TEST, SLS_FUERA_TEST),
  sprintf("  %-28s %8s %8s %8.2f%%", "Perdida muestral",
          paste0(sprintf("%.0f", LPM_PCT_LOSS), "%"),
          paste0(sprintf("%.0f", GLM_PCT_LOSS), "%"),
          SLS_PCT_LOSS),
  paste0("  † pseudo-R2 McFadden. ‡ sobre kappa (N=", fmt_n(SLS_N_KAPPA),
         "). § H-L de referencia en LPM y SLS (modelos lineales)."),
  ""
)

# Neutralidad temporal
txt_lines <- c(txt_lines,
  "## NEUTRALIDAD TEMPORAL (07c SLS)",
  paste0("AUC temporal SLS:  ", sprintf("%.4f", c07c$auc_test)),
  paste0("AUC base SLS 07b:  ", sprintf("%.4f", campo_contrato(c07c, "auc_base_07b", "e07m"))),
  paste0("Delta AUC:         ", sprintf("%+.4f", c07c$delta_auc_vs_07b)),
  paste0("Vars temp sel:     ", c07c$n_vars_temp_sel_1se),
  paste0("Vars temp boot>=10: ", n_temp_boot10),
  paste0("Resultado: ", txt_neutralidad),
  ""
)

if (!is.null(c07c$boot_temporal) && nrow(c07c$boot_temporal) > 0) {
  txt_lines <- c(txt_lines, "Variables temporales bootstrap (SLS):")
  for (i in seq_len(nrow(c07c$boot_temporal))) {
    bt_row <- c07c$boot_temporal[i, ]
    txt_lines <- c(txt_lines,
      paste0("  ", bt_row$variable,
             ": boot=", bt_row$seleccion_pct, "%",
             ", beta=", sprintf("%+.6f", bt_row$coef_media_cond),
             ", IC=[", sprintf("%.5f", bt_row$coef_ic_low),
             ", ", sprintf("%.5f", bt_row$coef_ic_high), "]"))
  }
  txt_lines <- c(txt_lines, "")
}

# Interacciones
n_interact_est_txt <- sum(c07d$boot_interact$estable, na.rm = TRUE)
txt_lines <- c(txt_lines,
  "## INTERACCIONES (07d SLS)",
  paste0("Interacc. candidatas:   ", c07d$n_interact_candidatas),
  paste0("Interacc. sel l.1se:    ", c07d$n_interact_sel_1se),
  paste0("Interacc. estables:     ", n_interact_est_txt),
  paste0("R2 con interacc (train): ", sprintf("%.4f", c07d$ols_r2)),
  paste0("AUC con interacciones:  ", sprintf("%.4f", c07d$auc_test)),
  paste0("Delta AUC vs base:      ", sprintf("%+.4f", c07d$delta_auc_vs_07b)),
  paste0("Resultado: ", txt_interacciones),
  ""
)

# Top interacciones estables
if (!is.null(c07d$boot_interact)) {
  interact_est_txt <- c07d$boot_interact %>%
    filter(estable) %>% arrange(desc(abs(coef_media_cond)))
  if (nrow(interact_est_txt) > 0) {
    txt_lines <- c(txt_lines, "Interacciones estables SLS (>= 80% boot, top por |beta|):")
    for (i in seq_len(min(nrow(interact_est_txt), 10))) {
      row_i <- interact_est_txt[i, ]
      txt_lines <- c(txt_lines,
        paste0("  ", gsub("_x_", " x ", gsub("\\.", " ", row_i$variable)),
               ": beta=", sprintf("%+.4f", row_i$coef_media_cond),
               ", boot=", row_i$seleccion_pct, "%",
               ", IC=[", sprintf("%.4f", row_i$coef_ic_low),
               ", ", sprintf("%.4f", row_i$coef_ic_high), "]"))
    }
    txt_lines <- c(txt_lines, "")
  }
}

txt_lines <- c(txt_lines,
  "## LIMITACIONES SLS",
  paste0("L1: Pred fuera [0,1] test = ", sprintf("%.2f", SLS_FUERA_TEST),
         "% -> clip [0,1] en backcasting (e08c)"),
  paste0("L2: Perdida muestral = ", sprintf("%.2f", SLS_PCT_LOSS),
         "% (umbral ", SLS_UMBRAL_LOSS, "%) -> documentar sesgo potencial"),
  "L3: R2 no comparable entre modelos -> reportar con nota explicita",
  paste0("L4: Heterocedasticidad (BP ", fmt_p(req("bp_pval")), ") -> SE clusterizados vcovCL(HC1)"),
  paste0("L5: ", n_interact_est_txt, " interacciones estables no adoptadas -> resultado exploratorio"),
  "",
  "## SIGUIENTE PASO",
  paste0("e08c -- Backcasting SLS al panel completo ", PERIODO_PANEL_TXT),
  paste0("  Modelo: 07b SLS (base, sin interacciones, sobre kappa)"),
  paste0("  Umbral Youden: ", sprintf("%.4f", val_umbral)),
  paste0("  Clipping requerido: pmax(0, pmin(1, pred)) para OOS"),
  ""
)

writeLines(txt_lines, PATH_TXT_07E)
cat("   [OK] TXT generado:", PATH_TXT_07E, "\n\n")

# 📑 7. Limpieza y checklist ---------------------------------------------------
cat("-- 6. Checklist de salidas ----------------------------------------\n")
cat("   [OK] HTML:", file.exists(PATH_07E_HTML_SLS), "\n")
cat("   [OK] TXT: ", file.exists(PATH_TXT_07E), "\n")

gc()

cat("\n===================================================================\n")
cat("SCRIPT 07e SLS COMPLETADO\n")
cat("  HTML:", basename(PATH_07E_HTML_SLS), "\n")
cat("  TXT: ", basename(PATH_TXT_07E), "\n")
cat("===================================================================\n")

toc()
