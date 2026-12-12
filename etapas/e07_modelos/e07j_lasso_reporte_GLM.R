# 🌟 e07j_lasso_reporte_GLM.R 🌟 ####
# OBJETIVO:
#    Reporte HTML exhaustivo Capa 4 GLM para el paper.
#    Consolida resultados de 07a-07d (GLM).
#
# INPUTS:
#    - rdos/contratos/e07f_contrato_lasso_GLM3T.rds    (c07a)
#    - rdos/modelos/e07f_modelo_lasso_GLM3T.rds          (cv_fit)
#    - rdos/contratos/e07g_contrato_postlasso_GLM3T.rds (c07b)
#    - rdos/contratos/e07h_contrato_tiempo_GLM3T.rds    (c07c)
#    - rdos/contratos/e07i_contrato_interacciones_GLM3T.rds (c07d)
#
# OUTPUTS:
#    - rdos/reportes/e07j_reporte_GLM_GLM3T.html
#    - rdos/reportes/e07j_notas_paper_GLM3T.txt
#
# NOMBRES DE COLUMNAS GLM (verificados en contratos):
#    c07b$metricas_clf:  Metrica|Valor|Valor_07b|Delta  (LONG) o wide segun version
#    c07b$roc_df:        especificidad|sensibilidad  (o fpr|tpr)
#    c07b$pr_df:         recall|precision|threshold
#    c07b$hl_df:         grupo|n|obs_mean|pred_mean
#    c07b$vif_tabla:     variable|GVIF|df|GVIF_adj
#    c07b$tabla_glm:     term|estimate|std.error|statistic|p.value|significancia|GVIF_adj
#    c07b$comp_coefs:    variable|coef_glm|se_glm|p_glm|sig_glm|coef_lasso|...
#    c07b$boot_summary:  variable|seleccion_pct|coef_media_cond|...
#    c07d$boot_interact: variable|seleccion_pct|coef_media_global|coef_media_cond|...
#    c07c$boot_temporal: idem
#    c07d$metricas_clf:  Metrica|Valor_07d|Valor_07b|Delta
#
# DIFERENCIAS vs LPM:
#    - cv_fit: AUC CV (mayor = mejor, no MSE)
#    - c07b: Pseudo-R2 McFadden en lugar de R2 | z-stat en lugar de t-stat
#    - Calibracion H-L: GLM calibra bien (p=0.457)
#    - 07c: efectos estacionales presentes pero sin impacto predictivo
#    - 07d: H-L colapsa con interacciones -> mantener 07b
#    - Limitaciones: distintas al LPM (sin L1/L2/L3 LPM)
#    - Paths y sufijos: GLM3T

# 📚 Librerías -----------------------------------------------------------------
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

# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e07j - Reporte GLM")
start_time <- Sys.time()
cat("===================================================================\n")
cat("SCRIPT 07e - REPORTE GLM EXHAUSTIVO\n")
cat("Inicio:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

# 🪫 1. Carga de contratos -----------------------------------------------------
cat("-- 1. Carga de contratos ------------------------------------------\n")

c07a   <- readRDS(PATH_07_CONTRATO_GLM)
cat("   [OK] c07a:", basename(PATH_07_CONTRATO_GLM), "\n")

cv_fit <- readRDS(PATH_07_MODELO_GLM)
cat("   [OK] cv_fit:", basename(PATH_07_MODELO_GLM), "\n")

c07b   <- readRDS(PATH_07B_CONTRATO_GLM)
cat("   [OK] c07b:", basename(PATH_07B_CONTRATO_GLM), "\n")

c07c   <- readRDS(PATH_07C_CONTRATO_GLM)
cat("   [OK] c07c:", basename(PATH_07C_CONTRATO_GLM), "\n")

c07d   <- readRDS(PATH_07D_CONTRATO_GLM)
cat("   [OK] c07d:", basename(PATH_07D_CONTRATO_GLM), "\n")

# 🪫 2. Helpers y extracción de valores ----------------------------------------
cat("-- 2. Helpers y extraccion de valores -----------------------------\n")

fmt_n <- function(x) format(x, big.mark = ",")

# AUC CV desde cv_fit (GLM: mayor = mejor)
auc_cv_1se <- cv_fit$cvm[cv_fit$lambda == cv_fit$lambda.1se]
auc_cv_max <- max(cv_fit$cvm)

# ── c07b: métricas del contrato e07g (D-054: sin respaldos) ─────────────────
# Hasta el 24/10/2026 cada métrica tenía un valor escrito a mano por si faltaba, y
# tres campos se pedían con un nombre que el contrato no tiene (auc_test,
# pseudo_r2_mcfadden, pct_pred_fuera_01): el reporte imprimía siempre AUC 0,8686,
# pseudo-R2 0,342 y 0% fuera de [0, 1], y si faltaba el IC del AUC lo fabricaba (±0,005).
# metricas_clf de e07g es WIDE: umbral|accuracy|sensibilidad|especificidad|precision|f1|mcc|kappa
mc <- campo_contrato(c07b, "metricas_clf", "e07g")
hard_stop(all(c("umbral", "accuracy", "sensibilidad", "especificidad",
                "precision", "f1", "mcc", "kappa") %in% names(mc)),
          "metricas_clf de e07g no tiene las columnas esperadas")
val_f1       <- mc$f1[1]
val_mcc      <- mc$mcc[1]
val_kappa    <- mc$kappa[1]
val_accuracy <- mc$accuracy[1]
val_sens     <- mc$sensibilidad[1]
val_spec     <- mc$especificidad[1]
val_ppv      <- mc$precision[1]
val_umbral   <- mc$umbral[1]
val_pct_fuera <- campo_contrato(c07b, "pct_fuera_01", "e07g")

# Pseudo-R² y AUC del modelo base
val_pseudo_r2 <- campo_contrato(c07b, "glm_pseudo_r2", "e07g")
val_auc_roc   <- campo_contrato(c07b, "auc_roc", "e07g")
val_auc_pr    <- campo_contrato(c07b, "auc_pr", "e07g")
val_aic       <- campo_contrato(c07b, "glm_aic", "e07g")
auc_ci_07b    <- campo_contrato(c07b, "auc_roc_ci", "e07g")   # c(inf, AUC, sup)
val_hl_stat   <- campo_contrato(c07b, "hl_stat", "e07g")
val_hl_pval   <- campo_contrato(c07b, "hl_pval", "e07g")
val_n_vif     <- campo_contrato(c07b, "n_vif_alto", "e07g")

# boot_summary en c07b: puede estar o no (en LPM estaba vacío)
has_boot_07b <- !is.null(c07b$boot_summary) &&
  is.data.frame(c07b$boot_summary) &&
  nrow(c07b$boot_summary) > 0

# c07d$boot_interact: derivar columna 'estable' si no existe
if (!is.null(c07d$boot_interact) && nrow(c07d$boot_interact) > 0) {
  if (!"estable" %in% names(c07d$boot_interact)) {
    c07d$boot_interact$estable <- c07d$boot_interact$seleccion_pct >= 80
  }
}

# Columnas de roc_df: puede ser fpr|tpr (LPM) o especificidad|sensibilidad (GLM)
roc_df_ok <- !is.null(c07b$roc_df) && nrow(c07b$roc_df) > 0
if (roc_df_ok) {
  if (!"fpr" %in% names(c07b$roc_df) && "especificidad" %in% names(c07b$roc_df)) {
    c07b$roc_df <- c07b$roc_df %>%
      mutate(fpr = 1 - especificidad, tpr = sensibilidad)
  }
}

# Columnas de hl_df: puede ser obs_formal|pred_media (LPM) o obs_mean|pred_mean (GLM)
hl_df_ok <- !is.null(c07b$hl_df) && nrow(c07b$hl_df) > 0
if (hl_df_ok) {
  if (!"obs_formal" %in% names(c07b$hl_df) && "obs_mean" %in% names(c07b$hl_df)) {
    c07b$hl_df <- c07b$hl_df %>%
      rename(obs_formal = obs_mean, pred_media = pred_mean)
  }
}

# Columnas de comp_coefs: GLM puede usar coef_glm/se_glm u otros nombres
# Renombrar defensivamente columna a columna segun lo que exista
comp_coefs_ok <- !is.null(c07b$comp_coefs) && nrow(c07b$comp_coefs) > 0
if (comp_coefs_ok) {
  cn <- names(c07b$comp_coefs)
  # Normalizar coef_ols
  if (!"coef_ols" %in% cn && "coef_glm" %in% cn)
    c07b$comp_coefs <- c07b$comp_coefs %>% rename(coef_ols = coef_glm)
  # Normalizar se_ols_cl — buscar cualquier columna de SE disponible
  cn <- names(c07b$comp_coefs)
  if (!"se_ols_cl" %in% cn) {
    se_candidate <- intersect(c("se_glm", "se_glm_cl", "std.error", "se"), cn)
    if (length(se_candidate) > 0) {
      c07b$comp_coefs <- c07b$comp_coefs %>% rename(se_ols_cl = !!se_candidate[1])
    } else {
      c07b$comp_coefs$se_ols_cl <- NA_real_
    }
  }
}

# Tabla GLM: puede llamarse tabla_glm o tabla_ols
if (is.null(c07b$tabla_ols) && !is.null(c07b$tabla_glm)) {
  c07b$tabla_ols <- c07b$tabla_glm
}

# ── AME: Average Marginal Effects desde c07b$ames ────────────────────────────
# Los log-odds se conservan en c07b$tabla_glm (disponibles pero no mostrados en reporte).
# Los AME (metodo delta via marginaleffects::avg_slopes) se presentan en su lugar,
# ya que son comparables en escala con coeficientes LPM/SLS y apropiados para un paper economico.
# NOTA: el campo en el contrato GLM (07b) se llama 'ames' (no 'ame_tabla').
# D-054: columnas del contrato e07g, sin nombres alternativos ni valores supletorios:
# variable|ame|se_ame|z_ame|p_ame|ame_ic_lo|ame_ic_hi|sig_ame
ame_df <- local({
  tbl <- as.data.frame(campo_contrato(c07b, "ames", "e07g"))
  hard_stop(nrow(tbl) > 0 && all(c("variable", "ame", "se_ame", "z_ame", "p_ame",
                                   "ame_ic_lo", "ame_ic_hi") %in% names(tbl)),
            "ames de e07g vacía o sin las columnas esperadas")
  out <- tbl %>% transmute(
    term      = as.character(variable),
    AME       = as.numeric(ame),
    SE        = as.numeric(se_ame),
    statistic = as.numeric(z_ame),
    p.value   = as.numeric(p_ame),
    conf.low  = as.numeric(ame_ic_lo),
    conf.high = as.numeric(ame_ic_hi)
  )
  # D-078: la tabla de e07g sale de marginaleffects y arrastra en un atributo el modelo entero con sus
  # datos, que transmute() conserva; la figura solo usa las columnas, y su .rds pesaba 358 MB
  attr(out, "marginaleffects") <- NULL
  out
})
ame_ok <- TRUE
cat("   AME tabla disponible:", ame_ok, "| filas:", if (ame_ok) nrow(ame_df) else 0L, "\n")

# n_vars post-LASSO
n_vars_glm <- campo_contrato(c07b, "n_vars_glm", "e07g")

# ── Frases que dependen de un número (D-054) ─────────────────────────────────
# Hasta el 24/10/2026 estaban escritas a mano y varias ya eran falsas (θ_A
# "significativo, AME ≈ −0,054"; H-L "no rechaza, p = 0,457"; "17 interacciones").
fmt_p <- function(p) if (p < 2e-16) "p < 2e-16" else sprintf("p = %.3g", p)
PERIODO_PANEL_TXT <- paste0(TRIM_INI, "T", ANIO_INI, "-", TRIM_FIN, "T", ANIO_FIN)

tab_glm_07b <- campo_contrato(c07b, "tabla_glm", "e07g")
ames_07b    <- as.data.frame(campo_contrato(c07b, "ames", "e07g"))
describir_theta <- function(term_theta, nombre) {
  f <- tab_glm_07b[tab_glm_07b$term == term_theta, ]
  a <- ames_07b[ames_07b$variable == term_theta, ]
  hard_stop(nrow(f) == 1 && nrow(a) == 1,
            paste0("tabla_glm o ames de e07g sin la fila ", term_theta))
  sprintf("%s: coeficiente %+.4f en log-odds (%s); efecto marginal promedio %+.4f (%s), %s al 5%%",
          nombre, f$estimate, fmt_p(f$p.value), a$ame, fmt_p(a$p_ame),
          if (a$p_ame < 0.05) "significativo" else "no significativo")
}
txt_theta_A <- describir_theta("theta_A_mA", "theta_A (factor cognitivo)")
txt_theta_B <- describir_theta("theta_B_mA", "theta_B (factor socioemocional)")

txt_hl <- sprintf("El test de Hosmer-Lemeshow %s la hipótesis nula de calibración perfecta (%s).",
                  if (val_hl_pval < 0.05) "rechaza" else "no rechaza", fmt_p(val_hl_pval))

tab_temp_07c <- campo_contrato(c07c, "tabla_temporal", "e07h")
coef_temp_max <- if (nrow(tab_temp_07c) > 0)
  max(abs(c(tab_temp_07c$coef_ic_low, tab_temp_07c$coef_ic_high))) else NA_real_
txt_efecto_temp <- if (is.finite(coef_temp_max))
  sprintf("coeficiente máximo (IC 95%% bootstrap) %.3f en log-odds", coef_temp_max) else
  "ninguna variable temporal pasa la receta"
txt_neutralidad <- sprintf(paste0("%s: %s de %s variables temporales seleccionadas en lambda.1se ",
                                  "(%s con bootstrap >= 10%%); %s; Delta AUC %+.4f"),
                           if (isTRUE(campo_contrato(c07c, "neutralidad_confirmada", "e07h")))
                             "Neutralidad temporal confirmada" else "Neutralidad temporal NO confirmada",
                           campo_contrato(c07c, "n_vars_temp_sel_1se", "e07h"),
                           campo_contrato(c07c, "n_vars_temp_recipe", "e07h"),
                           campo_contrato(c07c, "n_temp_sel_boot10", "e07h"),
                           txt_efecto_temp, campo_contrato(c07c, "delta_auc_vs_07b", "e07h"))

delta_auc_07d <- campo_contrato(c07d, "delta_auc_vs_07b", "e07i")
hl_pval_07d   <- campo_contrato(c07d, "glm_hl_pval", "e07i")
txt_interacciones <- sprintf(paste0(
  "Con las interacciones quedan %d estables (bootstrap >= 80%%); el AUC de prueba cambia en %+.4f ",
  "y el pseudo-R2 en %+.4f; Hosmer-Lemeshow con interacciones: %s (modelo base: %s). ",
  "El pipeline sigue con el modelo base (07b)."),
  campo_contrato(c07d, "n_interact_estable", "e07i"), delta_auc_07d,
  campo_contrato(c07d, "delta_pseudo_r2", "e07i"), fmt_p(hl_pval_07d), fmt_p(val_hl_pval))

cat("   [OK] Valores extraidos\n")
cat("   AUC test 07b:        ", round(val_auc_roc, 4), "\n")
cat("   Pseudo-R² McFadden:  ", round(val_pseudo_r2, 4), "\n")
cat("   boot_summary en c07b disponible:", has_boot_07b, "\n")

# 🔑 Paths locales -------------------------------------------------------------
PATH_07E_HTML <- file.path(DIR_REPORTES,
                           paste0("e07j_reporte_GLM_", SUFIJO_MODELO_GLM, ".html"))
PATH_TXT_07E  <- file.path(DIR_REPORTES,
                           paste0("e07j_notas_paper_", SUFIJO_MODELO_GLM, ".txt"))

cat("   HTML ->", PATH_07E_HTML, "\n")
cat("   TXT  ->", PATH_TXT_07E, "\n\n")

# 🪫 4. Construir Rmd por secciones --------------------------------------------
cat("-- 3. Construyendo Rmd por secciones ------------------------------\n")

rmd_temp <- tempfile(fileext = ".Rmd")
con <- file(rmd_temp, open = "wt", encoding = "UTF-8")

# ---- YAML + SETUP + RESUMEN ----
cat('---
title: "Modelo GLM -- Reporte Exhaustivo Capa 4"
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
    "N entrenamiento", "N test", "Variables candidatas LASSO",
    "Variables seleccionadas (lambda.1se)", "Variables GLM post-LASSO",
    "lambda.1se", "lambda.min", "AUC CV (lambda.1se)", "AUC CV (lambda.min)",
    "Pseudo-R2 McFadden", "AIC",
    "AUC-ROC", "AUC-PR", "F1-Score", "MCC",
    "Pred. fuera [0,1]", "Umbral Youden", "Accuracy"
  ),
  Valor = c(
    fmt_n(c07a$n_train), fmt_n(c07a$n_test),
    as.character(c07a$n_vars_candidatas),
    as.character(c07a$n_vars_sel_1se),
    as.character(n_vars_glm),
    sprintf("%.6f", cv_fit$lambda.1se),
    sprintf("%.6f", cv_fit$lambda.min),
    sprintf("%.6f", auc_cv_1se),
    sprintf("%.6f", auc_cv_max),
    sprintf("%.4f", val_pseudo_r2),
    ifelse(is.na(val_aic), "N/D", sprintf("%.1f", val_aic)),
    sprintf("%.4f [%.4f - %.4f]", val_auc_roc, auc_ci_07b[1], auc_ci_07b[3]),
    ifelse(is.na(val_auc_pr), "N/D", sprintf("%.4f", val_auc_pr)),
    sprintf("%.4f", val_f1),
    sprintf("%.4f", val_mcc),
    paste0(sprintf("%.2f", val_pct_fuera), "%"),
    sprintf("%.4f", val_umbral),
    sprintf("%.4f", val_accuracy)
  )
)

kable(kpi, format = "html", align = c("l", "r"),
      caption = "Indicadores clave del modelo GLM -- Capa 4") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "center") %>%
  row_spec(c(10, 12, 14, 15), bold = TRUE, background = "#d4edda") %>%
  column_spec(1, width = "20em")
```

---

', file = con)

# ---- METODOLOGIA ----
cat('# Metodologia

## Especificacion del modelo

El **Generalized Linear Model (GLM)** con link logit estima:

$$P(\\text{Formal}_i = 1 | X_i) = \\frac{1}{1 + e^{-X_i \\beta}}$$

donde $X_i$ incluye variables demograficas, educativas, laborales, geograficas, proxies longitudinales y los factores latentes $\\theta_A$ (habilidad cognitiva) y $\\theta_B$ (factor socioemocional) estimados por heterofactor MLE (Sarzosa & Urzua, 2016).

**Procedimiento de dos etapas:**

1. **Seleccion LASSO** (e07f): `cv.glmnet(family="binomial")` con 10-fold CV por cluster (`codusu`), optimizando AUC. $\\theta_A$ y $\\theta_B$ con `penalty.factor = 0` (siempre incluidos).
2. **GLM post-LASSO** (e07g): Regresion logit sobre las `r c07a$n_vars_sel_1se` variables seleccionadas. Errores estandar clusterizados por `codusu` (Cameron & Miller, 2015). Los coeficientes se expresan en **log-odds**; los efectos marginales promedio (AME) se reportan separadamente.

**Ventana de entrenamiento:** ', sprintf("Ultimos %d trimestres con formalidad observada (%s)", N_TRIMESTRES_TRAINING, paste(gsub("_", "", TRIMESTRES_FORMALIDAD), collapse = ", ")), '. Universo: ocupados con formalidad_empleo en {Formal oficial, Informal oficial}.

## Variables candidatas

```{r vars_candidatas}
tibble(
  Grupo = c("Demograficas", "Educativas", "Laborales",
            "Geograficas", "Familiares", "Proxies longitudinales",
            "Factores latentes"),
  Variables = c(
    "edad, edad^2, sexo, estado_civil, lugar_nacimiento, parentesco",
    "nivel_educ, asistencia_escuela, tipo_escuela, alfabetizacion",
    "seccion, calificacion, categoria_ocupacional, antiguedad",
    "aglomerado",
    "nbi, miembros_hogar, menores10, ich_score, residual_vivienda",
    "rezago_escolar, clima_educativo, emparejamiento_selectivo, calificacion_norm, entropia_estabilidad",
    "theta_A (habilidad cognitiva), theta_B (factor socioemocional)"
  ),
  N_approx = c("~6", "~4", "~4", "1", "~5", "~6", "2")
) %>%
  kable(format = "html", caption = "Grupos de variables candidatas para LASSO") %>%
  kable_styling(bootstrap_options = c("striped", "hover"), full_width = FALSE)
```

> **Nota:** Tras `step_dummy()` sobre categoricas, el total de columnas en la matrix de diseno es `r c07a$n_vars_candidatas`.

---

', file = con)

# ---- SELECCION LASSO ----
cat('# Seleccion LASSO

## Curva CV

```{r p1_curva_cv, fig.height=5}
# fig. 7.1b de la tesis -- estandar canonico D-019/D-022 (portado del redibujo definitivo)
cv_df <- tibble(
  log_lambda = log(cv_fit$lambda),
  auc        = cv_fit$cvm,
  auc_lo     = cv_fit$cvm - cv_fit$cvsd,
  auc_hi     = cv_fit$cvm + cv_fit$cvsd
)

p1 <- ggplot(cv_df, aes(x = log_lambda, y = auc)) +
  geom_ribbon(aes(ymin = auc_lo, ymax = auc_hi), fill = COL_GLM, alpha = 0.2) +
  geom_line(color = COL_OBSERVADO, linewidth = 0.8) +
  geom_vline(xintercept = log(cv_fit$lambda.1se), linetype = "dashed",
             color = PAL_DESCRIPTIVO[2], linewidth = 0.7) +
  geom_vline(xintercept = log(cv_fit$lambda.min), linetype = "dashed",
             color = PAL_DESCRIPTIVO[4], linewidth = 0.7) +
  annotate("text", x = log(cv_fit$lambda.1se), y = min(cv_df$auc) * 1.005,
           label = paste0("lambda.1se = ", num_coma(cv_fit$lambda.1se, 6)),
           hjust = -0.05, color = PAL_DESCRIPTIVO[2], size = 3.1) +
  annotate("text", x = log(cv_fit$lambda.min), y = min(cv_df$auc) * 1.002,
           label = paste0("lambda.min = ", num_coma(cv_fit$lambda.min, 6)),
           hjust = -0.05, color = PAL_DESCRIPTIVO[4], size = 3.1) +
  scale_x_continuous(labels = lbl_coma(0)) +
  scale_y_continuous(labels = lbl_coma(2)) +
  tr_labs(title = "Validacion cruzada LASSO -- AUC vs log(lambda)",
         subtitle = paste0("10-fold CV por cluster (codusu) | ",
                           c07a$n_vars_candidatas, " variables candidatas | binomial"),
         x = "log(lambda)", y = "AUC (validación cruzada)") +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  theme(plot.title = element_text(face = "bold"))
guardar_figura(p1, DIR_FIGURAS_07E_GLM, "lasso_path", 1,
               width = ANCHO_CANON_MEDIO, height = 3.7)
p1
```

## Comparacion lambda

```{r lambda_comp}
tibble(
  Criterio = c("lambda.1se (parsimonioso)", "lambda.min (maximo AUC)"),
  Lambda = c(sprintf("%.6f", cv_fit$lambda.1se), sprintf("%.6f", cv_fit$lambda.min)),
  AUC_CV = c(sprintf("%.6f", auc_cv_1se), sprintf("%.6f", auc_cv_max)),
  N_vars_sel = c(c07a$n_vars_sel_1se, c07a$n_vars_sel_min),
  Delta_AUC = c("ref.", sprintf("%+.6f", auc_cv_1se - auc_cv_max))
) %>%
  kable(format = "html", align = c("l", "r", "r", "r", "r"),
        caption = "Comparacion lambda.1se vs lambda.min (GLM binomial)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(1, bold = TRUE, background = "#d4edda")
```

## Dispersion LASSO vs GLM post-LASSO

```{r p3_scatter, fig.height=6}
if (comp_coefs_ok) {
  scatter_df <- c07b$comp_coefs %>%
    mutate(es_theta = grepl("theta", variable, ignore.case = TRUE))

  p3 <- ggplot(scatter_df, aes(x = coef_lasso, y = coef_ols)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = 0, color = "grey80") +
    geom_vline(xintercept = 0, color = "grey80") +
    geom_point(aes(color = es_theta, size = es_theta), alpha = 0.6) +
    scale_color_manual(values = c("FALSE" = COL_GLM, "TRUE" = PAL_DESCRIPTIVO[2]),
                       labels = c(tr("Otras variables"), tr("theta (factor latente)"))) +
    scale_size_manual(values = c("FALSE" = 2, "TRUE" = 4)) +
    geom_text(data = scatter_df %>% filter(es_theta),
              aes(label = gsub("_mA", "", variable)),
              nudge_x = 0.01, nudge_y = 0.01,
              size = 2.8, color = COL_OBSERVADO, fontface = "bold") +
    tr_labs(title = "Coeficientes LASSO vs GLM post-LASSO (log-odds)",
            x = "Coeficiente LASSO (regularizado)", y = "Coeficiente GLM (post-LASSO)",
            color = "", size = "") +
    theme_paper() +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold")) +
    guides(size = "none")
  guardar_figura(p3, DIR_FIGURAS_07E_GLM, "scatter", 2)
  p3
}
```

---

', file = con)

# ---- GLM POST-LASSO ----
cat('# GLM post-LASSO

## Bondad de ajuste

```{r bondad_ajuste}
tibble(
  Estadistico = c(
    "Pseudo-R2 McFadden", "AIC",
    "N observaciones", "Variables modelo",
    "Hosmer-Lemeshow chi2", "p(H-L)",
    "N vars VIF_adj > 3.16"
  ),
  Valor = c(
    sprintf("%.4f", val_pseudo_r2),
    sprintf("%.1f", val_aic),
    fmt_n(campo_contrato(c07b, "n_train", "e07g")),
    as.character(n_vars_glm),
    sprintf("%.2f", val_hl_stat),
    sprintf("%.4f", val_hl_pval),
    as.character(val_n_vif)
  )
) %>%
  kable(format = "html", align = c("l", "r"),
        caption = "Diagnosticos GLM post-LASSO (logit binomial)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(c(1, 5, 6), bold = TRUE, background = "#d4edda")
```

> **Nota:** El GLM no requiere BP ni RESET (la heterocedasticidad y la no-linealidad de la media estan resueltas por el link logit). La calibracion se evalua mediante Hosmer-Lemeshow.

## Tabla completa de coeficientes (AME)

> **Nota metodologica:** Se reportan los **Efectos Marginales Promedio (AME)** calculados via metodo delta (`marginaleffects::avg_slopes`). Los AME expresan el cambio en puntos de probabilidad sobre P(formal=1) ante una variacion unitaria de cada covariable, promediado sobre la distribucion observada. Son directamente comparables con los coeficientes del LPM. Los log-odds originales se conservan en `c07b$tabla_ols` para uso interno.

```{r tabla_glm_completa}
if (ame_ok) {
  # Mostrar AME: comparables con LPM, apropiados para publicacion economica
  sig_fn <- function(p) dplyr::case_when(
    is.na(p)   ~ "",
    p < 0.001  ~ "***",
    p < 0.01   ~ "**",
    p < 0.05   ~ "*",
    p < 0.1    ~ ".",
    TRUE       ~ ""
  )
  ame_df %>%
    mutate(
      Significancia = sig_fn(p.value),
      AME       = sprintf("%.4f", AME),
      SE        = sprintf("%.4f", SE),
      statistic = sprintf("%.2f", statistic),
      p.value   = ifelse(is.na(p.value), "N/D",
                         ifelse(p.value < 2e-16, "<2e-16", sprintf("%.4f", p.value))),
      conf.low  = sprintf("%.4f", conf.low),
      conf.high = sprintf("%.4f", conf.high)
    ) %>%
    rename(Variable = term, `IC 95% inf` = conf.low, `IC 95% sup` = conf.high,
           `z-stat` = statistic, `p-valor` = p.value) %>%
    kable(format = "html", align = c("l", rep("r", ncol(.) - 1)),
          caption = paste0("Efectos Marginales Promedio -- GLM post-LASSO | ",
                           n_vars_glm, " variables | metodo delta (avg_slopes) | ",
                           "N subsample = ", fmt_n(campo_contrato(c07b, "n_ame_subsample", "e07g")))) %>%
    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                  full_width = TRUE, font_size = 11)
} else if (!is.null(c07b$tabla_ols)) {
  # Fallback: log-odds si c07b$ames no disponible
  cat("> **Fallback:** c07b$ames no disponible. Se muestran log-odds.\n\n")
  c07b$tabla_ols %>%
    mutate(
      estimate  = sprintf("%.4f", estimate),
      std.error = sprintf("%.4f", std.error),
      statistic = sprintf("%.2f", statistic),
      p.value   = ifelse(p.value < 2e-16, "<2e-16", sprintf("%.4f", p.value))
    ) %>%
    kable(format = "html", align = c("l", rep("r", ncol(.) - 1)),
          caption = paste0("Coeficientes GLM post-LASSO (log-odds -- fallback) -- ",
                           n_vars_glm, " variables + intercepto")) %>%
    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                  full_width = TRUE, font_size = 11)
}
```

## Top 30 coeficientes (AME)

```{r p2_top30, fig.height=8}
# Intentar construir top30 desde AME; fallback a log-odds si no disponible
if (ame_ok) {
  # Unir ame_df con comp_coefs para obtener seleccion_pct y el flag de theta
  top30_base <- ame_df %>%
    filter(!grepl("Intercept", term, ignore.case = TRUE)) %>%
    mutate(
      es_theta      = grepl("theta", term, ignore.case = TRUE),
      variable_label = gsub("_mA$", "", term)
    )
  # Enriquecer con seleccion_pct de boot_summary si esta disponible
  if (comp_coefs_ok) {
    boot_sel <- c07b$comp_coefs %>%
      select(variable, any_of(c("seleccion_pct", "boot_pct")))
    top30_base <- top30_base %>%
      left_join(boot_sel, by = c("term" = "variable"))
  }
  top30 <- top30_base %>%
    dplyr::arrange(desc(abs(AME))) %>%
    slice_head(n = 30) %>%
    mutate(variable_label = factor(variable_label, levels = rev(variable_label)))

  top30 <- top30 %>%
    mutate(color_barra = if_else(AME > 0, COL_GLM, PAL_DESCRIPTIVO[2]))

  p2 <- ggplot(top30, aes(x = AME, y = variable_label)) +
    geom_vline(xintercept = 0, color = "grey70") +
    geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                   height = 0.3, color = COL_BANDA, linewidth = 0.5) +
    geom_col(aes(fill = color_barra), width = 0.6, alpha = 0.8) +
    geom_point(data = top30 %>% filter(es_theta),
               shape = 18, size = 4, color = PAL_DESCRIPTIVO[2]) +
    scale_fill_identity(guide = "none") +
    tr_labs(title = "Top 30 coeficientes GLM post-LASSO (AME | IC 95% metodo delta)",
            subtitle = "Efectos Marginales Promedio en probabilidad | Diamante = factores latentes theta",
            x = "AME -- cambio en P(formal=1) ante variacion unitaria", y = NULL) +
    theme_paper() +
    theme(plot.title = element_text(face = "bold"))
  guardar_figura(p2, DIR_FIGURAS_07E_GLM, "coefplot", 3, height = 7)
  p2

} else if (comp_coefs_ok) {
  # Fallback: log-odds si c07b$ames no disponible
  message("Top 30 fallback: usando log-odds (c07b$ames no disponible)")
  top30 <- c07b$comp_coefs %>%
    filter(!grepl("Intercept", variable, ignore.case = TRUE)) %>%
    arrange(desc(abs(coef_ols))) %>%
    slice_head(n = 30) %>%
    mutate(
      variable_label = gsub("_mA$", "", variable),
      es_theta = grepl("theta", variable, ignore.case = TRUE),
      variable_label = factor(variable_label, levels = rev(variable_label))
    )

  top30 <- top30 %>%
    mutate(color_barra = if_else(coef_ols > 0, COL_GLM, PAL_DESCRIPTIVO[2]))

  p2 <- ggplot(top30, aes(x = coef_ols, y = variable_label)) +
    geom_vline(xintercept = 0, color = "grey70") +
    geom_errorbarh(aes(xmin = coef_ols - 1.96 * se_ols_cl,
                       xmax = coef_ols + 1.96 * se_ols_cl),
                   height = 0.3, color = COL_BANDA, linewidth = 0.5) +
    geom_col(aes(fill = color_barra), width = 0.6, alpha = 0.8) +
    geom_point(data = top30 %>% filter(es_theta),
               shape = 18, size = 4, color = PAL_DESCRIPTIVO[2]) +
    scale_fill_identity(guide = "none") +
    tr_labs(title = "Top 30 coeficientes GLM post-LASSO [FALLBACK: log-odds]",
            subtitle = "c07b$ames no disponible -- usando log-odds | Diamante = factores latentes theta",
            x = "Coeficiente GLM -- log-odds (SE clusterizado)", y = NULL) +
    theme_paper() +
    theme(plot.title = element_text(face = "bold"))
  guardar_figura(p2, DIR_FIGURAS_07E_GLM, "coefplot", 3, height = 7)
  p2
}
```

## VIF

```{r vif_tabla}
if (!is.null(c07b$vif_tabla) && nrow(c07b$vif_tabla) > 0) {
  vif_df <- c07b$vif_tabla
  # Normalizar nombres de columnas
  if ("GVIF_adj" %in% names(vif_df)) {
    vif_col <- "GVIF_adj"
  } else if ("vif_comparable" %in% names(vif_df)) {
    vif_col <- "vif_comparable"
  } else {
    vif_col <- names(vif_df)[2]
  }
  vif_altos <- vif_df %>%
    filter(.data[[vif_col]] > 2) %>%
    arrange(desc(.data[[vif_col]])) %>%
    mutate(across(where(is.numeric), ~ sprintf("%.3f", .)))

  if (nrow(vif_altos) > 0) {
    kable(vif_altos, format = "html",
          caption = paste0("Variables con VIF_adj > 2 (",
                           nrow(vif_altos), " de ", nrow(vif_df), ")")) %>%
      kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                    full_width = FALSE)
  } else {
    cat("Ninguna variable con VIF_adj > 2.\n")
  }
}
```

---

', file = con)

# ---- FACTOR THETA ----
cat('# Factor latente theta

```{r theta_tabla}
theta_rows <- tryCatch(
  c07b$tabla_ols %>% filter(grepl("theta", term, ignore.case = TRUE)),
  error = function(e) NULL
)

if (!is.null(theta_rows) && nrow(theta_rows) > 0) {
  theta_show <- theta_rows %>%
    mutate(
      Factor   = gsub("_mA$", "", term),
      beta_GLM = sprintf("%.4f", estimate),
      SE_CL    = sprintf("%.4f", std.error),
      z_stat   = sprintf("%.2f", statistic),
      p        = ifelse(p.value < 2e-16, "<2e-16", sprintf("%.4f", p.value)),
      Sig      = significancia
    ) %>%
    select(Factor, beta_GLM, SE_CL, z_stat, p, Sig)

  kable(theta_show, format = "html", align = c("l", rep("r", 5)),
        caption = "Factores latentes theta en el modelo GLM post-LASSO (log-odds)") %>%
    kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                  full_width = FALSE, position = "center") %>%
    row_spec(1, bold = TRUE, background = "#d4edda")
}
```

**Los factores en el modelo post-LASSO** (los dos entran con penalty.factor = 0):

- `r txt_theta_A`.
- `r txt_theta_B`.

---

', file = con)

# ---- CLASIFICACION ----
cat('# Clasificacion

## ROC + PR combinados

```{r p4p5_roc_pr, fig.height=5}
if (roc_df_ok) {
  p_roc <- ggplot(c07b$roc_df, aes(x = fpr, y = tpr)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey70") +
    geom_line(color = COL_OBSERVADO, linewidth = 0.8) +
    annotate("text", x = 0.6, y = 0.3,
             label = paste0("AUC = ", sprintf("%.4f", val_auc_roc)),
             size = 3.5, color = PAL_DESCRIPTIVO[2], fontface = "bold") +
    tr_labs(title = "Curva ROC", x = "1 - Especificidad (FPR)", y = "Sensibilidad (TPR)") +
    theme_paper() +
    theme(plot.title = element_text(face = "bold"))

  if (!is.null(c07b$pr_df) && nrow(c07b$pr_df) > 0) {
    p_pr <- ggplot(c07b$pr_df, aes(x = recall, y = precision)) +
      geom_line(color = COL_OBSERVADO, linewidth = 0.8) +
      annotate("text", x = 0.4, y = 0.7,
               label = ifelse(is.na(val_auc_pr), "AUC-PR: N/D",
                              paste0("AUC-PR = ", sprintf("%.4f", val_auc_pr))),
               size = 3.5, color = PAL_DESCRIPTIVO[2], fontface = "bold") +
      tr_labs(title = "Curva Precision-Recall", x = "Recall", y = "Precision") +
      theme_paper() +
      theme(plot.title = element_text(face = "bold"))

    p_clf <- p_roc + p_pr +
      plot_annotation(title = tr("Clasificacion -- Modelo GLM post-LASSO"),
                      subtitle = paste0(tr("Umbral Youden"), " = ", sprintf("%.4f", val_umbral),
                                        " | N test = ", fmt_n(c07a$n_test)),
                      theme = theme(plot.title = element_text(face = "bold", size = 13)))
    guardar_figura(p_clf, DIR_FIGURAS_07E_GLM, "roc_pr", 4)
    p_clf
  } else {
    guardar_figura(p_roc, DIR_FIGURAS_07E_GLM, "roc_pr", 4)
    p_roc
  }
}
```

## Metricas de clasificacion

```{r metricas_clf}
met_long <- tibble(
  Metrica = c("Umbral Youden", "Accuracy", "Sensibilidad", "Especificidad",
              "Precision (PPV)", "F1-Score", "MCC", "Cohen Kappa"),
  Valor = c(val_umbral, val_accuracy, val_sens, val_spec,
            val_ppv, val_f1, val_mcc, val_kappa)
) %>%
  mutate(Valor = ifelse(is.na(Valor), "N/D", sprintf("%.4f", Valor)))

kable(met_long, format = "html", align = c("l", "r"),
      caption = "Metricas de clasificacion -- Test set, sin ponderar") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(which(grepl("F1|MCC", met_long$Metrica)),
           bold = TRUE, background = "#d4edda")
```

## Calibracion Hosmer-Lemeshow

```{r p6_calibracion, fig.height=5}
if (hl_df_ok) {
  p6 <- ggplot(c07b$hl_df, aes(x = pred_media, y = obs_formal)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(aes(size = n), color = COL_GLM, alpha = 0.7) +
    geom_line(color = COL_OBSERVADO, linewidth = 0.5) +
    scale_size_continuous(range = c(3, 10), name = tr("N obs por decil")) +
    annotate("text", x = 0.2, y = 0.9,
             label = paste0("H-L chi2 = ", sprintf("%.1f", val_hl_stat),
                            "\n", fmt_p(val_hl_pval)),
             size = 3.0, color = PAL_DESCRIPTIVO[4]) +
    tr_labs(title = "Calibracion Hosmer-Lemeshow por decil",
            subtitle = "Prediccion media vs proporcion observada",
            x = "Probabilidad predicha (media por decil)",
            y = "Proporcion observada (formal)") +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    theme_paper() +
    theme(plot.title = element_text(face = "bold"))
  guardar_figura(p6, DIR_FIGURAS_07E_GLM, "cal", 5)
  p6
}
```

> **Nota:** `r txt_hl`

---

', file = con)

# ---- ESTABILIDAD BOOTSTRAP ----
cat('# Estabilidad bootstrap

```{r boot_nota}
if (!has_boot_07b) {
  cat("**Nota:** El contrato 07b contiene bootstrap parcial.",
      "La estabilidad completa se evalua a traves de los scripts 07c (temporal) y 07d (interacciones).\n")
}
```

```{r boot_07b_plots}
if (has_boot_07b) {
  p7 <- ggplot(c07b$boot_summary, aes(x = seleccion_pct)) +
    geom_histogram(binwidth = 5, fill = COL_GLM, color = "white", alpha = 0.8) +
    geom_vline(xintercept = 80, linetype = "dashed", color = PAL_DESCRIPTIVO[2]) +
    tr_labs(title = "Distribucion de estabilidad bootstrap (07b GLM)",
            x = "% de bootstraps con seleccion", y = "Frecuencia") +
    theme_paper()
  guardar_figura(p7, DIR_FIGURAS_07E_GLM, "boot", 6)
  p7
}
```

---

', file = con)

# ---- ROBUSTEZ ----
cat('# Robustez

## 07c -- Neutralidad temporal

```{r robustez_07c}
tibble(
  Indicador = c("AUC modelo temporal", "AUC modelo base (07b)",
                "Delta AUC", "Variables temporales candidatas",
                "Variables temporales en recipe", "Variables temporales sel. lambda.1se",
                "Neutralidad (flag tecnico)", "Neutralidad (sustantiva)"),
  Valor = c(
    sprintf("%.4f", c07c$auc_test),
    sprintf("%.4f", campo_contrato(c07c, "auc_base_07b", "e07h")),
    sprintf("%+.4f", c07c$delta_auc_vs_07b),
    as.character(c07c$n_vars_temp_raw),
    as.character(c07c$n_vars_temp_recipe),
    as.character(c07c$n_vars_temp_sel_1se),
    ifelse(c07c$neutralidad_confirmada, "TRUE", "FALSE"),
    txt_efecto_temp
  )
) %>%
  kable(format = "html", align = c("l", "r"),
        caption = "Test de neutralidad temporal (e07h GLM)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(8, bold = TRUE, background = "#ffeeba") %>%
  row_spec(3, background = "#ffeeba")
```

```{r p9_boot_temporal, fig.height=4}
if (!is.null(c07c$boot_temporal) && nrow(c07c$boot_temporal) > 0) {
  # fig. 7.3a de la tesis -- estandar canonico D-019/D-022 (portado del redibujo definitivo)
  LBL_TEMP <- c("anio_X2025"  = "Nivel del año 2025",
                "periodo_num" = "Tendencia lineal del período")
  bt <- c07c$boot_temporal %>%
    mutate(variable_lbl = ifelse(variable %in% names(LBL_TEMP),
                                 LBL_TEMP[variable], variable),
           variable_lbl = factor(variable_lbl, levels = rev(variable_lbl)))

  p9 <- ggplot(bt, aes(x = coef_media_cond, y = variable_lbl)) +
    geom_vline(xintercept = 0, color = "grey70", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = coef_ic_low, xmax = coef_ic_high),
                   height = 0.25, color = COL_BANDA) +
    geom_point(size = 3, color = COL_GLM) +
    scale_x_continuous(labels = lbl_coma(2)) +
    tr_labs(title = "Variables temporales -- bootstrap (07c GLM)",
            subtitle = paste0(tr("Seleccionadas"), ": ", c07c$n_vars_temp_sel_1se,
                              " ", tr("de"), " ", c07c$n_vars_temp_recipe,
                              " | Delta AUC = ",
                              sprintf("%+.4f", c07c$delta_auc_vs_07b)),
            x = "Coeficiente log-odds (media condicional)", y = NULL) +
    theme_paper(base_size = BASE_SIZE_CANON) +
    theme(plot.title = element_text(face = "bold"))
  guardar_figura(p9, DIR_FIGURAS_07E_GLM, "boot_temporal", 7,
                 width = ANCHO_CANON, height = 2.4)
  p9
} else {
  cat("No se seleccionaron variables temporales.\n")
}
```

> **Resultado 07c:** `r txt_neutralidad`.

## 07d -- Interacciones seccion x categoria

```{r robustez_07d}
n_interact_est_07d <- sum(c07d$boot_interact$estable, na.rm = TRUE)
tibble(
  Indicador = c("Interacciones candidatas", "Interacciones sel. lambda.1se",
                "Interacciones estables (>= 80% boot)",
                "Variables totales sel. lambda.1se",
                "Variables GLM post-LASSO",
                "Pseudo-R2", "Pseudo-R2 base (07b)", "Delta Pseudo-R2",
                "AUC test", "AUC base (07b)", "Delta AUC",
                "Hosmer-Lemeshow p (07d)", "Hosmer-Lemeshow p (07b)"),
  Valor_07d = c(
    as.character(c07d$n_interact_candidatas),
    as.character(c07d$n_interact_sel_1se),
    as.character(n_interact_est_07d),
    as.character(c07d$n_vars_sel_1se),
    as.character(campo_contrato(c07d, "glm_n_vars", "e07i")),
    sprintf("%.4f", campo_contrato(c07d, "glm_pseudo_r2", "e07i")),
    sprintf("%.4f", campo_contrato(c07d, "glm_pseudo_r2_base", "e07i")),
    sprintf("%+.4f", campo_contrato(c07d, "delta_pseudo_r2", "e07i")),
    sprintf("%.4f", c07d$auc_test),
    sprintf("%.4f", c07d$auc_base_07b),
    sprintf("%+.4f", delta_auc_07d),
    sprintf("%.2e", hl_pval_07d),
    sprintf("%.2e", val_hl_pval)
  )
) %>%
  kable(format = "html", align = c("l", "r"),
        caption = "Interacciones seccion x categoria ocupacional (e07i GLM)") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE) %>%
  row_spec(c(8, 11), background = "#ffeeba") %>%
  row_spec(c(12, 13), background = "#f8d7da")
```

```{r p10_interact, fig.height=7}
if (!is.null(c07d$boot_interact) && nrow(c07d$boot_interact) > 0) {
  # fig. 7.3b de la tesis -- estandar canonico D-019/D-022 (portado del redibujo definitivo)
  SEC_ES <- c(
    "Servicio Domestico" = "Servicio doméstico",
    "Otros Desconocido" = "Otros / sin especificar",
    "Enseñanza" = "Enseñanza", "Salud" = "Salud",
    "Informatica y Comunicaciones" = "Informática y comunicaciones",
    "Servicios Personales y Comunitarios" = "Serv. personales y comunitarios",
    "Transporte" = "Transporte", "Comercio" = "Comercio",
    "Industria" = "Industria", "Agro y Mineria" = "Agro y minería",
    "Financieras e Inmobiliarias" = "Financieras e inmobiliarias",
    "Hoteleria y Gastronomia" = "Hotelería y gastronomía",
    "Profesionales y Administrativas" = "Serv. profesionales y administrativos",
    "Construccion" = "Construcción"
  )
  CAT_OCUP_ES <- c("Empleado" = "Empleado", "Cuenta Propia" = "Cuenta propia",
                   "Patrón" = "Patrón")
  lbl_interact <- function(v) {
    partes <- strsplit(v, "_x_", fixed = TRUE)[[1]]
    sec <- gsub("\\\\.", " ", sub("^seccion_", "", partes[1]))
    cat <- gsub("\\\\.", " ", sub("^categoria_ocupacional_", "", partes[2]))
    sec <- ifelse(sec %in% names(SEC_ES), SEC_ES[sec], sec)
    cat <- ifelse(cat %in% names(CAT_OCUP_ES), CAT_OCUP_ES[cat], cat)
    paste0(sec, " × ", cat)
  }
  interact_estables <- c07d$boot_interact %>%
    filter(estable) %>%
    arrange(desc(abs(coef_media_cond))) %>%
    mutate(
      variable_clean = vapply(variable, lbl_interact, character(1)),
      variable_clean = factor(variable_clean, levels = rev(variable_clean))
    )

  if (nrow(interact_estables) > 0) {
    interact_estables <- interact_estables %>%
      mutate(color_punto = if_else(coef_media_cond > 0, COL_GLM, PAL_DESCRIPTIVO[2]))

    p10 <- ggplot(interact_estables, aes(x = coef_media_cond, y = variable_clean)) +
      geom_vline(xintercept = 0, color = "grey70") +
      geom_errorbarh(aes(xmin = coef_ic_low, xmax = coef_ic_high),
                     height = 0.25, color = COL_BANDA) +
      geom_point(aes(color = color_punto), size = 2.6) +
      scale_color_identity(guide = "none") +
      scale_x_continuous(labels = lbl_coma(1)) +
      tr_labs(title = paste0(tr("Interacciones estables (>= 80% boot)"), ": ",
                             nrow(interact_estables), " ", tr("de"), " ", c07d$n_interact_candidatas),
              subtitle = "Coeficiente log-odds medio condicional + IC 95% bootstrap",
              x = "Coeficiente (log-odds)", y = NULL) +
      theme_paper(base_size = BASE_SIZE_CANON) +
      theme(plot.title = element_text(face = "bold"),
            axis.text.y = element_text(size = 9))
    guardar_figura(p10, DIR_FIGURAS_07E_GLM, "interacciones", 8,
                   width = ANCHO_CANON, height = 4.8)
    p10
  }
}
```

> **Resultado 07d:** `r txt_interacciones`

---

', file = con)

# ---- LIMITACIONES GLM + NOTAS + CONCLUSION ----
cat('# Limitaciones GLM

```{r limitaciones_glm}
tibble(
  ID = paste0("L", 1:4),
  Limitacion = c(
    "Interpretacion en log-odds",
    "Separacion perfecta potencial",
    "Efectos marginales no constantes",
    "Costo computacional"
  ),
  Evidencia = c(
    paste0(n_vars_glm, " coeficientes en log-odds; requieren transformacion para interpretacion directa"),
    "Posible en celdas con N bajo. LASSO mitiga via regularizacion",
    "AME varian por nivel de covariables. Reportados promedios marginales (AME) en 07b",
    "cv.glmnet binomial + bootstrap de 200 iteraciones; mas lento que el LPM"
  ),
  Tratamiento = c(
    "AMEs calculados en 07b (marginaleffects). Coeficientes log-odds reportados aqui",
    "penalty.factor = 0 para theta; step_zv elimina celdas vacias",
    "Interpretar AMEs, no log-odds directamente. Wooldridge (2010)",
    "Paralelizacion doParallel en todos los scripts. N_CORES = 7"
  )
) %>%
  kable(format = "html", align = c("c", "l", "l", "l"),
        caption = "Limitaciones conocidas del GLM y tratamientos aplicados") %>%
  kable_styling(bootstrap_options = c("striped", "hover"), full_width = TRUE) %>%
  column_spec(1, bold = TRUE, width = "3em") %>%
  column_spec(4, width = "25em")
```

---

# Notas tecnicas

```{r notas_tecnicas}
tibble(
  Parametro = c(
    "Entorno R", "LASSO engine", "CV folds", "CV clustering",
    "CV metrica", "SE clusterizados", "Penalty factor theta", "Penalty factor base",
    "Tema HTML", "Tablas", "Graficos",
    "Seed global", "N cores"
  ),
  Valor = c(
    paste0("R ", R.version$major, ".", R.version$minor),
    "glmnet (family = binomial, type.measure = auc)",
    "10-fold",
    "foldid por codusu",
    "AUC (mayor = mejor)",
    "vcovCL (HC1) por codusu",
    "0 (siempre incluidos)",
    "1 (regularizados)",
    "flatly (rmarkdown)",
    "knitr::kable + kableExtra",
    "ggplot2 + patchwork",
    as.character(SEED_GLOBAL),
    as.character(N_CORES)
  )
) %>%
  kable(format = "html", align = c("l", "l"),
        caption = "Configuracion tecnica del pipeline GLM") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE)
```

---

# Conclusion {.unnumbered}

El modelo GLM post-LASSO (logit binomial) con factores latentes theta demuestra capacidad predictiva solida (AUC = `r sprintf("%.4f", val_auc_roc)`, F1 = `r sprintf("%.4f", val_f1)`, Pseudo-R2 McFadden = `r sprintf("%.4f", val_pseudo_r2)`) sobre un test set de `r fmt_n(c07a$n_test)` observaciones. La seleccion LASSO reduce `r c07a$n_vars_candidatas` variables candidatas a `r c07a$n_vars_sel_1se` (criterio lambda.1se).

Factores latentes en el modelo post-LASSO: `r txt_theta_A`; `r txt_theta_B`.

Calibración: `r txt_hl`

Robustez: (1) `r txt_neutralidad`; (2) `r txt_interacciones`

**Siguiente paso:** e08b -- Backcasting al panel completo `r PERIODO_PANEL_TXT`.
', file = con)

close(con)
cat("   [OK] Rmd temporal escrito:", rmd_temp, "\n\n")

# 🪫 5. Render HTML ------------------------------------------------------------
cat("-- 4. Renderizando HTML -------------------------------------------\n")

rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_07E_HTML,
  quiet       = TRUE,
  envir       = environment()
)
unlink(rmd_temp)

cat("   [OK] HTML generado:", PATH_07E_HTML, "\n\n")

# 🪫 6. Generar TXT para el paper ----------------------------------------------
cat("-- 5. Generando TXT para el paper --------------------------------\n")

theta_rows_txt <- tryCatch(
  c07b$tabla_ols %>% filter(grepl("theta", term, ignore.case = TRUE)),
  error = function(e) NULL
)

txt_lines <- c(
  "# =================================================================",
  "# NOTAS PARA EL PAPER -- Modelo GLM (Generalized Linear Model, logit)",
  paste0("# Generado: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "# Script:   e07j_lasso_reporte_GLM.R (Capa 4)",
  "# =================================================================",
  "",
  "## MODELO BASE (07b GLM)",
  paste0("N train:           ", fmt_n(c07a$n_train)),
  paste0("N test:            ", fmt_n(c07a$n_test)),
  paste0("Vars candidatas:   ", c07a$n_vars_candidatas),
  paste0("Vars sel l.1se:    ", c07a$n_vars_sel_1se),
  paste0("Vars GLM:          ", n_vars_glm),
  paste0("lambda.1se:        ", sprintf("%.6f", cv_fit$lambda.1se)),
  paste0("lambda.min:        ", sprintf("%.6f", cv_fit$lambda.min)),
  paste0("AUC CV (l.1se):    ", sprintf("%.6f", auc_cv_1se)),
  paste0("AUC CV (l.min):    ", sprintf("%.6f", auc_cv_max)),
  paste0("Pseudo-R2 McF:     ", sprintf("%.4f", val_pseudo_r2)),
  paste0("AIC:               ", ifelse(is.na(val_aic), "N/D", sprintf("%.1f", val_aic))),
  paste0("AUC-ROC:           ", sprintf("%.4f", val_auc_roc),
         " [", sprintf("%.4f", auc_ci_07b[1]),
         "-", sprintf("%.4f", auc_ci_07b[3]), "]"),
  paste0("AUC-PR:            ", ifelse(is.na(val_auc_pr), "N/D",
                                       sprintf("%.4f", val_auc_pr))),
  paste0("F1:                ", sprintf("%.4f", val_f1)),
  paste0("MCC:               ", sprintf("%.4f", val_mcc)),
  paste0("Kappa:             ", sprintf("%.4f", val_kappa)),
  paste0("Accuracy:          ", sprintf("%.4f", val_accuracy)),
  paste0("Sensibilidad:      ", sprintf("%.4f", val_sens)),
  paste0("Especificidad:     ", sprintf("%.4f", val_spec)),
  paste0("Precision PPV:     ", ifelse(is.na(val_ppv), "N/D", sprintf("%.4f", val_ppv))),
  paste0("Umbral Youden:     ", sprintf("%.4f", val_umbral)),
  paste0("Pred fuera [0,1]:  ", sprintf("%.2f", val_pct_fuera), "%"),
  paste0("H-L: chi2=", sprintf("%.2f", val_hl_stat),
         ", p=", sprintf("%.2e", val_hl_pval)),
  paste0("VIF > 3.16:        ", val_n_vif, " variables"),
  ""
)

if (!is.null(theta_rows_txt) && nrow(theta_rows_txt) > 0) {
  txt_lines <- c(txt_lines, "## FACTORES LATENTES theta (log-odds)")
  for (i in seq_len(nrow(theta_rows_txt))) {
    r <- theta_rows_txt[i, ]
    txt_lines <- c(txt_lines,
      paste0("  ", r$term, ": beta=", sprintf("%.4f", r$estimate),
             ", SE=", sprintf("%.4f", r$std.error),
             ", z=", sprintf("%.2f", r$statistic),
             ", p=", ifelse(r$p.value < 2e-16, "<2e-16", sprintf("%.4f", r$p.value))))
  }
  txt_lines <- c(txt_lines, "")
}

txt_lines <- c(txt_lines,
  "## NEUTRALIDAD TEMPORAL (07c GLM)",
  paste0("AUC temporal:      ", sprintf("%.4f", c07c$auc_test)),
  paste0("AUC base 07b:      ", sprintf("%.4f", campo_contrato(c07c, "auc_base_07b", "e07h"))),
  paste0("Delta AUC:         ", sprintf("%+.4f", c07c$delta_auc_vs_07b)),
  paste0("Vars temp sel:     ", c07c$n_vars_temp_sel_1se),
  paste0("Vars temp boot10:  ", c07c$n_temp_sel_boot10),
  paste0("Resultado: ", txt_neutralidad),
  ""
)

if (!is.null(c07c$boot_temporal) && nrow(c07c$boot_temporal) > 0) {
  txt_lines <- c(txt_lines, "Variables temporales bootstrap:")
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

n_interact_est <- sum(c07d$boot_interact$estable, na.rm = TRUE)
txt_lines <- c(txt_lines,
  "## INTERACCIONES (07d GLM)",
  paste0("Interacc. candidatas:   ", c07d$n_interact_candidatas),
  paste0("Interacc. sel l.1se:    ", c07d$n_interact_sel_1se),
  paste0("Interacc. estables:     ", n_interact_est),
  paste0("Pseudo-R2 con inter.:   ", sprintf("%.4f", campo_contrato(c07d, "glm_pseudo_r2", "e07i"))),
  paste0("Delta Pseudo-R2:        ", sprintf("%+.4f", campo_contrato(c07d, "delta_pseudo_r2", "e07i"))),
  paste0("AUC con interacciones:  ", sprintf("%.4f", c07d$auc_test)),
  paste0("Delta AUC vs base:      ", sprintf("%+.4f", delta_auc_07d)),
  paste0("H-L p con inter.:       ", sprintf("%.2e", hl_pval_07d)),
  paste0("Resultado: ", txt_interacciones),
  ""
)

if (!is.null(c07d$boot_interact)) {
  interact_est <- c07d$boot_interact %>%
    filter(estable) %>%
    arrange(desc(abs(coef_media_cond)))
  if (nrow(interact_est) > 0) {
    txt_lines <- c(txt_lines,
      "Interacciones estables (>= 80% boot, top 10 por |beta|):")
    for (i in seq_len(min(nrow(interact_est), 10))) {
      row_i <- interact_est[i, ]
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
  "## LIMITACIONES GLM",
  "L1: Interpretacion en log-odds -> reportar AMEs (calculados en 07b)",
  "L2: Separacion perfecta potencial (N bajo en celdas) -> LASSO regulariza",
  "L3: AMEs no constantes -> interpretar medias marginales. Wooldridge (2010)",
  "L4: Costo computacional mayor que LPM",
  "",
  "## SIGUIENTE PASO",
  paste0("e08b -- Backcasting al panel completo ", PERIODO_PANEL_TXT),
  paste0("  Modelo: 07b GLM (base, sin interacciones)"),
  paste0("  Umbral Youden: ", sprintf("%.4f", val_umbral)),
  ""
)

writeLines(txt_lines, PATH_TXT_07E)
cat("   [OK] TXT generado:", PATH_TXT_07E, "\n\n")

# 📑 Checklist -----------------------------------------------------------------
cat("-- 6. Checklist de salidas ----------------------------------------\n")
cat("   [OK] HTML:", file.exists(PATH_07E_HTML), "\n")
cat("   [OK] TXT: ", file.exists(PATH_TXT_07E), "\n")

gc()

cat("\n===================================================================\n")
cat("SCRIPT 07e GLM COMPLETADO\n")
cat("  HTML:", basename(PATH_07E_HTML), "\n")
cat("  TXT: ", basename(PATH_TXT_07E), "\n")
cat("===================================================================\n")

toc()
