# ==============================================================================
# 🌟 e09o_ml_benchmark_confusion.R
# ==============================================================================
# OBJETIVO: (1) Acuerdo entre la clasificación desde las preguntas de base y la
#               oficial (EMPLEO) para los asalariados del solapamiento
#           (2) Contraste del GLM de producción con un random forest, contra la
#               formalidad OBSERVADA (D-054; especificación común con el 10o del paper)
#
# D-054 (24/10/2026). Hasta esa fecha la parte 2 predecía la clase del propio GLM
#   (formalidad_clase_cal_*), no la formalidad observada, con un logit re-ajustado
#   sobre 21 columnas y otra partición: no probaba lo que dice el cap. 9. Ahora:
#   - misma muestra de entrenamiento y de prueba y mismas columnas (ya pasadas por
#     la receta) que el GLM, leídas del artefacto de partición de e07f;
#   - el GLM es el de producción (LASSO en lambda.1se), con control de fidelidad:
#     su AUC de prueba tiene que ser igual al del contrato de e07f;
#   - random forest de 500 árboles (ranger, probabilidades, pesos normalizados),
#     mtry = floor(sqrt(p)), min.node.size = 20, semilla e hilos de parametros.R;
#   - sobre la muestra de prueba: AUC (como en producción), Brier, ECE, pendiente de
#     calibración y el error medio absoluto de la tasa por probabilidad media en los
#     trimestres del solapamiento, con criterio_theta() (la medida de D-052).
#   La parte 1 unía dos paneles por posición de fila; ahora se une por claves y el
#   universo son los trimestres del solapamiento (TRIMESTRES_FORMALIDAD), sin 2025_T4.
#
# INPUTS:   rdos/modelos/e07f_particion_GLM4T.rds  (PATH_07_PARTICION_GLM)
#           rdos/contratos/e07f_contrato_lasso_GLM4T.rds
#           rdos/datos/08_panel_formalidad_{SUFIJO_MODELO_SLS}.rds
#           rdos/datos/02_panel_con_taxonomia.rds
# OUTPUTS:  rdos/reportes/e09o_confusion_primitives_vs_oficial.txt
#           rdos/reportes/e09o_ml_benchmark.txt
#           rdos/figuras/e09o_ml_benchmark/e09o_ml_benchmark_roc_01.pdf
#           rdos/contratos/e09o_contrato_benchmark.rds
# TIEMPO ESTIMADO: ~5 min
# ==============================================================================

t_inicio <- proc.time()

# ── 📦 Paquetes ──────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(ggplot2)
  library(ranger)
  library(pROC)
})

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ==============================================================================
# 🌟 PARTE 1: ACUERDO — PREGUNTAS DE BASE VS EMPLEO OFICIAL (asalariados)
# ==============================================================================
cat("\n═══ PARTE 1: Preguntas de base vs EMPLEO oficial ═══\n")

# D-100 (DD-3, DD-9): la tabla de independientes lee la clase con el τ calibrado sobre todos los
# ocupados (columna _ocup), el objeto de hasta D-099; con la regla B es igual a la vigente.
col_clase_cal_glm <- COL_CLASE_CAL_OCUP

cat("📥 Cargando panel 08 (solapamiento, ocupados)...\n")
panel08 <- as.data.table(readRDS(PATH_08_PANEL_CONSOLIDADO))
hard_stop(all(c("id_individuo_hist", "periodo_id", "tipo_estimacion_pea", "condicion_actividad",
                "categoria_ocupacional", col_clase_cal_glm) %in% names(panel08)),
          "e09o: al panel 08 le faltan columnas de la parte 1")
overlap <- panel08[periodo_id %in% TRIMESTRES_FORMALIDAD &
                     tipo_estimacion_pea == "Observado" & condicion_actividad == "Ocupado",
                   c("id_individuo_hist", "periodo_id", "categoria_ocupacional", col_clase_cal_glm),
                   with = FALSE]
rm(panel08); gc()

cat("📥 Cargando panel 02 (formalidad oficial y desde las preguntas de base)...\n")
panel02 <- as.data.table(readRDS(file.path(DIR_DATOS, "02_panel_con_taxonomia.rds")))[
  , .(id_individuo_hist, periodo_id, formalidad_empleo, condicion_formalidad)]
hard_stop(!anyDuplicated(panel02, by = c("id_individuo_hist", "periodo_id")),
          "e09o: el panel 02 tiene claves (id_individuo_hist, periodo_id) repetidas")

# D-054: unión por claves (antes, por posición de fila)
n_ov <- nrow(overlap)
overlap <- merge(overlap, panel02, by = c("id_individuo_hist", "periodo_id"), all.x = TRUE)
hard_stop(nrow(overlap) == n_ov, "e09o: la unión por claves cambió el número de filas")
hard_stop(setequal(unique(overlap$periodo_id), TRIMESTRES_FORMALIDAD),
          "e09o: el universo de la parte 1 no son exactamente los trimestres del solapamiento")
rm(panel02); gc()
cat("N solapamiento, ocupados:", nrow(overlap), "\n")

empleados_ov <- overlap[categoria_ocupacional == "Empleado" &
                          formalidad_empleo %in% c("Formal oficial", "Informal oficial")]
hard_stop(!anyNA(empleados_ov$condicion_formalidad),
          "e09o: asalariados del solapamiento sin condicion_formalidad tras la unión por claves")
cat("\nEmpleados en el solapamiento con ambas medidas:", nrow(empleados_ov), "\n")

# Clasificación desde las preguntas de base: condicion_formalidad (replica desc_jubilatorio_asalariado)
empleados_ov[, nuestra := fifelse(condicion_formalidad == "Formal", "Formal", "Informal")]
empleados_ov[, oficial := fifelse(formalidad_empleo == "Formal oficial", "Formal", "Informal")]

cat("\n--- Empleados: preguntas de base vs EMPLEO oficial ---\n")
cm_emp <- table(Primitives = empleados_ov$nuestra, Oficial = empleados_ov$oficial)
print(cm_emp)
agree_emp <- sum(diag(cm_emp)) / sum(cm_emp)
cat(sprintf("Acuerdo: %.4f (%.2f%%)\n", agree_emp, agree_emp * 100))

indep_ov <- overlap[categoria_ocupacional %in% c("Patrón", "Cuenta Propia")]
indep_ov[, nuestra := get(col_clase_cal_glm)]
cat("\nIndependientes en el solapamiento:", nrow(indep_ov), "\n")
print(table(indep_ov$nuestra, useNA = "always"))

# D-100: con el vintage D-098 la clasificación oficial (EMPLEO, regla dual) cubre también a los
# independientes de la ventana, así que la clase del GLM se cruza con ella. Las filas sin
# clasificación oficial quedan fuera del cruce y se cuentan.
indep_ov[, oficial := oficial_a_binario(as.character(formalidad_empleo))]
e09o_indep_cmp <- indep_ov[!is.na(oficial) & nuestra %in% c("Formal", "Informal")]
hard_stop(nrow(e09o_indep_cmp) > 0,
          "e09o: ningún independiente del solapamiento tiene a la vez clase del GLM y clasificación oficial")
e09o_cm_ind <- table(GLM = factor(e09o_indep_cmp$nuestra, levels = c("Formal", "Informal")),
                     Oficial = factor(e09o_indep_cmp$oficial, levels = c("Formal", "Informal")))
e09o_agree_ind <- sum(diag(e09o_cm_ind)) / sum(e09o_cm_ind)
e09o_n_ind_sin_oficial <- indep_ov[is.na(oficial), .N]
cat("\n--- Independientes: clase del GLM (τ de todos los ocupados) vs EMPLEO oficial ---\n")
print(e09o_cm_ind)
cat(sprintf("Acuerdo: %.4f (%.2f%%) | sin clasificación oficial: %d\n",
            e09o_agree_ind, e09o_agree_ind * 100, e09o_n_ind_sin_oficial))

con <- file(file.path(DIR_REPORTES, "e09o_confusion_primitives_vs_oficial.txt"), "w")
cat("=== ACUERDO: PREGUNTAS DE BASE VS EMPLEO OFICIAL ===\n", file = con)
cat(sprintf("Generado: %s\n", Sys.time()), file = con)
cat(sprintf("Universo: ocupados de %s (unión por claves)\n\n",
            paste(TRIMESTRES_FORMALIDAD, collapse = ", ")), file = con)
cat("--- EMPLEADOS ---\n", file = con)
cat(sprintf("N: %d\n", nrow(empleados_ov)), file = con)
cat(sprintf("Acuerdo: %.4f (%.2f%%)\n\n", agree_emp, agree_emp * 100), file = con)
capture.output(print(cm_emp), file = con, append = TRUE)
if (requireNamespace("caret", quietly = TRUE)) {
  kappa_val <- caret::confusionMatrix(cm_emp)$overall["Kappa"]
  cat(sprintf("\nCohen's Kappa: %.4f\n", kappa_val), file = con)
}
cat("\n\n--- INDEPENDIENTES ---\n", file = con)
cat(sprintf("N: %d\n", nrow(indep_ov)), file = con)
cat(sprintf("Clasificación del GLM con el τ calibrado sobre todos los ocupados (columna %s):\n",
            col_clase_cal_glm), file = con)
capture.output(print(table(indep_ov$nuestra, useNA = "always")), file = con, append = TRUE)
cat(paste0("\nCon el vintage D-098 la clasificación oficial (EMPLEO, regla dual) cubre también a los\n",
           "independientes de la ventana. Cruce con ella (filas con las dos clasificaciones):\n"), file = con)
cat(sprintf("N: %d | sin clasificación oficial: %d\n", nrow(e09o_indep_cmp), e09o_n_ind_sin_oficial), file = con)
cat(sprintf("Acuerdo: %.4f (%.2f%%)\n\n", e09o_agree_ind, e09o_agree_ind * 100), file = con)
capture.output(print(e09o_cm_ind), file = con, append = TRUE)
close(con)
cat("✓ e09o_confusion_primitives_vs_oficial.txt\n")

n_empleados_ov <- nrow(empleados_ov)
e09o_n_indep_cmp <- nrow(e09o_indep_cmp)
rm(overlap, empleados_ov, indep_ov, e09o_indep_cmp); gc()

# ==============================================================================
# 🌟 PARTE 2: GLM DE PRODUCCIÓN VS RANDOM FOREST, CONTRA LA FORMALIDAD OBSERVADA
# ==============================================================================
cat("\n═══ PARTE 2: GLM de producción vs random forest (formalidad observada) ═══\n")

hard_stop(file.exists(PATH_07_PARTICION_GLM),
          paste0("No existe ", basename(PATH_07_PARTICION_GLM), " (lo escribe e07f)"))
part <- readRDS(PATH_07_PARTICION_GLM)
hard_stop(identical(part$sufijo_modelo, SUFIJO_MODELO_GLM) &&
            identical(part$modelo_theta, MODELO_HETEROFACTOR),
          "e09o: el artefacto de partición no es el de la especificación de esta corrida")
c07f <- readRDS(PATH_07_CONTRATO_GLM)

X_train <- part$X_train; X_test <- part$X_test
y_train <- part$y_train; y_test <- part$y_test
p_cols  <- ncol(X_train)
cat(sprintf("Entrenamiento: %s | prueba: %s | columnas: %d (las del GLM, ya pasadas por la receta)\n",
            format(nrow(X_train), big.mark = ","), format(nrow(X_test), big.mark = ","), p_cols))

# ── GLM de producción (LASSO en lambda.1se): la predicción de prueba de e07f ────
# AUC como en producción. e07f llama a pROC::roc() con weights = w_test, pero
# pROC no tiene ese argumento y lo ignora: el AUC de producción es sin ponderar,
# y así se calcula acá.
pred_glm <- part$pred_test
roc_glm  <- roc(response = y_test, predictor = pred_glm, quiet = TRUE)
auc_glm  <- as.numeric(auc(roc_glm))
hard_stop(isTRUE(all.equal(auc_glm, c07f$auc_test, tolerance = 1e-12)),
          sprintf(paste0("e09o: el AUC del GLM sobre el artefacto (%.10f) no es el del contrato de ",
                         "e07f (%.10f): ¿artefacto de otra corrida?"), auc_glm, c07f$auc_test))
cat(sprintf("  GLM de producción: AUC %.4f (igual al del contrato de e07f)\n", auc_glm))

# ── Random forest ────────────────────────────────────────────────────────────
RF_CONFIG <- list(num.trees = RF_BENCH_TREES, mtry = floor(sqrt(p_cols)), min.node.size = RF_BENCH_MIN_NODE,
                  semilla = SEED_GLOBAL, hilos = N_HILOS_RF_BENCH)
cat(sprintf("  Random forest: %d árboles | mtry %d | min.node.size %d | semilla %d | %d hilos\n",
            RF_CONFIG$num.trees, RF_CONFIG$mtry, RF_CONFIG$min.node.size,
            RF_CONFIG$semilla, RF_CONFIG$hilos))
rf_fit <- ranger(
  x             = X_train,
  y             = factor(y_train, levels = c(0, 1)),
  num.trees     = RF_CONFIG$num.trees,
  mtry          = RF_CONFIG$mtry,
  min.node.size = RF_CONFIG$min.node.size,
  probability   = TRUE,
  case.weights  = part$w_train,
  seed          = RF_CONFIG$semilla,
  num.threads   = RF_CONFIG$hilos
)
pred_rf <- predict(rf_fit, data = X_test, num.threads = RF_CONFIG$hilos)$predictions[, "1"]
roc_rf  <- roc(response = y_test, predictor = pred_rf, quiet = TRUE)
auc_rf  <- as.numeric(auc(roc_rf))

# ── Métricas sobre la muestra de prueba ─────────────────────────────────────
calc_ece <- function(pred, obs, bins = ECE_BINS) {
  breaks <- unique(quantile(pred, probs = seq(0, 1, length.out = bins + 1), na.rm = TRUE))
  hard_stop(length(breaks) >= 3, "e09o: predicciones sin variación suficiente para el ECE",
            id = "F-ECE", valor = length(breaks), umbral = 3L, metrica = "cortes del ECE", universo = "muestra de prueba")
  dt <- data.table(pred = pred, obs = obs, bin = cut(pred, breaks = breaks, include.lowest = TRUE))
  ece_tab <- dt[, .(n = .N, mp = mean(pred), mo = mean(obs)), by = bin]
  weighted.mean(abs(ece_tab$mp - ece_tab$mo), ece_tab$n)
}
cal_slope <- function(pred, obs) {
  df <- data.frame(y = obs, eta = qlogis(pmin(pmax(pred, 1e-6), 1 - 1e-6)))
  unname(coef(glm(y ~ eta, data = df, family = binomial()))["eta"])
}

brier_glm <- mean((pred_glm - y_test)^2);  brier_rf <- mean((pred_rf - y_test)^2)
ece_glm   <- calc_ece(pred_glm, y_test);   ece_rf   <- calc_ece(pred_rf, y_test)
slope_glm <- cal_slope(pred_glm, y_test);  slope_rf <- cal_slope(pred_rf, y_test)
delong    <- roc.test(roc_glm, roc_rf, method = "delong", paired = TRUE)

# Error medio absoluto de la tasa por probabilidad media en los trimestres del
# solapamiento: la medida de D-052, con la misma función que e07r (A = GLM, B = RF)
prueba_glm <- data.frame(part$claves_test, y = y_test, pondera = part$pondera_test, pred = pred_glm)
prueba_rf  <- data.frame(part$claves_test, y = y_test, pondera = part$pondera_test, pred = pred_rf)
tasa <- criterio_theta(prueba_glm, prueba_rf, n_boot = N_BOOT_THETA, semilla = SEED_GLOBAL)
por_trimestre <- data.frame(periodo = tasa$por_trimestre$periodo,
                            n_test = tasa$por_trimestre$n_test,
                            tasa_obs = tasa$por_trimestre$tasa_obs,
                            tasa_pred_glm = tasa$por_trimestre$tasa_pred_A,
                            tasa_pred_rf = tasa$por_trimestre$tasa_pred_B)

cat("\n  === RESULTADOS (muestra de prueba, formalidad observada) ===\n")
cat(sprintf("  %-34s %10s %10s\n", "Métrica", "GLM", "RF"))
cat(sprintf("  %-34s %10.4f %10.4f\n", "AUC-ROC", auc_glm, auc_rf))
cat(sprintf("  %-34s %10.4f %10.4f\n", "Brier", brier_glm, brier_rf))
cat(sprintf("  %-34s %10.4f %10.4f\n", "ECE (10 bins)", ece_glm, ece_rf))
cat(sprintf("  %-34s %10.3f %10.3f\n", "Pendiente de calibración", slope_glm, slope_rf))
cat(sprintf("  %-34s %10.3f %10.3f\n", "Error medio de la tasa (puntos)", tasa$mae_A, tasa$mae_B))
cat(sprintf("  RF − GLM en el error de la tasa: %+.3f puntos, IC 95%% [%.3f, %.3f]\n",
            tasa$dif_B_menos_A, tasa$ic95_dif[1], tasa$ic95_dif[2]))
cat(sprintf("  DeLong (pareado): p = %.4g\n", delong$p.value))

# ── Fig: ROC ─────────────────────────────────────────────────────────────────
etq_glm <- sprintf("GLM (AUC = %.4f)", auc_glm)
etq_rf  <- sprintf("RF (AUC = %.4f)", auc_rf)
roc_df <- rbind(
  data.frame(fpr = 1 - roc_glm$specificities, tpr = roc_glm$sensitivities, model = etq_glm),
  data.frame(fpr = 1 - roc_rf$specificities,  tpr = roc_rf$sensitivities,  model = etq_rf)
)
p_roc <- ggplot(roc_df, aes(x = fpr, y = tpr, color = model)) +
  geom_line(linewidth = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = COL_BANDA) +
  scale_color_manual(values = setNames(c(COL_GLM, COL_OBSERVADO), c(etq_glm, etq_rf))) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  tr_labs(title = "ROC: GLM vs Random Forest (muestra de prueba, formalidad observada)",
          x = "Tasa de falsos positivos", y = "Tasa de verdaderos positivos") +
  theme_paper() +
  theme(legend.position = c(0.7, 0.2),
        legend.background = element_rect(fill = alpha("#FFFFFF", 0.9), color = NA))
guardar_figura(p_roc, DIR_FIGURAS_10O, "roc", 1, width = 6, height = 6)

# ── Reporte ──────────────────────────────────────────────────────────────────
con2 <- file(file.path(DIR_REPORTES, "e09o_ml_benchmark.txt"), "w")
cat("=== GLM DE PRODUCCIÓN VS RANDOM FOREST — FORMALIDAD OBSERVADA (D-054) ===\n", file = con2)
cat(sprintf("Generado: %s\n", Sys.time()), file = con2)
cat(sprintf("Artefacto: %s | entrenamiento %d | prueba %d | columnas %d\n\n",
            basename(PATH_07_PARTICION_GLM), nrow(X_train), nrow(X_test), p_cols), file = con2)
cat(sprintf("%-34s %10s %10s\n", "Métrica", "GLM", "RF"), file = con2)
cat(sprintf("%-34s %10.4f %10.4f\n", "AUC-ROC", auc_glm, auc_rf), file = con2)
cat(sprintf("%-34s %10.4f %10.4f\n", "Brier", brier_glm, brier_rf), file = con2)
cat(sprintf("%-34s %10.4f %10.4f\n", "ECE (10 bins)", ece_glm, ece_rf), file = con2)
cat(sprintf("%-34s %10.3f %10.3f\n", "Pendiente de calibración", slope_glm, slope_rf), file = con2)
cat(sprintf("%-34s %10.3f %10.3f\n", "Error medio de la tasa (puntos)", tasa$mae_A, tasa$mae_B), file = con2)
cat(sprintf("\nRF − GLM en el error de la tasa: %+.3f puntos, IC 95%% [%.3f, %.3f] (bootstrap por hogar, %d réplicas)\n",
            tasa$dif_B_menos_A, tasa$ic95_dif[1], tasa$ic95_dif[2], tasa$n_boot), file = con2)
cat(sprintf("DeLong (pareado): p = %.4g\n\n", delong$p.value), file = con2)
capture.output(print(por_trimestre, row.names = FALSE, digits = 4), file = con2, append = TRUE)
close(con2)
cat("  ✓ e09o_ml_benchmark.txt\n")

# ==============================================================================
# 📦 CONTRATO
# ==============================================================================
cat("\n═══ Generando contrato e09o ═══\n")
contrato_10o <- list(
  script  = "e09o_ml_benchmark_confusion.R",
  fecha   = Sys.time(),
  # Parte 1: acuerdo preguntas de base vs EMPLEO oficial (asalariados del solapamiento)
  agreement_pct       = agree_emp * 100,
  n_empleados_overlap = n_empleados_ov,
  trimestres_overlap  = TRIMESTRES_FORMALIDAD,
  # (D-100, campos nuevos) independientes del solapamiento: clase del GLM con el τ de todos los
  # ocupados (columna _ocup) contra la clasificación oficial de EMPLEO (cubierta desde D-098)
  columna_clase_independientes   = col_clase_cal_glm,
  n_independientes_overlap_cmp   = e09o_n_indep_cmp,
  n_independientes_sin_oficial   = e09o_n_ind_sin_oficial,
  agreement_independientes_pct   = e09o_agree_ind * 100,
  # Parte 2: GLM de producción vs RF, contra la formalidad observada (D-054)
  objetivo            = "formalidad observada (y de la muestra de prueba del GLM)",
  particion           = basename(PATH_07_PARTICION_GLM),
  n_train             = nrow(X_train),
  n_test              = nrow(X_test),
  n_columnas          = p_cols,
  rf_config           = RF_CONFIG,
  auc_glm_bench       = auc_glm,
  auc_rf_bench        = auc_rf,
  brier_glm_bench     = brier_glm,
  brier_rf_bench      = brier_rf,
  ece_glm_bench       = ece_glm,
  ece_rf_bench        = ece_rf,
  cal_slope_glm_bench = slope_glm,
  cal_slope_rf_bench  = slope_rf,
  delong_p            = delong$p.value,
  mae_tasa_glm        = tasa$mae_A,
  mae_tasa_rf         = tasa$mae_B,
  dif_mae_rf_menos_glm = tasa$dif_B_menos_A,
  ic95_dif_mae        = tasa$ic95_dif,
  n_boot_mae          = tasa$n_boot,
  por_trimestre       = por_trimestre
)
path_contrato_10o <- file.path(DIR_CONTRATOS, "e09o_contrato_benchmark.rds")
saveRDS(contrato_10o, path_contrato_10o)
cat("  ✓", basename(path_contrato_10o), "\n")

rm(part, X_train, X_test, rf_fit); gc()
cat("\nTiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
