# 🌟 e13h_sin_factores.R 🌟 ####
# Benchmark sin factores latentes, reestimado (D-094; referí 3, c. 3)
#
# OBJETIVO: medir cuánto aportan θ_A y θ_B a la serie y al ajuste fuera de muestra, comparando la
#   especificación titular (*4T, con los factores entre las candidatas del LASSO y sin penalizar) con la
#   misma especificación reestimada sin ellos (*4TN, subcorrida N: 01_subcorrida_N.R). Mismo universo,
#   misma partición, mismos pliegues, mismo ajuste que proyecta (el posterior, D-105) y misma regla del
#   nivel (A): cada familia recalibra su τ del bloque en la ventana. Informa, no decide (como D-093):
#   (a) selección: candidatas, retenidas, λ 1se, variables que entran y salen sin θ (Jaccard sin θ), τ;
#   (b) serie de ocupados (universo de e11a, el de la serie publicada) con y sin factores, en los 28
#       trimestres en que la serie usa el modelo (TRIMESTRES_SERIE_MODELO), con y sin pandemia: correlación
#       (tasas redondeadas a dos decimales, como e08k), RMSE, diferencia media y máxima con su trimestre;
#       para la híbrida, la retropredicción pura (columna _ocup, τ de todos los ocupados) y la agregación
#       por probabilidad de D-078 (que no depende de τ), en las tres familias, sobre las filas con clase
#       (las del bloque «ocupados» de e08k, D-109);
#   (c) fuera de muestra: AUC de prueba del LASSO y del posterior con su IC. El IC del posterior es el
#       DeLong de e07b/g/l; el del LASSO GLM, DeLong sobre la predicción de prueba de la partición de e07f;
#       el del LASSO MPL y SLS, el bootstrap de reajuste de e07a/e07k (no guardan la predicción de prueba
#       del LASSO: cambio respecto del plan, REGISTRO_D094.md). Brier y ECE del posterior y diferencia
#       pareada de AUC por DeLong (posterior, tres familias; LASSO, GLM); el criterio de D-052 pareado
#       por hogar (lib/criterio_theta.R) con el LASSO y con el posterior GLM; y fuera_muestra de e08a/b/c
#       (los cuatro previos, 4T2023 a 3T2024, y 4T2025) con y sin factores, con el τ vigente (el del
#       bloque) y el alternativo (el de todos los ocupados, la retropredicción pura sobre «ocupados»);
#   (d) referencia cruzada, sin recalcular: cor_no_tA de e09c (θ_A fijado en la media del LASSO penalizado,
#       otro objeto) y las métricas con_theta / sin_theta del placebo (e12b, e12c);
#   (e) una figura: la serie publicada (GLM) y la serie sin factores (canon D-019 dentro del script).
#   Lectura: τ se recalibra, así que en la ventana el nivel del bloque coincide por construcción y la
#   diferencia vive en los 28 históricos; el LASSO sin θ puede absorber su información con otras
#   variables (educación, clima educativo, calificación), así que una serie casi igual no prueba que θ
#   «no importe». Desde el rediseño la serie es lo observado: solo las filas de origen «modelo» (0,1 a
#   0,2 % del peso) pueden diferir (lib/regla_hibrida.R); eso se informa, no se frena.
#
# INPUTS (PATH_* de config/parametros.R; *4TN, literales de §5, D-094):
#   e07a/f/k, e07b/g/l y e08a/b/c, *4T y *4TN · PATH_07_PARTICION_GLM y PATH_07_PARTICION_GLM_N (e07f) ·
#   PATH_08_PANEL_SLS y PATH_08_PANEL_SLS_N (e08c, con las columnas de las tres familias) ·
#   PATH_SERIE_ESTIMADA (e11a) · PATH_CONTRATO_E11 (e11i) · e09c_contrato_backcast_restr.rds ·
#   PATH_E12B_CONTRATO y PATH_E12C_CONTRATO del target principal (e12b, e12c; los del GLM: la llamada sin
#   sufijo arma la misma ruta antes y después del bucle por familia de D-095) · PATH_PLACEBO_CONFIG
#
# OUTPUTS:
#   PATH_13H_CONTRATO = DIR_CONTRATOS/e13h_contrato_sin_factores.rds   (sin fecha: dos pasadas dan el mismo archivo)
#   DIR_REPORTES/e13h_sin_factores.txt
#   DIR_FIGURAS/e13h_sin_factores/e13h_sin_factores_series_01.pdf (+ .rds de la figura, D-078)
#
# FRENOS: F-13H-CONFIG (proceso principal canónico: sin REPRO_SIN_FACTORES, sufijos *4T, regla A, τ en la
#   ventana), F-13H-CONTRATOS (los *4TN son del modelo sin factores y comparables con los *4T: sufijo,
#   theta_en_modelo, sin θ seleccionado ni en coef_post, mismo ajuste, regla, ventana, trimestres de τ y
#   tamaños de entrenamiento y prueba), F-13H-PRUEBA (misma muestra de prueba en las particiones de e07f y en
#   e07b/g: claves, y, pondera; e07l no guarda claves: su predicción tiene el largo de la muestra y reproduce
#   su AUC sobre la y de la partición; AUC del artefacto y del posterior de las tres familias reproducidos),
#   F-13H-FUERA (mismas filas y tasa observada en fuera_muestra de e08a/b/c), F-13H-UNIVERSO (e11a = panel
#   titular fila por fila; con y sin factores, mismo ponderador, tipo de estimación y origen de la híbrida, y
#   misma clase en toda fila que no es «modelo»), F-13H-SERIE (la serie titular del GLM = 100 ·
#   estimada_hibrida de e11i, TOL_13D_SERIE).
#   Informes: I-13H-SERIE-DIF, I-13H-SERIE-RMSE, I-13H-REDISENO, I-13H-AUC-POST, I-13H-D052, I-13H-D052-POST.
#
# TIEMPO ESTIMADO: ~5 minutos; pico de RAM ~4 GB (un contrato de e07g o un panel 08 por vez).

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})   # pROC se llama con pROC:: (sin adjuntarlo: no enmascara var y cov de stats)
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "regla_hibrida.R"))   # HIBRIDA_ORIGENES

e13h_t_inicio <- proc.time()
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "| salidas en", RUTA_OUTPUTS, "\n")

# 🧰 Funciones (todas con el prefijo del script, D-022) ------------------------------------------------

E13H_FAMILIAS <- c("LPM", "GLM", "SLS")
E13H_ID <- "id_individuo_hist"   # clave de individuo (como ID_VAR de e08b, e13a y e13d)
E13H_PREF <- list(lasso = c(LPM = "e07a_contrato_lasso_",       GLM = "e07f_contrato_lasso_",       SLS = "e07k_contrato_lasso_"),
                  post  = c(LPM = "e07b_contrato_postlasso_",   GLM = "e07g_contrato_postlasso_",   SLS = "e07l_contrato_postlasso_"),
                  back  = c(LPM = "e08a_contrato_backcasting_", GLM = "e08b_contrato_backcasting_", SLS = "e08c_contrato_backcasting_"))
e13h_ruta <- function(tipo, fam, sufijos) file.path(DIR_CONTRATOS, paste0(E13H_PREF[[tipo]][[fam]], sufijos[[fam]], ".rds"))

# Dos valores son distintos (NA contra NA cuenta como igual; como e13d)
e13h_distinto <- function(a, b) !((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))

# AUC de prueba del LASSO (el SLS lo guarda con otro nombre) y su IC bootstrap de reajuste (percentil de los
# AUC de los modelos reajustados en cada réplica de e07: no es un IC muestral como el DeLong)
e13h_auc_lasso <- function(c7, fam) {
  org <- paste("e07 LASSO", fam)
  a <- campo_contrato(c7, if (fam == "SLS") "auc_test_lasso" else "auc_test", org)
  b <- campo_contrato(c7, "auc_boot", org)
  c(auc = unname(a), ic_low = unname(b$ic_low), ic_high = unname(b$ic_high))
}

# Chequeos de comparabilidad de los contratos de una familia (con = *4T, sin = *4TN): devuelve un vector
# lógico con nombres; F-13H-CONTRATOS frena si alguno es FALSE
e13h_chequeos_contratos <- function(fam, c7c, c7s, cpc, cps, c8c, c8s, suf_con, suf_sin) {
  sel_s <- as.character(c7s$vars_seleccionadas)
  c(
    sufijo_lasso_con   = identical(c7c$sufijo_modelo, suf_con[[fam]]),
    sufijo_lasso_sin   = identical(c7s$sufijo_modelo, suf_sin[[fam]]),
    sufijo_post_con    = identical(cpc$sufijo_modelo, suf_con[[fam]]),
    sufijo_post_sin    = identical(cps$sufijo_modelo, suf_sin[[fam]]),
    sufijo_back_con    = identical(c8c$sufijo_modelo, suf_con[[fam]]),
    sufijo_back_sin    = identical(c8s$sufijo_modelo, suf_sin[[fam]]),
    theta_en_modelo    = is.null(c7c$theta_en_modelo) && isFALSE(c7s$theta_en_modelo),
    penalty_theta      = identical(c7c$penalty_factor_theta, 0) && identical(c7s$penalty_factor_theta, NA_real_),
    sin_theta_sel      = !any(grepl("^theta_", sel_s)) && !isTRUE(c7s$theta_A_mA_seleccionado) && !isTRUE(c7s$theta_B_mA_seleccionado),
    sin_theta_post     = is.null(cps$coef_post) || !any(grepl("^theta_", names(cps$coef_post))),
    n_train            = identical(c7c$n_train, c7s$n_train) && identical(cpc$n_train, cps$n_train),
    n_test             = identical(c7c$n_test, c7s$n_test) && identical(cpc$n_test, cps$n_test),
    ajuste             = identical(cpc$ajuste_proyeccion, cps$ajuste_proyeccion) &&
                         identical(c8c$ajuste_proyeccion, AJUSTE_PROYECCION) && identical(c8s$ajuste_proyeccion, AJUSTE_PROYECCION),
    regla              = identical(c8c$regla_nivel, "A") && identical(c8s$regla_nivel, "A") &&
                         identical(c8c$umbral_calibracion, c8c$umbral_calibracion_regla_A) &&
                         identical(c8s$umbral_calibracion, c8s$umbral_calibracion_regla_A),
    ventana            = identical(c8c$ventana_y_observados, c8s$ventana_y_observados),
    trimestres_tau     = identical(as.character(c8c$calibracion_regla_A$trimestres), TRIMESTRES_TAU) &&
                         identical(as.character(c8s$calibracion_regla_A$trimestres), TRIMESTRES_TAU)
  )
}

# Selección del LASSO con y sin factores (una fila por familia) y las variables que entran y salen
e13h_seleccion <- function(fam, c7c, c7s, c8c, c8s) {
  # enc2utf8: hay niveles con ñ y tildes (sort radix exige UTF-8 o latin1 declarado)
  sel_c <- setdiff(enc2utf8(as.character(c7c$vars_seleccionadas)), VARS_THETA_LASSO)   # sin θ: lo que el LASSO pudo cambiar
  sel_s <- enc2utf8(as.character(c7s$vars_seleccionadas))
  ac <- e13h_auc_lasso(c7c, fam); asf <- e13h_auc_lasso(c7s, fam)
  list(
    fila = data.frame(familia = fam,
                      n_vars_candidatas_con = c7c$n_vars_candidatas, n_vars_candidatas_sin = c7s$n_vars_candidatas,
                      n_vars_sel_1se_con = c7c$n_vars_sel_1se, n_vars_sel_1se_sin = c7s$n_vars_sel_1se,
                      theta_A_sel_con = isTRUE(c7c$theta_A_mA_seleccionado), theta_B_sel_con = isTRUE(c7c$theta_B_mA_seleccionado),
                      lambda_1se_con = c7c$lambda_1se, lambda_1se_sin = c7s$lambda_1se,
                      jaccard_sin_theta = length(intersect(sel_c, sel_s)) / length(union(sel_c, sel_s)),
                      n_entran = length(setdiff(sel_s, sel_c)), n_salen = length(setdiff(sel_c, sel_s)),
                      auc_lasso_con = ac[["auc"]], auc_lasso_con_boot_low = ac[["ic_low"]], auc_lasso_con_boot_high = ac[["ic_high"]],
                      auc_lasso_sin = asf[["auc"]], auc_lasso_sin_boot_low = asf[["ic_low"]], auc_lasso_sin_boot_high = asf[["ic_high"]],
                      tau_bloque_con = c8c$umbral_calibracion_regla_A, tau_bloque_sin = c8s$umbral_calibracion_regla_A,
                      tau_ocupados_con = c8c$umbral_calibracion_regla_B, tau_ocupados_sin = c8s$umbral_calibracion_regla_B,
                      tasa_obs_bloque_ventana = c8c$calibracion_regla_A$tasa_obs,
                      tasa_pred_bloque_ventana_con = c8c$calibracion_regla_A$tasa_pred,
                      tasa_pred_bloque_ventana_sin = c8s$calibracion_regla_A$tasa_pred,
                      stringsAsFactors = FALSE),
    entran = sort(setdiff(sel_s, sel_c), method = "radix"),
    salen  = sort(setdiff(sel_c, sel_s), method = "radix"))
}

# fuera_muestra de e08a/b/c con y sin factores: n de cada fila (exacto) y tasa observada (mismas filas y
# pesos, TOL_13D_INTERNA) tienen que coincidir; devuelve las filas por trimestre y el resumen, lado a lado.
# Con la regla A (F-13H-CONTRATOS), «cal» es el τ vigente, el del bloque (el de la serie), y «cal_alt» el de
# la otra regla, el de todos los ocupados (lib/fuera_muestra.R): en el universo «ocupados» la retropredicción
# pura es cal_alt; cal clasifica a todos los ocupados con un τ calibrado en el bloque
e13h_fuera_muestra <- function(fam, c8c, c8s) {
  org_c <- paste("e08", fam, "con"); org_s <- paste("e08", fam, "sin")
  fc <- as.data.frame(campo_contrato(c8c, "fuera_muestra", org_c)); fs <- as.data.frame(campo_contrato(c8s, "fuera_muestra", org_s))
  rc <- as.data.frame(campo_contrato(c8c, "fuera_muestra_resumen", org_c)); rs <- as.data.frame(campo_contrato(c8s, "fuera_muestra_resumen", org_s))
  k <- c("periodo", "muestra", "universo")
  v <- c("n", "n_hogares", "tasa_obs", "tasa_pred_cal", "tasa_pred_cal_alt", "tau_alt_ve_trimestre", "tasa_pred_pr",
         "delta_cal_pp", "delta_cal_alt_pp", "delta_pr_pp", "auc", "mae")
  ft <- merge(fc[, c(k, "lado", "tramo", v)], fs[, c(k, v)], by = k, suffixes = c("_con", "_sin"), all = TRUE, sort = TRUE)
  n_mal <- sum(is.na(ft$n_con) | is.na(ft$n_sin)) + sum(ft$n_con != ft$n_sin, na.rm = TRUE) +
    sum(ft$n_hogares_con != ft$n_hogares_sin, na.rm = TRUE) +
    sum(!(abs(ft$tasa_obs_con - ft$tasa_obs_sin) <= TOL_13D_INTERNA), na.rm = TRUE) +
    as.integer(nrow(fc) != nrow(fs)) + as.integer(nrow(ft) != nrow(fc))
  ft$familia <- fam
  ft$dif_delta_cal_pp     <- ft$delta_cal_pp_sin - ft$delta_cal_pp_con
  ft$dif_delta_cal_alt_pp <- ft$delta_cal_alt_pp_sin - ft$delta_cal_alt_pp_con
  ft$dif_delta_pr_pp      <- ft$delta_pr_pp_sin - ft$delta_pr_pp_con
  ft$dif_auc              <- ft$auc_sin - ft$auc_con
  kr <- c("tramo", "muestra", "universo")
  vr <- c("n_trimestres", "trimestres", "media_abs_delta_cal_pp", "sesgo_delta_cal_pp", "max_abs_delta_cal_pp",
          "media_abs_delta_cal_alt_pp", "sesgo_delta_cal_alt_pp", "max_abs_delta_cal_alt_pp",
          "media_abs_delta_pr_pp", "sesgo_delta_pr_pp", "max_abs_delta_pr_pp")
  fr <- merge(rc[, c(kr, vr)], rs[, c(kr, vr)], by = kr, suffixes = c("_con", "_sin"), all = TRUE, sort = TRUE)
  n_mal <- n_mal + sum(fr$trimestres_con != fr$trimestres_sin | is.na(fr$trimestres_con) | is.na(fr$trimestres_sin))
  fr$familia <- fam
  fr$dif_media_abs_delta_cal_pp     <- fr$media_abs_delta_cal_pp_sin - fr$media_abs_delta_cal_pp_con
  fr$dif_media_abs_delta_cal_alt_pp <- fr$media_abs_delta_cal_alt_pp_sin - fr$media_abs_delta_cal_alt_pp_con
  fr$dif_media_abs_delta_pr_pp      <- fr$media_abs_delta_pr_pp_sin - fr$media_abs_delta_pr_pp_con
  # La medida principal fuera de muestra de la ronda (E13C_MEDIDA_PRINCIPAL: GLM, año opuesto, no vistos, bloque)
  fr$medida_principal <- fam == E13C_MEDIDA_PRINCIPAL$familia & fr$tramo == E13C_MEDIDA_PRINCIPAL$tramo &
    fr$muestra == E13C_MEDIDA_PRINCIPAL$muestra & fr$universo == E13C_MEDIDA_PRINCIPAL$universo
  list(trimestres = ft, resumen = fr, n_mal = n_mal)
}

# ECE con ECE_BINS cajas por cuantiles de la predicción (réplica de calc_ece de e09o, sin data.table)
e13h_ece <- function(pred, obs, bins = ECE_BINS) {
  cortes <- unique(quantile(pred, probs = seq(0, 1, length.out = bins + 1), na.rm = TRUE))
  hard_stop(length(cortes) >= 3, "e13h: predicciones sin variación suficiente para el ECE")
  caja <- cut(pred, breaks = cortes, include.lowest = TRUE)
  n  <- tapply(pred, caja, length); mp <- tapply(pred, caja, mean); mo <- tapply(obs, caja, mean)
  ok <- !is.na(n)
  weighted.mean(abs(mp[ok] - mo[ok]), n[ok])
}

# Curva ROC con la llamada de e07b/g/l (levels y direction fijos)
e13h_roc <- function(y, p) pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)

# Diferencia pareada de AUC (sin − con) sobre la misma muestra de prueba: varianzas y covarianza de DeLong;
# IC 95 %, como el IC DeLong de e07b/g/l, y el p de roc.test
e13h_delong_pareado <- function(y, p_con, p_sin) {
  r_c <- e13h_roc(y, p_con); r_s <- e13h_roc(y, p_sin)
  d   <- as.numeric(pROC::auc(r_s)) - as.numeric(pROC::auc(r_c))
  v   <- pROC::var(r_s, method = "delong") + pROC::var(r_c, method = "delong") - 2 * pROC::cov(r_s, r_c, method = "delong")
  ee  <- sqrt(max(v, 0))
  data.frame(auc_con = as.numeric(pROC::auc(r_c)), auc_sin = as.numeric(pROC::auc(r_s)), dif_sin_menos_con = d, ee = ee,
             ic95_low = d - stats::qnorm(0.975) * ee, ic95_high = d + stats::qnorm(0.975) * ee,
             p_valor = pROC::roc.test(r_s, r_c, method = "delong", paired = TRUE)$p.value)
}

# Muestra de prueba en el formato de criterio_theta() (lib/criterio_theta.R, D-052)
e13h_prueba_df <- function(claves, y, pondera, pred) {
  data.frame(id_individuo_hist = as.character(claves$id_individuo_hist), periodo_id = as.character(claves$periodo_id),
             codusu = as.character(claves$codusu), y = as.numeric(y), pondera = as.numeric(pondera),
             pred = as.numeric(pred), stringsAsFactors = FALSE)
}
# Resultado de criterio_theta() con A = con factores y B = sin factores, con nombres que lo dicen
e13h_criterio <- function(res) list(
  mae_con_pp = res$mae_A, mae_sin_pp = res$mae_B, dif_sin_menos_con_pp = res$dif_B_menos_A, ic95_dif = res$ic95_dif,
  gana_sin_factores = identical(res$modelo_elegido, "B"), n_boot = res$n_boot, semilla = res$semilla,
  n_test = res$n_test, n_hogares_test = res$n_hogares_test,
  por_trimestre = stats::setNames(res$por_trimestre, c("periodo", "n_test", "tasa_obs", "tasa_pred_con", "tasa_pred_sin")),
  regla = paste("criterio de D-052 (lib/criterio_theta.R): MAE de la tasa por probabilidad media por trimestre, en",
                "puntos, sobre la muestra de prueba; «gana» sin factores solo si su error es menor y el IC 95 % de",
                "sin − con (bootstrap pareado por hogar) excluye el cero. Informa: D-094 no decide nada"))

# Series de ocupados por trimestre de una versión (con o sin factores), por familia: la híbrida, la
# retropredicción pura (_ocup) y la agregación por probabilidad de D-078 (en el bloque del modelo, la
# probabilidad de la PEA; fuera de él, la clase de la híbrida). Tasas en %, sobre las filas con clase de la
# híbrida (la retropredicción, además, con clase _ocup): las filas del bloque «ocupados» de e08k (D-109).
e13h_series <- function(u, trimestres) {
  do.call(rbind, lapply(E13H_FAMILIAS, function(f) {
    hib <- u[[paste0("hib_", f)]]; org <- u[[paste0("org_", f)]]; back <- u[[paste0("back_", f)]]; p <- u[[paste0("p_", f)]]
    mod <- org %in% "modelo"
    hard_stop(!anyNA(p[mod]), paste0("e13h: filas de origen «modelo» sin probabilidad de la PEA (", f, ")"))
    yprob <- ifelse(mod, p, as.numeric(hib == "Formal"))
    tasa <- function(num, den_ok) {
      g <- factor(u$periodo_id, levels = trimestres)
      w <- ifelse(den_ok, u$pondera, 0)
      s_num <- tapply(w * ifelse(den_ok, num, 0), g, sum); s_den <- tapply(w, g, sum)
      hard_stop(all(!is.na(s_den) & s_den > 0), paste0("e13h: trimestre sin filas con clase (", f, ")"))
      100 * as.numeric(s_num) / as.numeric(s_den)
    }
    ok_h <- !is.na(hib); ok_b <- ok_h & !is.na(back)
    rbind(data.frame(periodo_id = trimestres, familia = f, medida = "hibrida",
                     tasa = tasa(as.numeric(hib == "Formal"), ok_h), stringsAsFactors = FALSE),
          data.frame(periodo_id = trimestres, familia = f, medida = "retroprediccion",
                     tasa = tasa(as.numeric(back == "Formal"), ok_b), stringsAsFactors = FALSE),
          data.frame(periodo_id = trimestres, familia = f, medida = "probabilidad",
                     tasa = tasa(yprob, ok_h), stringsAsFactors = FALSE))
  }))
}

# Peso y aporte de las filas de origen «modelo» a la híbrida, por familia y trimestre, sobre las mismas filas y
# el mismo denominador que la tasa (filas con clase): peso en % del ponderador y aporte en pp,
# 100 · Σ_modelo w · (Formal_sin − Formal_con) / Σ w. Como F-13H-UNIVERSO deja igual toda fila que no es
# «modelo», la diferencia de la híbrida (sin − con) es este aporte salvo el orden de la suma (verificar_D094.R)
e13h_aporte_modelo <- function(uc, us, trimestres) {
  g <- factor(uc$periodo_id, levels = trimestres)
  do.call(rbind, lapply(E13H_FAMILIAS, function(f) {
    hc <- uc[[paste0("hib_", f)]]; hs <- us[[paste0("hib_", f)]]
    ok  <- !is.na(hc)
    mod <- ok & (uc[[paste0("org_", f)]] %in% "modelo")
    w   <- ifelse(ok, uc$pondera, 0)
    dfm <- ifelse(mod, as.numeric(hs %in% "Formal") - as.numeric(hc %in% "Formal"), 0)
    den <- as.numeric(tapply(w, g, sum))
    data.frame(periodo_id = trimestres, familia = f,
               pct_peso_modelo  = 100 * as.numeric(tapply(w * mod, g, sum)) / den,
               aporte_modelo_pp = 100 * as.numeric(tapply(w * dfm, g, sum)) / den,
               stringsAsFactors = FALSE)
  }))
}

# Métricas de la serie sin factores contra la titular en un conjunto de trimestres (pp): correlación de las
# tasas redondeadas a dos decimales (como e08k), RMSE, diferencia media (sin − con), media absoluta y máxima
e13h_metricas_serie <- function(s, muestra) {
  dif <- s$sin - s$con; k <- which.max(abs(dif))
  data.frame(muestra = muestra, n_trim = nrow(s),
             cor = stats::cor(round(s$con, 2), round(s$sin, 2)),
             rmse_pp = sqrt(mean(dif^2)), dif_media_pp = mean(dif), dif_media_abs_pp = mean(abs(dif)),
             dif_max_abs_pp = abs(dif[k]), dif_en_max_pp = dif[k], dif_max_trimestre = s$periodo_id[k],
             stringsAsFactors = FALSE)
}

# Lee un panel 08 consolidado (SLS: trae las columnas de las tres familias) y deja solo lo que hace falta,
# con nombres genéricos (hib_, org_, back_, p_ por familia)
e13h_leer_panel <- function(ruta, sufijos) {
  cols_f <- unlist(lapply(E13H_FAMILIAS, function(f)
    c(paste0("formalidad_hibrida_", sufijos[[f]], "_pea"), paste0("origen_hibrida_", sufijos[[f]], "_pea"),
      paste0("formalidad_clase_cal_ocup_", sufijos[[f]], "_pea"), paste0("prob_formal_", sufijos[[f]], "_pea"))))
  cols <- c(E13H_ID, "periodo_id", "pondera", "tipo_estimacion_pea", cols_f)
  pn <- readRDS(ruta)
  hard_stop(all(cols %in% names(pn)),
            paste0("e13h: a ", basename(ruta), " le faltan ", paste(setdiff(cols, names(pn)), collapse = ", ")))
  pn <- as.data.frame(pn)[, cols]
  invisible(gc(verbose = FALSE))
  names(pn) <- c(E13H_ID, "periodo_id", "pondera", "tipo_estimacion_pea",
                 unlist(lapply(E13H_FAMILIAS, function(f) paste0(c("hib_", "org_", "back_", "p_"), f))))
  for (cc in setdiff(names(pn), c("pondera", paste0("p_", E13H_FAMILIAS)))) pn[[cc]] <- as.character(pn[[cc]])
  pn
}

# 🚦 0. Entrada: proceso principal canónico ---------------------------------------------------------------
for (e13h_k in c("TOL_13D_SERIE", "TOL_13D_INTERNA", "TOL_PARTICION_AUC", "N_BOOT_THETA", "ECE_BINS", "VARS_THETA_LASSO",
                 "SUFIJOS_MODELO_N", "CONTRATOS_SIN_FACTORES", "PATH_07_PARTICION_GLM_N", "PATH_08_PANEL_SLS_N",
                 "PATH_13H_CONTRATO", "TRIMESTRES_SERIE_MODELO", "TRIMESTRES_PANDEMIA", "E13C_MEDIDA_PRINCIPAL"))
  hard_stop(exists(e13h_k, inherits = TRUE), paste0("e13h: falta ", e13h_k, " en config/parametros.R (D-094)"))
rm(e13h_k)
E13H_SUF_CON <- c(LPM = SUFIJO_MODELO_LPM, GLM = SUFIJO_MODELO_GLM, SLS = SUFIJO_MODELO_SLS)
E13H_SUF_SIN <- SUFIJOS_MODELO_N
e13h_cfg_ok <- !SIN_FACTORES && isTRUE(THETA_EN_MODELO) && identical(unname(E13H_SUF_CON), c("LPM4T", "GLM4T", "SLS4T")) &&
  identical(REGLA_NIVEL, "A") && identical(TAU_UNIVERSO, "ventana") && all(VARS_THETA_LASSO %in% VARS_MODELO_LASSO)
hard_stop(e13h_cfg_ok,
          "e13h: corre en el proceso principal canónico (sin REPRO_SIN_FACTORES, sufijos *4T, regla A, τ en la ventana, θ entre las candidatas)",
          id = "F-13H-CONFIG", valor = as.numeric(e13h_cfg_ok), umbral = 1,
          metrica = "proceso principal canónico (1 = sí)", universo = "configuración de la corrida")
rm(e13h_cfg_ok)
E13H_HIST  <- TRIMESTRES_SERIE_MODELO   # con la regla A, los 28 anteriores al rediseño (DD-8)
E13H_REDIS <- TRIMESTRES_OBSERVADOS
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")   # TARGETS_PLACEBO (referencia cruzada del placebo)
E13H_TARGET <- names(Filter(function(s) s$rol == "principal", TARGETS_PLACEBO))
hard_stop(length(E13H_TARGET) == 1L, "e13h: TARGETS_PLACEBO no tiene un solo target principal")

e13h_rutas <- list()
for (e13h_t in names(E13H_PREF)) for (e13h_f in E13H_FAMILIAS) {
  e13h_rutas[[paste(e13h_t, e13h_f, "con")]] <- e13h_ruta(e13h_t, e13h_f, E13H_SUF_CON)
  e13h_rutas[[paste(e13h_t, e13h_f, "sin")]] <- e13h_ruta(e13h_t, e13h_f, E13H_SUF_SIN)
}
rm(e13h_t, e13h_f)
hard_stop(identical(sort(basename(unlist(e13h_rutas[grepl(" sin$", names(e13h_rutas))])), method = "radix"),
                    sort(unname(CONTRATOS_SIN_FACTORES), method = "radix")),
          "e13h: los contratos *4TN que arma el script no son CONTRATOS_SIN_FACTORES (§5)")
hard_stop(identical(e13h_rutas[["lasso GLM con"]], PATH_07_CONTRATO_GLM) && identical(e13h_rutas[["post GLM con"]], PATH_07B_CONTRATO_GLM) &&
            identical(e13h_rutas[["back GLM con"]], PATH_08_CONTRATO_GLM) && identical(e13h_rutas[["lasso LPM con"]], PATH_07_CONTRATO) &&
            identical(e13h_rutas[["back SLS con"]], PATH_08_CONTRATO_SLS),
          "e13h: las rutas *4T que arma el script no son las de config")
e13h_insumos <- c(unlist(e13h_rutas), part_con = PATH_07_PARTICION_GLM, part_sin = PATH_07_PARTICION_GLM_N,
                  panel_con = PATH_08_PANEL_SLS, panel_sin = PATH_08_PANEL_SLS_N, e11a = PATH_SERIE_ESTIMADA,
                  e11i = PATH_CONTRATO_E11, e09c = file.path(DIR_CONTRATOS, "e09c_contrato_backcast_restr.rds"),
                  e12b = PATH_E12B_CONTRATO(E13H_TARGET), e12c = PATH_E12C_CONTRATO(E13H_TARGET))
e13h_faltan <- e13h_insumos[!file.exists(e13h_insumos)]
hard_stop(length(e13h_faltan) == 0L, paste("e13h: faltan insumos:", paste(basename(e13h_faltan), collapse = ", ")),
          id = "F-13H-CONTRATOS", valor = length(e13h_faltan), umbral = 0L,
          metrica = "insumos de e13h que no existen (los *4TN los escribe la subcorrida N)", universo = "insumos",
          n = length(e13h_insumos))
rm(e13h_faltan)

E13H_DIR_FIG <- file.path(DIR_FIGURAS, "e13h_sin_factores")
dir.create(E13H_DIR_FIG, showWarnings = FALSE, recursive = TRUE)
E13H_OUT_TXT <- file.path(DIR_REPORTES, "e13h_sin_factores.txt")

# 📑 1. Contratos de e07 y e08 (salvo e07g, que se lee en la sección 3) ------------------------------------
cat("\n── 1. Contratos con y sin factores ──\n")
e13h_c <- list()
for (e13h_n in names(e13h_rutas)) if (!grepl("^post GLM", e13h_n)) e13h_c[[e13h_n]] <- readRDS(e13h_rutas[[e13h_n]])
rm(e13h_n)
# e07g pesa ~0,7 GB (guarda la muestra de prueba y el modelo): de él, por ahora, solo los campos chicos
e13h_campos_post_glm <- c("sufijo_modelo", "n_train", "n_test", "ajuste_proyeccion", "coef_post", "claves_test",
                          "pred_test", "auc_roc", "auc_roc_ci")
for (e13h_v in c("con", "sin")) {
  e13h_x <- readRDS(e13h_rutas[[paste("post GLM", e13h_v)]])
  hard_stop(all(e13h_campos_post_glm %in% names(e13h_x)),
            paste("e13h: al contrato de e07g", e13h_v, "le faltan", paste(setdiff(e13h_campos_post_glm, names(e13h_x)), collapse = ", ")))
  e13h_c[[paste("post GLM", e13h_v)]] <- e13h_x[e13h_campos_post_glm]
  rm(e13h_x); invisible(gc(verbose = FALSE))
}
rm(e13h_v)
e13h_chk <- lapply(E13H_FAMILIAS, function(f) e13h_chequeos_contratos(
  f, e13h_c[[paste("lasso", f, "con")]], e13h_c[[paste("lasso", f, "sin")]],
  e13h_c[[paste("post", f, "con")]], e13h_c[[paste("post", f, "sin")]],
  e13h_c[[paste("back", f, "con")]], e13h_c[[paste("back", f, "sin")]], E13H_SUF_CON, E13H_SUF_SIN))
names(e13h_chk) <- E13H_FAMILIAS
# recycle0: sin fallas, paste(f, character(0)) da "f " y no vacío; así frenaba siempre (corrida del 3/12, 11:48)
e13h_chk_mal <- unlist(lapply(E13H_FAMILIAS, function(f) paste(f, names(e13h_chk[[f]])[!e13h_chk[[f]]], recycle0 = TRUE)))
hard_stop(length(e13h_chk_mal) == 0L,
          paste("e13h: los contratos *4TN no son del modelo sin factores o no son comparables con los *4T:",
                paste(e13h_chk_mal, collapse = ", ")),
          id = "F-13H-CONTRATOS", valor = length(e13h_chk_mal), umbral = 0L,
          metrica = "chequeos de comparabilidad fallidos (sufijos, θ, tamaños, ajuste, regla, ventana, trimestres de τ)",
          universo = "contratos de e07a/f/k, e07b/g/l y e08a/b/c, *4T y *4TN", n = sum(lengths(e13h_chk)))
rm(e13h_chk, e13h_chk_mal)

e13h_sel <- lapply(E13H_FAMILIAS, function(f) e13h_seleccion(
  f, e13h_c[[paste("lasso", f, "con")]], e13h_c[[paste("lasso", f, "sin")]],
  e13h_c[[paste("back", f, "con")]], e13h_c[[paste("back", f, "sin")]]))
names(e13h_sel) <- E13H_FAMILIAS
e13h_tab_sel <- do.call(rbind, lapply(e13h_sel, `[[`, "fila")); rownames(e13h_tab_sel) <- NULL
e13h_entran <- lapply(e13h_sel, `[[`, "entran")
e13h_salen  <- lapply(e13h_sel, `[[`, "salen")
rm(e13h_sel)
print(e13h_tab_sel[, c("familia", "n_vars_candidatas_con", "n_vars_candidatas_sin", "n_vars_sel_1se_con", "n_vars_sel_1se_sin",
                       "jaccard_sin_theta", "tau_bloque_con", "tau_bloque_sin", "auc_lasso_con", "auc_lasso_sin")], row.names = FALSE)

# 🌐 2. fuera_muestra de e08a/b/c (previos y 4T2025) ------------------------------------------------------
cat("\n── 2. Fuera de muestra (e08a/b/c) ──\n")
e13h_fm <- lapply(E13H_FAMILIAS, function(f) e13h_fuera_muestra(f, e13h_c[[paste("back", f, "con")]], e13h_c[[paste("back", f, "sin")]]))
e13h_fm_mal <- sum(vapply(e13h_fm, `[[`, numeric(1), "n_mal"))
hard_stop(e13h_fm_mal == 0,
          "e13h: fuera_muestra de e08a/b/c con y sin factores no tiene las mismas filas, hogares y tasa observada",
          id = "F-13H-FUERA", valor = e13h_fm_mal, umbral = 0,
          metrica = "filas de fuera_muestra (y tramos del resumen) que no coinciden en n, hogares, tasa observada o trimestres",
          universo = "fuera_muestra de e08a/b/c, *4T y *4TN", n = sum(vapply(e13h_fm, function(x) nrow(x$trimestres), integer(1))))
e13h_fm_trim <- do.call(rbind, lapply(e13h_fm, `[[`, "trimestres")); rownames(e13h_fm_trim) <- NULL
e13h_fm_res  <- do.call(rbind, lapply(e13h_fm, `[[`, "resumen"));    rownames(e13h_fm_res) <- NULL
hard_stop(sum(e13h_fm_res$medida_principal) == 1L,
          "e13h: el resumen de fuera_muestra no trae una sola fila de la medida principal (E13C_MEDIDA_PRINCIPAL)")
rm(e13h_fm, e13h_fm_mal)
E13H_COLS_FM <- c("familia", "tramo", "muestra", "universo", "media_abs_delta_cal_pp_con", "media_abs_delta_cal_pp_sin",
                  "media_abs_delta_cal_alt_pp_con", "media_abs_delta_cal_alt_pp_sin",
                  "media_abs_delta_pr_pp_con", "media_abs_delta_pr_pp_sin")
print(e13h_fm_res[, E13H_COLS_FM], row.names = FALSE, digits = 3)

# 🧪 3. Muestra de prueba: AUC, Brier, ECE, DeLong pareado y criterio de D-052 ---------------------------
cat("\n── 3. Muestra de prueba ──\n")
e13h_part <- lapply(c(con = PATH_07_PARTICION_GLM, sin = PATH_07_PARTICION_GLM_N), function(r) {
  p <- readRDS(r)
  p[c("sufijo_modelo", "modelo_theta", "semilla", "claves_test", "y_test", "pondera_test", "pred_test", "auc_test")]
})
invisible(gc(verbose = FALSE))
e13h_cl <- as.data.frame(e13h_part$con$claves_test)
e13h_y  <- as.numeric(e13h_part$con$y_test)
e13h_w  <- as.numeric(e13h_part$con$pondera_test)
e13h_mismas_claves <- function(a) {
  a <- as.data.frame(a)
  nrow(a) == nrow(e13h_cl) && all(vapply(c("id_individuo_hist", "periodo_id", "codusu"), function(k)
    identical(as.character(a[[k]]), as.character(e13h_cl[[k]])), logical(1)))
}
# Contratos del posterior por familia y versión, y su predicción de prueba recortada a [0, 1]
e13h_pc <- lapply(stats::setNames(E13H_FAMILIAS, E13H_FAMILIAS), function(f)
  list(con = e13h_c[[paste("post", f, "con")]], sin = e13h_c[[paste("post", f, "sin")]]))
e13h_post <- lapply(e13h_pc, function(x) list(con = x$con$pred_test$clip, sin = x$sin$pred_test$clip))
# AUC de una predicción sobre la y de la partición (NA si la predicción no tiene el largo de la muestra o trae NA)
e13h_auc_de <- function(p) if (is.numeric(p) && length(p) == length(e13h_y) && !anyNA(p))
  as.numeric(pROC::auc(e13h_roc(e13h_y, p))) else NA_real_
e13h_auc_rep <- c(
  lasso_con = abs(e13h_auc_de(e13h_part$con$pred_test) - e13h_part$con$auc_test),
  lasso_sin = abs(e13h_auc_de(e13h_part$sin$pred_test) - e13h_part$sin$auc_test),
  unlist(lapply(E13H_FAMILIAS, function(f) stats::setNames(vapply(c("con", "sin"), function(v)
    abs(e13h_auc_de(e13h_post[[f]][[v]]) - e13h_pc[[f]][[v]]$auc_roc), numeric(1)), paste0("post_", f, "_", c("con", "sin"))))))
e13h_prueba_chk <- c(
  sufijos   = identical(e13h_part$con$sufijo_modelo, E13H_SUF_CON[["GLM"]]) && identical(e13h_part$sin$sufijo_modelo, E13H_SUF_SIN[["GLM"]]),
  modelo_A  = identical(e13h_part$con$modelo_theta, "A") && identical(e13h_part$sin$modelo_theta, "A"),
  semilla   = identical(e13h_part$con$semilla, SEED_GLOBAL) && identical(e13h_part$sin$semilla, SEED_GLOBAL),
  claves    = e13h_mismas_claves(e13h_part$sin$claves_test),
  y         = identical(as.numeric(e13h_part$sin$y_test), e13h_y),
  pondera   = identical(as.numeric(e13h_part$sin$pondera_test), e13h_w),
  claves_07g = e13h_mismas_claves(e13h_pc$GLM$con$claves_test) && e13h_mismas_claves(e13h_pc$GLM$sin$claves_test),
  claves_07b = e13h_mismas_claves(e13h_pc$LPM$con$claves_test) && e13h_mismas_claves(e13h_pc$LPM$sin$claves_test),
  # e07l no guarda claves_test: su predicción tiene el largo de la muestra y su AUC se reproduce sobre la y de la
  # partición (auc_reproduce), cosa que una predicción en otro orden no haría
  largos    = all(vapply(E13H_FAMILIAS, function(f) all(vapply(c("con", "sin"), function(v)
                is.numeric(e13h_post[[f]][[v]]) && length(e13h_post[[f]][[v]]) == length(e13h_y), logical(1))), logical(1))),
  auc_lasso_contrato = identical(e13h_part$con$auc_test, e13h_c[["lasso GLM con"]]$auc_test) &&
                       identical(e13h_part$sin$auc_test, e13h_c[["lasso GLM sin"]]$auc_test),
  auc_reproduce = all(is.finite(e13h_auc_rep)) && all(e13h_auc_rep <= TOL_PARTICION_AUC))
hard_stop(all(e13h_prueba_chk),
          paste("e13h: la muestra de prueba con y sin factores no es la misma o no reproduce el AUC:",
                paste(names(e13h_prueba_chk)[!e13h_prueba_chk], collapse = ", ")),
          id = "F-13H-PRUEBA", valor = sum(!e13h_prueba_chk), umbral = 0L,
          metrica = "chequeos fallidos de la muestra de prueba (claves, y, pondera, largo y AUC del artefacto y del posterior de las tres familias)",
          universo = "muestra de prueba del GLM (e07f) y del posterior de las tres familias (e07b, e07g, e07l)", n = length(e13h_y))

# IC DeLong del AUC del LASSO GLM sobre la predicción de prueba de la partición de e07f (c(bajo, AUC, alto))
e13h_ci_lasso_glm <- lapply(c(con = "con", sin = "sin"), function(v)
  as.numeric(pROC::ci.auc(e13h_roc(e13h_y, e13h_part[[v]]$pred_test), method = "delong")))
E13H_IC_LASSO_METODO <- c(
  LPM = "bootstrap de reajuste de e07a (percentil; e07a no guarda la predicción de prueba del LASSO)",
  GLM = "DeLong sobre la predicción de prueba de la partición de e07f",
  SLS = "bootstrap de reajuste de e07k (percentil; e07k no guarda la predicción de prueba del LASSO)")
e13h_tab_prueba <- do.call(rbind, lapply(E13H_FAMILIAS, function(f) do.call(rbind, lapply(c("con", "sin"), function(v) {
  al <- e13h_auc_lasso(e13h_c[[paste("lasso", f, v)]], f)
  ic <- if (f == "GLM") e13h_ci_lasso_glm[[v]][c(1, 3)] else unname(al[c("ic_low", "ic_high")])
  cp <- e13h_pc[[f]][[v]]; pr <- e13h_post[[f]][[v]]
  data.frame(familia = f, version = v,
             auc_lasso = al[["auc"]], auc_lasso_ic_low = ic[1], auc_lasso_ic_high = ic[2], ic_lasso_metodo = E13H_IC_LASSO_METODO[[f]],
             auc_post = cp$auc_roc, auc_post_ic_low = cp$auc_roc_ci[1], auc_post_ic_high = cp$auc_roc_ci[3],
             brier_post = mean((pr - e13h_y)^2), ece_post = e13h_ece(pr, e13h_y),
             stringsAsFactors = FALSE)
}))))
rownames(e13h_tab_prueba) <- NULL
e13h_delong_post <- do.call(rbind, lapply(E13H_FAMILIAS, function(f)
  cbind(familia = f, e13h_delong_pareado(e13h_y, e13h_post[[f]]$con, e13h_post[[f]]$sin), stringsAsFactors = FALSE)))
e13h_delong_lasso <- cbind(familia = "GLM", e13h_delong_pareado(e13h_y, e13h_part$con$pred_test, e13h_part$sin$pred_test),
                           stringsAsFactors = FALSE)
e13h_d052_lasso <- e13h_criterio(criterio_theta(
  e13h_prueba_df(e13h_cl, e13h_y, e13h_w, e13h_part$con$pred_test),
  e13h_prueba_df(e13h_cl, e13h_y, e13h_w, e13h_part$sin$pred_test), n_boot = N_BOOT_THETA, semilla = SEED_GLOBAL))
e13h_d052_post <- e13h_criterio(criterio_theta(
  e13h_prueba_df(e13h_cl, e13h_y, e13h_w, e13h_post$GLM$con),
  e13h_prueba_df(e13h_cl, e13h_y, e13h_w, e13h_post$GLM$sin), n_boot = N_BOOT_THETA, semilla = SEED_GLOBAL))
print(e13h_tab_prueba, row.names = FALSE, digits = 4)
print(e13h_delong_post, row.names = FALSE, digits = 4)
print(e13h_delong_lasso, row.names = FALSE, digits = 4)
cat(sprintf("  D-052 (LASSO): MAE con %.3f | sin %.3f | sin − con %.3f [%.3f, %.3f]\n", e13h_d052_lasso$mae_con_pp,
            e13h_d052_lasso$mae_sin_pp, e13h_d052_lasso$dif_sin_menos_con_pp,
            e13h_d052_lasso$ic95_dif[1], e13h_d052_lasso$ic95_dif[2]))
cat(sprintf("  D-052 (posterior): MAE con %.3f | sin %.3f | sin − con %.3f [%.3f, %.3f]\n", e13h_d052_post$mae_con_pp,
            e13h_d052_post$mae_sin_pp, e13h_d052_post$dif_sin_menos_con_pp,
            e13h_d052_post$ic95_dif[1], e13h_d052_post$ic95_dif[2]))
informe("I-13H-AUC-POST", e13h_delong_post$dif_sin_menos_con[e13h_delong_post$familia == "GLM"],
        "AUC de prueba del posterior GLM sin factores − con factores (DeLong pareado)", "muestra de prueba del GLM",
        n = length(e13h_y))
informe("I-13H-D052", e13h_d052_lasso$dif_sin_menos_con_pp,
        "criterio de D-052 con el LASSO GLM: MAE sin factores − con factores (pp; el de e07r)", "muestra de prueba del GLM",
        n = length(e13h_y))
informe("I-13H-D052-POST", e13h_d052_post$dif_sin_menos_con_pp,
        "criterio de D-052 con el posterior GLM (el ajuste que proyecta la serie, D-105): MAE sin factores − con factores (pp)",
        "muestra de prueba del GLM", n = length(e13h_y))
rm(e13h_part, e13h_post, e13h_pc, e13h_cl, e13h_y, e13h_w, e13h_auc_rep, e13h_prueba_chk, e13h_ci_lasso_glm)
invisible(gc(verbose = FALSE))

# 📥 4. Universo de la serie publicada (e11a) y paneles 08 con y sin factores, uno por vez ------------------
cat("\n── 4. Universo y paneles ──\n")
e13h_s11 <- readRDS(PATH_SERIE_ESTIMADA)
e13h_cols_s11 <- c(E13H_ID, "periodo_id", "condicion_actividad", "pondera", "formalidad_hibrida")
hard_stop(all(e13h_cols_s11 %in% names(e13h_s11)),
          paste("e13h: a la serie de e11a le faltan", paste(setdiff(e13h_cols_s11, names(e13h_s11)), collapse = ", ")))
# Como e13d: los ocupados de e11a en el panel (la extensión con dato oficial posterior al panel no tiene modelo)
e13h_s11 <- as.data.frame(e13h_s11)[e13h_s11$condicion_actividad %in% "Ocupado" & e13h_s11$periodo_id %in% TRIMESTRES_PANEL,
                                    e13h_cols_s11]
invisible(gc(verbose = FALSE))
e13h_k11 <- paste(e13h_s11[[E13H_ID]], e13h_s11$periodo_id)
cat("  Ocupados de e11a en el panel:", format(nrow(e13h_s11), big.mark = "."), "\n")

e13h_universo <- function(ruta, sufijos) {
  pn <- e13h_leer_panel(ruta, sufijos)
  k  <- paste(pn[[E13H_ID]], pn$periodo_id)
  hard_stop(anyDuplicated(k) == 0, paste("e13h:", basename(ruta), "con claves duplicadas"))
  j  <- match(e13h_k11, k)
  n_sin <- sum(is.na(j)) + sum(duplicated(j[!is.na(j)]))
  hard_stop(n_sin == 0L, sprintf("e13h: %d ocupados de e11a sin fila (o con fila repetida) en %s", n_sin, basename(ruta)),
            id = "F-13H-UNIVERSO", valor = n_sin, umbral = 0L,
            metrica = paste("ocupados de e11a sin fila propia en", basename(ruta), "(faltantes + repetidas)"),
            universo = "ocupados de e11a en TRIMESTRES_PANEL", n = length(j))
  u <- pn[j, , drop = FALSE]
  rownames(u) <- NULL
  u
}
e13h_u_con <- e13h_universo(PATH_08_PANEL_SLS, E13H_SUF_CON)
invisible(gc(verbose = FALSE))
# La híbrida publicada y el ponderador de e11a son los del panel titular, fila por fila (como F-13D-SERIE)
e13h_n_dif_s11 <- sum(e13h_distinto(as.character(e13h_s11$formalidad_hibrida), e13h_u_con$hib_GLM) |
                        e13h_distinto(e13h_s11$pondera, e13h_u_con$pondera))
hard_stop(e13h_n_dif_s11 == 0L,
          sprintf("e13h: %d ocupados de e11a con híbrida o ponderador distintos de los del panel titular", e13h_n_dif_s11),
          id = "F-13H-UNIVERSO", valor = e13h_n_dif_s11, umbral = 0L,
          metrica = "ocupados de e11a con híbrida GLM o ponderador distintos del panel 08 titular",
          universo = "ocupados de e11a en TRIMESTRES_PANEL", n = nrow(e13h_s11))
rm(e13h_s11, e13h_n_dif_s11)
e13h_u_sin <- e13h_universo(PATH_08_PANEL_SLS_N, E13H_SUF_SIN)
invisible(gc(verbose = FALSE))

# Con y sin factores: mismas filas, mismo ponderador y tipo de estimación; por familia, mismo origen de la
# híbrida y misma clase en toda fila que no es «modelo» (lo observado y la medida vieja no dependen de θ)
e13h_dif_u <- c(
  pondera = sum(e13h_distinto(e13h_u_con$pondera, e13h_u_sin$pondera)),
  tipo    = sum(e13h_distinto(e13h_u_con$tipo_estimacion_pea, e13h_u_sin$tipo_estimacion_pea)),
  unlist(lapply(E13H_FAMILIAS, function(f) {
    oc <- e13h_u_con[[paste0("org_", f)]]; os <- e13h_u_sin[[paste0("org_", f)]]
    hc <- e13h_u_con[[paste0("hib_", f)]]; hs <- e13h_u_sin[[paste0("hib_", f)]]
    no_mod <- !(oc %in% "modelo")
    stats::setNames(c(sum(e13h_distinto(oc, os)), sum(is.na(hc) != is.na(hs)), sum(e13h_distinto(hc[no_mod], hs[no_mod])),
                      sum(!(oc %in% c(HIBRIDA_ORIGENES, NA_character_)))),
                    paste0(f, c("_origen", "_na_hibrida", "_clase_no_modelo", "_origen_desconocido")))
  })))
hard_stop(sum(e13h_dif_u) == 0,
          paste("e13h: con y sin factores difieren fuera de lo que predice el modelo:",
                paste(names(e13h_dif_u)[e13h_dif_u > 0], e13h_dif_u[e13h_dif_u > 0], sep = " = ", collapse = " | ")),
          id = "F-13H-UNIVERSO", valor = sum(e13h_dif_u), umbral = 0,
          metrica = "filas con ponderador, tipo de estimación, origen, NA de la híbrida o clase fuera del bloque del modelo distintos (con − sin)",
          universo = "ocupados de e11a en TRIMESTRES_PANEL, tres familias", n = nrow(e13h_u_con))
e13h_n_universo  <- nrow(e13h_u_con)
e13h_n_sin_theta <- sum(e13h_u_con$tipo_estimacion_pea %in% "Sin_theta")
# % del ponderador con origen «modelo» (GLM) sobre las filas con clase de la híbrida GLM (las de la tasa)
e13h_pct_modelo <- vapply(c(hist = "hist", redis = "redis"), function(tr) {
  m <- e13h_u_con$periodo_id %in% (if (tr == "hist") E13H_HIST else E13H_REDIS) & !is.na(e13h_u_con$hib_GLM)
  100 * sum(e13h_u_con$pondera[m & e13h_u_con$org_GLM %in% "modelo"]) / sum(e13h_u_con$pondera[m])
}, numeric(1))
rm(e13h_dif_u)

# 📈 5. Series con y sin factores ---------------------------------------------------------------------------
cat("\n── 5. Series de ocupados ──\n")
e13h_sc <- e13h_series(e13h_u_con, TRIMESTRES_PANEL)
e13h_ss <- e13h_series(e13h_u_sin, TRIMESTRES_PANEL)
# Peso y aporte del bloque del modelo por familia y trimestre (lo único que puede diferir en la híbrida)
e13h_aporte <- e13h_aporte_modelo(e13h_u_con, e13h_u_sin, TRIMESTRES_PANEL)
rm(e13h_u_con, e13h_u_sin); invisible(gc(verbose = FALSE))
hard_stop(identical(e13h_sc[, c("periodo_id", "familia", "medida")], e13h_ss[, c("periodo_id", "familia", "medida")]),
          "e13h: las series con y sin factores no tienen las mismas filas")
e13h_serie <- data.frame(e13h_sc[, c("periodo_id", "familia", "medida")], con = e13h_sc$tasa, sin = e13h_ss$tasa,
                         stringsAsFactors = FALSE)
e13h_serie$dif_pp       <- e13h_serie$sin - e13h_serie$con
e13h_serie$serie_modelo <- e13h_serie$periodo_id %in% E13H_HIST
e13h_serie$pandemia     <- e13h_serie$periodo_id %in% TRIMESTRES_PANDEMIA
e13h_j_ap  <- match(paste(e13h_serie$periodo_id, e13h_serie$familia), paste(e13h_aporte$periodo_id, e13h_aporte$familia))
e13h_es_hib <- e13h_serie$medida == "hibrida"
e13h_serie$pct_peso_modelo  <- ifelse(e13h_es_hib, e13h_aporte$pct_peso_modelo[e13h_j_ap], NA_real_)    # solo la híbrida
e13h_serie$aporte_modelo_pp <- ifelse(e13h_es_hib, e13h_aporte$aporte_modelo_pp[e13h_j_ap], NA_real_)   # ídem
rm(e13h_sc, e13h_ss, e13h_aporte, e13h_j_ap, e13h_es_hib)

# Fidelidad con la serie publicada (e11i, redondeada por e11d): la híbrida titular del GLM
e13h_sn <- as.data.frame(campo_contrato(readRDS(PATH_CONTRATO_E11), "serie_nacional", "e11i"))
hard_stop(all(c("periodo_id", "estimada_hibrida") %in% names(e13h_sn)) && anyDuplicated(e13h_sn$periodo_id) == 0 &&
            all(TRIMESTRES_PANEL %in% e13h_sn$periodo_id),
          "e13h: serie_nacional de e11i no trae todos los trimestres del panel (o los repite)")
e13h_tit <- e13h_serie[e13h_serie$familia == "GLM" & e13h_serie$medida == "hibrida", ]
e13h_dif_e11i <- max(abs(e13h_tit$con - 100 * e13h_sn$estimada_hibrida[match(e13h_tit$periodo_id, e13h_sn$periodo_id)]))
hard_stop(is.finite(e13h_dif_e11i) && e13h_dif_e11i <= TOL_13D_SERIE,
          sprintf("e13h: la serie titular difiere de 100 · estimada_hibrida de e11i en %.4f pp (tolerancia de redondeo %.4f): diferencia de universo, se corrige (D-068)",
                  e13h_dif_e11i, TOL_13D_SERIE),
          id = "F-13H-SERIE", valor = e13h_dif_e11i, umbral = TOL_13D_SERIE,
          metrica = "max |serie titular GLM sin redondear − 100 · estimada_hibrida de serie_nacional de e11i| (pp)",
          universo = "ocupados de e11a, TRIMESTRES_PANEL", n = length(TRIMESTRES_PANEL))
rm(e13h_sn, e13h_tit)

# Métricas en los trimestres del modelo (con y sin pandemia) por familia y medida; el rediseño aparte
e13h_tab_metricas <- do.call(rbind, lapply(E13H_FAMILIAS, function(f) do.call(rbind, lapply(c("hibrida", "retroprediccion", "probabilidad"), function(md) {
  s <- e13h_serie[e13h_serie$familia == f & e13h_serie$medida == md & e13h_serie$serie_modelo, ]
  cbind(familia = f, medida = md,
        rbind(e13h_metricas_serie(s, "con_pandemia"), e13h_metricas_serie(s[!s$pandemia, ], "sin_pandemia")),
        stringsAsFactors = FALSE)
}))))
rownames(e13h_tab_metricas) <- NULL
e13h_tab_redis <- do.call(rbind, lapply(E13H_FAMILIAS, function(f) {
  s <- e13h_serie[e13h_serie$familia == f & e13h_serie$medida == "hibrida" & e13h_serie$periodo_id %in% E13H_REDIS, ]
  data.frame(familia = f, n_trim = nrow(s), max_abs_dif_pp = max(abs(s$dif_pp)),
             max_abs_dif_trimestre = s$periodo_id[which.max(abs(s$dif_pp))],
             max_pct_peso_modelo = max(s$pct_peso_modelo), max_abs_aporte_modelo_pp = max(abs(s$aporte_modelo_pp)),
             stringsAsFactors = FALSE)
}))
print(e13h_tab_metricas[e13h_tab_metricas$muestra == "con_pandemia", ], row.names = FALSE, digits = 3)
print(e13h_tab_redis, row.names = FALSE, digits = 3)
e13h_glm_h <- e13h_tab_metricas[e13h_tab_metricas$familia == "GLM" & e13h_tab_metricas$medida == "hibrida" &
                                  e13h_tab_metricas$muestra == "con_pandemia", ]
informe("I-13H-SERIE-DIF", e13h_glm_h$dif_max_abs_pp,
        "max |serie sin factores − titular| en los trimestres del modelo (GLM, híbrida, pp)",
        "ocupados de e11a, TRIMESTRES_SERIE_MODELO", n = length(E13H_HIST))
informe("I-13H-SERIE-RMSE", e13h_glm_h$rmse_pp,
        "RMSE de la serie sin factores contra la titular en los trimestres del modelo (GLM, híbrida, pp)",
        "ocupados de e11a, TRIMESTRES_SERIE_MODELO", n = length(E13H_HIST))
informe("I-13H-REDISENO", e13h_tab_redis$max_abs_dif_pp[e13h_tab_redis$familia == "GLM"],
        "max |serie sin factores − titular| desde el rediseño (GLM, híbrida, pp; solo las filas de origen modelo pueden diferir)",
        "ocupados de e11a, TRIMESTRES_OBSERVADOS", n = length(E13H_REDIS))
rm(e13h_glm_h)

# 🔗 6. Referencia cruzada, sin recalcular: e09c y el placebo -------------------------------------------
cat("\n── 6. Referencia cruzada ──\n")
e13h_c9 <- readRDS(e13h_insumos[["e09c"]])
e13h_ref_e09c <- list(
  cor_no_tA = campo_contrato(e13h_c9, "cor_no_tA", "e09c"), rmse_no_tA = campo_contrato(e13h_c9, "rmse_no_tA", "e09c"),
  max_delta_no_tA = campo_contrato(e13h_c9, "max_delta_no_tA", "e09c"), n_trimestres = e13h_c9$n_trimestres,
  nota = paste("e09c no reestima: lleva θ_A a la media del entrenamiento en el LASSO penalizado, clasifica a todos los",
               "ocupados con el τ de todos los ocupados y compara contra su propia serie base. Es otro objeto: no se promedia",
               "con D-094 y la cita del paper que viene de e09c se reemplaza por esta etapa"))
e13h_c12b <- readRDS(e13h_insumos[["e12b"]])
e13h_c12c <- readRDS(e13h_insumos[["e12c"]])
e13h_met12 <- as.data.frame(campo_contrato(e13h_c12c, "metricas", "e12c"))
e13h_ref_placebo <- list(
  target = E13H_TARGET,
  delta_auc_theta = e13h_c12b$delta_auc_theta,   # con θ − sin θ (AUC de prueba del placebo, e12b)
  metricas = e13h_met12[e13h_met12$lectura %in% E13C_LECTURAS_PLACEBO & e13h_met12$agregacion %in% E13C_AGREGACION_PLACEBO, ,
                        drop = FALSE],
  nota = "e12b/e12c reestiman sin θ para el target placebo (el modo fidelidad corre solo con θ): referencia, no se recalcula")
rownames(e13h_ref_placebo$metricas) <- NULL
rm(e13h_c9, e13h_c12b, e13h_c12c, e13h_met12)

# 📊 7. Figura: la serie publicada y la serie sin factores (canon D-019) ------------------------------------
e13h_fig_df <- e13h_serie[e13h_serie$familia == "GLM" & e13h_serie$medida == "hibrida", c("periodo_id", "con", "sin")]
e13h_fig_df <- rbind(data.frame(periodo_id = e13h_fig_df$periodo_id, serie = "con", valor = e13h_fig_df$con),
                     data.frame(periodo_id = e13h_fig_df$periodo_id, serie = "sin", valor = e13h_fig_df$sin))
e13h_fig_df$fecha <- periodo_a_fecha(e13h_fig_df$periodo_id)
# docs/PALETA_TESIS.md: serie titular azul oscuro; la variante de robustez gris azulado y discontinua (como e13d)
e13h_etq <- c(con = "Serie publicada (con factores latentes)", sin = "Sin factores latentes (reestimada)")
e13h_col <- c(con = COL_GLM, sin = PAL_DESCRIPTIVO[4])
e13h_lty <- c(con = "solid", sin = "dashed")
e13h_fig <- ggplot(e13h_fig_df, aes(x = fecha, y = valor, colour = serie, linetype = serie, group = serie)) +
  banda_pandemia() +
  banda_observada() +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = e13h_col, labels = e13h_etq, breaks = names(e13h_etq)) +
  scale_linetype_manual(values = e13h_lty, labels = e13h_etq, breaks = names(e13h_etq)) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  labs(x = NULL, y = "Tasa de formalidad de los ocupados", colour = NULL, linetype = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom")
e13h_ruta_fig <- guardar_figura(e13h_fig, E13H_DIR_FIG, "series", 1L, width = ANCHO_CANON, height = 4.4)
rm(e13h_fig, e13h_fig_df)

# 💾 8. Contrato y reporte -------------------------------------------------------------------------------
e13h_glm <- function(md, mu) e13h_tab_metricas[e13h_tab_metricas$familia == "GLM" & e13h_tab_metricas$medida == md &
                                                 e13h_tab_metricas$muestra == mu, ]
e13h_g_con <- e13h_glm("hibrida", "con_pandemia"); e13h_g_sin <- e13h_glm("hibrida", "sin_pandemia")
E13H_LECTURA_FM <- paste(
  "fuera_muestra: «cal» es el τ vigente, el del bloque (regla A, el de la serie); «cal_alt», el de todos los ocupados",
  "(regla B); «pr», la probabilidad. La medida principal es la de E13C_MEDIDA_PRINCIPAL (GLM, año opuesto, no vistos,",
  "bloque predicho, cal; columna medida_principal). En el universo «ocupados» la retropredicción pura es cal_alt: cal",
  "clasifica a todos los ocupados con un τ calibrado sobre el bloque y no se cita como retropredicción")
e13h_contrato <- list(
  script   = "e13h_sin_factores.R",
  decision = "D-094 (referí 3, c. 3): benchmark sin factores latentes, reestimado",
  insumos  = basename(unname(e13h_insumos)),
  sufijos_con = E13H_SUF_CON, sufijos_sin = E13H_SUF_SIN,
  ajuste_proyeccion = AJUSTE_PROYECCION, regla_nivel = REGLA_NIVEL, trimestres_tau = TRIMESTRES_TAU,
  trimestres_modelo = E13H_HIST, trimestres_rediseno = E13H_REDIS, trimestres_pandemia = TRIMESTRES_PANDEMIA,
  candidatas_quitadas = VARS_THETA_LASSO,
  universo = "ocupados de e11a en TRIMESTRES_PANEL (la serie publicada); mismas filas con y sin factores; tasas sobre las filas con clase",
  n_universo = e13h_n_universo, n_sin_theta_universo = e13h_n_sin_theta,
  pct_peso_modelo_glm = e13h_pct_modelo,   # % del ponderador con origen «modelo» (GLM, filas con clase): trimestres del modelo y rediseño
  # (a) selección y τ
  seleccion = e13h_tab_sel, vars_entran = e13h_entran, vars_salen = e13h_salen,
  # (b) series y sus métricas (la híbrida lleva el peso y el aporte de las filas de origen «modelo»)
  serie = e13h_serie, metricas_serie = e13h_tab_metricas, rediseno = e13h_tab_redis,
  # Escalares de la serie publicada (GLM, híbrida) para generar_variables.R
  glm_cor_hib = e13h_g_con$cor, glm_rmse_hib_pp = e13h_g_con$rmse_pp, glm_dif_media_hib_pp = e13h_g_con$dif_media_pp,
  glm_dif_max_hib_pp = e13h_g_con$dif_max_abs_pp, glm_dif_max_hib_trimestre = e13h_g_con$dif_max_trimestre,
  glm_cor_hib_sin_pand = e13h_g_sin$cor, glm_rmse_hib_sin_pand_pp = e13h_g_sin$rmse_pp,
  glm_dif_media_hib_sin_pand_pp = e13h_g_sin$dif_media_pp, glm_dif_max_hib_sin_pand_pp = e13h_g_sin$dif_max_abs_pp,
  # (c) fuera de muestra
  prueba = e13h_tab_prueba, delong_post = e13h_delong_post, delong_lasso = e13h_delong_lasso,
  criterio_d052_lasso = e13h_d052_lasso, criterio_d052_post = e13h_d052_post,
  fuera_muestra_resumen = e13h_fm_res, fuera_muestra_trimestres = e13h_fm_trim, fuera_muestra_lectura = E13H_LECTURA_FM,
  # (d) referencia cruzada
  referencia_e09c = e13h_ref_e09c, referencia_placebo = e13h_ref_placebo,
  # Controles
  controles = list(dif_e11i_max_pp = e13h_dif_e11i, tol_e11i = TOL_13D_SERIE,
                   frenos = c("F-13H-CONFIG", "F-13H-CONTRATOS", "F-13H-FUERA", "F-13H-PRUEBA", "F-13H-UNIVERSO", "F-13H-SERIE"),
                   informes = c("I-13H-SERIE-DIF", "I-13H-SERIE-RMSE", "I-13H-REDISENO", "I-13H-AUC-POST", "I-13H-D052", "I-13H-D052-POST")),
  figura = basename(e13h_ruta_fig),
  lectura = paste(
    "τ se recalibra con la regla del bloque en la ventana: ahí el nivel del bloque coincide por construcción y la",
    "diferencia de nivel vive en los 28 trimestres del modelo. La agregación por probabilidad (D-078) no depende de τ.",
    "El LASSO sin θ puede absorber su información con otras variables (educación, clima educativo, calificación):",
    "una serie casi igual no prueba que θ no importe. Desde el rediseño la serie es lo observado y solo difieren las",
    "filas de origen «modelo». El análisis informa; no hay umbral de aceptación (como D-093).")
)
saveRDS(e13h_contrato, PATH_13H_CONTRATO)
cat(sprintf("\n   [✅] %s\n", basename(PATH_13H_CONTRATO)))

e13h_f <- function(x, dig = 2) formatC(x, format = "f", digits = dig, decimal.mark = ",")
e13h_tabla <- function(df, dig = 3) {
  out <- df
  for (cc in names(out)) if (is.numeric(out[[cc]]) && !is.integer(out[[cc]]))
    out[[cc]] <- formatC(out[[cc]], format = "f", digits = dig, decimal.mark = ",")
  capture.output(print(out, row.names = FALSE, right = TRUE))
}
e13h_d052_txt <- function(x, quien) sprintf("   D-052 con el %s: MAE con %s, sin %s; sin − con %s [IC 95 %%: %s, %s]", quien,
                                            e13h_f(x$mae_con_pp, 3), e13h_f(x$mae_sin_pp, 3), e13h_f(x$dif_sin_menos_con_pp, 3),
                                            e13h_f(x$ic95_dif[1], 3), e13h_f(x$ic95_dif[2], 3))
e13h_fm_p <- e13h_fm_res[e13h_fm_res$medida_principal, ]
e13h_L <- c("e13h: benchmark sin factores latentes, reestimado (D-094; referí 3, c. 3)",
            paste("Salidas:", RUTA_OUTPUTS, "| con:", paste(E13H_SUF_CON, collapse = "/"), "| sin:", paste(E13H_SUF_SIN, collapse = "/"),
                  "| ajuste", AJUSTE_PROYECCION, "| regla", REGLA_NIVEL),
            sprintf("Universo: %s ocupados de e11a (%s sin θ); peso del bloque del modelo (GLM, filas con clase): %s %% en los trimestres del modelo, %s %% desde el rediseño.",
                    format(e13h_n_universo, big.mark = "."), format(e13h_n_sin_theta, big.mark = "."),
                    e13h_f(e13h_pct_modelo[["hist"]]), e13h_f(e13h_pct_modelo[["redis"]])),
            sprintf("Frenos en verde. Serie titular contra e11i: máx. %s pp (tolerancia %s).", format(e13h_dif_e11i, digits = 3), format(TOL_13D_SERIE)),
            "", "1. Selección y umbral por familia", e13h_tabla(e13h_tab_sel[, c("familia", "n_vars_candidatas_con", "n_vars_candidatas_sin",
                                                                                  "n_vars_sel_1se_con", "n_vars_sel_1se_sin", "jaccard_sin_theta",
                                                                                  "n_entran", "n_salen", "tau_bloque_con", "tau_bloque_sin")]),
            unlist(lapply(E13H_FAMILIAS, function(f) sprintf("   %s entran: %s | salen: %s", f,
                                                            if (length(e13h_entran[[f]])) paste(e13h_entran[[f]], collapse = ", ") else "—",
                                                            if (length(e13h_salen[[f]])) paste(e13h_salen[[f]], collapse = ", ") else "—"))),
            "", "2. Serie sin factores contra la titular en los trimestres del modelo (pp; cor sobre tasas redondeadas)",
            e13h_tabla(e13h_tab_metricas),
            "", "3. Desde el rediseño (solo difieren las filas de origen «modelo»; peso en % de las filas con clase, aporte en pp)",
            e13h_tabla(e13h_tab_redis),
            "", "4. Muestra de prueba: AUC del LASSO y del posterior con su IC, Brier y ECE del posterior",
            "   IC del LASSO: GLM, DeLong sobre la predicción de prueba de e07f; MPL y SLS, bootstrap de reajuste de e07a/e07k",
            "   (percentil de los AUC de los modelos reajustados en cada réplica: no es comparable con un IC DeLong). IC del posterior: DeLong.",
            e13h_tabla(e13h_tab_prueba[, setdiff(names(e13h_tab_prueba), "ic_lasso_metodo")], 4),
            "   Diferencia pareada de AUC del posterior (sin − con, DeLong)", e13h_tabla(e13h_delong_post, 4),
            "   Diferencia pareada de AUC del LASSO GLM (sin − con, DeLong)", e13h_tabla(e13h_delong_lasso, 4),
            e13h_d052_txt(e13h_d052_lasso, "LASSO GLM (el de e07r)"),
            e13h_d052_txt(e13h_d052_post, "posterior GLM (el que proyecta la serie)"),
            "", "5. fuera_muestra de e08a/b/c (previos y 4T2025), con y sin factores (media de |Δ| por trimestre, pp)",
            "   cal = τ del bloque (regla A, el de la serie); cal_alt = τ de todos los ocupados (en «ocupados», la retropredicción pura); pr = probabilidad",
            e13h_tabla(e13h_fm_res[, E13H_COLS_FM]),
            sprintf("   Medida principal (E13C_MEDIDA_PRINCIPAL: %s, %s, %s, %s, cal): con %s pp, sin %s pp; sin − con %s pp",
                    e13h_fm_p$familia, e13h_fm_p$tramo, e13h_fm_p$muestra, e13h_fm_p$universo,
                    e13h_f(e13h_fm_p$media_abs_delta_cal_pp_con, 3), e13h_f(e13h_fm_p$media_abs_delta_cal_pp_sin, 3),
                    e13h_f(e13h_fm_p$dif_media_abs_delta_cal_pp, 3)),
            "", "6. Referencia cruzada (sin recalcular)",
            sprintf("   e09c (θ_A en la media, LASSO penalizado, otro objeto): cor %s, RMSE %s pp, máx. %s pp",
                    e13h_f(e13h_ref_e09c$cor_no_tA, 3), e13h_f(e13h_ref_e09c$rmse_no_tA), e13h_f(e13h_ref_e09c$max_delta_no_tA)),
            sprintf("   Placebo (%s): AUC con θ − sin θ = %s", E13H_TARGET,
                    if (is.numeric(e13h_ref_placebo$delta_auc_theta) && length(e13h_ref_placebo$delta_auc_theta) == 1)
                      e13h_f(e13h_ref_placebo$delta_auc_theta, 4) else "(ver contrato)"),
            "", paste("Lectura:", e13h_contrato$lectura), paste("Lectura de fuera_muestra:", E13H_LECTURA_FM),
            sprintf("Figura: %s", basename(e13h_ruta_fig)))
writeLines(e13h_L, E13H_OUT_TXT, useBytes = FALSE)
cat(sprintf("   [✅] %s\n", basename(E13H_OUT_TXT)))
cat(sprintf("\n✅ e13h completado en %.1f min\n", (proc.time() - e13h_t_inicio)[["elapsed"]] / 60))
