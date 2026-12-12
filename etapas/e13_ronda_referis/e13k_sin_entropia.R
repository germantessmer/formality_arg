# 🌟 e13k_sin_entropia.R 🌟 ####
# D-097 (pregunta 7 de los referís): cuánto del efecto marginal de θ_B (negativo en el GLM) depende de que una de
# sus propias proxies, la entropía de estabilidad, entre además como predictor.
#
# OBJETIVO: comparar el GLM post-LASSO canónico (GLM4T, «con») con el de la subcorrida SE (GLM4TSE, «sin»: e07f y
#   e07g con las mismas candidatas menos VARS_EXCLUIDAS_SE, los mismos pliegues y λ.1se elegido de nuevo):
#   1. vuelve a ajustar cada glm sin pesos desde la partición de e07f (X_train ya pasado por la receta, y, codusu),
#      con las variables finales del CSV de e07g en el orden de la selección de e07f, y frena si no reproduce los
#      log-odds y su EE agrupado del CSV (F-13K-FIDELIDAD). No carga el glm de e07g (680 MB) ni su contrato (742 MB);
#   2. efectos marginales promedio de θ_A, θ_B y la entropía sobre la MISMA submuestra de e07g (AME_N_SUBMUESTRA
#      filas sorteadas con SEED_GLOBAL): con la varianza del modelo (la que publica el anexo: e07g llama a
#      avg_slopes() sin vcov), con freno de fidelidad contra ame y se_ame del CSV (el «con» reproduce el −7,14), y
#      con la varianza agrupada por hogar (vcovCL, codusu, HC1), que es la que pide D-097. La de la varianza del
#      modelo se calcula con la MISMA llamada de e07g (todas las variables del glm, con el plan de future de e07g):
#      marginaleffects apila las filas de todas las variables pedidas en una sola predicción, así que pedir solo
#      tres cambia el apilado y el último dígito del EE (método delta con jacobiano numérico); con la llamada de
#      e07g el freno compara lo mismo con lo mismo, en todas las variables. El promedio sobre todo el
#      entrenamiento va como dato aparte;
#   3. correlación θ_B–entropía en el entrenamiento de e07 (X_train: imputado con la mediana y normalizado, lo que
#      ve el modelo) y en el universo de entrenamiento más prueba, con el 0,541 de e06d (todo el panel) leído de su
#      contrato como referencia. Como X_train ya viene imputado, informa cuántas filas caen en el valor de
#      imputación de cada variable (la mediana de entrenamiento normalizada, leída de la receta de e07f: imputadas
#      más las observadas iguales a la mediana) y la correlación sin esas filas;
#   4. λ.1se, nombres candidatos y columnas de la receta, seleccionadas y AUC de prueba (LASSO, de e07f;
#      post-LASSO, recalculado) de cada variante, y las variables que entran o salen de la receta, de la selección y
#      del glm final al sacar la entropía.
#   El script informa; la lectura del signo es de los autores (criterio de D-097).
#
# INPUTS:  DIR_MODELOS/e07f_particion_{GLM4T,GLM4TSE}.rds, DIR_MODELOS/e07f_recipe_lasso_GLM4T.rds,
#          DIR_REPORTES/e07g_comp_coefs_{GLM4T,GLM4TSE}.csv, DIR_CONTRATOS/e07f_contrato_lasso_{GLM4T,GLM4TSE}.rds,
#          DIR_CONTRATOS/e06d_contrato_diagnostico_theta.rds
# OUTPUTS: DIR_CONTRATOS/e13k_contrato_sin_entropia.rds   (sin fecha: dos pasadas dan el mismo archivo)
#          DIR_REPORTES/e13k_sin_entropia.txt, DIR_REPORTES/e13k_ame_sin_entropia.csv
# FRENOS:  F-13K-CONFIG (proceso con la configuración canónica), F-13K-INSUMOS, F-13K-VARIANTE (la SE es la misma
#          muestra sin la entropía), F-13K-FIDELIDAD (con) y F-13K-FIDELIDAD-SE (sin), contra el CSV de su e07g.
# INFORMES: I-13K-AME (θ_B con y sin), I-13K-COR (θ_B–entropía en el entrenamiento: con todas las filas, filas en
#          el valor de imputación y sin ellas), I-13K-FIDELIDAD (máxima diferencia).
# USO:     etapa e13k_sin_entropia del runner, después de la subcorrida se_candidatas; sobre V9, con
#          docs/evidencia/V9/correr_etapa_V9.R (docs/evidencia/D097/CORRIDA_D097.md).
# TIEMPO ESTIMADO: ~20 min. Dos glm de ~20 s, vcovCL y, sobre todo, dos veces la fase de efectos marginales de
#          e07g (avg_slopes con todas las variables: ~7,5 min cada una en V9). RAM: la de esa fase de e07g (no
#          medida aparte; del orden de 3 a 5 GB por el apilado de ~98 variables × 10.000 filas), por debajo del pico
#          de 9,4 GB de e07g.

suppressPackageStartupMessages({
  library(here)
  library(sandwich)        # vcovCL
  library(marginaleffects) # avg_slopes
  library(future)          # plan(): la misma llamada de efectos marginales que e07g
  library(pROC)
  library(readr)
})
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

e13k_out <- file.path(DIR_CONTRATOS, "e13k_contrato_sin_entropia.rds")
e13k_txt <- file.path(DIR_REPORTES,  "e13k_sin_entropia.txt")
e13k_csv <- file.path(DIR_REPORTES,  "e13k_ame_sin_entropia.csv")
e13k_L <- character(0)
e13k_lin <- function(...) { x <- paste0(...); e13k_L <<- c(e13k_L, x); cat(x, "\n") }
e13k_lin("e13k: GLM con y sin la entropía de estabilidad entre las candidatas (D-097)")
e13k_lin("")

# ── 0. Configuración e insumos ───────────────────────────────────────────────────────────────────────────
# El proceso tiene que ser el canónico (las rutas «con» son las de §8) y la variante SE la de §5
e13k_sufijo <- c(con = SUFIJO_MODELO_GLM, sin = SUFIJO_MODELO_GLM_SE)
hard_stop(CANDIDATAS_07F == CANDIDATAS_07F_DEFAULT && paste0(SUFIJO_MODELO_GLM, "SE") == SUFIJO_MODELO_GLM_SE,
          paste0("e13k corre en el proceso con la configuración canónica (candidatas '", CANDIDATAS_07F_DEFAULT,
                 "', sufijo del GLM igual al de la variante sin 'SE'): candidatas '", CANDIDATAS_07F, "', sufijo ", SUFIJO_MODELO_GLM),
          id = "F-13K-CONFIG", valor = paste(CANDIDATAS_07F, SUFIJO_MODELO_GLM, SUFIJO_MODELO_GLM_SE),
          metrica = "candidatas del proceso y sufijos con y sin la entropía", universo = "configuración")
e13k_rutas <- lapply(e13k_sufijo, function(s) c(
  particion = file.path(DIR_MODELOS,   paste0("e07f_particion_", s, ".rds")),
  coefs     = file.path(DIR_REPORTES,  paste0("e07g_comp_coefs_", s, ".csv")),
  lasso     = file.path(DIR_CONTRATOS, paste0("e07f_contrato_lasso_", s, ".rds"))))
# la receta canónica de e07f da el valor de imputación de θ_B y la entropía en X_train (sección 3)
e13k_receta_con <- file.path(DIR_MODELOS, paste0("e07f_recipe_lasso_", e13k_sufijo[["con"]], ".rds"))
e13k_insumos <- c(unlist(e13k_rutas), receta_con = e13k_receta_con, e06d = PATH_CONTRATO_06B)
e13k_faltan  <- e13k_insumos[!file.exists(e13k_insumos)]
hard_stop(length(e13k_faltan) == 0, paste("e13k: faltan insumos:", paste(basename(e13k_faltan), collapse = ", ")),
          id = "F-13K-INSUMOS", valor = length(e13k_faltan), umbral = 0L,
          metrica = "insumos faltantes (particiones y contratos de e07f, receta canónica de e07f, CSV de e07g, contrato de e06d)",
          universo = "rdos/", n = length(e13k_insumos))

e13k_lasso <- lapply(e13k_rutas, function(r) readRDS(r[["lasso"]]))
e13k_part  <- lapply(e13k_rutas, function(r) readRDS(r[["particion"]]))
e13k_coefs <- lapply(e13k_rutas, function(r) as.data.frame(read_csv(r[["coefs"]], show_col_types = FALSE, progress = FALSE)))
e13k_06d   <- readRDS(PATH_CONTRATO_06B)

# ── 1. La variante SE es la misma muestra, con las mismas claves, sin la entropía ─────────────────────────
e13k_cols_excluidas <- function(cols) cols[cols %in% VARS_EXCLUIDAS_SE |
                                             Reduce(`|`, lapply(paste0(VARS_EXCLUIDAS_SE, "_"), startsWith, x = cols))]
e13k_cand_sin <- e13k_lasso$sin$candidatas
e13k_chequeos <- c(
  sufijos        = identical(unname(vapply(e13k_lasso, `[[`, "", "sufijo_modelo")), unname(e13k_sufijo)) &&
                   identical(unname(vapply(e13k_part, `[[`, "", "sufijo_modelo")), unname(e13k_sufijo)),
  excluidas      = identical(e13k_lasso$sin$candidatas_excluidas, VARS_EXCLUIDAS_SE) && is.null(e13k_lasso$con$candidatas_excluidas),
  candidatas     = is.character(e13k_cand_sin) && all(e13k_cand_sin %in% VARS_MODELO_LASSO) && !any(VARS_EXCLUIDAS_SE %in% e13k_cand_sin) &&
                   all(setdiff(VARS_MODELO_LASSO, c(VARS_EXCLUIDAS_SE, VARS_MODELO_NOMBRES_INEXISTENTES)) %in% e13k_cand_sin),
  ajuste         = identical(e13k_lasso$con$ajuste_proyeccion, AJUSTE_PROYECCION) && identical(e13k_lasso$sin$ajuste_proyeccion, AJUSTE_PROYECCION),
  modelo_theta   = identical(e13k_part$con$modelo_theta, "A") && identical(e13k_part$sin$modelo_theta, "A"),
  filas          = identical(as.list(e13k_part$con$claves_train), as.list(e13k_part$sin$claves_train)) &&
                   identical(as.list(e13k_part$con$claves_test), as.list(e13k_part$sin$claves_test)) &&
                   identical(e13k_part$con$y_train, e13k_part$sin$y_train) && identical(e13k_part$con$y_test, e13k_part$sin$y_test),
  n_train        = nrow(e13k_part$con$X_train) == e13k_lasso$con$n_train && nrow(e13k_part$sin$X_train) == e13k_lasso$sin$n_train,
  sin_entropia   = length(e13k_cols_excluidas(colnames(e13k_part$sin$X_train))) == 0,
  con_entropia   = all(VARS_EXCLUIDAS_SE %in% colnames(e13k_part$con$X_train)) && "theta_B_mA" %in% colnames(e13k_part$con$X_train))
hard_stop(all(e13k_chequeos),
          paste("e13k: la variante SE no es la misma muestra sin la entropía:", paste(names(e13k_chequeos)[!e13k_chequeos], collapse = ", ")),
          id = "F-13K-VARIANTE", valor = sum(!e13k_chequeos), umbral = 0L,
          metrica = paste0("chequeos de la variante que fallan (", paste(names(e13k_chequeos), collapse = ", "), ")"),
          universo = "particiones y contratos de e07f con y sin la entropía", n = length(e13k_chequeos))
e13k_lin(sprintf("Variante sin %s: misma partición (%s de entrenamiento, %s de prueba), %d de %d candidatas de la base",
            paste(VARS_EXCLUIDAS_SE, collapse = ", "), format(nrow(e13k_part$con$X_train), big.mark = ".", decimal.mark = ","),
            format(nrow(e13k_part$con$X_test), big.mark = ".", decimal.mark = ","), length(e13k_cand_sin), length(VARS_MODELO_LASSO)))

# ── 2. Cada glm vuelto a ajustar, con fidelidad contra su e07g, y sus efectos marginales ────────────────────
e13k_vars_ame <- c("theta_A_mA", "theta_B_mA", VARS_EXCLUIDAS_SE)
# nombres que entraron a la receta de cada variante: el contrato SE los trae (candidatas); los de la canónica son los
# mismos más la entropía (mismo panel: los nombres inexistentes faltan en las dos, y F-13K-VARIANTE ya pidió que la
# entropía esté en la receta canónica). n_vars_candidatas de e07f son columnas de la receta (dummies incluidas)
e13k_n_nombres <- c(con = length(e13k_cand_sin) + length(VARS_EXCLUIDAS_SE), sin = length(e13k_cand_sin))
e13k_dmax <- function(x) if (length(x) == 0 || anyNA(x)) Inf else max(abs(x))
e13k_variante <- function(v) {
  p  <- e13k_part[[v]]
  cf <- e13k_coefs[[v]]
  # variables finales de e07g en su orden: la selección de e07f (vars_seleccionadas) con las columnas de la receta,
  # menos las aliasadas que e07g sacó (las que no llegaron al CSV); así se repite la fórmula de e07g
  vars <- intersect(intersect(e13k_lasso[[v]]$vars_seleccionadas, colnames(p$X_train)), cf$variable)
  hard_stop(setequal(vars, cf$variable) && !anyDuplicated(cf$variable),
            paste0("e13k (", v, "): las variables del CSV de e07g no son las seleccionadas por e07f: ",
                   paste(setdiff(cf$variable, vars), collapse = ", ")))
  df <- as.data.frame(p$X_train[, vars, drop = FALSE])
  df$formalidad_bin <- p$y_train
  df$codusu         <- p$claves_train$codusu
  m  <- glm(as.formula(paste("formalidad_bin ~", paste(vars, collapse = " + "))), data = df, family = binomial(link = "logit"))
  hard_stop(isTRUE(m$converged) && !anyNA(coef(m)), paste0("e13k (", v, "): el glm no convergió o tiene coeficientes NA"))
  V_cl <- vcovCL(m, cluster = df$codusu, type = "HC1")
  # efectos marginales sobre la submuestra de e07g: mismo sorteo, sin nada en el medio
  n_ame <- min(AME_N_SUBMUESTRA, nrow(df))
  set.seed(SEED_GLOBAL)
  idx_ame <- sample(nrow(df), n_ame)
  vs   <- intersect(e13k_vars_ame, vars)
  # varianza del modelo: la MISMA llamada de e07g (FASE 4: plan multisession con N_CORES, avg_slopes sobre la
  # submuestra sin `variables` ni `vcov`), para que el apilado de las predicciones y el EE salgan iguales al CSV
  plan(multisession, workers = N_CORES)
  a_todas <- as.data.frame(avg_slopes(m, newdata = df[idx_ame, ]))
  plan(sequential)
  a_m  <- a_todas[a_todas$term %in% vs, , drop = FALSE]
  a_cl <- as.data.frame(avg_slopes(m, newdata = df[idx_ame, ], variables = vs, vcov = V_cl))
  a_tr <- as.data.frame(avg_slopes(m, newdata = df, variables = vs, vcov = FALSE))
  # fidelidad contra el CSV de e07g, en todas las variables del glm: log-odds, EE agrupado, AME y EE del modelo
  ee_cl <- sqrt(diag(V_cl))[vars]
  hard_stop(setequal(a_todas$term, vars) && !anyDuplicated(a_todas$term),
            paste0("e13k (", v, "): avg_slopes no devolvió una fila por variable del glm"))
  dif <- c(coef_glm  = e13k_dmax(coef(m)[vars] - cf$coef_glm[match(vars, cf$variable)]),
           se_glm_cl = e13k_dmax(ee_cl - cf$se_glm_cl[match(vars, cf$variable)]),
           ame       = e13k_dmax(a_todas$estimate - cf$ame[match(a_todas$term, cf$variable)]),
           se_ame    = e13k_dmax(a_todas$std.error - cf$se_ame[match(a_todas$term, cf$variable)]))
  # AUC de prueba del post-LASSO, como e07g (sin ponderar, DeLong)
  pred <- pmax(0, pmin(1, predict(m, newdata = as.data.frame(p$X_test[, vars, drop = FALSE]), type = "response")))
  roc_v <- roc(p$y_test, pred, levels = c(0, 1), direction = "<", quiet = TRUE)
  tabla <- data.frame(
    variante   = v, sufijo = e13k_sufijo[[v]], variable = e13k_vars_ame,
    log_odds   = unname(coef(m)[e13k_vars_ame]),
    ee_log_odds_hogar = unname(ee_cl[e13k_vars_ame]),
    ame        = a_m$estimate[match(e13k_vars_ame, a_m$term)],
    ee_modelo  = a_m$std.error[match(e13k_vars_ame, a_m$term)],
    p_modelo   = a_m$p.value[match(e13k_vars_ame, a_m$term)],
    ee_hogar   = a_cl$std.error[match(e13k_vars_ame, a_cl$term)],
    p_hogar    = a_cl$p.value[match(e13k_vars_ame, a_cl$term)],
    ic_lo_hogar = a_cl$conf.low[match(e13k_vars_ame, a_cl$term)],
    ic_hi_hogar = a_cl$conf.high[match(e13k_vars_ame, a_cl$term)],
    ame_entrenamiento = a_tr$estimate[match(e13k_vars_ame, a_tr$term)],
    n_submuestra = n_ame, n_entrenamiento = nrow(df), n_hogares = length(unique(df$codusu)),
    stringsAsFactors = FALSE)
  list(tabla = tabla, dif = dif, vars_glm = vars, n_vars_glm = length(vars),
       auc_post = as.numeric(auc(roc_v)), auc_post_ci = as.numeric(ci.auc(roc_v, method = "delong")),
       columnas_receta = colnames(p$X_train),
       resumen = data.frame(variante = v, sufijo = e13k_sufijo[[v]],
                            lambda_1se = e13k_lasso[[v]]$lambda_1se,
                            n_nombres_candidatos = e13k_n_nombres[[v]],                 # nombres de VARS_MODELO_LASSO que entraron a la receta
                            n_columnas_receta = e13k_lasso[[v]]$n_vars_candidatas,      # ncol(X_train) de e07f (su campo n_vars_candidatas)
                            n_vars_sel_1se = e13k_lasso[[v]]$n_vars_sel_1se,
                            n_vars_glm = length(vars),
                            auc_test_lasso = e13k_lasso[[v]]$auc_test,
                            auc_test_post = as.numeric(auc(roc_v)),
                            theta_B_seleccionado = isTRUE(e13k_lasso[[v]]$theta_B_mA_seleccionado),
                            stringsAsFactors = FALSE))
}
e13k_res <- list()
for (e13k_v in names(e13k_sufijo)) {
  e13k_res[[e13k_v]] <- e13k_variante(e13k_v)
  e13k_id <- if (e13k_v == "con") "F-13K-FIDELIDAD" else "F-13K-FIDELIDAD-SE"
  hard_stop(all(e13k_res[[e13k_v]]$dif <= TOL_13K_FIDELIDAD),
            sprintf("e13k (%s): el glm vuelto a ajustar no reproduce el CSV de e07g (%s)", e13k_v,
                    paste(names(e13k_res[[e13k_v]]$dif), signif(e13k_res[[e13k_v]]$dif, 3), sep = " ", collapse = ", ")),
            id = e13k_id, valor = max(e13k_res[[e13k_v]]$dif), umbral = TOL_13K_FIDELIDAD,
            metrica = paste0("diferencia máxima con e07g_comp_coefs_", e13k_sufijo[[e13k_v]], ".csv (log-odds, EE agrupado, efecto marginal y su EE del modelo; todas las variables del glm)"),
            universo = "entrenamiento de e07f; efectos marginales sobre la submuestra de e07g", n = e13k_res[[e13k_v]]$n_vars_glm)
  e13k_lin(sprintf("%s (%s): glm con %d variables; diferencia máxima con el CSV de e07g %s (tolerancia %s)",
                   e13k_v, e13k_sufijo[[e13k_v]], e13k_res[[e13k_v]]$n_vars_glm, format(max(e13k_res[[e13k_v]]$dif), digits = 3),
                   format(TOL_13K_FIDELIDAD)))
}
e13k_ame <- rbind(e13k_res$con$tabla, e13k_res$sin$tabla)
e13k_resumen <- rbind(e13k_res$con$resumen, e13k_res$sin$resumen)
e13k_thB <- e13k_ame[e13k_ame$variable == "theta_B_mA", ]
informe("I-13K-AME", e13k_thB$ame[e13k_thB$variante == "con"],
        "efecto marginal promedio de θ_B con la entropía (proporción; submuestra de e07g)", "submuestra de entrenamiento", n = e13k_thB$n_submuestra[1])
informe("I-13K-AME", e13k_thB$ame[e13k_thB$variante == "sin"],
        "efecto marginal promedio de θ_B sin la entropía (proporción; submuestra de e07g)", "submuestra de entrenamiento", n = e13k_thB$n_submuestra[2])
informe("I-13K-FIDELIDAD", max(e13k_res$con$dif, e13k_res$sin$dif),
        "diferencia máxima del glm vuelto a ajustar con los CSV de e07g (las dos variantes)", "entrenamiento de e07f")

# ── 3. Correlación θ_B–entropía ──────────────────────────────────────────────────────────────────────────
# X_train y X_test ya pasaron por la receta: los NA de θ_B y de la entropía están en la mediana de entrenamiento,
# normalizada. Ese valor sale de la receta canónica de e07f (step_impute_median y step_normalize, la misma cuenta
# que hace bake: (mediana − media) / desvío) y se cuentan las filas que caen exactamente en él. Son las imputadas
# más las observadas iguales a la mediana: con una variable que repite valores, como la entropía, el conteo es
# una cota superior de las imputadas. La correlación se informa con todas las filas y sin las que caen en el valor
# de imputación de alguna de las dos.
e13k_vars_cor <- c("theta_B_mA", VARS_EXCLUIDAS_SE[1])
e13k_receta <- readRDS(e13k_receta_con)
e13k_paso <- function(clase) {
  i <- which(vapply(e13k_receta$steps, inherits, NA, what = clase))
  hard_stop(length(i) == 1, paste0("e13k: la receta canónica de e07f no tiene un solo ", clase))
  e13k_receta$steps[[i]]
}
e13k_paso_med <- e13k_paso("step_impute_median")
e13k_paso_nor <- e13k_paso("step_normalize")
e13k_valor_imp <- vapply(e13k_vars_cor, function(x)
  (as.numeric(e13k_paso_med$medians[[x]]) - e13k_paso_nor$means[[x]]) / e13k_paso_nor$sds[[x]], numeric(1))
hard_stop(all(is.finite(e13k_valor_imp)),
          paste("e13k: la receta canónica de e07f no trae mediana, media y desvío de", paste(e13k_vars_cor, collapse = " y ")))
rm(e13k_receta, e13k_paso_med, e13k_paso_nor); invisible(gc(verbose = FALSE))
e13k_cor <- function(X) {
  x <- X[, e13k_vars_cor[1]]; y <- X[, e13k_vars_cor[2]]
  hard_stop(!anyNA(x) && !anyNA(y), "e13k: X de e07f con NA en θ_B o la entropía (la receta imputa con la mediana)")
  en_x <- x == e13k_valor_imp[[1]]; en_y <- y == e13k_valor_imp[[2]]
  fuera <- !(en_x | en_y)
  c(r = cor(x, y), n_filas = length(x), n_valor_imp_thetaB = sum(en_x), n_valor_imp_entropia = sum(en_y),
    n_valor_imp_alguna = sum(!fuera), r_sin_valor_imp = if (sum(fuera) > 2) cor(x[fuera], y[fuera]) else NA_real_,
    n_sin_valor_imp = sum(fuera))
}
e13k_cor_train <- e13k_cor(e13k_part$con$X_train)
e13k_cor_univ  <- e13k_cor(rbind(e13k_part$con$X_train, e13k_part$con$X_test))
e13k_cor_06d   <- campo_contrato(campo_contrato(e13k_06d, "cors_observables", "e06d"), VARS_EXCLUIDAS_SE[1], "e06d$cors_observables")
informe("I-13K-COR", e13k_cor_train[["r"]],
        "correlación θ_B–entropía en el entrenamiento de e07 (X_train: imputado y normalizado; todas las filas, imputadas incluidas)",
        "entrenamiento de e07f", n = e13k_cor_train[["n_filas"]])
informe("I-13K-COR", e13k_cor_train[["n_valor_imp_alguna"]],
        "filas del entrenamiento con θ_B o la entropía en su valor de imputación (imputadas más observadas iguales a la mediana)",
        "entrenamiento de e07f", n = e13k_cor_train[["n_filas"]])
informe("I-13K-COR", e13k_cor_train[["r_sin_valor_imp"]],
        "correlación θ_B–entropía en el entrenamiento de e07, sin las filas en el valor de imputación de alguna de las dos",
        "entrenamiento de e07f", n = e13k_cor_train[["n_sin_valor_imp"]])
e13k_fmt_n <- function(x) format(x, big.mark = ".", decimal.mark = ",")
e13k_lin(sprintf("Correlación θ_B–entropía: entrenamiento %.4f (%s filas) | entrenamiento + prueba %.4f (%s filas) | e06d, todo el panel: %.4f",
                 e13k_cor_train[["r"]], e13k_fmt_n(e13k_cor_train[["n_filas"]]), e13k_cor_univ[["r"]],
                 e13k_fmt_n(e13k_cor_univ[["n_filas"]]), e13k_cor_06d))
e13k_lin(sprintf("  filas en el valor de imputación (imputadas más observadas iguales a la mediana), entrenamiento: θ_B %s, entropía %s, alguna %s",
                 e13k_fmt_n(e13k_cor_train[["n_valor_imp_thetaB"]]), e13k_fmt_n(e13k_cor_train[["n_valor_imp_entropia"]]),
                 e13k_fmt_n(e13k_cor_train[["n_valor_imp_alguna"]])))
e13k_lin(sprintf("  sin esas filas: entrenamiento %.4f (%s filas) | entrenamiento + prueba %.4f (%s filas)",
                 e13k_cor_train[["r_sin_valor_imp"]], e13k_fmt_n(e13k_cor_train[["n_sin_valor_imp"]]),
                 e13k_cor_univ[["r_sin_valor_imp"]], e13k_fmt_n(e13k_cor_univ[["n_sin_valor_imp"]])))

# ── 4. Qué entra y qué sale al sacar la entropía ───────────────────────────────────────────────────────────
e13k_cambios <- list(
  receta_solo_con    = setdiff(e13k_res$con$columnas_receta, e13k_res$sin$columnas_receta),
  receta_solo_sin    = setdiff(e13k_res$sin$columnas_receta, e13k_res$con$columnas_receta),
  seleccion_sale     = setdiff(e13k_lasso$con$vars_seleccionadas, e13k_lasso$sin$vars_seleccionadas),
  seleccion_entra    = setdiff(e13k_lasso$sin$vars_seleccionadas, e13k_lasso$con$vars_seleccionadas),
  glm_sale           = setdiff(e13k_res$con$vars_glm, e13k_res$sin$vars_glm),
  glm_entra          = setdiff(e13k_res$sin$vars_glm, e13k_res$con$vars_glm))

# ── 5. Salidas ───────────────────────────────────────────────────────────────────────────────────────────
e13k_lin("")
e13k_lin("Efectos marginales promedio (proporción; ×100 = puntos porcentuales), submuestra de e07g:")
for (e13k_i in seq_len(nrow(e13k_ame))) {
  e13k_r <- e13k_ame[e13k_i, ]
  if (is.na(e13k_r$ame)) { e13k_lin(sprintf("  %-4s %-22s (no está en el modelo)", e13k_r$variante, e13k_r$variable)); next }
  e13k_lin(sprintf("  %-4s %-22s AME %+.4f | EE modelo %.4f (p %.3g) | EE hogar %.4f (p %.3g) | log-odds %+.4f (EE hogar %.4f) | AME en todo el entrenamiento %+.4f",
                   e13k_r$variante, e13k_r$variable, e13k_r$ame, e13k_r$ee_modelo, e13k_r$p_modelo, e13k_r$ee_hogar, e13k_r$p_hogar,
                   e13k_r$log_odds, e13k_r$ee_log_odds_hogar, e13k_r$ame_entrenamiento))
}
e13k_lin("")
e13k_lin("Selección y ajuste:")
for (e13k_i in seq_len(nrow(e13k_resumen))) {
  e13k_r <- e13k_resumen[e13k_i, ]
  e13k_lin(sprintf("  %-4s λ.1se %.6f | nombres candidatos %d (columnas de la receta %d) | seleccionadas %d | glm %d | AUC de prueba LASSO %.4f, post-LASSO %.4f",
                   e13k_r$variante, e13k_r$lambda_1se, e13k_r$n_nombres_candidatos, e13k_r$n_columnas_receta, e13k_r$n_vars_sel_1se,
                   e13k_r$n_vars_glm, e13k_r$auc_test_lasso, e13k_r$auc_test_post))
}
for (e13k_k in names(e13k_cambios))
  e13k_lin(sprintf("  %-17s %s", e13k_k, if (length(e13k_cambios[[e13k_k]])) paste(e13k_cambios[[e13k_k]], collapse = ", ") else "(ninguna)"))
e13k_lin("")
e13k_lin("Lectura (D-097): signo y magnitud del efecto de θ_B en las dos variantes; θ_B está débilmente identificado (D-090)")
e13k_lin("y la diferencia mezcla sacar la variable con la nueva selección (ver lo que entra y sale). La lectura es de los autores.")

e13k_contrato <- list(
  script            = "e13k_sin_entropia.R",
  decision          = "D-097",
  sufijos           = e13k_sufijo,
  excluidas         = VARS_EXCLUIDAS_SE,
  ajuste_proyeccion = AJUSTE_PROYECCION,
  ame               = e13k_ame,          # variante × variable: ame, ee_modelo, p_modelo, ee_hogar, p_hogar, IC, log-odds, n
  resumen           = e13k_resumen,      # λ.1se, nombres candidatos y columnas de la receta, seleccionadas, glm, AUC de prueba
  cambios           = e13k_cambios,      # columnas de la receta, selección y glm que entran o salen
  # correlación sobre X de e07f (imputado y normalizado): n_filas incluye las imputadas; *_valor_imp cuenta las filas
  # en el valor de imputación (imputadas más observadas iguales a la mediana) y r_sin_valor_imp las deja afuera
  cor_thetaB_entropia_train    = e13k_cor_train[["r"]],
  n_filas_cor_train            = e13k_cor_train[["n_filas"]],
  cor_thetaB_entropia_universo = e13k_cor_univ[["r"]],
  n_filas_cor_universo         = e13k_cor_univ[["n_filas"]],
  cor_detalle                  = rbind(entrenamiento = e13k_cor_train, entrenamiento_prueba = e13k_cor_univ),
  valor_imputacion             = e13k_valor_imp,   # θ_B y entropía: mediana de entrenamiento normalizada (receta canónica de e07f)
  cor_thetaB_entropia_e06d     = e13k_cor_06d,   # referencia: todo el panel con θ (e06d)
  auc_post_ci       = list(con = e13k_res$con$auc_post_ci, sin = e13k_res$sin$auc_post_ci),
  fidelidad         = list(con = e13k_res$con$dif, sin = e13k_res$sin$dif, tolerancia = TOL_13K_FIDELIDAD),
  n_ame_submuestra  = AME_N_SUBMUESTRA,
  lectura           = paste("D-097: signo y magnitud del efecto de θ_B en las dos variantes. Si conserva el signo, el efecto no es",
                            "un subproducto de condicionar en su propia proxy; si lo cambia o se anula, el texto no puede leerlo aparte",
                            "de esa proxy. θ_B está débilmente identificado (D-090). La interpretación es de los autores.")
)
saveRDS(e13k_contrato, e13k_out)
write_csv(e13k_ame, e13k_csv)
writeLines(e13k_L, e13k_txt, useBytes = TRUE)
cat(sprintf("[✅] %s | %s | %s\n", basename(e13k_out), basename(e13k_csv), basename(e13k_txt)))
