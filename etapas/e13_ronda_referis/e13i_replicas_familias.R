# 🌟 e13i_replicas_familias.R 🌟 ####
# D-095 (referí 2, comentario 3; desvío n.º 3 del protocolo del placebo, aprobado por Germán el 1/12/2026): las
# réplicas bootstrap del posterior del LPM y del SLS y la varianza de la tasa del bloque de las tres familias, que la
# regla R4 (varianza inversa) de e13j necesita.
#
# OBJETIVO:
#   (1) Regenerar el bootstrap de e07a (LPM) y de e07k (SLS), que descartan sus réplicas (e07a l. 652, e07k l. 648),
#       sin tocar e07a ni e07k: mismo universo, misma partición (particion_80_20 con la huella de §12), misma receta
#       (la guardada), mismos pesos, misma λ.1se, mismos conglomerados (codusu) y set.seed(i) en la réplica i. Las
#       réplicas del LASSO tienen que reproducir boot_summary del contrato de cada familia (F-13I-BOOT-FIEL).
#   (2) En cada réplica, el posterior sobre el soporte del LASSO de esa réplica, con el procedimiento de producción de
#       cada familia (lib/posterior_lineal.R): el LPM con MCO sin pesos (e07b), el SLS con el recorte iterativo κ̂γ
#       (e07l). Es la construcción de DP-10 del GLM (e07f). Antes, el mismo procedimiento sobre toda la muestra de
#       entrenamiento tiene que reproducir el posterior de producción (F-13I-POST-FIEL).
#   (3) Con cada réplica (las del GLM son las de e07f, DP-10), la tasa ponderada del bloque predicho (no asalariados,
#       bloque_predicho()) por trimestre, en los 37 trimestres, clasificada con el τ del bloque de la familia, FIJO,
#       por el camino de e09d (§5a a §5g de e08 y predecir_posterior()). El punto tiene que reproducir la probabilidad y
#       la clase del panel consolidado fila por fila (F-13I-PRED-FIEL). En los trimestres históricos el bloque es el
#       origen «modelo» de la híbrida (F-13I-BLOQUE).
#   (4) var_f(q): varianza entre réplicas de la tasa del bloque de la familia f en el trimestre q, con las réplicas que
#       convergen; var_f: su promedio en los trimestres históricos (TRIMESTRES_SERIE_MODELO); pesos de la R4:
#       w_f ∝ 1/var_f. Como en e09d, con τ fijo la varianza no ve la incertidumbre del umbral, y la R4 ignora la
#       covarianza entre familias (se declara en D-095).
#
# INPUTS (PATH_* de config/parametros.R):
#   PATH_06_THETA, PATH_06_MODELO_HETERO (universo de entrenamiento, como e07a §1-§2) ·
#   PATH_07_CONTRATO, PATH_07B_CONTRATO, PATH_07_RECIPE_LASSO, PATH_08_CONTRATO_LPM (LPM) ·
#   PATH_07_CONTRATO_SLS, PATH_07B_CONTRATO_SLS, PATH_07_RECIPE_SLS, PATH_08_CONTRATO_SLS (SLS) ·
#   PATH_07_CONTRATO_GLM, PATH_07B_CONTRATO_GLM, PATH_07_RECIPE_GLM, PATH_08_CONTRATO_GLM, PATH_07F_COEF_BOOT_POST (GLM) ·
#   PATH_08_PANEL_CONSOLIDADO (probabilidades, clases y origen de la híbrida de las tres familias) · PATH_02_PANEL_TAX
#
# OUTPUTS:
#   PATH_E13I_CONTRATO                  rdos/contratos/e13i_contrato_replicas.rds
#   PATH_E13I_COEF_BOOT_POST("LPM"/"SLS") rdos/modelos/e13i_coef_boot_post_{LPM,SLS}4T.rds (como e07f_coef_boot_post)
#
# CONTROLES (D-068; registro en docs/METAPARAMETROS.md): frenos F-13I-INSUMOS, F-13I-PARTICION, F-13I-POST-FIEL,
#   F-13I-BOOT-FIEL, F-13I-BLOQUE, F-13I-PRED-FIEL; aviso A-13I-NO-CONV (réplicas que no convergen, 0, como
#   A-POST-BOOT-NO-CONV) y el freno sin id por encima de POST_BOOT_MAX_NO_CONV (como e09d); informes I-13I-VAR e
#   I-13I-PESO.
#
# TIEMPO Y RAM ESTIMADOS: 10 a 20 minutos; pico de 3 a 4 GB (el panel con θ en la sección 1, el consolidado en la 3,
#   nunca los dos a la vez; N_CORES workers con la matriz de entrenamiento, como e07a).

suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(ggplot2)
  library(recipes)
  library(glmnet)
  library(doParallel)
  library(foreach)
})
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "posterior.R"), encoding = "UTF-8")          # predecir_posterior(), verificar_ajuste()
source(here::here("lib", "regla_hibrida.R"))                          # bloque_predicho()
source(here::here("lib", "posterior_lineal.R"), encoding = "UTF-8")   # lpm_ajustar(), sls_ajustar() (D-095)

t_inicio <- proc.time()
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "| salidas en", RUTA_OUTPUTS, "\n")
ID_VAR <- "id_individuo_hist"   # como e08b y e13d
e13i_familias <- c("GLM", E13I_FAMILIAS_REGENERA)
e13i_link     <- c(GLM = "binomial", LPM = "gaussian", SLS = "gaussian")

# 🚦 0. Premisas e insumos ---------------------------------------------------------------------------------
e13i_premisas <- c(ajuste_posterior = identical(AJUSTE_PROYECCION, "posterior"), regla_A = identical(REGLA_NIVEL, "A"),
                   particion_observacion = identical(PARTICION_UNIDAD, "observacion"),
                   modelo_A = identical(MODELO_HETEROFACTOR, "A"),
                   familias = setequal(E13I_FAMILIAS_REGENERA, c("LPM", "SLS")))
hard_stop(all(e13i_premisas),
          paste("e13i: corre con la especificación canónica (posterior, regla A, partición por observación, θ del Modelo A)",
                "y regenera LPM y SLS; falla:", paste(names(e13i_premisas)[!e13i_premisas], collapse = ", ")),
          id = "F-13I-INSUMOS", valor = sum(!e13i_premisas), umbral = 0,
          metrica = "premisas de la etapa que no se cumplen (ajuste posterior, regla A, partición por observación, Modelo A, familias)",
          universo = "configuración de la corrida")
for (e13i_k in c("E13I_FAMILIAS_REGENERA", "E13J_TOL_FM", "SUFIJO_MODELO_FAMILIA", "PATH_E13I_CONTRATO",
                 "PATH_E13I_COEF_BOOT_POST", "POST_BOOT_MAX_NO_CONV", "TOL_POST_BOOT_REPLICA", "TOL_FID_PROB",
                 "SLS_MAX_ITER", "LASSO_N_BOOT"))
  hard_stop(exists(e13i_k, inherits = TRUE), paste0("e13i: falta ", e13i_k, " en config/parametros.R (§12, D-095)"))
rm(e13i_k)

e13i_rutas <- list(
  GLM = list(c07a = PATH_07_CONTRATO_GLM, c07b = PATH_07B_CONTRATO_GLM, c08 = PATH_08_CONTRATO_GLM, receta = PATH_07_RECIPE_GLM,
             prod_07a = "e07f", prod_07b = "e07g", prod_08 = "e08b"),
  LPM = list(c07a = PATH_07_CONTRATO,     c07b = PATH_07B_CONTRATO,     c08 = PATH_08_CONTRATO_LPM, receta = PATH_07_RECIPE_LASSO,
             prod_07a = "e07a", prod_07b = "e07b", prod_08 = "e08a"),
  SLS = list(c07a = PATH_07_CONTRATO_SLS, c07b = PATH_07B_CONTRATO_SLS, c08 = PATH_08_CONTRATO_SLS, receta = PATH_07_RECIPE_SLS,
             prod_07a = "e07k", prod_07b = "e07l", prod_08 = "e08c"))
e13i_insumos <- c(unlist(lapply(e13i_rutas, function(r) c(r$c07a, r$c07b, r$c08, r$receta))),
                  PATH_07F_COEF_BOOT_POST, PATH_06_THETA, PATH_06_MODELO_HETERO, PATH_08_PANEL_CONSOLIDADO, PATH_02_PANEL_TAX)
e13i_faltan <- e13i_insumos[!file.exists(e13i_insumos)]
hard_stop(!length(e13i_faltan), paste("e13i: faltan insumos:", paste(basename(e13i_faltan), collapse = ", ")),
          id = "F-13I-INSUMOS", valor = length(e13i_faltan), umbral = 0, metrica = "insumos de e13i que no existen",
          universo = "rdos/ de la corrida", n = length(e13i_insumos))
rm(e13i_faltan, e13i_insumos)

# Contratos (livianos) y verificación del ajuste con que se hicieron (F-AJUSTE-COHERENTE, lib/posterior.R)
e13i_c <- lapply(e13i_rutas, function(r) list(c07a = readRDS(r$c07a), c07b = readRDS(r$c07b), c08 = readRDS(r$c08)))
for (e13i_f in e13i_familias) {
  for (e13i_kc in c("prod_07a", "prod_07b", "prod_08")) {
    e13i_prod <- e13i_rutas[[e13i_f]][[e13i_kc]]
    if (e13i_prod %in% CONTRATOS_AJUSTE) verificar_ajuste(e13i_c[[e13i_f]][[sub("^prod_", "c", e13i_kc)]], e13i_prod)
  }
}
rm(e13i_f, e13i_kc, e13i_prod)

# τ del bloque de cada familia (regla A: umbral_calibracion es el del bloque, como frena e13d) y coeficientes del
# posterior puntual de producción (LPM y GLM: coef_post de e07b/e07g; SLS: los del lm de e07l, en tabla_ols)
e13i_tau <- vapply(e13i_familias, function(f) campo_contrato(e13i_c[[f]]$c08, "umbral_calibracion", paste("e08", f)), numeric(1))
e13i_tau_ok <- vapply(e13i_familias, function(f) {
  c8 <- e13i_c[[f]]$c08
  identical(c8$regla_nivel, "A") && identical(c8$umbral_calibracion, c8$umbral_calibracion_regla_A) &&
    is.finite(c8$umbral_calibracion) && c8$umbral_calibracion > 0 && c8$umbral_calibracion < 1
}, logical(1))
hard_stop(all(e13i_tau_ok),
          paste("e13i: contratos de e08 sin la regla del bloque o sin τ del bloque válido:", paste(e13i_familias[!e13i_tau_ok], collapse = ", ")),
          id = "F-13I-INSUMOS", valor = sum(!e13i_tau_ok), umbral = 0,
          metrica = "contratos de e08a/b/c con regla distinta de A o umbral_calibracion distinto del τ del bloque",
          universo = "contratos de e08a, e08b y e08c", n = length(e13i_familias))
e13i_coef_punto <- list(
  GLM = campo_contrato(e13i_c$GLM$c07b, "coef_post", "e07g"),
  LPM = campo_contrato(e13i_c$LPM$c07b, "coef_post", "e07b"),
  SLS = local({
    t <- campo_contrato(e13i_c$SLS$c07b, "tabla_ols", "e07l")
    setNames(as.numeric(t$estimate), as.character(t$term))
  }))
hard_stop(setequal(names(e13i_coef_punto$SLS), c("(Intercept)", e13i_c$SLS$c07b$vars_ols)) && !anyNA(e13i_coef_punto$SLS),
          "e13i: los coeficientes de tabla_ols de e07l no son el intercepto y vars_ols")
cat("τ del bloque:", paste(names(e13i_tau), sprintf("%.3f", e13i_tau), collapse = " | "), "\n")


# 📥 1. Universo de entrenamiento (réplica literal de e07a §1-§2) -----------------------------------------
cat("\n── 1. Universo de entrenamiento (como e07a) ──\n")
e13i_panel <- readRDS(PATH_06_THETA)
e13i_th <- readRDS(PATH_06_MODELO_HETERO)[[paste0("modelo_", MODELO_HETEROFACTOR)]]$theta_data
hard_stop(!is.null(e13i_th) && all(c("id_individuo_hist", "periodo_id") %in% names(e13i_th)),
          "e13i: el modelo del heterofactor no trae theta_data con sus claves")
e13i_th <- e13i_th %>%
  rename(theta_A_mA = any_of(c("theta_A", "thetaA", "theta_a")),
         theta_B_mA = any_of(c("theta_B", "thetaB", "theta_b"))) %>%
  select(id_individuo_hist, periodo_id, theta_A_mA, theta_B_mA)
e13i_panel <- e13i_panel %>%
  left_join(e13i_th, by = c("id_individuo_hist", "periodo_id"), relationship = "many-to-one")
rm(e13i_th); invisible(gc(verbose = FALSE))

e13i_vars <- c(VARS_META_LASSO, VARS_MODELO_LASSO)   # e07a §2a
e13i_faltan <- setdiff(e13i_vars, names(e13i_panel))
hard_stop(all(e13i_faltan %in% VARS_MODELO_NOMBRES_INEXISTENTES),
          paste("e13i: variables de la lista del modelo ausentes del panel:",
                paste(setdiff(e13i_faltan, VARS_MODELO_NOMBRES_INEXISTENTES), collapse = ", ")))
e13i_vars <- setdiff(e13i_vars, e13i_faltan)
rm(e13i_faltan)

e13i_train_raw <- e13i_panel %>%
  filter(
    condicion_actividad == "Ocupado",
    formalidad_empleo %in% c("Formal oficial", "Informal oficial"),
    periodo_id %in% TRIMESTRES_FORMALIDAD
  ) %>%
  select(all_of(e13i_vars)) %>%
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
rm(e13i_panel); invisible(gc(verbose = FALSE))

# e07a §2c: el mismo sorteo (particion_80_20, por observación, con la semilla y la huella de §12)
e13i_idx_train <- particion_80_20(e13i_train_raw$formalidad_bin, e13i_train_raw$codusu,
                             unidad = PARTICION_UNIDAD, prop = LASSO_PROP_ENTRENAMIENTO,
                             semilla = SEED_GLOBAL, huella_esperada = PARTICION_H_HUELLA,
                             n_test_esperado = PARTICION_H_N_TEST)
e13i_df_train <- e13i_train_raw[e13i_idx_train, ]
e13i_n_test <- nrow(e13i_train_raw) - length(e13i_idx_train)
rm(e13i_train_raw, e13i_idx_train); invisible(gc(verbose = FALSE))
e13i_df_recipe <- e13i_df_train %>% select(-pondera, -formalidad_empleo, -codusu)   # e07a §3
e13i_y   <- e13i_df_train$formalidad_bin
e13i_w_train   <- e13i_df_train$pondera / mean(e13i_df_train$pondera)
cat(sprintf("   Entrenamiento: %s filas | prueba: %s | hogares: %s\n", format(nrow(e13i_df_train), big.mark = "."),
            format(e13i_n_test, big.mark = "."), format(length(unique(e13i_df_train$codusu)), big.mark = ".")))

# e07a §3 (bake_matrix): la matriz de entrenamiento con la receta guardada de la familia
e13i_matriz_train <- function(receta) {
  X <- bake(receta, new_data = e13i_df_recipe, composition = "matrix")
  X[, colnames(X) != "formalidad_bin", drop = FALSE]
}


# 🔁 2. Réplicas del LASSO y del posterior del LPM y del SLS -------------------------------------------------
cat("\n── 2. Réplicas del LASSO y del posterior (LPM y SLS) ──\n")
e13i_fid <- data.frame(control = character(0), familia = character(0), valor = numeric(0), umbral = numeric(0),
                       ok = logical(0), stringsAsFactors = FALSE)
e13i_anota <- function(control, familia, valor, umbral, ok) {
  e13i_fid[nrow(e13i_fid) + 1L, ] <<- list(control, familia, as.numeric(valor), as.numeric(umbral), isTRUE(ok))
  cat(sprintf("   [%s] %-4s %-62s %s\n", if (isTRUE(ok)) "ok" else "NO", familia, control, format(valor, digits = 4)))
  isTRUE(ok)
}
# El posterior de cada familia sobre una matriz (lib/posterior_lineal.R)
e13i_posterior <- function(e13i_fam, X, y) if (e13i_fam == "LPM") lpm_ajustar(X, y) else sls_ajustar(X, y, SLS_MAX_ITER)

e13i_boot <- list()
for (e13i_fam in E13I_FAMILIAS_REGENERA) {
  cat(sprintf("\n   ▶ %s\n", e13i_fam))
  e13i_c07a <- e13i_c[[e13i_fam]]$c07a; e13i_c07b <- e13i_c[[e13i_fam]]$c07b
  e13i_X <- e13i_matriz_train(readRDS(e13i_rutas[[e13i_fam]]$receta))

  # Partición y matriz iguales a las de producción
  e13i_part <- c(n_train = nrow(e13i_X) == campo_contrato(e13i_c07a, "n_train", e13i_fam),
                 n_test = e13i_n_test == campo_contrato(e13i_c07a, "n_test", e13i_fam),
                 n_vars = ncol(e13i_X) == campo_contrato(e13i_c07a, "n_vars_candidatas", e13i_fam))
  hard_stop(all(e13i_part),
            paste("e13i:", e13i_fam, "- la partición o la matriz reconstruidas no son las de producción:",
                  paste(names(e13i_part)[!e13i_part], collapse = ", ")),
            id = "F-13I-PARTICION", valor = sum(!e13i_part), umbral = 0,
            metrica = paste0("n de entrenamiento, n de prueba y columnas de la matriz distintos del contrato de e07 (", e13i_fam, ")"),
            universo = "universo de entrenamiento (ocupados con formalidad observada en la ventana)", n = nrow(e13i_X))

  e13i_pf <- rep(1, ncol(e13i_X))
  e13i_pf[colnames(e13i_X) %in% c("theta_A_mA", "theta_B_mA")] <- 0
  e13i_lambda <- campo_contrato(e13i_c07a, "lambda_1se", e13i_fam)

  # (a) El posterior puntual con el procedimiento de las réplicas reproduce el de producción (columnas de la selección
  #     del LASSO en el orden de producción: |β| decreciente, vars_seleccionadas; el orden no cambia las predicciones
  #     ni el recorte, solo cuál columna colineal se declara aliasada, y así las aliasadas son las de e07b/e07l. En las
  #     réplicas, (b), el soporte va en el orden de la matriz)
  e13i_sel <- intersect(campo_contrato(e13i_c07a, "vars_seleccionadas", e13i_fam), colnames(e13i_X))
  e13i_pp  <- e13i_posterior(e13i_fam, e13i_X[, e13i_sel, drop = FALSE], e13i_y)
  e13i_ref <- e13i_coef_punto[[e13i_fam]]
  e13i_ali_ref <- as.character(e13i_c07b$vars_aliasadas)   # e07b y e07l: columnas sacadas antes de re-estimar (D-061)
  e13i_nm  <- setdiff(names(e13i_pp$coef), e13i_pp$aliasadas)
  e13i_ok_nm <- setequal(e13i_nm, names(e13i_ref)) && setequal(e13i_pp$aliasadas, e13i_ali_ref)
  e13i_dif <- if (e13i_ok_nm) max(abs(e13i_pp$coef[e13i_nm] - e13i_ref[e13i_nm])) else Inf
  e13i_anota("posterior puntual = producción: columnas y aliasadas", e13i_fam, as.numeric(e13i_ok_nm), 1, e13i_ok_nm)
  e13i_anota("posterior puntual = producción: máx |Δβ|", e13i_fam, e13i_dif, TOL_POST_BOOT_REPLICA, e13i_dif <= TOL_POST_BOOT_REPLICA)
  e13i_ok_sls <- TRUE
  if (e13i_fam == "SLS") {
    e13i_ok_sls <- isTRUE(e13i_pp$converged == isTRUE(e13i_c07b$converged)) && e13i_pp$n_final == e13i_c07b$n_final &&
      e13i_pp$n_iter == e13i_c07b$n_iteraciones
    e13i_anota("SLS puntual = e07l: convergencia, n final e iteraciones", e13i_fam, as.numeric(e13i_ok_sls), 1, e13i_ok_sls)
  }
  e13i_ok_post <- e13i_ok_nm && e13i_dif <= TOL_POST_BOOT_REPLICA && e13i_ok_sls
  hard_stop(e13i_ok_post,
            paste0("e13i: ", e13i_fam, " - el posterior de lib/posterior_lineal.R sobre toda la muestra de entrenamiento no reproduce el de ",
                   e13i_rutas[[e13i_fam]]$prod_07b, " (máx |Δβ| ", format(e13i_dif, digits = 3), ")"),
            id = "F-13I-POST-FIEL", valor = e13i_dif, umbral = TOL_POST_BOOT_REPLICA,
            metrica = paste0("máx |coeficiente del posterior puntual - el de ", e13i_rutas[[e13i_fam]]$prod_07b,
                             "| (columnas, aliasadas", if (e13i_fam == "SLS") ", convergencia, n final e iteraciones" else "", " iguales) (", e13i_fam, ")"),
            universo = "muestra de entrenamiento", n = nrow(e13i_X))
  rm(e13i_sel, e13i_pp, e13i_ref, e13i_ali_ref, e13i_nm, e13i_ok_nm, e13i_dif, e13i_ok_sls, e13i_ok_post)

  # (b) Las réplicas: el bucle de e07a §6 (por hogar, set.seed(i), glmnet gaussiano en λ.1se fija) y, en cada una,
  #     el posterior sobre su soporte. Un error del posterior queda en la fila (no se descarta en silencio, DP-10)
  e13i_idx_hogar <- split(seq_len(nrow(e13i_X)), e13i_df_train$codusu)
  hard_stop(sum(lengths(e13i_idx_hogar)) == nrow(e13i_X), "e13i: bootstrap por hogar: codusu con NA o desalineado con X_train")
  e13i_cl <- makeCluster(N_CORES)
  registerDoParallel(e13i_cl)
  # (las funciones del posterior viven en el entorno global: se exportan por nombre y no arrastran el del script)
  clusterExport(e13i_cl, c("e13i_X", "e13i_y", "e13i_w_train", "e13i_pf", "e13i_idx_hogar", "e13i_lambda", "e13i_fam",
                           "SLS_MAX_ITER", "lpm_ajustar", "sls_ajustar", ".matriz_posterior"),
                envir = environment())
  e13i_t0 <- Sys.time()
  e13i_res <- foreach(i = seq_len(LASSO_N_BOOT), .packages = "glmnet") %dopar% {
    set.seed(i)
    idx_b <- unlist(e13i_idx_hogar[sample(length(e13i_idx_hogar), replace = TRUE)], use.names = FALSE)
    X_b <- e13i_X[idx_b, ]
    y_b <- e13i_y[idx_b]
    w_b <- e13i_w_train[idx_b]
    fit_b <- glmnet(X_b, y_b, weights = w_b, alpha = 1, family = "gaussian",
                    penalty.factor = e13i_pf, lambda = e13i_lambda)
    coef_b <- as.vector(coef(fit_b, s = e13i_lambda))
    names(coef_b) <- rownames(coef(fit_b))
    sop <- setdiff(names(coef_b)[coef_b != 0], "(Intercept)")
    coef_p <- setNames(rep(NA_real_, length(coef_b)), names(coef_b))
    post <- tryCatch(if (e13i_fam == "LPM") lpm_ajustar(X_b[, sop, drop = FALSE], y_b) else
                       sls_ajustar(X_b[, sop, drop = FALSE], y_b, SLS_MAX_ITER),
                     error = function(e) e)
    if (inherits(post, "error"))
      return(list(replica = i, coef_lasso = coef_b, coef_post = coef_p, converged = FALSE, error = TRUE,
                  mensaje = conditionMessage(post), n_iter = NA_integer_, n_final = NA_integer_, n_coef_na = NA_integer_))
    coef_p[] <- 0
    coef_p[names(post$coef)] <- post$coef
    list(replica = i, coef_lasso = coef_b, coef_post = coef_p, converged = isTRUE(post$converged), error = FALSE,
         mensaje = NA_character_, n_iter = as.integer(post$n_iter), n_final = as.integer(post$n_final),
         n_coef_na = as.integer(post$n_coef_na))
  }
  stopCluster(e13i_cl)
  cat(sprintf("   %d réplicas en %.1f min\n", length(e13i_res), as.numeric(difftime(Sys.time(), e13i_t0, units = "mins"))))
  hard_stop(length(e13i_res) == LASSO_N_BOOT &&
              identical(vapply(e13i_res, function(r) as.integer(r$replica), integer(1)), seq_len(LASSO_N_BOOT)),
            paste("e13i:", e13i_fam, "- el bootstrap no devolvió todas las réplicas en orden"))

  # (c) Fidelidad de las réplicas del LASSO: boot_summary de e07a/e07k (seleccion_pct exacto; media y desvío de cada
  #     coeficiente con la tolerancia de punto flotante de DP-10)
  e13i_coef_lasso <- do.call(rbind, lapply(e13i_res, `[[`, "coef_lasso"))
  e13i_bs <- data.frame(variable          = colnames(e13i_coef_lasso),
                   seleccion_pct     = apply(e13i_coef_lasso, 2, function(x) mean(x != 0) * 100),
                   coef_media_global = apply(e13i_coef_lasso, 2, mean),
                   coef_sd           = apply(e13i_coef_lasso, 2, sd),
                   stringsAsFactors = FALSE, row.names = NULL)
  e13i_bs <- e13i_bs[e13i_bs$variable != "(Intercept)", ]
  e13i_ref_bs <- campo_contrato(e13i_c07a, "boot_summary", e13i_fam)
  e13i_j <- match(as.character(e13i_ref_bs$variable), e13i_bs$variable)
  e13i_ok_var <- !anyNA(e13i_j) && nrow(e13i_ref_bs) == nrow(e13i_bs)
  e13i_dsel <- if (e13i_ok_var) max(abs(e13i_bs$seleccion_pct[e13i_j] - e13i_ref_bs$seleccion_pct)) else Inf
  e13i_dmed <- if (e13i_ok_var) max(abs(e13i_bs$coef_media_global[e13i_j] - e13i_ref_bs$coef_media_global)) else Inf
  e13i_dsd  <- if (e13i_ok_var) max(abs(e13i_bs$coef_sd[e13i_j] - e13i_ref_bs$coef_sd)) else Inf
  e13i_anota("réplicas = boot_summary: variables", e13i_fam, as.numeric(e13i_ok_var), 1, e13i_ok_var)
  e13i_anota("réplicas = boot_summary: máx |Δ seleccion_pct|", e13i_fam, e13i_dsel, 0, e13i_dsel == 0)
  e13i_anota("réplicas = boot_summary: máx |Δ coef_media_global|", e13i_fam, e13i_dmed, TOL_POST_BOOT_REPLICA, e13i_dmed <= TOL_POST_BOOT_REPLICA)
  e13i_anota("réplicas = boot_summary: máx |Δ coef_sd|", e13i_fam, e13i_dsd, TOL_POST_BOOT_REPLICA, e13i_dsd <= TOL_POST_BOOT_REPLICA)
  e13i_ok_boot <- e13i_ok_var && e13i_dsel == 0 && e13i_dmed <= TOL_POST_BOOT_REPLICA && e13i_dsd <= TOL_POST_BOOT_REPLICA
  hard_stop(e13i_ok_boot,
            paste0("e13i: ", e13i_fam, " - las réplicas regeneradas del LASSO no reproducen boot_summary de ", e13i_rutas[[e13i_fam]]$prod_07a,
                   ": los índices del bootstrap no son los de producción y no se sigue (la alternativa, tocar e07a/e07k, es otra decisión)"),
            id = "F-13I-BOOT-FIEL", valor = max(e13i_dsel, e13i_dmed, e13i_dsd), umbral = TOL_POST_BOOT_REPLICA,
            metrica = paste0("máx |Δ| de seleccion_pct, coef_media_global y coef_sd de las réplicas regeneradas contra boot_summary de ",
                             e13i_rutas[[e13i_fam]]$prod_07a, " (", e13i_fam, ")"),
            universo = "réplicas bootstrap por hogar de la muestra de entrenamiento", n = LASSO_N_BOOT)

  e13i_coef_post <- do.call(rbind, lapply(e13i_res, `[[`, "coef_post"))
  colnames(e13i_coef_post) <- colnames(e13i_coef_lasso)
  e13i_rep <- data.frame(
    replica   = vapply(e13i_res, function(r) as.integer(r$replica), integer(1)),
    converged = vapply(e13i_res, function(r) isTRUE(r$converged), logical(1)),
    error     = vapply(e13i_res, function(r) isTRUE(r$error), logical(1)),
    mensaje_error = vapply(e13i_res, function(r) as.character(r$mensaje), character(1)),
    n_iter    = vapply(e13i_res, function(r) as.integer(r$n_iter), integer(1)),
    n_final   = vapply(e13i_res, function(r) as.integer(r$n_final), integer(1)),
    n_coef_na = vapply(e13i_res, function(r) as.integer(r$n_coef_na), integer(1)),
    stringsAsFactors = FALSE)
  hard_stop(!anyNA(e13i_coef_post[!e13i_rep$error, , drop = FALSE]),
            paste("e13i:", e13i_fam, "- réplicas del posterior sin error con coeficientes NA"))
  saveRDS(list(script = "e13i_replicas_familias.R", decision = "D-095", familia = e13i_fam,
               sufijo_modelo = SUFIJO_MODELO_FAMILIA[[e13i_fam]],
               ajuste = if (e13i_fam == "LPM") "posterior: MCO sin pesos (lpm_ajustar, como e07b) sobre el soporte del LASSO de cada réplica" else
                 "posterior: recorte iterativo κ̂γ (sls_ajustar, como e07l) sobre el soporte del LASSO de cada réplica",
               lambda_1se = e13i_lambda, n_boot = LASSO_N_BOOT, max_iter = if (e13i_fam == "SLS") SLS_MAX_ITER else NA_integer_,
               coef = e13i_coef_post,     # réplicas × coeficientes; cero fuera del soporte y en las aliasadas; NA en las filas con error
               replicas = e13i_rep),
          PATH_E13I_COEF_BOOT_POST(e13i_fam))
  cat(sprintf("   %s: réplicas que no convergieron %d | con error %d | con columnas aliasadas %d → %s\n", e13i_fam,
              sum(!e13i_rep$converged), sum(e13i_rep$error), sum(e13i_rep$n_coef_na > 0, na.rm = TRUE),
              basename(PATH_E13I_COEF_BOOT_POST(e13i_fam))))
  e13i_boot[[e13i_fam]] <- list(coef = e13i_coef_post, replicas = e13i_rep, lambda_1se = e13i_lambda)
  rm(e13i_c07a, e13i_c07b, e13i_X, e13i_pf, e13i_lambda, e13i_idx_hogar, e13i_cl, e13i_t0, e13i_res, e13i_coef_lasso, e13i_bs, e13i_ref_bs, e13i_j,
     e13i_ok_var, e13i_dsel, e13i_dmed, e13i_dsd, e13i_ok_boot, e13i_coef_post, e13i_rep)
  invisible(gc(verbose = FALSE))
}
rm(e13i_fam, e13i_df_train, e13i_df_recipe, e13i_y, e13i_w_train); invisible(gc(verbose = FALSE))

# Las del GLM: las de e07f (DP-10), con su estructura (como las lee e09d)
e13i_bp <- readRDS(PATH_07F_COEF_BOOT_POST)
hard_stop(identical(e13i_bp$sufijo_modelo, SUFIJO_MODELO_GLM) && is.matrix(e13i_bp$coef) && is.data.frame(e13i_bp$replicas) &&
            all(c("replica", "converged", "error", "n_coef_na") %in% names(e13i_bp$replicas)) &&
            nrow(e13i_bp$coef) == nrow(e13i_bp$replicas) &&
            identical(as.integer(e13i_bp$replicas$replica), seq_len(nrow(e13i_bp$coef))),
          "e13i: el bootstrap del posterior de e07f no tiene la estructura esperada")
e13i_boot$GLM <- list(coef = e13i_bp$coef,
                      replicas = data.frame(replica = as.integer(e13i_bp$replicas$replica),
                                            converged = e13i_bp$replicas$converged %in% TRUE,
                                            error = e13i_bp$replicas$error %in% TRUE,
                                            mensaje_error = as.character(e13i_bp$replicas$mensaje_error),
                                            n_iter = as.integer(e13i_bp$replicas$iter), n_final = NA_integer_,
                                            n_coef_na = as.integer(e13i_bp$replicas$n_coef_na), stringsAsFactors = FALSE),
                      lambda_1se = e13i_bp$lambda_1se)
rm(e13i_bp)

# Réplicas que no convergen: se excluyen de la varianza y se cuentan (DP-11; desvío n.º 5, punto 5)
e13i_no_conv <- vapply(e13i_familias, function(f) sum(!e13i_boot[[f]]$replicas$converged), integer(1))
for (e13i_f in e13i_familias) {
  control("A-13I-NO-CONV", e13i_no_conv[[e13i_f]], 0L, "<=",
          paste0("réplicas del posterior que no convergieron o dieron error, excluidas de la varianza (", e13i_f, ")"),
          "réplicas bootstrap del posterior", n = nrow(e13i_boot[[e13i_f]]$replicas))
  hard_stop(e13i_no_conv[[e13i_f]] <= POST_BOOT_MAX_NO_CONV,
            sprintf(paste("e13i: %s - %d réplicas del posterior no convergen (más que POST_BOOT_MAX_NO_CONV = %d); la solución",
                          "se busca dentro del posterior y se registra antes de seguir (DP-11, desvío n.º 5)"),
                    e13i_f, e13i_no_conv[[e13i_f]], POST_BOOT_MAX_NO_CONV))
}
rm(e13i_f)


# 📥 3. Bloque predicho en el panel consolidado ----------------------------------------------------------------
cat("\n── 3. Bloque predicho (panel consolidado) ──\n")
e13i_cf <- readRDS(PATH_02_PANEL_TAX)[, c(ID_VAR, "periodo_id", "condicion_formalidad")]
hard_stop(anyDuplicated(e13i_cf[, c(ID_VAR, "periodo_id")]) == 0, "e13i: panel 02 con claves duplicadas")
e13i_cf_clave <- paste(e13i_cf[[ID_VAR]], e13i_cf$periodo_id)
e13i_cf_val   <- as.character(e13i_cf$condicion_formalidad)
rm(e13i_cf); invisible(gc(verbose = FALSE))

e13i_recetas <- lapply(e13i_familias, function(f) readRDS(e13i_rutas[[f]]$receta))
names(e13i_recetas) <- e13i_familias
e13i_vars_receta <- unique(unlist(lapply(e13i_recetas, function(r) r$var_info$variable[r$var_info$role != "outcome"])))
e13i_vars_panel  <- unique(sub("^theta_([AB])_mA$", "theta_\\1", e13i_vars_receta))
e13i_col <- function(tipo, f) paste0(tipo, SUFIJO_MODELO_FAMILIA[[f]], "_pea")
e13i_cols_prob  <- vapply(e13i_familias, function(f) e13i_col("prob_formal_", f), character(1))
e13i_cols_clase <- vapply(e13i_familias, function(f) e13i_col("formalidad_clase_cal_", f), character(1))
e13i_col_origen <- e13i_col("origen_hibrida_", "GLM")
e13i_cols <- unique(c(ID_VAR, "periodo_id", "condicion_actividad", "pondera", e13i_cols_prob, e13i_cols_clase,
                      e13i_col_origen, e13i_vars_panel))

e13i_pn <- readRDS(PATH_08_PANEL_CONSOLIDADO)
e13i_faltan <- setdiff(e13i_cols, names(e13i_pn))
hard_stop(!length(e13i_faltan), paste("e13i: al panel consolidado le faltan:", paste(e13i_faltan, collapse = ", ")))
e13i_pn <- as.data.frame(e13i_pn)
e13i_pn <- e13i_pn[e13i_pn$condicion_actividad %in% "Ocupado" & !is.na(e13i_pn[[e13i_cols_prob[["GLM"]]]]), e13i_cols]
invisible(gc(verbose = FALSE))
hard_stop(anyDuplicated(paste(e13i_pn[[ID_VAR]], e13i_pn$periodo_id)) == 0, "e13i: panel consolidado con claves duplicadas")
e13i_pn$cf     <- e13i_cf_val[match(paste(e13i_pn[[ID_VAR]], e13i_pn$periodo_id), e13i_cf_clave)]
e13i_pn$bloque <- bloque_predicho(e13i_pn$cf)
rm(e13i_cf_clave, e13i_cf_val); invisible(gc(verbose = FALSE))

# F-13I-BLOQUE: las tres familias predicen las mismas filas, y en los trimestres históricos el bloque es el origen
# «modelo» de la híbrida (la serie que R0 publica; regla A: medida vieja donde condicion_formalidad la tiene)
e13i_hist <- e13i_pn$periodo_id %in% TRIMESTRES_SERIE_MODELO
e13i_n_sin_prob <- sum(is.na(e13i_pn[[e13i_cols_prob[["LPM"]]]]) | is.na(e13i_pn[[e13i_cols_prob[["SLS"]]]]))
e13i_n_dist_org <- sum(xor(e13i_pn$bloque[e13i_hist], as.character(e13i_pn[[e13i_col_origen]][e13i_hist]) %in% "modelo"))
hard_stop(e13i_n_sin_prob == 0L && e13i_n_dist_org == 0L,
          sprintf("e13i: %d ocupados con probabilidad del GLM sin la del LPM o del SLS, %d filas históricas donde el bloque no es el origen «modelo»",
                  e13i_n_sin_prob, e13i_n_dist_org),
          id = "F-13I-BLOQUE", valor = e13i_n_sin_prob + e13i_n_dist_org, umbral = 0,
          metrica = "ocupados sin probabilidad de las tres familias + filas de TRIMESTRES_SERIE_MODELO con bloque distinto del origen «modelo» de la híbrida",
          universo = "ocupados con probabilidad del GLM en el panel consolidado", n = nrow(e13i_pn))
rm(e13i_hist, e13i_n_sin_prob, e13i_n_dist_org)

e13i_blq <- e13i_pn[e13i_pn$bloque, , drop = FALSE]
rm(e13i_pn); invisible(gc(verbose = FALSE))
e13i_periodos <- sort(unique(e13i_blq$periodo_id))
hard_stop(identical(e13i_periodos, TRIMESTRES_PANEL), "e13i: el bloque predicho no tiene filas en todos los trimestres del panel")
e13i_q  <- match(e13i_blq$periodo_id, e13i_periodos)
e13i_w  <- e13i_blq$pondera
hard_stop(!anyNA(e13i_w), "e13i: ponderadores NA en el bloque")
e13i_Wq <- as.vector(rowsum(e13i_w, e13i_q, reorder = TRUE))
cat(sprintf("   Bloque: %s filas en %d trimestres\n", format(nrow(e13i_blq), big.mark = "."), length(e13i_periodos)))

# Camino de producción de e08 §5a a §5g (el de e09d con el posterior): lugar_nacimiento recodificado, θ con el nombre
# de la receta, «No aplica» → NA, resultado vacío, variables de la receta, bake
e13i_feat <- e13i_blq[, intersect(e13i_vars_panel, names(e13i_blq)), drop = FALSE]
if ("lugar_nacimiento" %in% names(e13i_feat))
  e13i_feat$lugar_nacimiento <- case_when(
    e13i_feat$lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
    e13i_feat$lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
    e13i_feat$lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
    TRUE ~ e13i_feat$lugar_nacimiento)
names(e13i_feat)[names(e13i_feat) == "theta_A"] <- "theta_A_mA"
names(e13i_feat)[names(e13i_feat) == "theta_B"] <- "theta_B_mA"
for (e13i_v in names(e13i_feat)) if (is.character(e13i_feat[[e13i_v]])) e13i_feat[[e13i_v]][e13i_feat[[e13i_v]] %in% LABELS_NO_APLICA] <- NA_character_
e13i_feat$formalidad_bin <- NA_real_
rm(e13i_v)

# Tasa del bloque por trimestre (proporción) de una clase 0/1
e13i_tasa_q <- function(clase) as.vector(rowsum(e13i_w * clase, e13i_q, reorder = TRUE)) / e13i_Wq

e13i_tasas <- list(); e13i_resumen <- list()
for (e13i_f in e13i_familias) {
  cat(sprintf("   ▶ %s: matriz del bloque y réplicas\n", e13i_f))
  e13i_r <- e13i_recetas[[e13i_f]]
  e13i_vr <- e13i_r$var_info$variable
  hard_stop(all(e13i_vr %in% names(e13i_feat)), paste("e13i:", e13i_f, "- variables de la receta ausentes del bloque:",
                                            paste(setdiff(e13i_vr, names(e13i_feat)), collapse = ", ")))
  e13i_X_blq <- bake(e13i_r, new_data = e13i_feat[, e13i_vr, drop = FALSE])
  e13i_X_blq <- as.matrix(e13i_X_blq[, setdiff(names(e13i_X_blq), "formalidad_bin"), drop = FALSE])
  hard_stop(nrow(e13i_X_blq) == nrow(e13i_blq) && !anyNA(e13i_X_blq), paste("e13i:", e13i_f, "- la matriz del bloque tiene faltantes o no tiene sus filas"))

  # Punto: la probabilidad del panel fila por fila (TOL_FID_PROB, como e09d) y la clase con el τ del bloque
  e13i_recorte <- function(p) if (e13i_link[[e13i_f]] == "gaussian") pmax(0, pmin(1, p)) else p
  e13i_p_hat <- e13i_recorte(predecir_posterior(e13i_X_blq, e13i_coef_punto[[e13i_f]], e13i_link[[e13i_f]]))
  e13i_d_p   <- max(abs(e13i_p_hat - e13i_blq[[e13i_cols_prob[[e13i_f]]]]))
  e13i_n_cl  <- sum((e13i_p_hat >= e13i_tau[[e13i_f]]) != (as.character(e13i_blq[[e13i_cols_clase[[e13i_f]]]]) %in% "Formal"))
  e13i_anota("probabilidad puntual del bloque = panel: máx |Δ|", e13i_f, e13i_d_p, TOL_FID_PROB, e13i_d_p <= TOL_FID_PROB)
  e13i_anota("clase con el τ del bloque = formalidad_clase_cal: filas distintas", e13i_f, e13i_n_cl, 0, e13i_n_cl == 0L)
  hard_stop(e13i_d_p <= TOL_FID_PROB && e13i_n_cl == 0L,
            sprintf("e13i: %s - el posterior puntual no reproduce el panel consolidado en el bloque (máx |Δp| %.3g, clases distintas %d)",
                    e13i_f, e13i_d_p, e13i_n_cl),
            id = "F-13I-PRED-FIEL", valor = e13i_d_p, umbral = TOL_FID_PROB,
            metrica = paste0("máx |probabilidad del posterior puntual - ", e13i_cols_prob[[e13i_f]], "| (y 0 clases distintas con el τ del bloque) (", e13i_f, ")"),
            universo = "bloque predicho, ocupados con probabilidad, 37 trimestres", n = nrow(e13i_X_blq))
  e13i_tasa_punto <- e13i_tasa_q(as.numeric(e13i_p_hat >= e13i_tau[[e13i_f]]))
  e13i_tasa_panel <- e13i_tasa_q(as.numeric(as.character(e13i_blq[[e13i_cols_clase[[e13i_f]]]]) %in% "Formal"))
  e13i_d_t <- max(abs(e13i_tasa_punto - e13i_tasa_panel))
  hard_stop(e13i_d_t <= E13J_TOL_FM,
            sprintf("e13i: %s - la tasa puntual del bloque no reproduce la de la clase del panel (máx |Δ| %.3g)", e13i_f, e13i_d_t),
            id = "F-13I-PRED-FIEL", valor = e13i_d_t, umbral = E13J_TOL_FM,
            metrica = paste0("máx |tasa del bloque por trimestre con el posterior puntual - con formalidad_clase_cal del panel| (", e13i_f, ")"),
            universo = "bloque predicho por trimestre, 37 trimestres", n = length(e13i_periodos))

  # Réplicas: las que tienen coeficientes (sin error); la varianza, con las que convergieron
  e13i_b <- e13i_boot[[e13i_f]]
  e13i_con_coef <- which(!e13i_b$replicas$error)
  e13i_tasas_r <- vapply(e13i_con_coef, function(k) {
    e13i_tasa_q(as.numeric(e13i_recorte(predecir_posterior(e13i_X_blq, e13i_b$coef[k, ], e13i_link[[e13i_f]])) >= e13i_tau[[e13i_f]]))
  }, numeric(length(e13i_periodos)))
  if (is.null(dim(e13i_tasas_r))) e13i_tasas_r <- matrix(e13i_tasas_r, nrow = length(e13i_periodos))
  dimnames(e13i_tasas_r) <- list(e13i_periodos, paste0("r", e13i_b$replicas$replica[e13i_con_coef]))
  e13i_usadas <- e13i_b$replicas$converged[e13i_con_coef]
  e13i_tr_u <- e13i_tasas_r[, e13i_usadas, drop = FALSE]
  e13i_tasas[[e13i_f]] <- e13i_tasas_r
  e13i_resumen[[e13i_f]] <- data.frame(
    familia = e13i_f, periodo_id = e13i_periodos, serie_modelo = e13i_periodos %in% TRIMESTRES_SERIE_MODELO,
    n = as.vector(table(factor(e13i_q, levels = seq_along(e13i_periodos)))), peso = e13i_Wq, tau = e13i_tau[[e13i_f]],
    tasa_punto = e13i_tasa_punto, tasa_media = rowMeans(e13i_tr_u), tasa_sd = apply(e13i_tr_u, 1, sd), var = apply(e13i_tr_u, 1, var),
    n_replicas = ncol(e13i_tr_u), stringsAsFactors = FALSE, row.names = NULL)
  rm(e13i_r, e13i_vr, e13i_X_blq, e13i_recorte, e13i_p_hat, e13i_d_p, e13i_n_cl, e13i_tasa_punto, e13i_tasa_panel, e13i_d_t, e13i_b, e13i_con_coef, e13i_tasas_r, e13i_usadas, e13i_tr_u)
  invisible(gc(verbose = FALSE))
}
rm(e13i_f, e13i_feat)
e13i_resumen <- do.call(rbind, e13i_resumen); rownames(e13i_resumen) <- NULL


# ⚖️ 4. var_f y pesos de la R4 ---------------------------------------------------------------------------------
cat("\n── 4. Varianza de la tasa del bloque y pesos de la R4 ──\n")
e13i_var <- do.call(rbind, lapply(e13i_familias, function(f) {
  d <- e13i_resumen[e13i_resumen$familia == f & e13i_resumen$serie_modelo, ]
  data.frame(familia = f, n_trim = nrow(d), var_media = mean(d$var), sd_media_pp = 100 * mean(d$tasa_sd),
             sd_rms_pp = 100 * sqrt(mean(d$var)), var_min = min(d$var), var_max = max(d$var),
             n_replicas = d$n_replicas[1], stringsAsFactors = FALSE)
}))
hard_stop(all(is.finite(e13i_var$var_media)) && all(e13i_var$var_media > 0) && all(e13i_var$n_trim == length(TRIMESTRES_SERIE_MODELO)),
          "e13i: una varianza media del bloque no es positiva y finita, o no cubre TRIMESTRES_SERIE_MODELO")
e13i_pesos <- setNames((1 / e13i_var$var_media) / sum(1 / e13i_var$var_media), e13i_var$familia)
e13i_var$peso_ivw <- unname(e13i_pesos[e13i_var$familia])
print(e13i_var, row.names = FALSE, digits = 4)
for (e13i_f in e13i_familias) {
  informe("I-13I-VAR", 1e4 * e13i_var$var_media[e13i_var$familia == e13i_f],
          paste0("varianza bootstrap media de la tasa trimestral del bloque, en pp² (", e13i_f, ")"),
          "bloque predicho, TRIMESTRES_SERIE_MODELO", n = length(TRIMESTRES_SERIE_MODELO))
  informe("I-13I-PESO", e13i_pesos[[e13i_f]], paste0("peso de la familia en la R4 (varianza inversa) (", e13i_f, ")"),
          "bloque predicho, TRIMESTRES_SERIE_MODELO", n = length(TRIMESTRES_SERIE_MODELO))
}
rm(e13i_f)


# 📦 5. Contrato ---------------------------------------------------------------------------------------------
hard_stop(all(e13i_fid$ok), "e13i: quedó un control de fidelidad en NO (la tabla está arriba)")
e13i_replicas <- do.call(rbind, lapply(e13i_familias, function(f) cbind(familia = f, e13i_boot[[f]]$replicas,
                                                                        stringsAsFactors = FALSE)))
e13i_contrato <- list(
  script            = "e13i_replicas_familias.R",
  fecha             = Sys.time(),
  decision          = "D-095",
  protocolo         = "docs/placebo/PROTOCOLO.md §10, desvío n.º 3 (aprobado el 1/12/2026)",
  ajuste_proyeccion = AJUSTE_PROYECCION,
  regla_nivel       = REGLA_NIVEL,
  familias          = e13i_familias,
  sufijos           = SUFIJO_MODELO_FAMILIA[e13i_familias],
  umbrales          = e13i_tau,                    # τ del bloque de cada familia (fijo entre réplicas)
  n_boot            = LASSO_N_BOOT,
  lambda_1se        = vapply(e13i_familias, function(f) e13i_boot[[f]]$lambda_1se, numeric(1)),
  fidelidad         = e13i_fid,
  replicas          = e13i_replicas,               # por familia y réplica: converged, error, iteraciones, n final, aliasadas
  n_no_convergio    = e13i_no_conv,
  tasa_bloque       = e13i_resumen,                # familia × trimestre: punto, media, sd y varianza entre réplicas usadas
  tasas_replicas    = e13i_tasas,                  # familia: trimestres × réplicas con coeficientes (proporción)
  varianza          = e13i_var,                    # var_f en TRIMESTRES_SERIE_MODELO y el peso de la R4
  pesos_ivw         = e13i_pesos,
  trimestres_varianza = TRIMESTRES_SERIE_MODELO,
  archivos_replicas = vapply(E13I_FAMILIAS_REGENERA, function(f) basename(PATH_E13I_COEF_BOOT_POST(f)), character(1)),
  nota = paste("Réplicas del posterior del LPM y del SLS regeneradas sin tocar e07a/e07k (fidelidad contra boot_summary);",
               "las del GLM son las de e07f (DP-10). Varianza de la tasa del bloque con τ fijo y el posterior reestimado en",
               "cada réplica, como e09d: no ve la incertidumbre del umbral; los pesos ignoran la covarianza entre familias.",
               "Las réplicas que no convergen se excluyen de la varianza y se cuentan (DP-11).")
)
saveRDS(e13i_contrato, PATH_E13I_CONTRATO)
cat(sprintf("\nContrato: %s | pesos R4: %s\n", basename(PATH_E13I_CONTRATO),
            paste(names(e13i_pesos), sprintf("%.3f", e13i_pesos), collapse = " | ")))
cat(sprintf("Tiempo: %.1f min\n", (proc.time() - t_inicio)[["elapsed"]] / 60))
