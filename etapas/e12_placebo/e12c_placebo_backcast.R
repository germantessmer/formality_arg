# 🌟 e12c_placebo_backcast.R 🌟 ####
# OBJETIVO:
#    Pseudo-retropredicción de UN target placebo (PROTOCOLO.md, secciones 4.4-4.5, 5,
#    6 y 7): aplica los modelos e12b (con θ / sin θ) a los ocupados de los 36 trimestres,
#    arma las series por lectura (total / no asalariados / pseudo-híbrida), y calcula
#    métricas de niveles, tendencias, horizonte y correlatos; benchmarks ingenuos N1 y
#    N2 con skill; y bandas bootstrap (solo target principal, análogas a e09d).
#    Modo "fidelidad": con el modelo y el recipe de PRODUCCIÓN reproduce, fila por
#    fila, la probabilidad que e08b_backcasting_GLM.R guardó en el panel para los
#    Observados de la ventana y de los trimestres posteriores (TRIMESTRES_VALIDACION,
#    el universo de comp_por_trimestre de c08), y las tasas/AUC/MAE de c08. Los
#    observados anteriores a la ventana (TRIMESTRES_PREVIOS, D-098) se excluyen y se
#    cuentan en el contrato. Si no reproduce, frena; sin fidelidad aprobada no se
#    corre ningún placebo (misma regla que e12b).
#    Desvío n.º 4 del protocolo (D-093, D-100 DD-10): (1) τ por lectura: `total` clasifica
#    con umbral_calibracion_ocupados de e12b (todos los ocupados con θ) y las lecturas del
#    bloque con umbral_calibracion (el de la regla vigente: con la regla del bloque, el del
#    bloque no asalariado); las bandas clasifican cada réplica con los dos. (2) Marca
#    serie_modelo (periodo_id en TRIMESTRES_SERIE_MODELO) en ocup, series, horizonte, naive y
#    bandas: los históricos de las métricas, el skill, los correlatos y la cobertura son los
#    marcados (en_muestra()). h conserva su definición (distancia a la ventana); el contrato
#    lleva h_min_historico y h_max_historico. Con la regla B nada de esto cambia un valor.
#    (3) En la fidelidad, con la regla del bloque las tasas se comparan sobre el bloque,
#    como comp_por_trimestre de metricas_calibracion de c08 (DD-6).
#    D-105 (DP-13, desvío n.º 5), solo con AJUSTE_PROYECCION "posterior": prob_<v> es la del posterior
#    (coef_post del modelo de e12b; en fidelidad, coef_post de e07g, y el control fila por fila contra el
#    panel 08 verifica el posterior), clasificada con los τ del posterior; el chequeo interno compara con
#    auc_post_test. Las bandas re-estiman el posterior en cada réplica (las que no convergen se excluyen,
#    se cuentan y frenan por encima de POST_BOOT_MAX_NO_CONV). La probabilidad del LASSO queda en
#    prob_<v>_penalizado y su lectura en robustez_penalizado (series, métricas, skill, sin bandas, con
#    los τ del LASSO). Con "penalizado" todas las salidas quedan como estaban (DP-3).
#    D-095 (desvío n.º 3 del protocolo, aprobado el 1/12/2026): bucle interno por familia, FAMILIAS_PLACEBO (config
#    §12; por defecto solo el GLM, con su código y sus salidas de siempre, byte a byte). El LPM y el SLS leen los
#    modelos de e12b de su familia, su panel 08 (LPM: PATH_08_PANEL_LPM; SLS: PATH_08_PANEL_SLS) y, en la fidelidad,
#    la receta, el LASSO, el posterior y el contrato de producción de su familia (e07a/e07b/e08a y e07k/e07l/e08c);
#    su probabilidad es la lineal del posterior recortada a [0, 1], como pred_clip de e08a/e08c. Solo con el ajuste
#    posterior. Salidas con el sufijo de la familia (PATH_E12C_*(..., sufijo)).
#
# USO (D-071): el runner lo ejecuta con source(), sin argumentos. Recorre
#    TARGETS_CORRIDA_PLACEBO: primero "fidelidad" y después los tres targets; cada
#    target es una llamada a correr_target_e12c(). Sin fidelidad aprobada no se corre
#    ningún target. Sin paralelismo: predicción por chunks de trimestre (RAM baja,
#    determinístico).
#
# INPUTS (solo lectura):
#    - PATH_08_PANEL_GLM                  → panel consolidado: X, θ, tipo_estimacion_pea,
#                                           prob de producción (modo fidelidad)
#    - PATH_02_PANEL_TAX                  → condicion_formalidad (bloque de la híbrida, e08k)
#    - PATH_06_MODELO_HETERO              → theta_data del Modelo A (aserción de θ)
#    - PATH_E12A_TARGETS                   → Y binarizada (e12a)
#    - PATH_E12B_MODELO(target, variante)  → cv_fit + recipe + umbrales + claves_test
#    - PATH_E12B_CONTRATO(target)          → auc_test de referencia (chequeo interno)
#    - PATH_E12B_COEF_BOOT(target)         → matriz bootstrap (solo principal)
#    - PATH_07_MODELO_GLM, PATH_07_RECIPE_GLM, PATH_08_CONTRATO_GLM → modo fidelidad
#
# OUTPUTS (prefijo e12c, D-022; carpetas estándar de rdos/):
#    - PATH_E12C_PRED(target)     → predicciones a nivel individual (36 trimestres)
#    - PATH_E12C_CONTRATO(target) → series, métricas, horizonte, correlatos, skill, bandas
#
# QUÉ REPLICA DE PRODUCCIÓN:
#    - e08b §5a/§5g/§6: recodificación de lugar_nacimiento, bake con recipe entrenado,
#      predict(cv_fit, s = "lambda.1se", type = "response"). En modo fidelidad también
#      §5d (labels "No aplica" → NA); en modo placebo NO, porque e12b entrenó sin ella.
#    - e08b §10 / e09d §4: clasificación con el umbral de calibración (desde D-100, el
#      calibrado sobre el universo de cada lectura: desvío n.º 4).
#    - e08k §3: bloque predicho de la híbrida = condicion_formalidad ∉ {Formal, No formal}.
#    - e09d §5-6: bandas desde la matriz bootstrap (logit inverso, umbral cal, cuantiles).
#
# TIEMPO ESTIMADO: ~5-10 min por target | RAM: pico ~3 GB al cargar el panel 08

# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(pROC)
  library(recipes)
})

# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")
source(here::here("lib", "posterior.R"), encoding = "UTF-8")   # D-105: predecir_posterior(), verificar_ajuste()

# ⌛ Inicio contador de tiempo -------------------------------------------------
t_inicio <- proc.time()

# Lectura de artefactos: freno con mensaje si falta el archivo; los campos de los
# contratos se leen con campo_contrato() (lib/validaciones.R, D-066).
leer_rds <- function(path) {
  hard_stop(file.exists(path), paste0("Archivo no encontrado: ", path))
  readRDS(path)
}

# D-105 (DP-1, DP-13): el ajuste que proyecta; toda rama nueva va bajo esta condición (DP-3)
E12C_POST <- AJUSTE_PROYECCION == "posterior"

MODOS_VALIDOS <- c(MODO_FIDELIDAD_PLACEBO, names(TARGETS_PLACEBO))
hard_stop(all(TARGETS_CORRIDA_PLACEBO %in% MODOS_VALIDOS) && TARGETS_CORRIDA_PLACEBO[1] == MODO_FIDELIDAD_PLACEBO,
          "TARGETS_CORRIDA_PLACEBO debe empezar por el modo fidelidad y contener solo targets del protocolo.")

# D-095 (desvío n.º 3): lo que depende de la familia. Con el GLM son exactamente las rutas, los productores y el
# enlace de siempre; el LPM y el SLS leen los de su familia. `sfx` se agrega a los textos de los controles y los
# informes de las otras familias (con el GLM es vacío: sus filas de controles no cambian).
e12c_familia <- function(familia) {
  switch(familia,
    GLM = list(familia = "GLM", sufijo = SUFIJO_MODELO_GLM, sfx = "", enlace = "binomial",
               path_panel = PATH_08_PANEL_GLM, path_08 = PATH_08_CONTRATO_GLM, prod_08 = "e08b",
               path_modelo = PATH_07_MODELO_GLM, path_receta = PATH_07_RECIPE_GLM,
               path_07b = PATH_07B_CONTRATO_GLM, prod_07b = "e07g"),
    LPM = list(familia = "LPM", sufijo = SUFIJO_MODELO_LPM, sfx = " (familia LPM)", enlace = "gaussian",
               path_panel = PATH_08_PANEL_LPM, path_08 = PATH_08_CONTRATO_LPM, prod_08 = "e08a",
               path_modelo = PATH_07_MODELO_LASSO, path_receta = PATH_07_RECIPE_LASSO,
               path_07b = PATH_07B_CONTRATO, prod_07b = "e07b"),
    SLS = list(familia = "SLS", sufijo = SUFIJO_MODELO_SLS, sfx = " (familia SLS)", enlace = "gaussian",
               path_panel = PATH_08_PANEL_SLS, path_08 = PATH_08_CONTRATO_SLS, prod_08 = "e08c",
               path_modelo = PATH_07_MODELO_SLS, path_receta = PATH_07_RECIPE_SLS,
               path_07b = PATH_07B_CONTRATO_SLS, prod_07b = "e07l"),
    stop("e12c: familia desconocida '", familia, "'", call. = FALSE))
}

# Un target por llamada: el cuerpo es el del script 11c del paper (docs/placebo/original_paper/),
# sin re-indentar para que el diff contra el original sea legible.
# D-095: FAMILIA elige la familia (por defecto el GLM, el de siempre)
# D-111/D-123 (placebo inverso): ventana, exigir_fidelidad, sufijo_ventana y dir_controles como en e12b, con los
# valores canónicos por defecto. guardar_draws = TRUE suma a bandas las tasas de cada réplica de la lectura
# no_asal_hibrida (bandas$draws), para el IC95 de C de e13n; por defecto no se guarda nada nuevo.
correr_target_e12c <- function(TARGET_RUN, FAMILIA = "GLM", ventana = TRIMESTRES_FORMALIDAD,
                               exigir_fidelidad = TRUE, sufijo_ventana = "", dir_controles = NULL,
                               guardar_draws = FALSE) {

if (!is.null(dir_controles)) DIR_CONTROLES <- dir_controles   # lo lee .dir_controles() (lib/validaciones.R)
E12C_FAM <- e12c_familia(FAMILIA)
E12C_FAM$sufijo <- paste0(E12C_FAM$sufijo, sufijo_ventana)
# D-095: el LPM y el SLS entran al placebo con el desvío n.º 3, que los fija con el ajuste posterior
hard_stop(FAMILIA == "GLM" || E12C_POST,
          paste0("e12c: el placebo del ", FAMILIA, " corre solo con el ajuste posterior (desvío n.º 3 del protocolo, D-095)"))

ES_FIDELIDAD  <- TARGET_RUN == MODO_FIDELIDAD_PLACEBO
VARIANTE_PROD <- "produccion"
VARIANTES     <- if (ES_FIDELIDAD) VARIANTE_PROD else VARIANTES_PLACEBO
VARIANTE_BOOT <- VARIANTES_PLACEBO[1]   # e12b bootstrapeó la variante con θ
HACER_BANDAS  <- !ES_FIDELIDAD && TARGET_RUN %in% TARGETS_BOOT_PLACEBO
CLAVES        <- c("id_individuo_hist", "periodo_id")
COL_TIPO_PEA  <- "tipo_estimacion_pea"
COL_PROB_PROD <- paste0("prob_formal_", e12c_familia(FAMILIA)$sufijo, "_pea")   # e08b §10 (nombre dinámico; D-095: el de la familia). D-111: sin sufijo_ventana, que no existe en el panel 08
COL_PROB      <- function(v) paste0("prob_", v)
# D-105 (DP-13, desvío n.º 5 punto 6): con el posterior, la probabilidad del LASSO va como robustez en los
# targets (no en fidelidad), en prob_<v>_penalizado
e12c_con_pen  <- E12C_POST && !ES_FIDELIDAD
e12c_col_pen  <- function(v) paste0(COL_PROB(v), "_penalizado")

cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  🚀 SCRIPT e12c — BACKCAST PLACEBO | target: %s%s\n", TARGET_RUN, E12C_FAM$sfx))
cat("═══════════════════════════════════════════════════════════════════\n")

fmt_n <- function(x) format(x, big.mark = ".", decimal.mark = ",")
wmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  if (!any(ok)) return(NA_real_)
  weighted.mean(x[ok], w[ok])
}
# AUC con clases fijas: un AUC < 0,5 se ve como tal (no se invierte la dirección)
auc_fijo <- function(y, p) {
  if (length(unique(y)) < 2) return(NA_real_)
  as.numeric(auc(roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)))
}

set.seed(SEED_GLOBAL)


# 🪫 1. Condición previa y modelos ----------------------------------------------
cat("\n── 1. Modelos y condición previa ───────────────────────────────────\n")

if (ES_FIDELIDAD) {
  c08 <- leer_rds(E12C_FAM$path_08)               # D-095: con el GLM, PATH_08_CONTRATO_GLM,
  recipe_prod <- leer_rds(E12C_FAM$path_receta)   #   PATH_07_RECIPE_GLM y PATH_07_MODELO_GLM
  modelos <- setNames(list(list(
    cv_fit             = leer_rds(E12C_FAM$path_modelo),
    recipe_prepped     = recipe_prod,
    x_vars             = recipe_prod$var_info$variable[recipe_prod$var_info$role == "predictor"],
    umbral_calibracion = campo_contrato(c08, "umbral_calibracion"),
    umbral_youden      = campo_contrato(c08, "umbral_youden"),
    # D-100 (DD-10): el τ de todos los ocupados de producción (la regla B) y el universo de cada τ
    umbral_calibracion_ocupados = campo_contrato(c08, "umbral_calibracion_regla_B"),
    universo_tau       = list(calibracion = campo_contrato(campo_contrato(c08, "calibracion_tau"), "poblacion"),
                              calibracion_ocupados = "ocupados")
  )), VARIANTE_PROD)
  rm(recipe_prod)
  verificar_ajuste(c08, E12C_FAM$prod_08)   # D-105 (DP-4): F-AJUSTE-COHERENTE (con el GLM, "e08b")
  # D-105 (DP-13): con el posterior, la fidelidad predice con coef_post de e07g, el mismo que usa e08b
  # D-095: el LPM con coef_post de e07b (el de e08a); el SLS con los coeficientes del lm de e07l (tabla_ols), el que
  # predice e08c (e07l no está en CONTRATOS_AJUSTE: el SLS proyecta siempre con su posterior)
  if (E12C_POST) {
    e12c_c07g <- leer_rds(E12C_FAM$path_07b)
    if (FAMILIA == "SLS") {
      e12c_tols <- campo_contrato(e12c_c07g, "tabla_ols")
      modelos[[VARIANTE_PROD]]$coef_post <- setNames(as.numeric(e12c_tols$estimate), as.character(e12c_tols$term))
      rm(e12c_tols)
    } else {
    verificar_ajuste(e12c_c07g, E12C_FAM$prod_07b)
    modelos[[VARIANTE_PROD]]$coef_post <- campo_contrato(e12c_c07g, "coef_post")
    }
    rm(e12c_c07g)
  }
  hard_stop(!is.na(modelos[[VARIANTE_PROD]]$umbral_calibracion), "c08 sin umbral_calibracion.")
  cat(sprintf("   Producción: %d predictores | umbral cal %.4f\n",
              length(modelos[[VARIANTE_PROD]]$x_vars), modelos[[VARIANTE_PROD]]$umbral_calibracion))
} else {
  if (!exigir_fidelidad) cat("   [D-111] Fidelidad de e12c no exigida (ventana fuera del rediseño)\n")
  if (exigir_fidelidad) {
  path_fid <- PATH_E12C_CONTRATO(MODO_FIDELIDAD_PLACEBO, E12C_FAM$sufijo)   # D-095: la fidelidad de la familia
  hard_stop(file.exists(path_fid),
            "Falta el contrato de fidelidad de e12c. Correr primero: e12c fidelidad")
  e12c_c_fid <- leer_rds(path_fid)
  verificar_ajuste(e12c_c_fid, "e12c")   # D-105 (DP-4): la fidelidad se hizo con el mismo ajuste
  hard_stop(isTRUE(e12c_c_fid$fidelidad$reproduce),
            "El test de fidelidad de e12c NO reprodujo e08b/c08. No se corre ningún placebo.")
  rm(e12c_c_fid)
  cat("   [✅] Test de fidelidad de e12c aprobado\n")
  }

  c12b    <- leer_rds(PATH_E12B_CONTRATO(TARGET_RUN, E12C_FAM$sufijo))
  verificar_ajuste(c12b, "e12b")   # D-105 (DP-4): F-AJUSTE-COHERENTE
  modelos <- setNames(lapply(VARIANTES, function(v) leer_rds(PATH_E12B_MODELO(TARGET_RUN, v, E12C_FAM$sufijo))),
                      VARIANTES)
  for (v in VARIANTES) {
    # D-100 (DD-10): umbral_calibracion_ocupados (lectura total) y universo_tau entran en la lista;
    # un modelo de e12b anterior al desvío n.º 4 frena acá en vez de dar NULL en silencio
    hard_stop(all(c("cv_fit", "recipe_prepped", "x_vars", "umbral_calibracion",
                    "umbral_youden", "claves_test", "umbral_calibracion_ocupados",
                    "universo_tau") %in% names(modelos[[v]])),
              paste0("Modelo e12b incompleto: ", v))
    # Los τ del modelo se calibraron con la regla de esta corrida (en fidelidad lo controla c08)
    hard_stop(identical(modelos[[v]]$universo_tau$regla_nivel, REGLA_NIVEL),
              paste0("Modelo e12b ", v, " de ", TARGET_RUN, " calibrado con la regla '",
                     paste(modelos[[v]]$universo_tau$regla_nivel, collapse = ""),
                     "' y la regla vigente es ", REGLA_NIVEL, ". Correr de nuevo e12b."))
    # D-105 (DP-13): con el posterior el modelo trae sus coeficientes y los τ del LASSO para la robustez
    if (E12C_POST) {
      hard_stop(all(c("coef_post", "umbral_calibracion_penalizado", "umbral_calibracion_ocupados_penalizado",
                      "ajuste_proyeccion") %in% names(modelos[[v]])) &&
                  identical(modelos[[v]]$ajuste_proyeccion, AJUSTE_PROYECCION),
                paste0("Modelo e12b ", v, " de ", TARGET_RUN, " sin el posterior (D-105). Correr de nuevo e12b."))
      cat(sprintf("   %-9s: posterior con %d coeficientes | τ del LASSO (robustez) %.4f, ocupados %.4f | AUC posterior e12b %.4f\n",
                  v, length(modelos[[v]]$coef_post), modelos[[v]]$umbral_calibracion_penalizado,
                  modelos[[v]]$umbral_calibracion_ocupados_penalizado,
                  campo_contrato(c12b$variantes[[v]], "auc_post_test")))
    }
    cat(sprintf("   %-9s: %d vars | umbral cal %.4f (%s) | ocupados %.4f | Youden %.4f | AUC test e12b %.4f\n",
                v, length(modelos[[v]]$x_vars), modelos[[v]]$umbral_calibracion,
                modelos[[v]]$universo_tau$calibracion, modelos[[v]]$umbral_calibracion_ocupados,
                modelos[[v]]$umbral_youden, campo_contrato(c12b$variantes[[v]], "auc_test")))
  }
  claves_test <- modelos[[1]]$claves_test %>% mutate(in_test = TRUE)
}
x_vars_all <- Reduce(union, lapply(modelos, `[[`, "x_vars"))

coef_boot <- NULL
if (HACER_BANDAS) {
  cb <- leer_rds(PATH_E12B_COEF_BOOT(TARGET_RUN, E12C_FAM$sufijo))
  hard_stop(identical(cb$variante, VARIANTE_BOOT) && "(Intercept)" %in% colnames(cb$coef_boot),
            "coef_boot de e12b sin intercepto o de otra variante.")
  coef_boot <- cb$coef_boot
  # D-105 (DP-11, DP-13): con el posterior, las bandas usan sus coeficientes por réplica. Las réplicas que
  # no convergen (con las que dieron error) se excluyen de las bandas y se cuentan: aviso si hay alguna y
  # freno si son más que POST_BOOT_MAX_NO_CONV. Se predice con todas las que tienen coeficientes (las que
  # no dieron error), para guardar también la banda con todas si alguna se excluye.
  if (E12C_POST) {
    hard_stop(all(c("coef_boot_post", "post_convergio", "post_error", "post_n_coef_na") %in% names(cb)) &&
                identical(cb$ajuste_proyeccion, AJUSTE_PROYECCION),
              "coef_boot de e12b sin el posterior de las réplicas (D-105). Correr de nuevo e12b.")
    hard_stop(nrow(cb$coef_boot_post) == nrow(coef_boot) && length(cb$post_convergio) == nrow(coef_boot) &&
                length(cb$post_error) == nrow(coef_boot) && !anyNA(cb$post_convergio) && !anyNA(cb$post_error),
              "coef_boot_post de e12b desalineado con coef_boot o con su diagnóstico")
    e12c_n_boot_post   <- nrow(cb$coef_boot_post)
    e12c_n_no_conv     <- sum(!cb$post_convergio)
    e12c_n_error_post  <- sum(cb$post_error)
    e12c_n_coef_na_post <- sum(cb$post_n_coef_na[!cb$post_error])
    control("A-PLACEBO-POST-NO-CONV", e12c_n_no_conv, 0L, "<=",
            paste0("réplicas del bootstrap del placebo cuyo posterior no convergió o dio error, ", TARGET_RUN, E12C_FAM$sfx),
            "réplicas bootstrap de e12b (variante con θ)", n = e12c_n_boot_post)
    hard_stop(e12c_n_no_conv <= POST_BOOT_MAX_NO_CONV,
              sprintf("e12c: %d réplicas del posterior no convergieron o dieron error (tope POST_BOOT_MAX_NO_CONV = %d). La solución se busca dentro del posterior y se registra antes de seguir (D-105, DP-11).",
                      e12c_n_no_conv, POST_BOOT_MAX_NO_CONV))
    coef_boot <- cb$coef_boot_post[!cb$post_error, , drop = FALSE]
    e12c_draw_usada <- cb$post_convergio[!cb$post_error]   # sobre las filas de coef_boot
    hard_stop(!anyNA(coef_boot), "coef_boot_post con NA en una réplica sin error (los NA de las réplicas van en cero, DP-11)")
  }
  rm(cb)
  cat(sprintf("   Bootstrap: %d draws × %d coeficientes (variante %s)\n",
              nrow(coef_boot), ncol(coef_boot), VARIANTE_BOOT))
}


# 🪫 2. Universo: ocupados de 36 trimestres + θ + bloque híbrida + Y ---------------
cat("\n── 2. Universo ─────────────────────────────────────────────────────\n")

# 2a. condicion_formalidad (fuente del bloque predicho de la híbrida, e08k §3).
#     Se carga antes del panel 08 para no sumar picos de RAM.
cf <- leer_rds(PATH_02_PANEL_TAX) %>%
  select(all_of(CLAVES), condicion_formalidad)
hard_stop(anyDuplicated(cf[, CLAVES]) == 0, "PATH_02_PANEL_TAX con claves duplicadas.")
invisible(gc(verbose = FALSE))

# 2b. Panel 08 (consolidado): solo ocupados y solo columnas necesarias
panel <- leer_rds(E12C_FAM$path_panel)   # D-095: con el GLM, PATH_08_PANEL_GLM
cols_base <- c(CLAVES, "pondera", "condicion_actividad", COL_TIPO_PEA, COL_PROB_PROD,
               "formalidad_empleo", "categoria_ocupacional", "edad", "theta_A", "theta_B",
               setdiff(VARS_CORRELATOS_PLACEBO, "grupo_edad"))
x_panel   <- setdiff(x_vars_all, VARS_THETA_PROD)   # θ viene como theta_A/theta_B
faltantes <- setdiff(c(cols_base, x_panel), names(panel))
hard_stop(length(faltantes) == 0,
          paste0("Columnas ausentes en PATH_08_PANEL_GLM: ", paste(faltantes, collapse = ", ")))

ocup <- panel %>%
  filter(condicion_actividad == "Ocupado") %>%
  select(all_of(unique(c(cols_base, x_panel)))) %>%
  mutate(across(where(is.factor), as.character))
n_panel_total <- nrow(panel)
rm(panel); invisible(gc(verbose = FALSE))

n_ocupados <- nrow(ocup)
tabla_tipo <- table(ocup[[COL_TIPO_PEA]], useNA = "ifany")
cat(sprintf("   Panel: %s filas | ocupados: %s\n", fmt_n(n_panel_total), fmt_n(n_ocupados)))
cat("   tipo_estimacion_pea (ocupados):",
    paste(sprintf("%s=%s", names(tabla_tipo), fmt_n(as.integer(tabla_tipo))), collapse = " | "), "\n")

# 2c. Requisito de θ (08a:203-204: sin θ no se predice)
sin_theta <- is.na(ocup$theta_A) | is.na(ocup$theta_B)
n_sin_theta         <- sum(sin_theta)
n_sin_theta_overlap <- sum(sin_theta & ocup$periodo_id %in% ventana)
ocup <- ocup[!sin_theta, ]
rm(sin_theta)

# 2d. Aserción de θ: panel (e08b §5c) vs theta_data del Modelo A (e07f/e12b) — decisión 2
modelo_hetero <- leer_rds(PATH_06_MODELO_HETERO)
hard_stop(!is.null(modelo_hetero$modelo_A$theta_data), "modelo_hetero$modelo_A$theta_data es NULL.")
theta_data_mA <- modelo_hetero$modelo_A$theta_data %>%
  rename(theta_A_mA = any_of(c("theta_A", "thetaA", "theta_a")),
         theta_B_mA = any_of(c("theta_B", "thetaB", "theta_b"))) %>%
  select(all_of(CLAVES), all_of(VARS_THETA_PROD))
rm(modelo_hetero)

chk <- ocup %>% select(all_of(CLAVES), theta_A, theta_B) %>%
  left_join(theta_data_mA, by = CLAVES, relationship = "many-to-one")
theta_check <- list(
  n_comparados = nrow(chk),
  n_sin_match  = sum(is.na(chk$theta_A_mA) | is.na(chk$theta_B_mA)),
  max_diff_A   = max(abs(chk$theta_A - chk$theta_A_mA), na.rm = TRUE),
  max_diff_B   = max(abs(chk$theta_B - chk$theta_B_mA), na.rm = TRUE),
  tolerancia   = TOL_THETA_PANEL
)
theta_check$ok <- theta_check$n_sin_match == 0 &&
  theta_check$max_diff_A <= TOL_THETA_PANEL && theta_check$max_diff_B <= TOL_THETA_PANEL
rm(chk, theta_data_mA); invisible(gc(verbose = FALSE))
cat(sprintf("   θ panel vs theta_data: %s comparados | sin match %d | máx |Δ| A %.2e, B %.2e → %s\n",
            fmt_n(theta_check$n_comparados), theta_check$n_sin_match,
            theta_check$max_diff_A, theta_check$max_diff_B, if (theta_check$ok) "✅" else "❌"))
hard_stop(theta_check$ok,
          "θ del panel ≠ theta_data del Modelo A: inconsistencia de PRODUCCIÓN (e07f vs 08). Revisar antes de seguir.",
          id = "F-PLACEBO-THETA", valor = max(theta_check$max_diff_A, theta_check$max_diff_B), umbral = TOL_THETA_PANEL,
          metrica = paste0("max |theta del panel de ", E12C_FAM$prod_08, " - theta_data del Modelo A| (y sin match)", E12C_FAM$sfx),
          universo = "ocupados con theta, todos los trimestres", n = theta_check$n_comparados)

ocup <- ocup %>%
  rename(theta_A_mA = theta_A, theta_B_mA = theta_B) %>%
  left_join(cf, by = CLAVES, relationship = "many-to-one") %>%
  mutate(
    en_overlap      = periodo_id %in% ventana,
    adelante        = es_trimestre_adelante(periodo_id),   # desvío n.º 2: lectura aparte
    pandemia        = periodo_id %in% TRIMESTRES_PANDEMIA,
    serie_modelo    = periodo_id %in% TRIMESTRES_SERIE_MODELO,   # D-100 (DD-10): históricos del desvío n.º 4; sin corte de filas
    trim_cal        = sub("^.*_", "", periodo_id),
    bloque_predicho = !(condicion_formalidad %in% NIVELES_CF_OBSERVADA),   # e08k:166-170
    asal_categoria  = categoria_ocupacional == CATEGORIA_ASALARIADO,
    grupo_edad      = as.character(cut(edad, breaks = GRUPOS_EDAD_BREAKS,
                                       labels = GRUPOS_EDAD_LABELS, right = TRUE)),
    # Réplica literal de e07f:202-209 / e08b §5a / e12b §2b
    lugar_nacimiento = case_when(
      lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
      lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
      lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
      TRUE ~ lugar_nacimiento
    )
  )
rm(cf)

# 2e. Cruce bloque de la híbrida × categoría ocupacional (decisión 1)
cruce_bloques <- ocup %>%
  group_by(condicion_formalidad, categoria_ocupacional, bloque_predicho, asal_categoria) %>%
  summarise(n = n(), peso = sum(pondera), .groups = "drop")
n_discordantes <- sum(ocup$bloque_predicho == ocup$asal_categoria)
bloque_por_periodo <- ocup %>%
  group_by(periodo_id) %>%
  summarise(n = n(), pct_bloque_predicho_w = weighted.mean(bloque_predicho, pondera) * 100,
            pct_no_asal_categoria_w = weighted.mean(!asal_categoria, pondera) * 100,
            .groups = "drop")
cat(sprintf("   Bloque predicho (híbrida e08k): %.1f%% de los ocupados | discordantes con categoría: %d\n",
            mean(ocup$bloque_predicho) * 100, n_discordantes))

# 2f. Y
if (ES_FIDELIDAD) {
  # Universo de validación de c08: Observados (ocupados con formalidad válida y θ) de la
  # ventana y de los trimestres posteriores (TRIMESTRES_VALIDACION, el mask_obs de e08b)
  ocup <- ocup %>%
    filter(.data[[COL_TIPO_PEA]] == TIPO_OBSERVADO_PROD) %>%
    mutate(y_bin = case_when(formalidad_empleo == "Formal oficial"   ~ 1L,
                             formalidad_empleo == "Informal oficial" ~ 0L,
                             TRUE                                    ~ NA_integer_),
           in_test = NA)
  hard_stop(!anyNA(ocup$y_bin), "Observados con formalidad no válida.")
  # Con P37, el universo de validación de c08 incluye los trimestres observados posteriores
  # a la ventana (2025_T4 con la canónica): producción los valida igual (e09p), así que la
  # fidelidad también. D-098: con el rediseño desde PRIMER_TRIMESTRE_REDISENO, una ventana que
  # no empieza en el primer observado deja Observados ANTES de ella (TRIMESTRES_PREVIOS). No son
  # ventana ni posteriores: e08b no los valida (mask_obs = TRIMESTRES_VALIDACION) y la fidelidad
  # tampoco. Se excluyen y se cuentan; tiene que ser exactamente ese conjunto.
  e12c_es_previo <- !ocup$en_overlap & !ocup$adelante
  e12c_n_previos <- sum(e12c_es_previo)
  hard_stop(all(ocup$periodo_id[e12c_es_previo] %in% TRIMESTRES_PREVIOS),
            paste0("Observados fuera de la ventana, de los posteriores y de TRIMESTRES_PREVIOS: ",
                   paste(setdiff(unique(ocup$periodo_id[e12c_es_previo]), TRIMESTRES_PREVIOS), collapse = ", ")))
  if (e12c_n_previos > 0) ocup <- ocup[!e12c_es_previo, ]
  rm(e12c_es_previo)
  e12c_trim_fidelidad <- sort(unique(ocup$periodo_id))
  # F-FID-UNIVERSO: la fidelidad compara n, tasas, AUC y MAE contra comp_por_trimestre de c08;
  # solo tiene sentido si e08b (TRIMESTRES_VALIDACION) y e12c (Observado menos PREVIOS) definen el
  # mismo universo. Un desajuste frena acá con su nombre, no como «no reproduce» más abajo.
  e12c_trim_c08 <- campo_contrato(c08, "comp_por_trimestre")$periodo
  hard_stop(setequal(e12c_trim_fidelidad, e12c_trim_c08),
            paste0("Universo de la fidelidad (", paste(e12c_trim_fidelidad, collapse = ", "),
                   ") distinto del de comp_por_trimestre de c08 (", paste(e12c_trim_c08, collapse = ", "), ")"),
            id = "F-FID-UNIVERSO", valor = length(e12c_trim_fidelidad), umbral = length(e12c_trim_c08),
            metrica = paste0("trimestres de la fidelidad de e12c = trimestres de comp_por_trimestre de ", E12C_FAM$prod_08, E12C_FAM$sfx),
            universo = "ocupados observados de la ventana y de los trimestres posteriores", n = nrow(ocup))
  rm(e12c_trim_c08)
  cat(sprintf("   Fidelidad: %s observados en %d trimestres (%s..%s) | previos a la ventana excluidos: %s\n",
              fmt_n(nrow(ocup)), length(e12c_trim_fidelidad), min(e12c_trim_fidelidad),
              max(e12c_trim_fidelidad), fmt_n(e12c_n_previos)))
  n_y_na <- 0L
} else {
  e12c_n_previos      <- NA_integer_     # solo el modo fidelidad excluye previos
  e12c_trim_fidelidad <- NA_character_
  col_y   <- paste0(PREFIJO_Y_PLACEBO, TARGET_RUN)
  targets <- leer_rds(PATH_E12A_TARGETS)
  hard_stop(all(c(CLAVES, col_y) %in% names(targets)),
            paste0("PATH_E12A_TARGETS no tiene las claves o la columna ", col_y))
  ocup <- ocup %>%
    left_join(targets %>% select(all_of(CLAVES), y_bin = all_of(col_y)),
              by = CLAVES, relationship = "many-to-one")
  rm(targets)
  n_y_na <- sum(is.na(ocup$y_bin))
  ocup <- ocup %>%
    filter(!is.na(y_bin)) %>%
    left_join(claves_test, by = CLAVES, relationship = "many-to-one") %>%
    mutate(in_test = coalesce(in_test, FALSE))
  n_test_match <- sum(ocup$in_test)
  # Las claves_test de e12b sin θ (a lo sumo n_sin_theta_overlap) no están en este universo
  hard_stop(nrow(claves_test) - n_test_match <= n_sin_theta_overlap,
            sprintf("claves_test de e12b no matchean: %d esperadas, %d encontradas.",
                    nrow(claves_test), n_test_match))
}

periodos        <- sort(unique(ocup$periodo_id))
idx_overlap_ini <- match(min(ventana), periodos)
cat(sprintf("   Universo: %s ocupados con θ e Y (sin θ: %d | Y NA: %s) | %d trimestres | overlap: %s\n",
            fmt_n(nrow(ocup)), n_sin_theta, fmt_n(n_y_na), length(periodos),
            fmt_n(sum(ocup$en_overlap))))
es_hist <- !ocup$en_overlap & !ocup$adelante & ocup$serie_modelo   # D-100: históricos marcados
cat(sprintf("   Prevalencia ponderada de Y: históricos %.1f%% | overlap %.1f%%\n",
            wmean(ocup$y_bin[es_hist], ocup$pondera[es_hist]) * 100,
            wmean(ocup$y_bin[ocup$en_overlap],  ocup$pondera[ocup$en_overlap])  * 100))
rm(es_hist)
# D-100 (DD-10, desvío n.º 4): periodos e idx_overlap_ini siguen sobre todos los trimestres (h no
# cambia); los históricos que cuentan son los anteriores a la ventana que están en TRIMESTRES_SERIE_MODELO
e12c_es_hist_periodo <- !periodos %in% ventana & !es_trimestre_adelante(periodos) &
  periodos %in% TRIMESTRES_SERIE_MODELO
N_TRIM_HIST <- sum(e12c_es_hist_periodo)
e12c_trim_hist <- periodos[e12c_es_hist_periodo]
e12c_h_hist    <- idx_overlap_ini - which(e12c_es_hist_periodo)   # la misma h de series y horizonte
if (!ES_FIDELIDAD)
  hard_stop(N_TRIM_HIST > 0, "e12c: no queda ningún trimestre histórico (anterior a la ventana y en TRIMESTRES_SERIE_MODELO)")
e12c_h_min_hist <- if (N_TRIM_HIST > 0) min(e12c_h_hist) else NA_integer_   # NA solo en modo fidelidad
e12c_h_max_hist <- if (N_TRIM_HIST > 0) max(e12c_h_hist) else NA_integer_
rm(e12c_es_hist_periodo, e12c_h_hist)


# 🪫 3. Predicción por chunks de trimestre (réplica e08b §5-6) --------------------
cat("\n── 3. Predicción ───────────────────────────────────────────────────\n")

# Bake con el recipe entrenado. El outcome dummy se llama como lo espera cada recipe
# (formalidad_bin en producción, y_bin en e12b); se lee de var_info, no se fija a mano.
prep_chunk <- function(df, modelo, convertir_no_aplica) {
  rec     <- modelo$recipe_prepped
  outcome <- rec$var_info$variable[rec$var_info$role == "outcome"]
  x <- df %>% select(any_of(modelo$x_vars))
  if (convertir_no_aplica) {   # e08b §5d
    x <- x %>% mutate(across(where(is.character),
                             ~ if_else(. %in% LABELS_NO_APLICA_PROD, NA_character_, .)))
  }
  x[[outcome]] <- NA_real_
  # D-078: recipes avisa en cada chunk que 26 columnas eran factores en el prep() y llegan como texto;
  # el primer paso del recipe las pasa a texto igual, y la fidelidad contra e08b da 0 (227 avisos en la
  # corrida 5). Se calla solo ese aviso.
  X <- silenciar_aviso(bake(rec, new_data = x, composition = "matrix"),
                       "columns that were factors when the recipe was prepped")
  X[, colnames(X) != outcome, drop = FALSE]
}
# Réplica de e12b pred_lasso / e08b §6b (el GLM ya está en [0,1]; el clip es inocuo)
predecir <- function(X, cv_fit) {
  pmax(0, pmin(1, as.vector(predict(cv_fit, newx = X, s = "lambda.1se", type = "response"))))
}
# Máscaras de las lecturas (protocolo sección 5)
mascara_lectura <- function(df, lectura) {
  switch(lectura,
         total             = rep(TRUE, nrow(df)),
         no_asal_hibrida   = df$bloque_predicho,
         no_asal_categoria = !df$asal_categoria,
         pseudo_hibrida    = rep(TRUE, nrow(df)))
}
# Vector agregable: clase (umbral cal) o probabilidad; en la pseudo-híbrida la
# verdad reemplaza a la predicción fuera del bloque predicho (e08k §3)
valor_lectura <- function(df, prob, lectura, agregacion, umbral) {
  base <- if (agregacion == "umbral_cal") as.numeric(prob >= umbral) else prob
  if (lectura == "pseudo_hibrida") base <- if_else(df$bloque_predicho, base, as.numeric(df$y_bin))
  base
}
# Desvío n.º 4 (D-100, DD-10): τ calibrado sobre el universo de cada lectura. `total` (todos los
# ocupados) con el τ de todos los ocupados de e12b; las lecturas del bloque con el τ vigente. Con
# la regla B los dos son el mismo. Recibe el modelo para que otro ajuste pase sus τ (D-105, DP-13).
e12c_umbral_lectura <- function(modelo, lectura) {
  u <- if (identical(lectura, "total")) modelo$umbral_calibracion_ocupados else modelo$umbral_calibracion
  hard_stop(is.numeric(u) && length(u) == 1 && !is.na(u),
            paste0("e12c: el modelo no trae el τ de la lectura ", lectura))
  u
}

for (v in VARIANTES) ocup[[COL_PROB(v)]] <- NA_real_
if (e12c_con_pen) for (v in VARIANTES) ocup[[e12c_col_pen(v)]] <- NA_real_   # D-105: robustez del LASSO
# D-105 (DP-7): el posterior predice por el camino único (el recorte es inocuo en el GLM, como e08b)
e12c_predecir_post <- function(X, beta) pmax(0, pmin(1, predecir_posterior(X, beta, E12C_FAM$enlace)))   # D-095: el LPM y el SLS, lineal recortada como pred_clip
n_no_aplica_presentes <- 0L
n_cols_X <- setNames(integer(length(VARIANTES)), VARIANTES)

if (HACER_BANDAS) {
  N_DRAWS <- nrow(coef_boot)
  B_int   <- coef_boot[, "(Intercept)"]
  B_coef  <- coef_boot[, colnames(coef_boot) != "(Intercept)", drop = FALSE]
  draws_arr <- array(NA_real_,
                     dim = c(length(periodos), length(LECTURAS_PLACEBO),
                             length(AGREGACIONES_PLACEBO), N_DRAWS),
                     dimnames = list(periodos, LECTURAS_PLACEBO, AGREGACIONES_PLACEBO, NULL))
  umbral_boot <- modelos[[VARIANTE_BOOT]]$umbral_calibracion
  # D-100 (DD-10): la lectura total clasifica cada réplica con el τ de todos los ocupados
  e12c_umbral_boot_ocup <- e12c_umbral_lectura(modelos[[VARIANTE_BOOT]], "total")
}

for (i in seq_along(periodos)) {
  p    <- periodos[i]
  idx  <- which(ocup$periodo_id == p)
  df_q <- ocup[idx, ]

  chars <- df_q %>% select(any_of(x_vars_all)) %>% select(where(is.character))
  if (ncol(chars)) {
    n_no_aplica_presentes <- n_no_aplica_presentes +
      sum(vapply(chars, function(col) sum(col %in% LABELS_NO_APLICA_PROD), integer(1)))
  }

  for (v in VARIANTES) {
    X <- prep_chunk(df_q, modelos[[v]], convertir_no_aplica = ES_FIDELIDAD)
    hard_stop(nrow(X) == length(idx), paste0("bake devolvió otra cantidad de filas en ", p))
    hard_stop(ncol(X) == modelos[[v]]$cv_fit$glmnet.fit$dim[1],
              sprintf("X tiene %d columnas y el cv_fit espera %d (%s, %s)",
                      ncol(X), modelos[[v]]$cv_fit$glmnet.fit$dim[1], v, p))
    n_cols_X[v] <- ncol(X)
    ocup[[COL_PROB(v)]][idx] <- predecir(X, modelos[[v]]$cv_fit)
    # D-105 (DP-13): con el posterior, prob_<v> es la del posterior y la del LASSO pasa a la columna de robustez
    if (E12C_POST) {
      if (e12c_con_pen) ocup[[e12c_col_pen(v)]][idx] <- ocup[[COL_PROB(v)]][idx]
      ocup[[COL_PROB(v)]][idx] <- e12c_predecir_post(X, modelos[[v]]$coef_post)
    }

    if (HACER_BANDAS && v == VARIANTE_BOOT) {
      if (E12C_POST) {
        # D-105 (DP-13): las columnas de las réplicas están en X; cada réplica por predecir_posterior (DP-7)
        hard_stop(all(colnames(B_coef) %in% colnames(X)),
                  "Columnas del posterior de las réplicas que no están en el bake.")
        # D-095: el LPM y el SLS, la probabilidad lineal recortada a [0, 1] (con el GLM, la de siempre)
        prob_d <- matrix(vapply(seq_len(N_DRAWS), function(d) if (FAMILIA == "GLM") predecir_posterior(X, coef_boot[d, ], "binomial") else e12c_predecir_post(X, coef_boot[d, ]),
                                numeric(nrow(X))), nrow = nrow(X))   # n × draws
      } else {
        hard_stop(setequal(colnames(B_coef), colnames(X)),
                  "Las columnas de coef_boot no coinciden con las del bake.")
        eta     <- X[, colnames(B_coef), drop = FALSE] %*% t(B_coef)
        prob_d  <- 1 / (1 + exp(-(eta + rep(B_int, each = nrow(X)))))   # n × draws
        rm(eta)
      }
      clase_d <- (prob_d >= umbral_boot) * 1
      e12c_clase_d_ocup <- (prob_d >= e12c_umbral_boot_ocup) * 1   # D-100: lectura total (con B, igual a clase_d)
      w_q     <- df_q$pondera
      for (L in LECTURAS_PLACEBO) {
        m <- mascara_lectura(df_q, L)
        if (!any(m)) next
        for (A in AGREGACIONES_PLACEBO) {
          val <- if (A == "umbral_cal") { if (L == "total") e12c_clase_d_ocup else clase_d } else prob_d
          if (L == "pseudo_hibrida") val[!df_q$bloque_predicho, ] <- df_q$y_bin[!df_q$bloque_predicho]
          draws_arr[i, L, A, ] <- colSums(val[m, , drop = FALSE] * w_q[m]) / sum(w_q[m])
        }
      }
      rm(prob_d, clase_d, e12c_clase_d_ocup, val)
    }
    rm(X)
  }
  if (i %% 6 == 0 || i == length(periodos)) {
    cat(sprintf("   %s (%d/%d) | prob media %s\n", p, i, length(periodos),
                paste(sprintf("%s %.3f", VARIANTES, sapply(VARIANTES, function(v)
                  mean(ocup[[COL_PROB(v)]][idx]))), collapse = " | ")))
  }
}
rm(df_q, idx, chars); invisible(gc(verbose = FALSE))
hard_stop(all(!is.na(ocup[[COL_PROB(VARIANTES[1])]])), "Quedaron probabilidades NA.")
# D-105 (DP-11): las bandas se arman con las réplicas que convergieron (n_draws cuenta solo esas); el
# arreglo con todas las que tienen coeficientes queda para la banda con todas, si alguna se excluye
if (HACER_BANDAS && E12C_POST) {
  e12c_draws_todas   <- draws_arr
  e12c_n_draws_todas <- N_DRAWS
  draws_arr <- draws_arr[, , , e12c_draw_usada, drop = FALSE]
  N_DRAWS   <- sum(e12c_draw_usada)
}
cat(sprintf("   Labels 'No aplica' presentes en X: %s (%s)\n", fmt_n(n_no_aplica_presentes),
            if (ES_FIDELIDAD) "convertidas a NA como e08b §5d" else "sin convertir, como e12b"))


# 🪫 4. Fidelidad (vs e08b/c08) o chequeo interno (vs e12b) --------------------------
cat("\n── 4. Chequeo del arnés ────────────────────────────────────────────\n")

fidelidad <- NULL; chequeo_interno <- NULL
e12c_chequeo_pen <- NULL   # D-105: chequeo de la columna del LASSO (solo con el posterior, en los targets)
if (ES_FIDELIDAD) {
  prob_e12c <- ocup[[COL_PROB(VARIANTE_PROD)]]
  prob_08  <- ocup[[COL_PROB_PROD]]
  umbral_c <- modelos[[VARIANTE_PROD]]$umbral_calibracion
  # e08b §8a-8c (llamada literal con `weights`, que pROC ignora) y §8e por trimestre
  auc_e12c <- as.numeric(auc(roc(response = ocup$y_bin, predictor = prob_e12c,
                                weights = ocup$pondera / mean(ocup$pondera), quiet = TRUE)))
  mae_e12c <- mean(abs(prob_e12c - ocup$y_bin))
  # D-100 (DD-6): comp_por_trimestre de metricas_calibracion de c08 está calculado sobre la población
  # del τ vigente ($universo). Con la regla del bloque la máscara del bloque va sobre todo el cálculo de
  # las tasas (tasa_obs y tasa_pred_cal); n_observados, el AUC y el MAE siguen sobre todos los observados.
  e12c_univ_cal_08 <- campo_contrato(c08$metricas_calibracion, "universo")
  hard_stop(identical(e12c_univ_cal_08, if (TAU_POBLACION == "bloque") "bloque_no_asalariado" else "ocupados"),
            paste0("metricas_calibracion de c08 tiene universo '", e12c_univ_cal_08,
                   "' y la regla vigente es ", REGLA_NIVEL, " (TAU_POBLACION '", TAU_POBLACION, "')"))
  e12c_m_fid <- if (identical(e12c_univ_cal_08, "bloque_no_asalariado")) ocup$bloque_predicho else rep(TRUE, nrow(ocup))
  tasas_e12c <- ocup[e12c_m_fid, ] %>% group_by(periodo = periodo_id) %>%
    summarise(n = n(), tasa_obs = weighted.mean(y_bin, pondera),
              tasa_pred_cal = weighted.mean(as.integer(.data[[COL_PROB(VARIANTE_PROD)]] >= umbral_c), pondera),
              .groups = "drop")
  tasas_08 <- as.data.frame(campo_contrato(c08$metricas_calibracion, "comp_por_trimestre"))
  cmp <- tasas_e12c %>% inner_join(tasas_08, by = "periodo", suffix = c("_e12c", "_08"))
  hard_stop(nrow(cmp) == nrow(tasas_e12c), "comp_por_trimestre de c08 no cubre los trimestres del overlap.")

  comparar <- function(campo, a, b, tol, bloqueante = TRUE) {
    tibble(campo = campo, arnes = a, produccion = b, diff = abs(a - b), tol = tol,
           ok = is.finite(a) && is.finite(b) && abs(a - b) <= tol, bloqueante = bloqueante)
  }
  tabla_fid <- bind_rows(
    comparar("max_diff_prob_fila",     max(abs(prob_e12c - prob_08)), 0, TOL_FID_PROB),
    comparar("n_observados",           nrow(ocup), sum(campo_contrato(c08, "comp_por_trimestre")$n), 0),
    comparar("auc_global_train_08",    auc_e12c, campo_contrato(c08, "auc_global_train"), TOL_FID_AUC),
    comparar("mae_global_train_08",    mae_e12c, campo_contrato(c08, "mae_global_train"), TOL_FID_MAE),
    comparar("max_diff_tasa_obs",      max(abs(cmp$tasa_obs_e12c - cmp$tasa_obs_08)), 0, TOL_FID_TASA),
    comparar("max_diff_tasa_pred_cal", max(abs(cmp$tasa_pred_cal_e12c - cmp$tasa_pred_cal_08)), 0, TOL_FID_TASA)
  )
  # D-100 (DD-10; campo nuevo, no bloqueante): la columna _ocup de producción, todos los observados
  # clasificados con umbral_calibracion_regla_B, contra metricas_calibracion_regla_B de c08
  e12c_umbral_ocup_08 <- modelos[[VARIANTE_PROD]]$umbral_calibracion_ocupados
  e12c_tasas_ocup <- ocup %>% group_by(periodo = periodo_id) %>%
    summarise(n = n(), tasa_obs = weighted.mean(y_bin, pondera),
              tasa_pred_cal = weighted.mean(as.integer(.data[[COL_PROB(VARIANTE_PROD)]] >= e12c_umbral_ocup_08), pondera),
              .groups = "drop")
  e12c_tasas_08_ocup <- as.data.frame(campo_contrato(campo_contrato(c08, "metricas_calibracion_regla_B"),
                                                     "comp_por_trimestre"))
  e12c_cmp_ocup <- e12c_tasas_ocup %>% inner_join(e12c_tasas_08_ocup, by = "periodo", suffix = c("_e12c", "_08"))
  hard_stop(nrow(e12c_cmp_ocup) == nrow(e12c_tasas_ocup),
            "comp_por_trimestre de metricas_calibracion_regla_B de c08 no cubre los trimestres de la fidelidad.")
  e12c_tabla_ocup <- bind_rows(
    comparar("max_diff_tasa_obs_ocup",      max(abs(e12c_cmp_ocup$tasa_obs_e12c - e12c_cmp_ocup$tasa_obs_08)), 0,
             TOL_FID_TASA, bloqueante = FALSE),
    comparar("max_diff_tasa_pred_cal_ocup", max(abs(e12c_cmp_ocup$tasa_pred_cal_e12c - e12c_cmp_ocup$tasa_pred_cal_08)), 0,
             TOL_FID_TASA, bloqueante = FALSE)
  )
  fidelidad <- list(tabla = tabla_fid, comparacion_trimestres = cmp,
                    reproduce = all(tabla_fid$ok[tabla_fid$bloqueante]),
                    # D-100 (campos nuevos): universo de las tasas de la tabla y la columna _ocup aparte
                    universo_tasas = e12c_univ_cal_08,
                    tabla_ocup = e12c_tabla_ocup, comparacion_trimestres_ocup = e12c_cmp_ocup)
  for (r in seq_len(nrow(tabla_fid))) {
    cat(sprintf("   [%s] %-24s %14.8f | %14.8f\n", if (tabla_fid$ok[r]) "✅" else "❌",
                tabla_fid$campo[r], tabla_fid$arnes[r], tabla_fid$produccion[r]))
  }
  for (r in seq_len(nrow(e12c_tabla_ocup))) {
    cat(sprintf("   [%s] %-28s %14.8f | %14.8f (informativo, τ de todos los ocupados)\n",
                if (e12c_tabla_ocup$ok[r]) "✅" else "❌",
                e12c_tabla_ocup$campo[r], e12c_tabla_ocup$arnes[r], e12c_tabla_ocup$produccion[r]))
  }
  rm(e12c_tasas_ocup, e12c_tasas_08_ocup, e12c_cmp_ocup, e12c_tabla_ocup, e12c_m_fid)
} else {
  # Sobre las claves_test de e12b, e12c debe reproducir el AUC test del contrato e12b.
  # Llamada literal de e12b (auto-dirección, `weights` ignorado por pROC).
  te <- ocup %>% filter(in_test)
  chequeo_interno <- bind_rows(lapply(VARIANTES, function(v) {
    if (E12C_POST) {
      # D-105 (DP-13): contra auc_post_test de e12b, con su misma llamada a roc()
      auc_e12c <- as.numeric(auc(roc(te$y_bin, te[[COL_PROB(v)]], levels = c(0, 1), direction = "<",
                                    quiet = TRUE)))
      brier   <- weighted.mean((te[[COL_PROB(v)]] - te$y_bin)^2, te$pondera)
      ref_auc <- campo_contrato(c12b$variantes[[v]], "auc_post_test")
      ref_br  <- campo_contrato(c12b$variantes[[v]], "brier_post_test_w")
    } else {
    auc_e12c <- as.numeric(auc(roc(response = te$y_bin, predictor = te[[COL_PROB(v)]],
                                  weights = te$pondera, quiet = TRUE)))
    brier   <- weighted.mean((te[[COL_PROB(v)]] - te$y_bin)^2, te$pondera)
    ref_auc <- campo_contrato(c12b$variantes[[v]], "auc_test")
    ref_br  <- campo_contrato(c12b$variantes[[v]], "brier_test_w")
    }
    tibble(variante = v, n_test = nrow(te), auc_e12c = auc_e12c, auc_e12b = ref_auc,
           brier_e12c = brier, brier_e12b = ref_br,
           ok = is.finite(ref_auc) && abs(auc_e12c - ref_auc) <= TOL_FID_AUC)
  }))
  # D-105 (desvío n.º 5 punto 6): la misma verificación de la columna del LASSO, informativa (robustez)
  if (e12c_con_pen) {
    e12c_chequeo_pen <- bind_rows(lapply(VARIANTES, function(v) {
      auc_e12c <- as.numeric(auc(roc(response = te$y_bin, predictor = te[[e12c_col_pen(v)]],
                                    weights = te$pondera, quiet = TRUE)))
      ref_auc  <- campo_contrato(c12b$variantes[[v]], "auc_test")
      tibble(variante = v, n_test = nrow(te), auc_e12c = auc_e12c, auc_e12b = ref_auc,
             brier_e12c = weighted.mean((te[[e12c_col_pen(v)]] - te$y_bin)^2, te$pondera),
             brier_e12b = campo_contrato(c12b$variantes[[v]], "brier_test_w"),
             ok = is.finite(ref_auc) && abs(auc_e12c - ref_auc) <= TOL_FID_AUC)
    }))
  }
  rm(te)
  for (r in seq_len(nrow(chequeo_interno))) {
    cat(sprintf("   [%s] %-9s AUC test e12c %.4f | e12b %.4f | Brier %.4f | %.4f (n=%s)\n",
                if (chequeo_interno$ok[r]) "✅" else "❌", chequeo_interno$variante[r],
                chequeo_interno$auc_e12c[r], chequeo_interno$auc_e12b[r],
                chequeo_interno$brier_e12c[r], chequeo_interno$brier_e12b[r],
                fmt_n(chequeo_interno$n_test[r])))
  }
}


# 🪫 5. Series, métricas, benchmarks, horizonte, correlatos, bandas ---------------
series <- metricas <- naive <- skill <- horizonte <- correlatos <- NULL
bandas <- NULL; n1 <- NULL; n2 <- NULL; adelante_tab <- NULL
e12c_robustez_pen <- NULL   # D-105 (desvío n.º 5 punto 6): solo con el posterior, en los targets

if (!ES_FIDELIDAD) {
  cat(sprintf("\n── 5. Series y métricas (%d trimestres históricos) ─────────────────\n", N_TRIM_HIST))

  # 5a. Series por trimestre × lectura × variante × agregación
  grid <- expand_grid(variante = VARIANTES, lectura = LECTURAS_PLACEBO, agregacion = AGREGACIONES_PLACEBO)
  series <- bind_rows(pmap(grid, function(variante, lectura, agregacion) {
    m   <- mascara_lectura(ocup, lectura)
    val <- valor_lectura(ocup, ocup[[COL_PROB(variante)]], lectura, agregacion,
                         e12c_umbral_lectura(modelos[[variante]], lectura))   # D-100: τ por lectura
    tibble(periodo_id = ocup$periodo_id[m], y = ocup$y_bin[m], pred = val[m], w = ocup$pondera[m]) %>%
      group_by(periodo_id) %>%
      summarise(n = n(), peso = sum(w), tasa_obs = weighted.mean(y, w),
                tasa_pred = weighted.mean(pred, w), .groups = "drop") %>%
      mutate(variante = variante, lectura = lectura, agregacion = agregacion)
  })) %>%
    mutate(brecha_pp  = (tasa_pred - tasa_obs) * 100,
           en_overlap = periodo_id %in% ventana,
           adelante   = es_trimestre_adelante(periodo_id),
           pandemia   = periodo_id %in% TRIMESTRES_PANDEMIA,
           h          = idx_overlap_ini - match(periodo_id, periodos),     # h ≥ 1: histórico
           serie_modelo = periodo_id %in% TRIMESTRES_SERIE_MODELO) %>%   # D-100 (DD-10): columna nueva, al final
    arrange(variante, lectura, agregacion, periodo_id)

  # 5b. Métricas de niveles y tendencias (sección 6), con y sin pandemia. Solo los
  #     trimestres históricos (h ≥ 1): el posterior a la ventana va aparte (5g).
  #     Desvío n.º 4 (D-100, DD-10): y solo los marcados serie_modelo (con la regla del bloque, los
  #     anteriores al rediseño). en_muestra() tiene cuatro usuarios (métricas, referencias ingenuas,
  #     correlatos y cobertura de las bandas) y frena si el marco no trae la marca: sin ella,
  #     `x & NULL` daría logical(0) y el skill quedaría vacío en silencio.
  MUESTRAS <- c("con_pandemia", "sin_pandemia")
  en_muestra <- function(df, muestra) {
    hard_stop("serie_modelo" %in% names(df), "en_muestra(): el marco no trae la marca serie_modelo (D-100, DD-10)")
    !df$en_overlap & !df$adelante & df$serie_modelo & (muestra == "con_pandemia" | !df$pandemia)
  }

  calc_metricas <- function(s, muestra) {
    s <- s %>% arrange(periodo_id)
    s$en_m   <- en_muestra(s, muestra)
    s <- s %>%
      mutate(d_pred = tasa_pred - lag(tasa_pred), d_obs = tasa_obs - lag(tasa_obs),
             d_ok   = en_m & lag(en_m, default = FALSE))   # Δ solo entre trimestres consecutivos de la muestra
    m <- s[s$en_m, ]
    tibble(muestra = muestra, n_trim = nrow(m),
           sesgo_pp = mean(m$brecha_pp), mae_pp = mean(abs(m$brecha_pp)), max_abs_pp = max(abs(m$brecha_pp)),
           corr_niveles = suppressWarnings(cor(m$tasa_pred, m$tasa_obs)),
           n_delta = sum(s$d_ok),
           corr_delta = suppressWarnings(cor(s$d_pred[s$d_ok], s$d_obs[s$d_ok])))
  }
  metricas <- series %>% filter(!en_overlap, !adelante) %>%
    group_by(variante, lectura, agregacion) %>%
    group_modify(~ bind_rows(lapply(MUESTRAS, function(mu) calc_metricas(.x, mu)))) %>%
    ungroup()

  # 5c. Benchmarks ingenuos (sección 7): N1 = media ponderada del overlap; N2 = mismo
  #     trimestre calendario del overlap. Universo de referencia por lectura: el propio;
  #     para no_asal_hibrida se usa el de no_asal_categoria, que coincide con el bloque
  #     de la híbrida salvo en las filas discordantes del cruce (7 de 775k; documentado).
  ov <- ocup %>% filter(en_overlap)
  ref_universo <- c(total = "total", no_asal_hibrida = "noasal", no_asal_categoria = "noasal")
  n1 <- list(total  = wmean(ov$y_bin, ov$pondera),
             noasal = wmean(ov$y_bin[!ov$asal_categoria], ov$pondera[!ov$asal_categoria]))
  n2 <- ov %>% group_by(trim_cal) %>%
    summarise(total  = wmean(y_bin, pondera),
              noasal = wmean(y_bin[!asal_categoria], pondera[!asal_categoria]), .groups = "drop")
  rm(ov)
  hard_stop(nrow(n2) == 4, "El overlap no tiene los 4 trimestres calendario para N2.")

  naive_individual <- function(benchmark, universo) {
    if (benchmark == "N1") rep(n1[[universo]], nrow(ocup))
    else n2[[universo]][match(ocup$trim_cal, n2$trim_cal)]
  }
  naive <- bind_rows(lapply(c("N1", "N2"), function(bm) {
    bind_rows(lapply(LECTURAS_PLACEBO, function(L) {
      m <- mascara_lectura(ocup, L)
      val <- if (L == "pseudo_hibrida") {
        if_else(ocup$bloque_predicho, naive_individual(bm, "noasal"), as.numeric(ocup$y_bin))
      } else naive_individual(bm, ref_universo[[L]])
      tibble(periodo_id = ocup$periodo_id[m], y = ocup$y_bin[m], nv = val[m], w = ocup$pondera[m]) %>%
        group_by(periodo_id) %>%
        summarise(tasa_obs = weighted.mean(y, w), tasa_naive = weighted.mean(nv, w), .groups = "drop") %>%
        mutate(benchmark = bm, lectura = L)
    }))
  })) %>%
    mutate(brecha_naive_pp = (tasa_naive - tasa_obs) * 100,
           en_overlap = periodo_id %in% ventana,
           adelante   = es_trimestre_adelante(periodo_id),
           pandemia   = periodo_id %in% TRIMESTRES_PANDEMIA,
           serie_modelo = periodo_id %in% TRIMESTRES_SERIE_MODELO)   # D-100: mae_naive y skill sobre los mismos trimestres que el modelo

  mae_naive <- bind_rows(lapply(MUESTRAS, function(mu) {
    naive[en_muestra(naive, mu), ] %>%
      group_by(benchmark, lectura) %>%
      summarise(mae_naive_pp = mean(abs(brecha_naive_pp)), .groups = "drop") %>%
      mutate(muestra = mu)
  }))
  skill <- metricas %>% select(variante, lectura, agregacion, muestra, n_trim, mae_modelo_pp = mae_pp) %>%
    inner_join(mae_naive, by = c("lectura", "muestra"), relationship = "many-to-many") %>%
    mutate(skill = 1 - mae_modelo_pp / mae_naive_pp) %>%
    arrange(variante, lectura, agregacion, muestra, benchmark)

  # 5d. Horizonte (sección 6): AUC, Brier y brecha por trimestre, h = distancia al overlap
  horizonte <- bind_rows(lapply(VARIANTES, function(v) {
    bind_rows(lapply(LECTURAS_DETALLE, function(L) {
      m <- mascara_lectura(ocup, L)
      tibble(periodo_id = ocup$periodo_id[m], y = ocup$y_bin[m], p = ocup[[COL_PROB(v)]][m], w = ocup$pondera[m]) %>%
        group_by(periodo_id) %>%
        summarise(n = n(), auc = auc_fijo(y, p), brier_w = weighted.mean((p - y)^2, w), .groups = "drop") %>%
        mutate(variante = v, lectura = L)
    }))
  })) %>%
    left_join(series %>% select(periodo_id, variante, lectura, agregacion, brecha_pp) %>%
                pivot_wider(names_from = agregacion, values_from = brecha_pp, names_prefix = "brecha_pp_"),
              by = c("periodo_id", "variante", "lectura")) %>%
    mutate(en_overlap = periodo_id %in% ventana,
           adelante   = es_trimestre_adelante(periodo_id),
           pandemia   = periodo_id %in% TRIMESTRES_PANDEMIA,
           h          = idx_overlap_ini - match(periodo_id, periodos),
           serie_modelo = periodo_id %in% TRIMESTRES_SERIE_MODELO) %>%   # D-100 (DD-10): h sin cambio
    arrange(variante, lectura, periodo_id)

  # 5e. Correlatos (sección 6): brecha pooled en históricos por grupo
  correlatos <- bind_rows(pmap(
    expand_grid(variante = VARIANTES, lectura = LECTURAS_DETALLE, agregacion = AGREGACIONES_PLACEBO,
                muestra = MUESTRAS, variable = VARS_CORRELATOS_PLACEBO),
    function(variante, lectura, agregacion, muestra, variable) {
      m   <- mascara_lectura(ocup, lectura) & en_muestra(ocup, muestra)
      val <- valor_lectura(ocup, ocup[[COL_PROB(variante)]], lectura, agregacion,
                           e12c_umbral_lectura(modelos[[variante]], lectura))   # D-100: τ por lectura
      tibble(grupo = ocup[[variable]][m], y = ocup$y_bin[m], pred = val[m], w = ocup$pondera[m]) %>%
        filter(!is.na(grupo)) %>%
        group_by(grupo) %>%
        summarise(n = n(), peso = sum(w), tasa_obs = weighted.mean(y, w),
                  tasa_pred = weighted.mean(pred, w), .groups = "drop") %>%
        mutate(brecha_pp = (tasa_pred - tasa_obs) * 100, variante = variante, lectura = lectura,
               agregacion = agregacion, muestra = muestra, variable = variable)
    })) %>%
    select(variante, lectura, agregacion, muestra, variable, grupo, everything())

  # 5f. Bandas bootstrap (sección 6; réplica e09d §6) — solo principal, variante con θ
  if (HACER_BANDAS) {
    q <- function(x, pr) as.numeric(quantile(x, probs = pr, na.rm = TRUE))
    bandas_tab <- bind_rows(pmap(
      expand_grid(lectura = LECTURAS_PLACEBO, agregacion = AGREGACIONES_PLACEBO),
      function(lectura, agregacion) {
        d <- draws_arr[, lectura, agregacion, ]   # periodos × draws
        tibble(periodo_id = periodos, lectura = lectura, agregacion = agregacion,
               n_draws    = rowSums(!is.na(d)),
               tasa_media = rowMeans(d, na.rm = TRUE), tasa_sd = apply(d, 1, sd, na.rm = TRUE),
               ic_025 = apply(d, 1, q, PROBS_IC_PLACEBO[1]), ic_975 = apply(d, 1, q, PROBS_IC_PLACEBO[2]),
               ic_050 = apply(d, 1, q, PROBS_IC_PLACEBO[3]), ic_950 = apply(d, 1, q, PROBS_IC_PLACEBO[4]))
      })) %>%
      filter(n_draws > 0) %>%
      inner_join(series %>% filter(variante == VARIANTE_BOOT) %>%
                   select(periodo_id, lectura, agregacion, tasa_obs, tasa_punto = tasa_pred,
                          en_overlap, adelante, pandemia, h, serie_modelo),   # D-100: la marca para en_muestra()
                 by = c("periodo_id", "lectura", "agregacion")) %>%
      mutate(dentro_ic95 = tasa_obs >= ic_025 & tasa_obs <= ic_975,
             dentro_ic90 = tasa_obs >= ic_050 & tasa_obs <= ic_950)
    cobertura <- bind_rows(lapply(MUESTRAS, function(mu) {
      bandas_tab[en_muestra(bandas_tab, mu), ] %>%
        group_by(lectura, agregacion) %>%
        summarise(n_trim = n(), cobertura_ic95 = mean(dentro_ic95) * 100,
                  cobertura_ic90 = mean(dentro_ic90) * 100,
                  ancho_medio_ic95_pp = mean(ic_975 - ic_025) * 100, .groups = "drop") %>%
        mutate(muestra = mu)
    }))
    bandas <- list(variante = VARIANTE_BOOT, n_draws = N_DRAWS, umbral = umbral_boot,
                   tabla = as.data.frame(bandas_tab), cobertura = as.data.frame(cobertura),
                   nota = paste("Bandas de incertidumbre paramétrica (coeficientes bootstrap de e12b,",
                                "réplica de e09d); no incluyen el error muestral de la serie observada."),
                   # D-100 (DD-10, campo nuevo): τ con que se clasifican las réplicas de la lectura total
                   umbral_ocupados = e12c_umbral_boot_ocup)
    # D-111: tasas de cada réplica (periodos × agregaciones × réplicas) de no_asal_hibrida, solo si se piden
    if (guardar_draws) bandas$draws <- draws_arr[, "no_asal_hibrida", , , drop = FALSE]
    # D-105 (DP-11, DP-13; campos nuevos, solo con el posterior): réplicas excluidas y, si alguna se
    # excluyó, la banda con todas las que tienen coeficientes (las que dieron error no tienen)
    if (E12C_POST) {
      bandas$nota <- paste("Bandas de incertidumbre paramétrica: el posterior re-estimado sin pesos en cada réplica",
                           "bootstrap de e12b sobre las variables que retiene el LASSO de la réplica (D-105, DP-10 a",
                           "DP-13); las réplicas que no convergen se excluyen y se cuentan. No incluyen el error",
                           "muestral de la serie observada.")
      bandas$ajuste_proyeccion <- AJUSTE_PROYECCION
      bandas$n_replicas        <- e12c_n_boot_post
      bandas$n_no_convergio    <- e12c_n_no_conv
      bandas$n_error           <- e12c_n_error_post
      bandas$n_coef_na         <- e12c_n_coef_na_post
      bandas$n_draws_todas     <- e12c_n_draws_todas
      if (N_DRAWS < e12c_n_draws_todas) {
        bandas$tabla_todas <- as.data.frame(bind_rows(pmap(
          expand_grid(lectura = LECTURAS_PLACEBO, agregacion = AGREGACIONES_PLACEBO),
          function(lectura, agregacion) {
            d <- e12c_draws_todas[, lectura, agregacion, ]   # periodos × draws
            tibble(periodo_id = periodos, lectura = lectura, agregacion = agregacion,
                   n_draws    = rowSums(!is.na(d)),
                   tasa_media = rowMeans(d, na.rm = TRUE), tasa_sd = apply(d, 1, sd, na.rm = TRUE),
                   ic_025 = apply(d, 1, q, PROBS_IC_PLACEBO[1]), ic_975 = apply(d, 1, q, PROBS_IC_PLACEBO[2]),
                   ic_050 = apply(d, 1, q, PROBS_IC_PLACEBO[3]), ic_950 = apply(d, 1, q, PROBS_IC_PLACEBO[4]))
          })) %>% filter(n_draws > 0))
      }
      rm(e12c_draws_todas)
    }
    rm(draws_arr, bandas_tab)
  }

  # 5g. Lectura aparte del trimestre posterior a la ventana (desvío n.º 2 del protocolo):
  #     brecha del modelo y de los benchmarks ingenuos en ese trimestre, y su AUC y Brier.
  #     No entra en ninguna métrica pre-registrada (métricas, skill, horizonte, correlatos
  #     ni cobertura de las bandas: todas filtran con en_muestra()).
  if (any(series$adelante)) {
    adelante_tab <- series %>% filter(adelante) %>%
      select(periodo_id, variante, lectura, agregacion, n, tasa_obs, tasa_pred, brecha_pp) %>%
      left_join(naive %>% filter(adelante) %>%
                  select(periodo_id, lectura, benchmark, brecha_naive_pp) %>%
                  pivot_wider(names_from = benchmark, values_from = brecha_naive_pp,
                              names_prefix = "brecha_pp_"),
                by = c("periodo_id", "lectura")) %>%
      left_join(horizonte %>% filter(adelante) %>% select(periodo_id, variante, lectura, auc, brier_w),
                by = c("periodo_id", "variante", "lectura")) %>%
      arrange(variante, lectura, agregacion)
    for (r in which(adelante_tab$variante == VARIANTES[1] & adelante_tab$lectura == "total")) {
      cat(sprintf("   adelante %s | %-10s total: brecha %+.2f pp (N1 %+.2f, N2 %+.2f)\n",
                  adelante_tab$periodo_id[r], adelante_tab$agregacion[r], adelante_tab$brecha_pp[r],
                  adelante_tab$brecha_pp_N1[r], adelante_tab$brecha_pp_N2[r]))
    }
  }

  # Resumen breve por variante y lectura (sin pandemia, umbral cal)
  res <- metricas %>% filter(muestra == "sin_pandemia", agregacion == "umbral_cal") %>%
    left_join(skill %>% filter(muestra == "sin_pandemia", agregacion == "umbral_cal") %>%
                select(variante, lectura, benchmark, skill) %>%
                pivot_wider(names_from = benchmark, values_from = skill, names_prefix = "skill_"),
              by = c("variante", "lectura"))
  for (r in seq_len(nrow(res))) {
    cat(sprintf("   %-9s %-17s sesgo %+5.2f | MAE %4.2f | máx %4.2f pp | r niv %+.2f | r Δ %+.2f | skill N1 %+.2f N2 %+.2f\n",
                res$variante[r], res$lectura[r], res$sesgo_pp[r], res$mae_pp[r], res$max_abs_pp[r],
                res$corr_niveles[r], res$corr_delta[r], res$skill_N1[r], res$skill_N2[r]))
    if (res$variante[r] == VARIANTES_PLACEBO[1] && res$lectura[r] %in% LECTURAS_DETALLE) {
      informe("I-PLACEBO-SKILL", round(res$skill_N1[r], 3),
              paste0("skill contra N1, ", TARGET_RUN, " / ", res$lectura[r], " (umbral calibrado, sin pandemia)", E12C_FAM$sfx),
              "trimestres históricos", n = res$n_trim[r])
      informe("I-PLACEBO-MAE", round(res$mae_pp[r], 3),
              paste0("MAE de la tasa trimestral (pp), ", TARGET_RUN, " / ", res$lectura[r], " (umbral calibrado, sin pandemia)", E12C_FAM$sfx),
              "trimestres históricos", n = res$n_trim[r])
    }
  }
  rm(res)
  if (!is.null(bandas)) {
    cb <- bandas$cobertura %>% filter(muestra == "sin_pandemia", agregacion == "umbral_cal", lectura == "total")
    informe("I-PLACEBO-COBERTURA-IC95", round(cb$cobertura_ic95, 1),
            paste0("cobertura empírica del IC95 de las bandas bootstrap (%), ", TARGET_RUN, " / total (umbral calibrado, sin pandemia)", E12C_FAM$sfx),
            "trimestres históricos", n = cb$n_trim)
    # D-100 (DD-12): la cobertura en la serie pseudo-híbrida (campo que D-093 dejó para la corrida canónica)
    cb <- bandas$cobertura %>% filter(muestra == "sin_pandemia", agregacion == "umbral_cal", lectura == "pseudo_hibrida")
    informe("I-PLACEBO-COBERTURA-IC95-PSEUDO", round(cb$cobertura_ic95, 1),
            paste0("cobertura empírica del IC95 de las bandas bootstrap (%), ", TARGET_RUN, " / pseudo_hibrida (umbral calibrado, sin pandemia)", E12C_FAM$sfx),
            "trimestres históricos", n = cb$n_trim)
    rm(cb)
  }

  # 5h. D-105 (DP-13, desvío n.º 5 punto 6): el placebo con el LASSO penalizado como robustez, solo con el
  #     posterior. Series, métricas de §6 y skill de §7 por lectura y variante, sin bandas, con la
  #     probabilidad prob_<v>_penalizado y los τ del LASSO de cada lectura (umbral_calibracion_penalizado
  #     para las del bloque, umbral_calibracion_ocupados_penalizado para total; desvío n.º 4). Mismas
  #     funciones y mismos trimestres que la lectura principal (en_muestra, calc_metricas, mae_naive).
  if (e12c_con_pen) {
    e12c_tau_pen <- lapply(modelos, function(m) list(umbral_calibracion          = m$umbral_calibracion_penalizado,
                                                     umbral_calibracion_ocupados = m$umbral_calibracion_ocupados_penalizado))
    e12c_series_pen <- bind_rows(pmap(grid, function(variante, lectura, agregacion) {
      m   <- mascara_lectura(ocup, lectura)
      val <- valor_lectura(ocup, ocup[[e12c_col_pen(variante)]], lectura, agregacion,
                           e12c_umbral_lectura(e12c_tau_pen[[variante]], lectura))
      tibble(periodo_id = ocup$periodo_id[m], y = ocup$y_bin[m], pred = val[m], w = ocup$pondera[m]) %>%
        group_by(periodo_id) %>%
        summarise(n = n(), peso = sum(w), tasa_obs = weighted.mean(y, w),
                  tasa_pred = weighted.mean(pred, w), .groups = "drop") %>%
        mutate(variante = variante, lectura = lectura, agregacion = agregacion)
    })) %>%
      mutate(brecha_pp  = (tasa_pred - tasa_obs) * 100,
             en_overlap = periodo_id %in% ventana,
             adelante   = es_trimestre_adelante(periodo_id),
             pandemia   = periodo_id %in% TRIMESTRES_PANDEMIA,
             h          = idx_overlap_ini - match(periodo_id, periodos),
             serie_modelo = periodo_id %in% TRIMESTRES_SERIE_MODELO) %>%
      arrange(variante, lectura, agregacion, periodo_id)
    e12c_metricas_pen <- e12c_series_pen %>% filter(!en_overlap, !adelante) %>%
      group_by(variante, lectura, agregacion) %>%
      group_modify(~ bind_rows(lapply(MUESTRAS, function(mu) calc_metricas(.x, mu)))) %>%
      ungroup()
    e12c_skill_pen <- e12c_metricas_pen %>%
      select(variante, lectura, agregacion, muestra, n_trim, mae_modelo_pp = mae_pp) %>%
      inner_join(mae_naive, by = c("lectura", "muestra"), relationship = "many-to-many") %>%
      mutate(skill = 1 - mae_modelo_pp / mae_naive_pp) %>%
      arrange(variante, lectura, agregacion, muestra, benchmark)
    e12c_robustez_pen <- list(
      umbrales        = lapply(e12c_tau_pen, function(u) list(calibracion          = u$umbral_calibracion,
                                                              calibracion_ocupados = u$umbral_calibracion_ocupados)),
      columna_prob    = setNames(e12c_col_pen(VARIANTES), VARIANTES),
      series          = as.data.frame(e12c_series_pen),
      metricas        = as.data.frame(e12c_metricas_pen),
      skill           = as.data.frame(e12c_skill_pen),
      chequeo_interno = as.data.frame(e12c_chequeo_pen),
      nota            = paste("Robustez del desvío n.º 5 (punto 6): el placebo con el ajuste penalizado (LASSO en",
                              "λ.1se), clasificado con los τ calibrados sobre su probabilidad; sin bandas. Los",
                              "criterios de la sección 7 se leen con el posterior."))
    e12c_res_pen <- e12c_metricas_pen %>% filter(muestra == "sin_pandemia", agregacion == "umbral_cal")
    for (r in seq_len(nrow(e12c_res_pen))) {
      cat(sprintf("   (LASSO, robustez) %-9s %-17s sesgo %+5.2f | MAE %4.2f pp\n",
                  e12c_res_pen$variante[r], e12c_res_pen$lectura[r], e12c_res_pen$sesgo_pp[r], e12c_res_pen$mae_pp[r]))
    }
    rm(e12c_tau_pen, e12c_series_pen, e12c_metricas_pen, e12c_skill_pen, e12c_res_pen)
  }
}


# 🪫 6. Guardado: predicciones + contrato ----------------------------------------
cat("\n── 6. Guardado ─────────────────────────────────────────────────────\n")

pred_out <- ocup %>%
  select(all_of(CLAVES), pondera, y_bin, en_overlap, adelante, pandemia, in_test, bloque_predicho,
         asal_categoria, condicion_formalidad, all_of(VARS_CORRELATOS_PLACEBO),
         any_of(COL_PROB_PROD), all_of(COL_PROB(VARIANTES)),
         all_of(if (e12c_con_pen) e12c_col_pen(VARIANTES) else character(0)))   # D-105: robustez, solo con el posterior
saveRDS(pred_out, PATH_E12C_PRED(TARGET_RUN, E12C_FAM$sufijo))

protocolo_commit <- tryCatch(
  system2("git", c("log", "-n", "1", "--format=%h", "--", shQuote(PATH_PLACEBO_PROTOCOLO)),
          stdout = TRUE, stderr = FALSE)[1],
  error = function(e) NA_character_
)

contrato_e12c <- list(
  script            = "e12c_placebo_backcast.R",
  fecha             = Sys.time(),
  protocolo_commit  = protocolo_commit,
  sufijo_modelo     = E12C_FAM$sufijo,   # D-095: con el GLM, SUFIJO_MODELO_GLM
  target            = TARGET_RUN,
  rol               = if (ES_FIDELIDAD) MODO_FIDELIDAD_PLACEBO else TARGETS_PLACEBO[[TARGET_RUN]]$rol,
  modo_fidelidad    = ES_FIDELIDAD,
  variantes         = VARIANTES,
  # D-100 (DD-10): `calibracion` es el τ vigente, como hasta D-099 (con la regla del bloque, el del
  # bloque); campos nuevos: el τ de todos los ocupados (lectura total) y el universo de `calibracion`
  # D-105 (DP-13): con el posterior, calibracion y calibracion_ocupados son los del posterior y los del
  # LASSO van en dos campos nuevos (solo con el posterior y en los targets)
  umbrales          = lapply(modelos, function(m) c(list(calibracion = m$umbral_calibracion,
                                                        youden = m$umbral_youden,
                                                        calibracion_ocupados = m$umbral_calibracion_ocupados,
                                                        universo = m$universo_tau$calibracion),
                                                   if (e12c_con_pen) list(
                                                     calibracion_penalizado          = m$umbral_calibracion_penalizado,
                                                     calibracion_ocupados_penalizado = m$umbral_calibracion_ocupados_penalizado))),
  lambda_1se        = lapply(modelos, function(m) m$cv_fit$lambda.1se),
  n_cols_X          = n_cols_X,
  # Universo
  n_panel_total     = n_panel_total,
  n_ocupados        = n_ocupados,
  n_sin_theta       = n_sin_theta,
  n_y_na            = n_y_na,
  n_universo        = nrow(ocup),
  n_overlap         = sum(ocup$en_overlap),
  n_historicos      = sum(!ocup$en_overlap & !ocup$adelante & ocup$serie_modelo),   # D-100: filas marcadas
  n_adelante        = sum(ocup$adelante),
  n_trim_historicos = N_TRIM_HIST,                                                    # D-100: trimestres marcados
  n_test_overlap    = if (ES_FIDELIDAD) NA_integer_ else sum(ocup$in_test),
  periodos          = periodos,
  tipo_estimacion_ocupados = tabla_tipo,
  n_no_aplica_presentes    = n_no_aplica_presentes,
  # Decisiones 1 y 2
  bloques           = list(regla_primaria   = "condicion_formalidad ∉ {Formal, No formal} (e08k §3)",
                           regla_secundaria = paste0("categoria_ocupacional != ", CATEGORIA_ASALARIADO),
                           cruce            = as.data.frame(cruce_bloques),
                           n_discordantes   = n_discordantes,
                           por_periodo      = as.data.frame(bloque_por_periodo)),
  theta_check       = theta_check,
  # Chequeos del arnés
  fidelidad         = fidelidad,
  chequeo_interno   = if (!is.null(chequeo_interno)) as.data.frame(chequeo_interno),
  # Resultados (protocolo secciones 5-7)
  lecturas          = LECTURAS_PLACEBO,
  agregaciones      = AGREGACIONES_PLACEBO,
  series            = if (!is.null(series))     as.data.frame(series),
  metricas          = if (!is.null(metricas))   as.data.frame(metricas),
  benchmarks        = if (!is.null(naive)) list(
                        n1 = n1, n2 = as.data.frame(n2), series_naive = as.data.frame(naive),
                        nota_no_asal_hibrida = sprintf(paste(
                          "N1/N2 de no_asal_hibrida usan el universo de no_asal_categoria,",
                          "que coincide con el bloque de la híbrida salvo en %d filas discordantes."),
                          n_discordantes)),
  skill             = if (!is.null(skill))      as.data.frame(skill),
  horizonte         = if (!is.null(horizonte))  as.data.frame(horizonte),
  correlatos        = if (!is.null(correlatos)) as.data.frame(correlatos),
  bandas            = bandas,
  # Desvío n.º 2 del protocolo: el trimestre posterior a la ventana, aparte
  adelante          = if (!is.null(adelante_tab)) list(
                        trimestres = unique(adelante_tab$periodo_id),
                        tabla      = as.data.frame(adelante_tab),
                        nota       = paste("Trimestre observado posterior a la ventana de entrenamiento",
                                           "(desvío n.º 2 del PROTOCOLO): lectura aparte, hacia adelante;",
                                           "no entra en métricas, skill, horizonte, correlatos ni bandas.")),
  # D-098 (campos nuevos, solo modo fidelidad; NA en los targets): universo de la fidelidad =
  # Observados de la ventana y de los posteriores; los anteriores a la ventana se excluyen
  n_observados_previos_excluidos = e12c_n_previos,
  trimestres_fidelidad           = e12c_trim_fidelidad,
  # D-100 (DD-10, desvío n.º 4; campos nuevos): históricos = anteriores a la ventana y en
  # TRIMESTRES_SERIE_MODELO (marca serie_modelo); h conserva su definición, así que con la regla del
  # bloque los históricos van de h_min_historico a h_max_historico (NA en modo fidelidad, sin históricos)
  regla_nivel                    = REGLA_NIVEL,
  trimestres_historicos          = e12c_trim_hist,
  h_min_historico                = e12c_h_min_hist,
  h_max_historico                = e12c_h_max_hist,
  n_historicos_fuera_serie_modelo = sum(!ocup$en_overlap & !ocup$adelante & !ocup$serie_modelo),
  # D-105 (DP-3, DP-4; campo nuevo, en los dos modos): el ajuste con que se predijo prob_<v>
  ajuste_proyeccion              = AJUSTE_PROYECCION
)
# D-105 (DP-13; campo nuevo, solo con el posterior y en los targets): la robustez con el LASSO penalizado
if (e12c_con_pen) contrato_e12c$robustez_penalizado <- e12c_robustez_pen
if (FAMILIA != "GLM") contrato_e12c$familia <- FAMILIA   # D-095 (campo nuevo, solo LPM y SLS)
saveRDS(contrato_e12c, PATH_E12C_CONTRATO(TARGET_RUN, E12C_FAM$sufijo))


# 📑 Checklist -----------------------------------------------------------------
cat("\n═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  📋 RESUMEN SCRIPT e12c — BACKCAST PLACEBO | %s\n", TARGET_RUN))
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  Universo: %s ocupados | históricos %s | overlap %s | adelante %s | trimestres %d\n",
            fmt_n(nrow(ocup)), fmt_n(sum(!ocup$en_overlap & !ocup$adelante & ocup$serie_modelo)), fmt_n(sum(ocup$en_overlap)),
            fmt_n(sum(ocup$adelante)), length(periodos)))
if (E12C_POST) {
  cat(sprintf("  Ajuste: posterior (D-105)%s%s\n",
              if (e12c_con_pen) " | robustez con el LASSO en robustez_penalizado" else "",
              if (!is.null(bandas)) sprintf(" | bandas con %d de %d réplicas (no convergieron o con error: %d)",
                                            bandas$n_draws, bandas$n_replicas, bandas$n_no_convergio) else ""))
}
if (ES_FIDELIDAD) {
  cat(sprintf("  Fidelidad vs e08b/c08: %s\n", if (fidelidad$reproduce) "REPRODUCE ✅" else "NO REPRODUCE ❌"))
} else {
  cat(sprintf("  Chequeo interno vs e12b: %s\n",
              if (all(chequeo_interno$ok)) "REPRODUCE ✅" else "NO REPRODUCE ❌"))
  if (!is.null(bandas)) {
    cb95 <- bandas$cobertura %>% filter(muestra == "sin_pandemia", agregacion == "umbral_cal")
    for (r in seq_len(nrow(cb95))) {
      cat(sprintf("  Bandas %-17s cobertura IC95 %5.1f%% | ancho medio %.2f pp (sin pandemia)\n",
                  cb95$lectura[r], cb95$cobertura_ic95[r], cb95$ancho_medio_ic95_pp[r]))
    }
  }
}
cat("\n  📑 CHECKLIST DE SALIDAS:\n")
for (pth in c(PATH_E12C_PRED(TARGET_RUN, E12C_FAM$sufijo), PATH_E12C_CONTRATO(TARGET_RUN, E12C_FAM$sufijo))) {
  cat(sprintf("  [%s] %s\n", if (file.exists(pth)) "✅" else "❌", basename(pth)))
}
cat("═══════════════════════════════════════════════════════════════════\n")

arnes_ok <- if (ES_FIDELIDAD) fidelidad$reproduce else all(chequeo_interno$ok)
n_fallidos <- if (ES_FIDELIDAD) sum(!fidelidad$tabla$ok[fidelidad$tabla$bloqueante]) else sum(!chequeo_interno$ok)

rm(ocup, pred_out, contrato_e12c, modelos)
invisible(gc(verbose = FALSE))

cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")

# El contrato ya quedó guardado con el resultado del chequeo: el freno deja registro.
if (ES_FIDELIDAD) {
  hard_stop(arnes_ok, "TEST DE FIDELIDAD NO REPRODUCE e08b/c08. No correr ningún placebo con e12c.",
            id = "F-PLACEBO-FIDELIDAD-BACKCAST", valor = n_fallidos, umbral = 0,
            metrica = paste0("campos bloqueantes del test de fidelidad (probabilidad fila por fila, n, AUC, MAE, tasas) que no reproducen ",
                             E12C_FAM$prod_08, E12C_FAM$sfx),
            universo = "ocupados observados de la ventana y de los trimestres posteriores")
} else {
  hard_stop(arnes_ok, "El arnés de e12c NO reproduce el AUC test de e12b. Revisar bake/predict antes de leer resultados.",
            id = "F-PLACEBO-ARNES", valor = n_fallidos, umbral = 0,
            metrica = paste0("variantes de ", TARGET_RUN, " cuyo AUC de prueba en e12c no reproduce el de e12b", E12C_FAM$sfx),
            universo = "claves de prueba de e12b")
}

cat(sprintf("\n✅ e12c completado (%s)\n", TARGET_RUN))
invisible(arnes_ok)
}


# 🪫 7. Corrida: fidelidad y después los targets ----------------------------------
# D-095: bucle interno por familia (FAMILIAS_PLACEBO, config §12; en la canónica solo el GLM). Cada familia corre su
# fidelidad primero (la compuerta de sus targets).
# D-111: con options(e12c.solo_funciones = TRUE), source() define las funciones y no corre nada (lo usa e13n).
if (!isTRUE(getOption("e12c.solo_funciones"))) {
for (e12c_fam in FAMILIAS_PLACEBO) {
for (tg in TARGETS_CORRIDA_PLACEBO) {
  cat(sprintf("\n%s\n  ▶ e12c | target %d/%d: %s%s\n%s\n", strrep("═", 67),
              match(tg, TARGETS_CORRIDA_PLACEBO), length(TARGETS_CORRIDA_PLACEBO), tg,
              if (e12c_fam == "GLM") "" else paste0(" | familia ", e12c_fam), strrep("═", 67)))
  correr_target_e12c(tg, e12c_fam)
  invisible(gc(verbose = FALSE))
}
}

cat("Tiempo total e12c:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
cat("\n✅ Script e12c completado exitosamente\n")
}
