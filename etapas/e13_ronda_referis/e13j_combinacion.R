# 🌟 e13j_combinacion.R 🌟 ####
# D-095 (referí 2, comentario 3; desvío n.º 3 del protocolo del placebo, aprobado por Germán el 1/12/2026): la
# comparación formal de la regla vigente con las combinaciones de las tres familias, con una función de pérdida y un
# criterio de decisión fijados antes de ver ningún resultado del LPM o del SLS.
#
# REGLAS (E13J_REGLAS, config §12). La combinación opera solo en el bloque predicho (no asalariados); lo observado y
#   la medida vieja quedan fijos.
#   R0  GLM con su τ del bloque (la vigente) · R1 LPM y R2 SLS solos, con su τ del bloque (contexto)
#   R3  promedio simple de las tres tasas del bloque (cada familia con su τ): promedio de clases agregado, no voto
#   R4  varianza inversa sobre esas tasas, pesos fijos w_f ∝ 1/var_f de e13i (R3 es su caso de pesos iguales)
#   R5  (informativa) probabilidad media de las tres familias (LPM y SLS recortadas) con τ recalibrado sobre el
#       bloque de la ventana, con GRILLA_UMBRAL_CALIBRACION y la regla de e08b_calibrar_tau
#   R6  (informativa) retropredicción pura del GLM: cada fila del bloque con el τ de todos los ocupados
#   R7  (informativa) suma de probabilidades del GLM
#
# PÉRDIDA: error absoluto medio (pp) de la tasa trimestral ponderada del bloque contra la clasificación observada
#   (formalidad_valida, regla dual); además sesgo, máximo y correlación de los cambios trimestrales.
# DÓNDE: formalidad en los cuatro previos (tramo anio_opuesto, 4T2023 a 3T2024, viviendas no vistas: la medida que
#   decide), en la ventana (dentro de muestra) y en 4T2025 (control), con todas las viviendas y con las no vistas.
#   Placebo: 28 trimestres históricos, con y sin pandemia, lecturas no_asal_hibrida y pseudo_hibrida, agregación
#   umbral_cal (R7 = suma de probabilidades), tres targets, dos variantes; R4 solo en el principal con θ (el único
#   con bandas); N1, N2 y skill para cada regla. El placebo informa, no decide.
# CRITERIO: D = MAE(Rk) − MAE(R0), k ∈ {R3, R4}, bootstrap pareado por vivienda (N_BOOT_THETA réplicas,
#   set.seed(SEED_GLOBAL) una vez), intervalo BC al 95 % con la mecánica de D-102 (comparar_ajustes_D102.R: p0 con
#   la mitad de los empates, Φ(2·z0 ± 1,96), percentil simple si p0 es 0 o 1). Modelos, τ y pesos fijos entre
#   réplicas. Si el intervalo incluye el cero, queda R0; si excluye el cero del lado de Rk, se declara que Rk supera a
#   R0 y adoptarla es otra decisión de los autores, con su corrida. D-095 no cambia la serie publicada.
#
# INPUTS: PATH_E13I_CONTRATO · PATH_08_PANEL_CONSOLIDADO · PATH_02_PANEL_TAX · PATH_08_CONTRATO_LPM/_GLM/_SLS ·
#   e09d_contrato_ci_bootstrap.rds · PATH_E12C_CONTRATO y PATH_E12C_PRED de cada target y familia (sufijo de la
#   familia) · PATH_PLACEBO_CONFIG
# OUTPUTS: PATH_E13J_CONTRATO (rdos/contratos/e13j_contrato_combinacion.rds) · PATH_E13J_TXT (rdos/reportes/)
# CONTROLES: frenos F-13J-INSUMOS, F-13J-TAU, F-13J-FM, F-13J-BOOT, F-13J-SERIE, F-13J-PLACEBO; informes
#   I-13J-MAE, I-13J-MARGEN, I-13J-TAU-R5.
# TIEMPO Y RAM ESTIMADOS: 3 a 6 minutos; pico de unos 3 GB (el panel consolidado, después un archivo de predicciones
#   del placebo por vez).

suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(ggplot2)
})
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "regla_hibrida.R"))   # bloque_predicho(), HIBRIDA_TIPO_OBSERVADO
if (!exists("metricas_fuera_muestra")) source(here::here("lib", "fuera_muestra.R"), encoding = "UTF-8")
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")   # TARGETS_PLACEBO, VARIANTES_PLACEBO, es_trimestre_adelante()

t_inicio <- proc.time()
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "| salidas en", RUTA_OUTPUTS, "\n")
ID_VAR <- "id_individuo_hist"
e13j_fam    <- c("GLM", "LPM", "SLS")
e13j_reglas <- names(E13J_REGLAS)
e13j_mp     <- E13J_MEDIDA_PRINCIPAL
e13j_txt <- c("D-095: comparación de reglas de combinación de las tres familias (referí 2, comentario 3)",
       paste("Corrida:", format(Sys.time(), "%Y-%m-%d %H:%M"), "| salidas:", RUTA_OUTPUTS), "")
e13j_linea <- function(...) { s <- paste0(...); cat(s, "\n"); e13j_txt <<- c(e13j_txt, s); invisible(s) }
e13j_tabla_txt <- function(df, dig = 3) {
  out <- as.data.frame(df)
  for (c in names(out)) if (is.numeric(out[[c]]) && !is.integer(out[[c]]))
    out[[c]] <- formatC(out[[c]], format = "f", digits = dig, decimal.mark = ",")
  capture.output(print(out, row.names = FALSE, right = TRUE))
}
e13j_f3 <- function(x) formatC(x, format = "f", digits = 3, decimal.mark = ",")

# 🚦 0. Premisas e insumos ---------------------------------------------------------------------------------
e13j_premisas <- c(regla_A = identical(REGLA_NIVEL, "A"), ajuste_posterior = identical(AJUSTE_PROYECCION, "posterior"),
                   reglas = identical(e13j_reglas, paste0("R", 0:7)) && identical(E13J_REGLA_BASE, "R0") &&
                     all(E13J_REGLAS_DECIDEN %in% e13j_reglas) && identical(unname(E13J_FAMILIA_REGLA), e13j_fam),
                   medida = identical(e13j_mp$universo, "bloque_predicho") && e13j_mp$muestra %in% c("todos", "no_vistos"),
                   # el percentil simple y la BC al mismo nivel (los dos de D-102): Φ⁻¹ de los dos cuantiles, a dos
                   # decimales (los de 1,96), es ∓E13J_Z_BC
                   nivel_ic = length(E13J_PROB_IC_SIMPLE) == 2L &&
                     all(round(qnorm(E13J_PROB_IC_SIMPLE), 2) == c(-E13J_Z_BC, E13J_Z_BC)))
hard_stop(all(e13j_premisas),
          paste("e13j: premisas que no se cumplen:", paste(names(e13j_premisas)[!e13j_premisas], collapse = ", ")),
          id = "F-13J-INSUMOS", valor = sum(!e13j_premisas), umbral = 0,
          metrica = "premisas de la etapa que no se cumplen (regla A, ajuste posterior, reglas R0 a R7 y familias, medida principal, nivel de los dos intervalos)",
          universo = "configuración de la corrida")
e13j_targets  <- names(TARGETS_PLACEBO)
e13j_principal <- names(Filter(function(s) s$rol == "principal", TARGETS_PLACEBO))
e13j_path_09d <- file.path(DIR_CONTRATOS, "e09d_contrato_ci_bootstrap.rds")
e13j_c08_rutas <- c(GLM = PATH_08_CONTRATO_GLM, LPM = PATH_08_CONTRATO_LPM, SLS = PATH_08_CONTRATO_SLS)
e13j_insumos <- c(PATH_E13I_CONTRATO, PATH_08_PANEL_CONSOLIDADO, PATH_02_PANEL_TAX, e13j_c08_rutas, e13j_path_09d,
                  unlist(lapply(e13j_targets, function(t) unlist(lapply(e13j_fam, function(f)
                    c(PATH_E12C_CONTRATO(t, SUFIJO_MODELO_FAMILIA[[f]]), PATH_E12C_PRED(t, SUFIJO_MODELO_FAMILIA[[f]])))))))
e13j_faltan <- e13j_insumos[!file.exists(e13j_insumos)]
hard_stop(!length(e13j_faltan), paste("e13j: faltan insumos:", paste(basename(e13j_faltan), collapse = ", ")),
          id = "F-13J-INSUMOS", valor = length(e13j_faltan), umbral = 0, metrica = "insumos de e13j que no existen",
          universo = "rdos/ de la corrida", n = length(e13j_insumos))
rm(e13j_faltan)

# 📑 1. Contratos: τ de cada familia (e08) y pesos de la R4 (e13i) ----------------------------------------------
cat("\n── 1. Umbrales y pesos ──\n")
e13j_c08 <- lapply(e13j_c08_rutas, readRDS)
e13j_tau   <- vapply(e13j_fam, function(f) campo_contrato(e13j_c08[[f]], "umbral_calibracion", paste("e08", f)), numeric(1))
e13j_tau_b <- vapply(e13j_fam, function(f) campo_contrato(e13j_c08[[f]], "umbral_calibracion_regla_B", paste("e08", f)), numeric(1))
e13j_c13i  <- readRDS(PATH_E13I_CONTRATO)
e13j_w <- e13j_c13i$pesos_ivw[e13j_fam]
e13j_ok_c <- vapply(e13j_fam, function(f) identical(e13j_c08[[f]]$regla_nivel, "A") &&
                      identical(e13j_c08[[f]]$umbral_calibracion, e13j_c08[[f]]$umbral_calibracion_regla_A), logical(1))
e13j_ok_i <- isTRUE(all(e13j_c13i$fidelidad$ok)) && !anyNA(e13j_w) && all(e13j_w > 0) && abs(sum(e13j_w) - 1) <= E13J_TOL_FM &&
  isTRUE(all.equal(unname(e13j_c13i$umbrales[e13j_fam]), unname(e13j_tau), tolerance = 0)) &&
  identical(e13j_c13i$ajuste_proyeccion, AJUSTE_PROYECCION)
hard_stop(all(e13j_ok_c) && e13j_ok_i,
          "e13j: contratos de e08 sin la regla del bloque, o e13i con otros τ, sin fidelidad aprobada o con pesos inválidos",
          id = "F-13J-INSUMOS", valor = sum(!e13j_ok_c) + !e13j_ok_i, umbral = 0,
          metrica = "contratos de e08 con otra regla + contrato de e13i incoherente (τ, fidelidad, pesos que no suman 1, ajuste)",
          universo = "contratos de e08a, e08b, e08c y e13i", n = 4L)
e13j_linea("Umbrales del bloque (e08): ", paste(e13j_fam, e13j_f3(e13j_tau), sep = " ", collapse = " | "),
      " | de todos los ocupados: ", paste(e13j_fam, e13j_f3(e13j_tau_b), sep = " ", collapse = " | "))
e13j_linea("Pesos de la R4 (e13i, w_f ∝ 1/var_f en ", length(e13j_c13i$trimestres_varianza), " trimestres históricos): ",
      paste(e13j_fam, e13j_f3(e13j_w), sep = " ", collapse = " | "))

# 📥 2. Panel consolidado ---------------------------------------------------------------------------------------
cat("\n── 2. Panel consolidado ──\n")
e13j_cf <- readRDS(PATH_02_PANEL_TAX)[, c(ID_VAR, "periodo_id", "condicion_formalidad")]
hard_stop(anyDuplicated(e13j_cf[, c(ID_VAR, "periodo_id")]) == 0, "e13j: panel 02 con claves duplicadas")
e13j_cf_clave <- paste(e13j_cf[[ID_VAR]], e13j_cf$periodo_id); e13j_cf_val <- as.character(e13j_cf$condicion_formalidad)
rm(e13j_cf); invisible(gc(verbose = FALSE))

e13j_col_f <- function(tipo, f) paste0(tipo, SUFIJO_MODELO_FAMILIA[[f]], "_pea")
e13j_col_p <- vapply(e13j_fam, function(f) e13j_col_f("prob_formal_", f), character(1))
e13j_col_c <- vapply(e13j_fam, function(f) e13j_col_f("formalidad_clase_cal_", f), character(1))
e13j_col_c_ocup <- e13j_col_f("formalidad_clase_cal_ocup_", "GLM")
e13j_col_hib    <- e13j_col_f("formalidad_hibrida_", "GLM")
e13j_col_org    <- e13j_col_f("origen_hibrida_", "GLM")
e13j_cols <- c(ID_VAR, "periodo_id", "condicion_actividad", "tipo_estimacion_pea", "formalidad_valida", "pondera",
          e13j_col_p, e13j_col_c, e13j_col_c_ocup, e13j_col_hib, e13j_col_org)
e13j_pn <- readRDS(PATH_08_PANEL_CONSOLIDADO)
hard_stop(all(e13j_cols %in% names(e13j_pn)), paste("e13j: al panel consolidado le faltan:", paste(setdiff(e13j_cols, names(e13j_pn)), collapse = ", ")))
# Viviendas de la ventana: todo el panel, como e08a/b/c (hogares_ventana) y D-102
e13j_hv <- unique(hogar_de_id_hist(e13j_pn[[ID_VAR]][e13j_pn$periodo_id %in% TRIMESTRES_FORMALIDAD]))
e13j_pn <- as.data.frame(e13j_pn)
e13j_pn <- e13j_pn[e13j_pn$condicion_actividad %in% "Ocupado" & !is.na(e13j_pn[[e13j_col_p[["GLM"]]]]), e13j_cols]
invisible(gc(verbose = FALSE))
for (e13j_k in c("tipo_estimacion_pea", "formalidad_valida", e13j_col_c, e13j_col_c_ocup, e13j_col_hib, e13j_col_org))
  e13j_pn[[e13j_k]] <- as.character(e13j_pn[[e13j_k]])
rm(e13j_k)
hard_stop(anyDuplicated(paste(e13j_pn[[ID_VAR]], e13j_pn$periodo_id)) == 0, "e13j: panel consolidado con claves duplicadas")
e13j_pn$cf     <- e13j_cf_val[match(paste(e13j_pn[[ID_VAR]], e13j_pn$periodo_id), e13j_cf_clave)]
e13j_pn$bloque <- bloque_predicho(e13j_pn$cf)
e13j_pn$obs    <- e13j_pn$tipo_estimacion_pea %in% HIBRIDA_TIPO_OBSERVADO
e13j_pn$y      <- ifelse(e13j_pn$obs, as.integer(e13j_pn$formalidad_valida == "Formal oficial"), NA_integer_)
e13j_pn$viv    <- hogar_de_id_hist(e13j_pn[[ID_VAR]])
e13j_pn$visto  <- e13j_pn$viv %in% e13j_hv
rm(e13j_cf_clave, e13j_cf_val); invisible(gc(verbose = FALSE))
e13j_n_hv <- vapply(e13j_fam, function(f) as.numeric(campo_contrato(e13j_c08[[f]]$hogares_ventana, "n_hogares", paste("e08", f))), numeric(1))
e13j_n_sinp <- sum(is.na(e13j_pn[[e13j_col_p[["LPM"]]]]) | is.na(e13j_pn[[e13j_col_p[["SLS"]]]]))
hard_stop(all(e13j_n_hv == length(e13j_hv)) && e13j_n_sinp == 0L && !anyNA(e13j_pn$viv) && !anyNA(e13j_pn$pondera),
          sprintf("e13j: viviendas de la ventana %d (e08: %s) o %d ocupados sin la probabilidad de las tres familias",
                  length(e13j_hv), paste(e13j_n_hv, collapse = "/"), e13j_n_sinp),
          id = "F-13J-FM", valor = sum(e13j_n_hv != length(e13j_hv)) + e13j_n_sinp, umbral = 0,
          metrica = "familias con otro número de viviendas de la ventana que e08 + ocupados sin las tres probabilidades",
          universo = "ocupados con probabilidad del GLM en el panel consolidado", n = nrow(e13j_pn))
e13j_p  <- sapply(e13j_fam, function(f) e13j_pn[[e13j_col_p[[f]]]])          # filas × familias (LPM y SLS ya recortadas, como pred_clip)
e13j_cl <- sapply(e13j_fam, function(f) as.numeric(e13j_p[, f] >= e13j_tau[[f]]))
cat("  Ocupados con probabilidad:", format(nrow(e13j_pn), big.mark = "."), "| viviendas de la ventana:", format(length(e13j_hv), big.mark = "."), "\n")

# F-13J-TAU: la clase con el τ de cada familia es la columna del panel; la del τ de todos los ocupados del GLM, también
e13j_dist <- vapply(e13j_fam, function(f) {
  m <- !is.na(e13j_pn[[e13j_col_c[[f]]]]); sum((e13j_cl[m, f] == 1) != (e13j_pn[[e13j_col_c[[f]]]][m] == "Formal"))
}, numeric(1))
e13j_m <- !is.na(e13j_pn[[e13j_col_c_ocup]])
e13j_dist_ocup <- sum((e13j_p[e13j_m, "GLM"] >= e13j_tau_b[["GLM"]]) != (e13j_pn[[e13j_col_c_ocup]][e13j_m] == "Formal"))
rm(e13j_m)
hard_stop(sum(e13j_dist) + e13j_dist_ocup == 0,
          paste0("e13j: la clase p ≥ τ no reproduce las columnas del panel (", paste(e13j_fam, e13j_dist, collapse = ", "),
                 "; GLM con τ de todos los ocupados: ", e13j_dist_ocup, ")"),
          id = "F-13J-TAU", valor = sum(e13j_dist) + e13j_dist_ocup, umbral = 0,
          metrica = "filas con p ≥ τ distinta de formalidad_clase_cal (tres familias) y de la clase _ocup del GLM",
          universo = "ocupados con probabilidad del GLM en el panel consolidado", n = nrow(e13j_pn))

# R5: τ recalibrado de la probabilidad media sobre el bloque de la ventana (regla de e08b_calibrar_tau)
e13j_calibrar <- function(p, y, w, grilla) {
  tasa_obs <- weighted.mean(y, w)
  tasas    <- vapply(grilla, function(u) weighted.mean(as.integer(p >= u), w), numeric(1))
  k        <- which.min(abs(tasas - tasa_obs))
  list(n = length(y), tasa_obs = tasa_obs, umbral = grilla[k], tasa_pred = tasas[k], en_borde = k %in% c(1L, length(grilla)))
}
e13j_pbar <- rowMeans(e13j_p)
e13j_m_tau <- e13j_pn$obs & e13j_pn$periodo_id %in% TRIMESTRES_TAU & e13j_pn$bloque
e13j_tau5 <- e13j_calibrar(e13j_pbar[e13j_m_tau], e13j_pn$y[e13j_m_tau], e13j_pn$pondera[e13j_m_tau], GRILLA_UMBRAL_CALIBRACION)
# La misma función reproduce el τ del bloque de cada familia de e08 (prueba de que el universo es el de producción)
e13j_tau_rec <- vapply(e13j_fam, function(f) e13j_calibrar(e13j_p[e13j_m_tau, f], e13j_pn$y[e13j_m_tau], e13j_pn$pondera[e13j_m_tau], GRILLA_UMBRAL_CALIBRACION)$umbral, numeric(1))
hard_stop(max(abs(e13j_tau_rec - e13j_tau)) <= E13J_TOL_FM,
          paste("e13j: el τ del bloque recalculado no es el de e08:", paste(e13j_fam, e13j_f3(e13j_tau_rec), collapse = ", ")),
          id = "F-13J-TAU", valor = max(abs(e13j_tau_rec - e13j_tau)), umbral = E13J_TOL_FM,
          metrica = "máx |τ del bloque recalculado sobre el panel - umbral_calibracion de e08| (tres familias)",
          universo = "Observado del bloque en TRIMESTRES_TAU", n = sum(e13j_m_tau))
informe("I-13J-TAU-R5", e13j_tau5$umbral, "τ de la R5 (probabilidad media de las tres familias) recalibrado sobre el bloque de la ventana",
        "Observado del bloque en TRIMESTRES_TAU", n = e13j_tau5$n)
if (e13j_tau5$en_borde) e13j_linea("AVISO: el τ de la R5 cae en un extremo de GRILLA_UMBRAL_CALIBRACION (R5 es informativa; se declara).")
e13j_linea("τ de la R5 (probabilidad media, recalibrado sobre el bloque de la ventana): ", e13j_f3(e13j_tau5$umbral),
      " | tasa observada ", e13j_f3(100 * e13j_tau5$tasa_obs), " %, clasificada ", e13j_f3(100 * e13j_tau5$tasa_pred), " %")
rm(e13j_m_tau, e13j_tau_rec)

# Valor de cada regla individual por fila (R3 y R4 son combinaciones de tasas: se arman después)
e13j_val <- cbind(R0 = e13j_cl[, "GLM"], R1 = e13j_cl[, "LPM"], R2 = e13j_cl[, "SLS"],
             R5 = as.numeric(e13j_pbar >= e13j_tau5$umbral), R6 = as.numeric(e13j_p[, "GLM"] >= e13j_tau_b[["GLM"]]), R7 = e13j_p[, "GLM"])
e13j_combinar <- function(t) {   # t: data.frame con R0, R1, R2, R5, R6, R7 (tasas); agrega R3 y R4 y ordena R0..R7
  t$R3 <- (t$R0 + t$R1 + t$R2) / 3
  t$R4 <- e13j_w[["GLM"]] * t$R0 + e13j_w[["LPM"]] * t$R1 + e13j_w[["SLS"]] * t$R2
  t[, c(setdiff(names(t), e13j_reglas), e13j_reglas)]
}

# 🔎 3. Fidelidad: tasas de cada familia = fuera_muestra de e08a/b/c (F-13J-FM) ---------------------------------
cat("\n── 3. Fidelidad contra fuera_muestra de e08 ──\n")
e13j_fid_fm <- do.call(rbind, lapply(e13j_fam, function(f) {
  fm <- metricas_fuera_muestra(y = e13j_pn$y, p = e13j_p[, f], w = e13j_pn$pondera, periodo = e13j_pn$periodo_id, hogar = e13j_pn$viv,
                               bloque = e13j_pn$bloque, umbral = e13j_tau[[f]], umbral_alt = e13j_tau_b[[f]],
                               previos = TRIMESTRES_PREVIOS, posteriores = TRIMESTRES_POSTERIORES,
                               hogares_ventana = e13j_hv, trimestres_tau_alt = TRIMESTRES_TAU)$fuera_muestra
  ref <- as.data.frame(campo_contrato(e13j_c08[[f]], "fuera_muestra", paste("e08", f)))
  kk  <- function(d) paste(d$periodo, d$muestra, d$universo)
  j   <- match(kk(ref), kk(fm))
  ok_f <- !anyNA(j) && nrow(fm) == nrow(ref) && all(fm$n[j] == ref$n)
  dif <- if (ok_f) max(abs(c(fm$tasa_obs[j] - ref$tasa_obs, fm$tasa_pred_cal[j] - ref$tasa_pred_cal,
                             fm$tasa_pred_cal_alt[j] - ref$tasa_pred_cal_alt, fm$tasa_pred_pr[j] - ref$tasa_pred_pr)),
                       na.rm = TRUE) else Inf
  data.frame(familia = f, filas = nrow(ref), filas_y_n_iguales = ok_f, dif_max = dif, stringsAsFactors = FALSE)
}))
print(e13j_fid_fm, row.names = FALSE)
hard_stop(all(e13j_fid_fm$filas_y_n_iguales) && all(e13j_fid_fm$dif_max <= E13J_TOL_FM),
          "e13j: las tasas por trimestre recalculadas no reproducen fuera_muestra de e08a/b/c",
          id = "F-13J-FM", valor = max(e13j_fid_fm$dif_max), umbral = E13J_TOL_FM,
          metrica = "máx |tasa observada, con τ del bloque, con τ de todos los ocupados y probabilidad media - fuera_muestra de e08| (tres familias)",
          universo = "Observado de TRIMESTRES_PREVIOS y TRIMESTRES_POSTERIORES (todos y no vistos; ocupados y bloque)",
          n = sum(e13j_fid_fm$filas))

# 📊 4. Formalidad: tasa por trimestre de cada regla, pérdidas --------------------------------------------------
cat("\n── 4. Formalidad: reglas por trimestre ──\n")
e13j_tramo <- c(tramos_fuera_muestra(TRIMESTRES_PREVIOS, TRIMESTRES_POSTERIORES),
           setNames(rep("ventana", length(TRIMESTRES_FORMALIDAD)), TRIMESTRES_FORMALIDAD))
e13j_q_eval  <- sort(names(e13j_tramo))
e13j_q_princ <- sort(names(e13j_tramo)[e13j_tramo == e13j_mp$tramo])
hard_stop(length(e13j_q_princ) == 4L && all(e13j_q_princ %in% TRIMESTRES_PREVIOS),
          "e13j: el tramo de la medida principal no son cuatro trimestres previos a la ventana",
          id = "F-13J-INSUMOS", valor = length(e13j_q_princ), umbral = 4L,
          metrica = "trimestres previos a la ventana en el tramo de la medida principal", universo = "configuración de la corrida")
e13j_e_obs <- e13j_pn$obs & e13j_pn$bloque & e13j_pn$periodo_id %in% e13j_q_eval
e13j_tasas_por_trimestre <- function(m) {
  g <- factor(e13j_pn$periodo_id[m], levels = e13j_q_eval)
  w <- e13j_pn$pondera[m]
  W <- as.vector(tapply(w, g, sum))
  agg <- function(x) as.vector(tapply(w * x, g, sum)) / W
  t <- data.frame(periodo_id = e13j_q_eval, n = as.vector(table(g)),
                  n_viviendas = as.vector(tapply(e13j_pn$viv[m], g, function(v) length(unique(v)))),
                  tasa_obs = agg(e13j_pn$y[m]), stringsAsFactors = FALSE)
  for (r in colnames(e13j_val)) t[[r]] <- agg(e13j_val[m, r])
  e13j_combinar(t)
}
e13j_por_trimestre <- do.call(rbind, lapply(c("todos", "no_vistos"), function(mu) {
  m <- e13j_e_obs & (mu == "todos" | !e13j_pn$visto)
  t <- e13j_tasas_por_trimestre(m)
  t <- t[t$n > 0, ]
  cbind(tramo = unname(e13j_tramo[t$periodo_id]), muestra = mu, t, stringsAsFactors = FALSE)
}))
rownames(e13j_por_trimestre) <- NULL
e13j_perdida <- function(t, r) {   # t: filas de un tramo y una muestra, ordenadas por trimestre
  d <- 100 * (t[[r]] - t$tasa_obs)
  dc <- diff(t[[r]]); do <- diff(t$tasa_obs)
  data.frame(regla = r, n_trim = nrow(t), mae_pp = mean(abs(d)), sesgo_pp = mean(d), max_abs_pp = max(abs(d)),
             trimestre_max = t$periodo_id[which.max(abs(d))],
             corr_cambios = if (length(dc) >= 2) suppressWarnings(cor(dc, do)) else NA_real_, stringsAsFactors = FALSE)
}
e13j_perdidas <- do.call(rbind, lapply(split(e13j_por_trimestre, list(e13j_por_trimestre$tramo, e13j_por_trimestre$muestra), drop = TRUE), function(t) {
  t <- t[order(t$periodo_id), ]
  cbind(tramo = t$tramo[1], muestra = t$muestra[1], do.call(rbind, lapply(e13j_reglas, function(r) e13j_perdida(t, r))),
        stringsAsFactors = FALSE)
}))
rownames(e13j_perdidas) <- NULL
e13j_perdidas$dif_mae_vs_R0_pp <- e13j_perdidas$mae_pp - e13j_perdidas$mae_pp[match(paste(e13j_perdidas$tramo, e13j_perdidas$muestra, E13J_REGLA_BASE),
                                                                    paste(e13j_perdidas$tramo, e13j_perdidas$muestra, e13j_perdidas$regla))]
e13j_pp_mp <- e13j_perdidas[e13j_perdidas$tramo == e13j_mp$tramo & e13j_perdidas$muestra == e13j_mp$muestra, ]
for (e13j_r in e13j_reglas)
  informe("I-13J-MAE", e13j_pp_mp$mae_pp[e13j_pp_mp$regla == e13j_r],
          paste0("error absoluto medio de la tasa del bloque (pp), ", e13j_r, ", medida principal"),
          paste0("bloque, ", e13j_mp$tramo, " (", paste(e13j_q_princ, collapse = ", "), "), ", e13j_mp$muestra), n = 4L)
e13j_linea("")
e13j_linea("1. Pérdidas en la formalidad (pp; R5 a R7 informativas; la ventana es dentro de muestra y 4T2025 es control)")
e13j_txt <- c(e13j_txt, e13j_tabla_txt(e13j_perdidas[, c("tramo", "muestra", "regla", "n_trim", "mae_pp", "sesgo_pp", "max_abs_pp",
                                 "corr_cambios", "dif_mae_vs_R0_pp")], 3))

# ⚖️ 5. Margen: bootstrap pareado por vivienda e intervalo BC (mecánica de D-102) -------------------------------
cat("\n── 5. Margen ──\n")
e13j_e <- which(e13j_pn$obs & e13j_pn$bloque & e13j_pn$periodo_id %in% e13j_q_princ &
                (e13j_mp$muestra == "todos" | !e13j_pn$visto))   # la muestra de la medida principal (E13J_MEDIDA_PRINCIPAL)
e13j_viv_f <- factor(e13j_pn$viv[e13j_e], levels = sort(unique(e13j_pn$viv[e13j_e]), method = "radix"))   # orden fijo, sin locale
e13j_v  <- nlevels(e13j_viv_f)
e13j_qi <- match(e13j_pn$periodo_id[e13j_e], e13j_q_princ)
e13j_cols_s <- list()
for (e13j_q in seq_along(e13j_q_princ)) {
  e13j_iq <- as.numeric(e13j_qi == e13j_q)
  e13j_cols_s[[paste0("w_", e13j_q)]]  <- e13j_pn$pondera[e13j_e] * e13j_iq
  e13j_cols_s[[paste0("wy_", e13j_q)]] <- e13j_pn$pondera[e13j_e] * e13j_pn$y[e13j_e] * e13j_iq
  for (e13j_f in e13j_fam) e13j_cols_s[[paste0("wc", e13j_f, "_", e13j_q)]] <- e13j_pn$pondera[e13j_e] * e13j_cl[e13j_e, e13j_f] * e13j_iq
}
e13j_s <- rowsum(do.call(cbind, e13j_cols_s), as.integer(e13j_viv_f))   # V × columnas, filas en el orden de los niveles
rm(e13j_cols_s, e13j_q, e13j_iq, e13j_f)
e13j_mae_de_totales <- function(tot) {   # tot: réplicas × columnas de S; devuelve réplicas × (R0, R3, R4)
  tasa <- function(cl, q) tot[, paste0(cl, "_", q)] / tot[, paste0("w_", q)]
  d <- lapply(c("R0", "R3", "R4"), function(r) sapply(seq_along(e13j_q_princ), function(q) {
    rf <- sapply(e13j_fam, function(f) tasa(paste0("wc", f), q))
    if (is.null(dim(rf))) rf <- matrix(rf, nrow = 1, dimnames = list(NULL, e13j_fam))
    t_r <- switch(r, R0 = rf[, "GLM"], R3 = rowMeans(rf), R4 = as.vector(rf[, e13j_fam, drop = FALSE] %*% e13j_w[e13j_fam]))
    t_r - tasa("wy", q)
  }))
  out <- sapply(d, function(m) { if (is.null(dim(m))) m <- matrix(m, nrow = 1); 100 * rowMeans(abs(m)) })
  if (is.null(dim(out))) out <- matrix(out, nrow = 1)
  colnames(out) <- c("R0", "R3", "R4")
  out
}
e13j_mae_hat <- e13j_mae_de_totales(matrix(colSums(e13j_s), nrow = 1, dimnames = list(NULL, colnames(e13j_s))))[1, ]
e13j_dif_hat <- max(abs(e13j_mae_hat - e13j_pp_mp$mae_pp[match(c("R0", "R3", "R4"), e13j_pp_mp$regla)]))
hard_stop(e13j_dif_hat <= E13J_TOL_FM && e13j_v > 0,
          "e13j: la agregación por vivienda no reproduce la medida principal",
          id = "F-13J-BOOT", valor = e13j_dif_hat, umbral = E13J_TOL_FM,
          metrica = "máx |MAE de R0, R3 y R4 desde los totales por vivienda - MAE de la tabla de pérdidas|",
          universo = paste0("bloque observado de ", e13j_mp$tramo, ", ", e13j_mp$muestra), n = e13j_v)
set.seed(SEED_GLOBAL)   # una sola vez, inmediatamente antes del primer sorteo (como D-102)
e13j_cuentas <- matrix(0, nrow = N_BOOT_THETA, ncol = e13j_v)
for (e13j_b in seq_len(N_BOOT_THETA)) e13j_cuentas[e13j_b, ] <- tabulate(sample.int(e13j_v, e13j_v, replace = TRUE), nbins = e13j_v)
e13j_tot_rep <- e13j_cuentas %*% e13j_s
e13j_vacias <- sum(e13j_tot_rep[, grep("^w_", colnames(e13j_s))] <= 0)
hard_stop(e13j_vacias == 0L, "e13j: una réplica dejó un trimestre sin filas",
          id = "F-13J-BOOT", valor = e13j_vacias, umbral = 0,
          metrica = "réplicas × trimestres sin filas en el bootstrap pareado por vivienda",
          universo = paste0("bloque observado de ", e13j_mp$tramo, ", ", e13j_mp$muestra), n = N_BOOT_THETA)
e13j_mae_rep <- e13j_mae_de_totales(e13j_tot_rep)
rm(e13j_cuentas, e13j_tot_rep, e13j_b); invisible(gc(verbose = FALSE))

e13j_intervalo <- function(d_rep, d_hat) {   # D-102, comparar_ajustes_D102.R l. 501-513
  p0 <- mean(d_rep < d_hat) + 0.5 * mean(d_rep == d_hat)
  simple <- unname(quantile(d_rep, E13J_PROB_IC_SIMPLE, type = 7))
  if (p0 <= 0 || p0 >= 1) {
    bc <- simple; metodo <- "percentil simple (p0 en 0 o 1: la BC no está definida; D-102)"
  } else {
    z0 <- qnorm(p0)
    bc <- unname(quantile(d_rep, pnorm(c(2 * z0 - E13J_Z_BC, 2 * z0 + E13J_Z_BC)), type = 7)); metodo <- "BC"
  }
  excluye <- function(ic) (ic[1] > 0 && ic[2] > 0) || (ic[1] < 0 && ic[2] < 0)
  list(d_hat = d_hat, p0 = p0, bc = bc, simple = simple, metodo = metodo,
       excluye_bc = excluye(bc), excluye_simple = excluye(simple))
}
e13j_ic <- lapply(setNames(E13J_REGLAS_DECIDEN, E13J_REGLAS_DECIDEN), function(k)
  e13j_intervalo(e13j_mae_rep[, k] - e13j_mae_rep[, E13J_REGLA_BASE], e13j_mae_hat[[k]] - e13j_mae_hat[[E13J_REGLA_BASE]]))
# Regla de decisión (desvío n.º 3, punto 5; el signo lo da el intervalo, como en D-102)
e13j_veredicto <- function(ic) {
  s <- if (ic$excluye_bc) sign(ic$bc[1]) else 0
  if (s < 0) "la combinación tiene menos error que R0 con un intervalo que excluye el cero: se declara; adoptarla es otra decisión de los autores, con su corrida" else
  if (s > 0) "R0 tiene menos error que la combinación con un intervalo que excluye el cero: queda R0" else
    "el intervalo incluye el cero: empate, y por la regla registrada queda R0"
}
e13j_margen <- do.call(rbind, lapply(names(e13j_ic), function(k) with(e13j_ic[[k]], data.frame(
  regla = k, contra = E13J_REGLA_BASE, D_hat_pp = d_hat, p0 = p0, bc_inf = bc[1], bc_sup = bc[2], metodo = metodo,
  excluye_cero = excluye_bc, simple_inf = simple[1], simple_sup = simple[2], simple_excluye = excluye_simple,
  contradice_signo = excluye_bc && sign(d_hat) != sign(bc[1]), veredicto = e13j_veredicto(e13j_ic[[k]]),
  n_viviendas = e13j_v, n_filas = length(e13j_e), n_boot = N_BOOT_THETA, stringsAsFactors = FALSE))))
for (e13j_k in names(e13j_ic)) {
  informe("I-13J-MARGEN", e13j_ic[[e13j_k]]$d_hat, paste0("D = MAE(", e13j_k, ") - MAE(R0), pp, medida principal"),
          paste0("bloque, ", e13j_mp$tramo, ", ", e13j_mp$muestra), n = e13j_v)
  informe("I-13J-MARGEN", e13j_ic[[e13j_k]]$bc[1], paste0("límite inferior del intervalo (", e13j_ic[[e13j_k]]$metodo, ") de D, ", e13j_k),
          paste0("bootstrap pareado por vivienda, ", N_BOOT_THETA, " réplicas"), n = e13j_v)
  informe("I-13J-MARGEN", e13j_ic[[e13j_k]]$bc[2], paste0("límite superior del intervalo (", e13j_ic[[e13j_k]]$metodo, ") de D, ", e13j_k),
          paste0("bootstrap pareado por vivienda, ", N_BOOT_THETA, " réplicas"), n = e13j_v)
}
e13j_decision <- if (any(vapply(e13j_ic, function(ic) ic$excluye_bc && ic$bc[2] < 0, logical(1))))
  paste("Supera a R0, con un intervalo que excluye el cero:",
        paste(names(e13j_ic)[vapply(e13j_ic, function(ic) ic$excluye_bc && ic$bc[2] < 0, logical(1))], collapse = " y "),
        ". Se declara; la serie publicada sigue con R0 y adoptar la combinación es otra decisión, con su corrida (D-095).") else
  "Queda R0: ninguna combinación (R3, R4) tiene menos error que R0 con un intervalo que excluye el cero (D-095)."
e13j_linea("")
e13j_linea("2. Margen: D = MAE(Rk) − MAE(R0) en la medida principal (", e13j_mp$tramo, ": ", paste(e13j_q_princ, collapse = ", "), "; ",
      e13j_mp$muestra, "; bloque), bootstrap pareado por vivienda (", N_BOOT_THETA, " réplicas, set.seed(", SEED_GLOBAL,
      ") una vez; τ, modelos y pesos fijos), intervalo BC al 95 % (D-102). ", e13j_v, " viviendas, ", length(e13j_e), " filas.")
e13j_txt <- c(e13j_txt, e13j_tabla_txt(e13j_margen[, c("regla", "contra", "D_hat_pp", "p0", "bc_inf", "bc_sup", "metodo", "excluye_cero",
                               "simple_inf", "simple_sup")], 3))
for (e13j_k in names(e13j_ic)) e13j_linea("   ", e13j_k, ": ", e13j_margen$veredicto[e13j_margen$regla == e13j_k], ".")
e13j_linea("   DECISIÓN: ", e13j_decision)
e13j_linea("   Multiplicidad: se comparan dos reglas contra R0 (R3 y R4), cada una con su intervalo al 95 %, sin corrección:",
      " el registro no la fijó y se declara.")

# 📈 6. Serie histórica por regla (bloque y ocupados) ------------------------------------------------------------
cat("\n── 6. Serie histórica ──\n")
e13j_hist <- TRIMESTRES_SERIE_MODELO
e13j_eleg <- e13j_pn[[e13j_col_hib]] %in% c("Formal", "Informal")   # el universo de e09d: ocupados con probabilidad y híbrida
e13j_modelo <- e13j_eleg & e13j_pn[[e13j_col_org]] %in% "modelo"
e13j_blq_h  <- e13j_pn$bloque & e13j_pn$periodo_id %in% e13j_hist
e13j_n_blq <- sum(xor(e13j_blq_h, e13j_modelo & e13j_pn$periodo_id %in% e13j_hist))
e13j_g_h <- factor(e13j_pn$periodo_id, levels = e13j_hist)
e13j_sum_q <- function(x, m) { v <- as.vector(tapply(x[m], e13j_g_h[m], sum)); v[is.na(v)] <- 0; v }
e13j_w_blk <- e13j_sum_q(e13j_pn$pondera, e13j_blq_h)
e13j_serie_bloque <- data.frame(periodo_id = e13j_hist, pandemia = e13j_hist %in% TRIMESTRES_PANDEMIA, peso_bloque = e13j_w_blk,
                           stringsAsFactors = FALSE)
for (e13j_r in colnames(e13j_val)) e13j_serie_bloque[[e13j_r]] <- e13j_sum_q(e13j_pn$pondera * e13j_val[, e13j_r], e13j_blq_h) / e13j_w_blk
e13j_serie_bloque <- e13j_combinar(e13j_serie_bloque)
e13j_fijo   <- e13j_eleg & !e13j_modelo & e13j_pn$periodo_id %in% e13j_hist
e13j_f_fijo <- e13j_sum_q(e13j_pn$pondera * (e13j_pn[[e13j_col_hib]] == "Formal"), e13j_fijo)
e13j_w_tot  <- e13j_sum_q(e13j_pn$pondera, e13j_eleg & e13j_pn$periodo_id %in% e13j_hist)
e13j_serie_ocupados <- e13j_serie_bloque[, c("periodo_id", "pandemia")]
for (e13j_r in e13j_reglas) e13j_serie_ocupados[[e13j_r]] <- (e13j_f_fijo + e13j_w_blk * e13j_serie_bloque[[e13j_r]]) / e13j_w_tot
# F-13J-SERIE: el bloque es el origen «modelo»; R0 sobre ocupados es la serie publicada (e09d, dos decimales) y las
# tasas del bloque de cada familia son las de e13i
e13j_c09d <- readRDS(e13j_path_09d)
e13j_s9 <- e13j_c09d$serie[match(e13j_hist, e13j_c09d$serie$periodo_id), ]
e13j_dif_09d <- max(abs(100 * e13j_serie_ocupados$R0 - e13j_s9$tasa_punto))
e13j_tb <- e13j_c13i$tasa_bloque
e13j_dif_13i <- max(vapply(e13j_fam, function(f) {
  t <- e13j_tb[e13j_tb$familia == f, ]; t <- t[match(e13j_hist, t$periodo_id), ]
  max(abs(e13j_serie_bloque[[names(E13J_FAMILIA_REGLA)[E13J_FAMILIA_REGLA == f]]] - t$tasa_punto))
}, numeric(1)))
hard_stop(e13j_n_blq == 0L && !anyNA(e13j_s9$tasa_punto) && e13j_dif_09d <= TOL_13D_SERIE && e13j_dif_13i <= E13J_TOL_FM,
          sprintf(paste("e13j: serie histórica incoherente: %d filas con bloque distinto del origen «modelo»;",
                        "R0 contra e09d %.4f pp (tolerancia %.4f); familias contra e13i %.3g"),
                  e13j_n_blq, e13j_dif_09d, TOL_13D_SERIE, e13j_dif_13i),
          id = "F-13J-SERIE", valor = e13j_dif_09d, umbral = TOL_13D_SERIE,
          metrica = "máx |100 · R0 sobre ocupados - tasa_punto de e09d| (y 0 filas con bloque distinto de «modelo»; tasas del bloque = e13i)",
          universo = "ocupados con híbrida, TRIMESTRES_SERIE_MODELO", n = length(e13j_hist))
e13j_resumen_serie <- do.call(rbind, lapply(setdiff(e13j_reglas, E13J_REGLA_BASE), function(r) do.call(rbind, lapply(
  c("con_pandemia", "sin_pandemia"), function(mu) {
    m <- mu == "con_pandemia" | !e13j_serie_bloque$pandemia
    db <- 100 * (e13j_serie_bloque[[r]][m] - e13j_serie_bloque$R0[m]); do <- 100 * (e13j_serie_ocupados[[r]][m] - e13j_serie_ocupados$R0[m])
    data.frame(regla = r, muestra = mu, n_trim = sum(m), dif_media_bloque_pp = mean(db), dif_max_abs_bloque_pp = max(abs(db)),
               trimestre_max_bloque = e13j_serie_bloque$periodo_id[m][which.max(abs(db))],
               dif_media_ocupados_pp = mean(do), dif_max_abs_ocupados_pp = max(abs(do)),
               corr_con_R0_bloque = cor(e13j_serie_bloque[[r]][m], e13j_serie_bloque$R0[m]), stringsAsFactors = FALSE)
  }))))
e13j_linea("")
e13j_linea("3. Serie histórica (", length(e13j_hist), " trimestres): cada regla contra R0, en el bloque y sobre ocupados (pp; sin verdad observada)")
e13j_txt <- c(e13j_txt, e13j_tabla_txt(e13j_resumen_serie, 3))
rm(e13j_eleg, e13j_modelo, e13j_blq_h, e13j_fijo, e13j_g_h)
rm(e13j_pn, e13j_p, e13j_cl, e13j_val, e13j_pbar); invisible(gc(verbose = FALSE))

# 🧪 7. Placebo: reglas sobre las predicciones de e12c de las tres familias -------------------------------------
cat("\n── 7. Placebo ──\n")
e13j_mae_naive_de <- function(c12) {
  s <- as.data.frame(c12$skill)
  unique(s[, c("lectura", "muestra", "benchmark", "mae_naive_pp")])
}
e13j_fid_pl <- data.frame(target = character(0), variante = character(0), control = character(0), valor = numeric(0),
                     tolerancia = numeric(0),
                     stringsAsFactors = FALSE)
e13j_anota_pl <- function(t, v, ctl, x, tol = 0) e13j_fid_pl[nrow(e13j_fid_pl) + 1L, ] <<- list(t, v, ctl, as.numeric(x), tol)
e13j_pl_series <- list(); e13j_pl_metricas <- list(); e13j_pl_skill <- list(); e13j_pl_pesos <- list(); e13j_pl_tau5 <- list()
for (e13j_tg in e13j_targets) {
  cat("   ▶", e13j_tg, "\n")
  e13j_c12 <- lapply(setNames(e13j_fam, e13j_fam), function(f) readRDS(PATH_E12C_CONTRATO(e13j_tg, SUFIJO_MODELO_FAMILIA[[f]])))
  e13j_ok_c12 <- vapply(e13j_fam, function(f) identical(e13j_c12[[f]]$ajuste_proyeccion, AJUSTE_PROYECCION) &&
                     identical(e13j_c12[[f]]$regla_nivel, REGLA_NIVEL) && isTRUE(all(e13j_c12[[f]]$chequeo_interno$ok)), logical(1))
  e13j_anota_pl(e13j_tg, NA, "contratos de e12c coherentes (ajuste, regla y chequeo interno) en las tres familias", sum(!e13j_ok_c12))
  # N1 y N2 no dependen de la familia (salen de la Y del solapamiento): iguales en los tres contratos
  e13j_nv <- lapply(e13j_c12, e13j_mae_naive_de)
  e13j_nv_ok <- all(vapply(e13j_fam[-1], function(f) isTRUE(all.equal(e13j_nv[[f]][order(e13j_nv[[f]]$lectura, e13j_nv[[f]]$muestra, e13j_nv[[f]]$benchmark), ],
                                                            e13j_nv$GLM[order(e13j_nv$GLM$lectura, e13j_nv$GLM$muestra, e13j_nv$GLM$benchmark), ],
                                                            check.attributes = FALSE, tolerance = TOL_13D_PLACEBO)), logical(1)))
  e13j_anota_pl(e13j_tg, NA, "N1 y N2 distintos entre familias (0 = iguales)", 1 - e13j_nv_ok)
  # Predicciones individuales, alineadas por clave con las del GLM
  e13j_pr <- lapply(setNames(e13j_fam, e13j_fam), function(f) {
    d <- as.data.frame(readRDS(PATH_E12C_PRED(e13j_tg, SUFIJO_MODELO_FAMILIA[[f]])))
    d[, intersect(c(ID_VAR, "periodo_id", "pondera", "y_bin", "en_overlap", "adelante", "pandemia", "bloque_predicho",
                    paste0("prob_", VARIANTES_PLACEBO)), names(d))]
  })
  e13j_k_g <- paste(e13j_pr$GLM[[ID_VAR]], e13j_pr$GLM$periodo_id)
  e13j_al <- lapply(e13j_fam, function(f) match(e13j_k_g, paste(e13j_pr[[f]][[ID_VAR]], e13j_pr[[f]]$periodo_id)))
  names(e13j_al) <- e13j_fam
  e13j_dist_al <- sum(vapply(e13j_fam, function(f) {
    j <- e13j_al[[f]]
    if (anyNA(j) || nrow(e13j_pr[[f]]) != nrow(e13j_pr$GLM)) return(Inf)
    sum(e13j_pr[[f]]$y_bin[j] != e13j_pr$GLM$y_bin) + sum(e13j_pr[[f]]$pondera[j] != e13j_pr$GLM$pondera) +
      sum(e13j_pr[[f]]$bloque_predicho[j] != e13j_pr$GLM$bloque_predicho)
  }, numeric(1)))
  e13j_anota_pl(e13j_tg, NA, "filas del placebo distintas entre familias (claves, Y, ponderador o bloque)", e13j_dist_al)
  e13j_base <- e13j_pr$GLM[, c("periodo_id", "pondera", "y_bin", "en_overlap", "adelante", "pandemia", "bloque_predicho")]
  e13j_base$hist <- !e13j_base$en_overlap & !e13j_base$adelante & e13j_base$periodo_id %in% TRIMESTRES_SERIE_MODELO
  e13j_periodos <- sort(unique(e13j_base$periodo_id))
  e13j_gq <- factor(e13j_base$periodo_id, levels = e13j_periodos)
  for (e13j_variante in VARIANTES_PLACEBO) {
    e13j_col <- paste0("prob_", e13j_variante)
    e13j_Pp <- sapply(e13j_fam, function(f) e13j_pr[[f]][[e13j_col]][e13j_al[[f]]])
    e13j_tau_f <- vapply(e13j_fam, function(f) e13j_c12[[f]]$umbrales[[e13j_variante]]$calibracion, numeric(1))
    e13j_tau_og <- e13j_c12$GLM$umbrales[[e13j_variante]]$calibracion_ocupados
    e13j_ov_b <- e13j_base$en_overlap & e13j_base$bloque_predicho
    # La regla de e12b sobre las mismas filas reproduce el τ del bloque de cada familia (universo y grilla del placebo)
    e13j_tau_rec_pl <- vapply(e13j_fam, function(f) e13j_calibrar(e13j_Pp[e13j_ov_b, f], e13j_base$y_bin[e13j_ov_b], e13j_base$pondera[e13j_ov_b], GRILLA_UMBRAL_PLACEBO)$umbral, numeric(1))
    e13j_anota_pl(e13j_tg, e13j_variante, "máx |τ del bloque recalculado - umbrales de e12c| (tres familias)", max(abs(e13j_tau_rec_pl - e13j_tau_f)), TOL_13D_PLACEBO)
    e13j_t5 <- e13j_calibrar(rowMeans(e13j_Pp)[e13j_ov_b], e13j_base$y_bin[e13j_ov_b], e13j_base$pondera[e13j_ov_b], GRILLA_UMBRAL_PLACEBO)
    e13j_pl_tau5[[paste(e13j_tg, e13j_variante)]] <- data.frame(target = e13j_tg, variante = e13j_variante, tau_R5 = e13j_t5$umbral, en_borde = e13j_t5$en_borde,
                                               stringsAsFactors = FALSE)
    e13j_Vp <- cbind(R0 = as.numeric(e13j_Pp[, "GLM"] >= e13j_tau_f[["GLM"]]), R1 = as.numeric(e13j_Pp[, "LPM"] >= e13j_tau_f[["LPM"]]),
                R2 = as.numeric(e13j_Pp[, "SLS"] >= e13j_tau_f[["SLS"]]), R5 = as.numeric(rowMeans(e13j_Pp) >= e13j_t5$umbral),
                R6 = as.numeric(e13j_Pp[, "GLM"] >= e13j_tau_og), R7 = e13j_Pp[, "GLM"])
    # Pesos de la R4 del placebo: solo el target principal con θ (el único con bandas, protocolo 4.5)
    e13j_w_pl <- NULL
    if (e13j_tg == e13j_principal && identical(e13j_variante, VARIANTES_PLACEBO[1])) {
      e13j_var_pl <- vapply(e13j_fam, function(f) {
        bt <- as.data.frame(e13j_c12[[f]]$bandas$tabla)
        hard_stop(identical(e13j_c12[[f]]$bandas$variante, e13j_variante), paste("e13j: las bandas de e12c de", f, "no son de la variante", e13j_variante))
        b <- bt[bt$lectura == E13J_LECTURA_VAR_PLACEBO & bt$agregacion == E13J_AGREGACION_PLACEBO &
                  !bt$en_overlap & !bt$adelante & bt$serie_modelo, ]
        hard_stop(nrow(b) == length(TRIMESTRES_SERIE_MODELO) - sum(TRIMESTRES_SERIE_MODELO %in% TRIMESTRES_FORMALIDAD) &&
                    all(is.finite(b$tasa_sd)), paste("e13j: bandas de e12c de", f, "sin los trimestres históricos"))
        mean(b$tasa_sd^2)
      }, numeric(1))
      e13j_w_pl <- (1 / e13j_var_pl) / sum(1 / e13j_var_pl)
      e13j_pl_pesos[[e13j_tg]] <- data.frame(target = e13j_tg, variante = e13j_variante, familia = e13j_fam, var_media = e13j_var_pl, peso = e13j_w_pl,
                                        stringsAsFactors = FALSE)
    }
    for (e13j_Lc in E13J_LECTURAS_PLACEBO) {
      e13j_m <- if (e13j_Lc == "no_asal_hibrida") e13j_base$bloque_predicho else rep(TRUE, nrow(e13j_base))
      e13j_val_pl <- e13j_Vp
      if (e13j_Lc == "pseudo_hibrida") e13j_val_pl[!e13j_base$bloque_predicho, ] <- e13j_base$y_bin[!e13j_base$bloque_predicho]
      e13j_W_pl <- as.vector(tapply(e13j_base$pondera[e13j_m], e13j_gq[e13j_m], sum))
      e13j_agg_pl <- function(x) as.vector(tapply(e13j_base$pondera[e13j_m] * x[e13j_m], e13j_gq[e13j_m], sum)) / e13j_W_pl
      e13j_s_pl <- data.frame(target = e13j_tg, variante = e13j_variante, lectura = e13j_Lc, periodo_id = e13j_periodos, tasa_obs = e13j_agg_pl(e13j_base$y_bin),
                      stringsAsFactors = FALSE)
      for (e13j_r in colnames(e13j_Vp)) e13j_s_pl[[e13j_r]] <- e13j_agg_pl(e13j_val_pl[, e13j_r])
      e13j_s_pl$R3 <- (e13j_s_pl$R0 + e13j_s_pl$R1 + e13j_s_pl$R2) / 3
      e13j_s_pl$R4 <- if (is.null(e13j_w_pl)) NA_real_ else e13j_w_pl[["GLM"]] * e13j_s_pl$R0 + e13j_w_pl[["LPM"]] * e13j_s_pl$R1 + e13j_w_pl[["SLS"]] * e13j_s_pl$R2
      e13j_s_pl <- e13j_s_pl[, c("target", "variante", "lectura", "periodo_id", "tasa_obs", e13j_reglas)]
      e13j_s_pl$en_overlap <- e13j_s_pl$periodo_id %in% TRIMESTRES_FORMALIDAD
      e13j_s_pl$adelante   <- es_trimestre_adelante(e13j_s_pl$periodo_id)
      e13j_s_pl$pandemia   <- e13j_s_pl$periodo_id %in% TRIMESTRES_PANDEMIA
      e13j_s_pl$hist       <- !e13j_s_pl$en_overlap & !e13j_s_pl$adelante & e13j_s_pl$periodo_id %in% TRIMESTRES_SERIE_MODELO
      # Fidelidad: cada familia (umbral calibrado) y la R7 (suma de probabilidades del GLM) son las series de e12c
      e13j_dif_pl <- max(vapply(c(e13j_fam, "R7"), function(f) {
        fam <- if (f == "R7") "GLM" else f
        ag  <- if (f == "R7") "suma_prob" else E13J_AGREGACION_PLACEBO
        r   <- if (f == "R7") "R7" else names(E13J_FAMILIA_REGLA)[E13J_FAMILIA_REGLA == f]
        se <- as.data.frame(e13j_c12[[fam]]$series)
        se <- se[se$variante == e13j_variante & se$lectura == e13j_Lc & se$agregacion == ag, ]
        j <- match(e13j_s_pl$periodo_id, se$periodo_id)
        if (anyNA(j)) return(Inf)
        max(abs(c(e13j_s_pl[[r]] - se$tasa_pred[j], e13j_s_pl$tasa_obs - se$tasa_obs[j])))
      }, numeric(1)))
      e13j_anota_pl(e13j_tg, e13j_variante, paste0("máx |serie recalculada - serie de e12c| (", e13j_Lc, "; tres familias y R7)"), e13j_dif_pl, TOL_13D_PLACEBO)
      e13j_pl_series[[paste(e13j_tg, e13j_variante, e13j_Lc)]] <- e13j_s_pl
      # Métricas de la sección 6 sobre los históricos, con y sin pandemia (como calc_metricas de e12c)
      for (e13j_mu in c("con_pandemia", "sin_pandemia")) {
        e13j_sm <- e13j_s_pl[order(e13j_s_pl$periodo_id), ]
        e13j_en_m <- e13j_sm$hist & (e13j_mu == "con_pandemia" | !e13j_sm$pandemia)
        e13j_d_ok <- e13j_en_m & c(FALSE, head(e13j_en_m, -1))
        for (e13j_r in e13j_reglas) {
          if (all(is.na(e13j_sm[[e13j_r]]))) next
          e13j_br <- 100 * (e13j_sm[[e13j_r]] - e13j_sm$tasa_obs)
          e13j_dp <- c(NA, diff(e13j_sm[[e13j_r]])); e13j_dob <- c(NA, diff(e13j_sm$tasa_obs))
          e13j_pl_metricas[[paste(e13j_tg, e13j_variante, e13j_Lc, e13j_mu, e13j_r)]] <- data.frame(
            target = e13j_tg, variante = e13j_variante, lectura = e13j_Lc, muestra = e13j_mu, regla = e13j_r, n_trim = sum(e13j_en_m),
            sesgo_pp = mean(e13j_br[e13j_en_m]), mae_pp = mean(abs(e13j_br[e13j_en_m])), max_abs_pp = max(abs(e13j_br[e13j_en_m])),
            corr_niveles = suppressWarnings(cor(e13j_sm[[e13j_r]][e13j_en_m], e13j_sm$tasa_obs[e13j_en_m])), n_delta = sum(e13j_d_ok),
            corr_delta = suppressWarnings(cor(e13j_dp[e13j_d_ok], e13j_dob[e13j_d_ok])), stringsAsFactors = FALSE)
        }
      }
    }
    rm(e13j_Pp, e13j_Vp, e13j_tau_f, e13j_tau_og, e13j_ov_b, e13j_tau_rec_pl, e13j_t5, e13j_w_pl)
  }
  e13j_pl_skill[[e13j_tg]] <- e13j_nv$GLM
  rm(e13j_c12, e13j_pr, e13j_nv, e13j_nv_ok, e13j_k_g, e13j_al, e13j_dist_al, e13j_base, e13j_periodos, e13j_gq, e13j_ok_c12); invisible(gc(verbose = FALSE))
}
e13j_pl_series   <- do.call(rbind, e13j_pl_series);   rownames(e13j_pl_series) <- NULL
e13j_pl_metricas <- do.call(rbind, e13j_pl_metricas); rownames(e13j_pl_metricas) <- NULL
e13j_pl_pesos    <- do.call(rbind, e13j_pl_pesos);    rownames(e13j_pl_pesos) <- NULL
e13j_pl_tau5     <- do.call(rbind, e13j_pl_tau5);     rownames(e13j_pl_tau5) <- NULL
e13j_naive <- do.call(rbind, lapply(names(e13j_pl_skill), function(t) cbind(target = t, e13j_pl_skill[[t]], stringsAsFactors = FALSE)))
e13j_pl_skill <- merge(e13j_pl_metricas[, c("target", "variante", "lectura", "muestra", "regla", "n_trim", "mae_pp")],
                       e13j_naive, by = c("target", "lectura", "muestra"))
e13j_pl_skill$skill <- 1 - e13j_pl_skill$mae_pp / e13j_pl_skill$mae_naive_pp
e13j_pl_skill <- e13j_pl_skill[order(e13j_pl_skill$target, e13j_pl_skill$variante, e13j_pl_skill$lectura,
                                     e13j_pl_skill$muestra, e13j_pl_skill$regla, e13j_pl_skill$benchmark), ]
rownames(e13j_pl_skill) <- NULL
# F-13J-PLACEBO: contratos coherentes, N1/N2 iguales, mismas filas, τ y series de cada familia = e12c
e13j_fid_pl_mal <- !(e13j_fid_pl$valor <= e13j_fid_pl$tolerancia)   # conteos con tolerancia 0; diferencias con TOL_13D_PLACEBO
print(e13j_fid_pl, row.names = FALSE)
hard_stop(!any(e13j_fid_pl_mal),
          paste("e13j: el placebo recalculado no reproduce e12c:", paste(unique(e13j_fid_pl$control[e13j_fid_pl_mal]), collapse = " | ")),
          id = "F-13J-PLACEBO", valor = sum(e13j_fid_pl_mal), umbral = 0,
          metrica = "controles del placebo que fallan (contratos, N1/N2, filas, τ y series de las tres familias contra e12c, TOL_13D_PLACEBO)",
          universo = "predicciones de e12c de los tres targets y las dos variantes", n = nrow(e13j_fid_pl))
e13j_linea("")
e13j_linea("4. Placebo (informa, no decide): MAE en pp sobre los trimestres históricos, umbral calibrado (R7: suma de probabilidades)")
e13j_pm <- e13j_pl_metricas
e13j_pm_w <- reshape(e13j_pm[, c("target", "variante", "lectura", "muestra", "regla", "mae_pp")], idvar = c("target", "variante", "lectura", "muestra"),
                timevar = "regla", direction = "wide")
names(e13j_pm_w) <- sub("^mae_pp\\.", "", names(e13j_pm_w))
e13j_txt <- c(e13j_txt, e13j_tabla_txt(e13j_pm_w[order(e13j_pm_w$target, e13j_pm_w$variante, e13j_pm_w$lectura, e13j_pm_w$muestra), ], 2))
if (!is.null(e13j_pl_pesos)) { e13j_linea("   Pesos de la R4 del placebo (", e13j_principal, ", con θ):"); e13j_txt <- c(e13j_txt, e13j_tabla_txt(e13j_pl_pesos, 4)) }


# 📦 8. Contrato y reporte ------------------------------------------------------------------------------------
contrato_e13j <- list(
  script            = "e13j_combinacion.R",
  fecha             = Sys.time(),
  decision          = "D-095",
  protocolo         = "docs/placebo/PROTOCOLO.md §10, desvío n.º 3 (aprobado el 1/12/2026)",
  ajuste_proyeccion = AJUSTE_PROYECCION,
  regla_nivel       = REGLA_NIVEL,
  reglas            = data.frame(regla = e13j_reglas, descripcion = unname(E13J_REGLAS[e13j_reglas]),
                                 decide = e13j_reglas %in% E13J_REGLAS_DECIDEN, base = e13j_reglas == E13J_REGLA_BASE,
                                 stringsAsFactors = FALSE),
  medida_principal  = e13j_mp,
  umbrales          = list(bloque = e13j_tau, ocupados = e13j_tau_b, R5 = e13j_tau5),
  pesos_ivw         = list(formalidad = e13j_w, varianza = e13j_c13i$varianza, placebo = e13j_pl_pesos),
  por_trimestre     = e13j_por_trimestre,          # tramo × muestra × trimestre: tasa observada y de cada regla (proporción)
  perdidas          = e13j_perdidas,               # regla × tramo × muestra: MAE, sesgo, máximo, correlación de cambios (pp)
  margen            = e13j_margen,                 # D = MAE(Rk) − MAE(R0), Rk ∈ {R3, R4}: D̂, p0, BC, percentil simple, veredicto
  mae_replicas      = e13j_mae_rep,                # réplicas × (R0, R3, R4)
  decision_texto    = e13j_decision,
  serie_historica   = list(bloque = e13j_serie_bloque, ocupados = e13j_serie_ocupados, resumen = e13j_resumen_serie,
                           dif_max_R0_e09d_pp = e13j_dif_09d),
  placebo           = list(series = e13j_pl_series, metricas = e13j_pl_metricas, skill = e13j_pl_skill,
                           tau_R5 = e13j_pl_tau5, fidelidad = e13j_fid_pl,
                           lecturas = E13J_LECTURAS_PLACEBO, agregacion = E13J_AGREGACION_PLACEBO),
  fidelidad         = list(fuera_muestra = e13j_fid_fm, tau_clases_distintas = c(e13j_dist, GLM_ocup = e13j_dist_ocup),
                           serie_R0_vs_e09d_pp = e13j_dif_09d, bloque_vs_e13i = e13j_dif_13i, margen_vs_perdidas = e13j_dif_hat),
  n_viviendas_ventana = length(e13j_hv),
  nota = paste("La combinación opera solo en el bloque predicho; lo observado y la medida vieja quedan fijos. La R4 ignora",
               "la incertidumbre de τ y la covarianza entre familias; R3 es su caso de pesos iguales. Los cuatro previos",
               "están pegados a la ventana: no prueban lo que pasa años atrás, que es lo que mira el placebo. D-095 no",
               "cambia la serie publicada.")
)
saveRDS(contrato_e13j, PATH_E13J_CONTRATO)
e13j_linea("")
e13j_linea(sprintf("Fin en %.1f min. Contrato: %s", (proc.time() - t_inicio)[["elapsed"]] / 60, basename(PATH_E13J_CONTRATO)))
writeLines(e13j_txt, PATH_E13J_TXT, useBytes = TRUE)
cat("\nContrato:", PATH_E13J_CONTRATO, "\nReporte:", PATH_E13J_TXT, "\n")
