# 🌟 e13d_regla_umbral.R 🌟 ####
# Robustez de la regla del umbral y campos de D-093 sobre la serie nueva (D-100, DD-11; regla del
# bloque de D-093, decisión de los autores del 27/11/2026)
#
# OBJETIVO: con la regla del bloque vigente (REGLA_NIVEL "A"), sobre las salidas de la corrida:
#   (a) τ de las dos reglas por familia (contratos de e08a/b/c) y los de GLM recalculados del panel;
#   (b) la serie de ocupados con la regla del bloque (A, la publicada: columna híbrida del panel GLM
#       sobre el universo de ocupados de e11a) y con la regla de todos los ocupados (B, robustez: la
#       híbrida armada con hibrida_regla() y la regla B sobre el mismo universo), en todos los
#       trimestres del panel; su brecha contra la medida vieja, la diferencia A − B, el salto en la
#       entrada al rediseño contra los cambios trimestrales de la medida vieja (I-SALTO-REDISENO), el
#       mismo salto por categoría ocupacional (I-SALTO-REDISENO-CAT) y la distancia de cada regla a lo
#       observado en el rediseño;
#   (c) de D-093 sobre la serie nueva: la tabla por sexo, edad y región, la constancia de la
#       descomposición de la brecha (el bloque de la híbrida se define con condicion_formalidad, DD-9)
#       y la fila del bloque de la matriz de confusión con τ del bloque (con el de todos los ocupados
#       al lado);
#   (d) de la lista de Paper 12 (DD-19, §3.13 del plan): jaccard_seleccion (A3), tabla_bloques con el
#       mapa columna → variable → bloque (A4) y composicion_bloque_predicho (A13);
#   (e) el placebo del target principal con τ del bloque y con τ de todos los ocupados, lecturas
#       no_asal_hibrida y pseudo_hibrida (trimestres del modelo con y sin pandemia, y la ventana);
#   (f) una figura con las series A y B, la medida vieja y la observada (canon D-019 dentro del script).
#   Porteo de e13a (calibración l. 61-66, series l. 141-158, placebo l. 174-201; originales intactos,
#   renombres con prefijo e13d_) para una sola ventana, la vigente, con los frenos invertidos (A
#   vigente). Los trimestres en que la serie usa el modelo son TRIMESTRES_SERIE_MODELO (DD-8) y el
#   rediseño va aparte. Sin veredicto: informa (D-093).
#
# INPUTS (PATH_* de config/parametros.R, bajo REPRO_RUTA_OUTPUTS):
#   PATH_08_PANEL_GLM (e08b) · PATH_02_PANEL_TAX (e05c) · PATH_SERIE_ESTIMADA (e11a) ·
#   PATH_CONTRATO_E11 (e11i, serie_nacional) · PATH_08_CONTRATO_LPM / _GLM / _SLS (e08a/b/c) ·
#   PATH_07_CONTRATO / PATH_07_CONTRATO_GLM / PATH_07_CONTRATO_SLS (e07a/f/k) ·
#   PATH_E12C_PRED y PATH_E12C_CONTRATO del target principal (e12c) · PATH_PLACEBO_CONFIG
#
# OUTPUTS:
#   DIR_CONTRATOS/e13d_contrato_regla_umbral.rds   (sin fecha: dos pasadas dan el mismo archivo)
#   DIR_REPORTES/e13d_regla_umbral.txt
#   DIR_FIGURAS/e13d_regla_umbral/e13d_regla_umbral_series_01.pdf (+ .rds de la figura, D-078)
#
# FRENOS: F-13D-REGLA (primer control: REGLA_NIVEL "A"; después, contratos de e08a/b/c producidos con
#   la regla del bloque), F-13D-TAU (τ de las dos reglas recalculados del panel GLM = los de e08b, en
#   la grilla; clases del panel = p ≥ τ; τ del placebo = e12c dentro de TOL_13D_PLACEBO), F-13D-SERIE
#   (la híbrida de e11a = la del panel, fila por fila; serie A y B = fórmula de e13a dentro de
#   TOL_13D_INTERNA; serie A = 100 · estimada_hibrida de serie_nacional de e11i dentro de
#   TOL_13D_SERIE), F-13D-PLACEBO (brechas del placebo con τ del bloque = e12c dentro de
#   TOL_13D_PLACEBO), F-13D-BLOQUES (A3/A4: contratos de e07 que cierran, reparto de
#   E13D_BLOQUES_PREDICTORES, mapa columna → variable y sumas de tabla_bloques). Sin F-13A-RUTA: corre
#   sobre rdos\ (etapa e13_regla_umbral del runner).
#   Informes: I-SALTO-REDISENO, I-SALTO-REDISENO-CAT.
#
# TIEMPO ESTIMADO: ~5 minutos; pico de RAM ~3 GB (como e13a: un panel por vez).

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "regla_hibrida.R"))   # D-100: bloque_predicho(), hibrida_regla()

t_inicio <- proc.time()
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "| salidas en", RUTA_OUTPUTS, "\n")

# 🚦 0. Entrada: la regla vigente es la del bloque (DD-11) ---------------------------------------------
# Con la regla B los demás frenos de e13d saltarían por construcción: la columna híbrida, la
# serie_nacional de e11i y las lecturas del bloque de e12c serían las de la regla B.
hard_stop(identical(REGLA_NIVEL, "A"),
          paste0("e13d: corre solo con la regla del bloque vigente (REGLA_NIVEL = \"A\"); vale \"", REGLA_NIVEL,
                 "\". La robustez de la regla de todos los ocupados sale de esta etapa corrida con A (D-100, DD-11)"),
          id = "F-13D-REGLA", valor = as.numeric(identical(REGLA_NIVEL, "A")), umbral = 1,
          metrica = "regla vigente del bloque (REGLA_NIVEL == A)", universo = "configuración de la corrida")

# Constantes de §12 que usa esta etapa (D-065: ninguna se escribe en el script)
for (e13d_k in c("TOL_13D_SERIE", "TOL_13D_PLACEBO", "TOL_13D_INTERNA", "E13D_PROBS_SALTO",
                 "E13D_BLOQUES_PREDICTORES", "TRIMESTRES_SERIE_MODELO", "NIVELES_CF_OBSERVADA"))
  hard_stop(exists(e13d_k, inherits = TRUE), paste0("e13d: falta ", e13d_k, " en config/parametros.R (§12, D-100)"))
rm(e13d_k)

ID_VAR <- "id_individuo_hist"   # como e08b y e13a
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")   # TARGETS_PLACEBO
E13D_TARGET <- names(Filter(function(s) s$rol == "principal", TARGETS_PLACEBO))
hard_stop(length(E13D_TARGET) == 1L, "e13d: TARGETS_PLACEBO no tiene un solo target principal")
E13D_VARIANTE_PL <- E13C_VARIANTE_PLACEBO          # como e13a
E13D_COL_PL      <- paste0("prob_", E13D_VARIANTE_PL)
E13D_HIST        <- TRIMESTRES_SERIE_MODELO        # con A: los anteriores al rediseño (DD-8)
E13D_REDIS       <- TRIMESTRES_OBSERVADOS
E13D_ULT_HIST    <- max(E13D_HIST)
E13D_PRI_RED     <- PRIMER_TRIMESTRE_REDISENO
e13d_ok_part <- identical(trimestre_siguiente(E13D_ULT_HIST), E13D_PRI_RED) && identical(min(E13D_REDIS), E13D_PRI_RED) &&
  identical(sort(c(E13D_HIST, E13D_REDIS)), TRIMESTRES_PANEL)
hard_stop(e13d_ok_part,
          "e13d: TRIMESTRES_SERIE_MODELO y TRIMESTRES_OBSERVADOS no parten el panel en el rediseño (¿regla B?)",
          id = "F-13D-REGLA", valor = as.numeric(e13d_ok_part), umbral = 1,
          metrica = "TRIMESTRES_SERIE_MODELO y TRIMESTRES_OBSERVADOS parten TRIMESTRES_PANEL en el rediseño (1 = sí)",
          universo = "configuración de la corrida", n = length(TRIMESTRES_PANEL))
rm(e13d_ok_part)
E13D_FAMILIAS <- c("LPM", "GLM", "SLS")

e13d_contratos_08 <- c(LPM = PATH_08_CONTRATO_LPM, GLM = PATH_08_CONTRATO_GLM, SLS = PATH_08_CONTRATO_SLS)
e13d_contratos_07 <- c(LPM = PATH_07_CONTRATO, GLM = PATH_07_CONTRATO_GLM, SLS = PATH_07_CONTRATO_SLS)
e13d_insumos <- c(e13d_contratos_08, e13d_contratos_07, panel_08 = PATH_08_PANEL_GLM, panel_02 = PATH_02_PANEL_TAX,
                  e11a = PATH_SERIE_ESTIMADA, e11i = PATH_CONTRATO_E11,
                  e12c_pred = PATH_E12C_PRED(E13D_TARGET), e12c = PATH_E12C_CONTRATO(E13D_TARGET))
e13d_faltan <- e13d_insumos[!file.exists(e13d_insumos)]
hard_stop(length(e13d_faltan) == 0L, paste("e13d: faltan insumos:", paste(basename(e13d_faltan), collapse = ", ")))
rm(e13d_faltan)

E13D_OUT_CONTRATO <- file.path(DIR_CONTRATOS, "e13d_contrato_regla_umbral.rds")
E13D_OUT_TXT      <- file.path(DIR_REPORTES, "e13d_regla_umbral.txt")
E13D_DIR_FIG      <- file.path(DIR_FIGURAS, "e13d_regla_umbral")
dir.create(E13D_DIR_FIG, showWarnings = FALSE, recursive = TRUE)

# τ que iguala la tasa clasificada a la observada (réplica de e13a l. 61-66, de e08b §8e y de e12b)
e13d_calibrar <- function(p, y, w, grilla) {
  tasa_obs <- weighted.mean(y, w)
  tasas    <- vapply(grilla, function(u) weighted.mean(as.integer(p >= u), w), numeric(1))
  k        <- which.min(abs(tasas - tasa_obs))
  list(n = length(y), tasa_obs = tasa_obs, umbral = grilla[k], tasa_pred = tasas[k])
}
# Promedio y tasa sobre un conjunto que tiene que tener filas con dato: un vacío o un NA frena (sin NA
# silencioso que pase a las tablas y al contrato)
e13d_wm   <- function(x, w) {
  hard_stop(length(x) > 0L && !anyNA(x) && !anyNA(w),
            "e13d: promedio ponderado sobre un conjunto vacío o con NA (trimestre o grupo sin filas con dato)")
  weighted.mean(x, w)
}
e13d_tasa <- function(clase, w) {   # en %, sobre las filas con clase (como e11d)
  hard_stop(any(!is.na(clase) & !is.na(w)), "e13d: tasa de formalidad sobre un conjunto sin filas con clase")
  100 * tasa_formal(clase, w)
}
e13d_distinto <- function(a, b) !((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))

# 📑 1. τ de las dos reglas por familia (contratos de e08a/b/c) ---------------------------------------
cat("\n── 1. τ de las dos reglas por familia ──\n")
e13d_c08 <- lapply(e13d_contratos_08, readRDS)
e13d_tau_familias <- do.call(rbind, lapply(E13D_FAMILIAS, function(f) {
  c8 <- e13d_c08[[f]]; org <- paste0("e08 ", f)
  cA <- campo_contrato(c8, "calibracion_regla_A", org); cB <- campo_contrato(c8, "calibracion_regla_B", org)
  data.frame(familia = f, regla_nivel = campo_contrato(c8, "regla_nivel", org),
             tau_vigente = campo_contrato(c8, "umbral_calibracion", org),
             tau_A = campo_contrato(c8, "umbral_calibracion_regla_A", org),
             tau_B = campo_contrato(c8, "umbral_calibracion_regla_B", org),
             dif_A_B = c8$umbral_calibracion_regla_A - c8$umbral_calibracion_regla_B,
             n_A = cA$n, n_hogares_A = cA$n_hogares, tasa_obs_A = cA$tasa_obs, tasa_pred_A = cA$tasa_pred,
             en_borde_A = cA$en_borde_grilla,
             n_B = cB$n, n_hogares_B = cB$n_hogares, tasa_obs_B = cB$tasa_obs, tasa_pred_B = cB$tasa_pred,
             en_borde_B = cB$en_borde_grilla, stringsAsFactors = FALSE)
}))
print(e13d_tau_familias[, c("familia", "regla_nivel", "tau_vigente", "tau_A", "tau_B", "n_A", "n_B")], row.names = FALSE)
e13d_mal_regla <- !(e13d_tau_familias$regla_nivel %in% "A") |
  !mapply(identical, e13d_tau_familias$tau_vigente, e13d_tau_familias$tau_A)
hard_stop(!any(e13d_mal_regla),
          paste("e13d: contratos de e08 producidos con otra regla:", paste(e13d_tau_familias$familia[e13d_mal_regla], collapse = ", ")),
          id = "F-13D-REGLA", valor = sum(e13d_mal_regla), umbral = 0,
          metrica = "contratos de e08a/b/c con regla_nivel distinta de A o umbral_calibracion distinto del τ del bloque",
          universo = "contratos de e08a, e08b y e08c", n = length(E13D_FAMILIAS))
rm(e13d_mal_regla)
e13d_cal_A_glm <- e13d_c08$GLM$calibracion_regla_A
e13d_n_trim_cal <- sum(!identical(as.character(e13d_cal_A_glm$trimestres), TRIMESTRES_TAU),
                       !identical(as.character(e13d_c08$GLM$calibracion_regla_B$trimestres), TRIMESTRES_TAU))
hard_stop(e13d_n_trim_cal == 0L,
          "e13d: los trimestres de calibración de e08b no son TRIMESTRES_TAU de esta corrida",
          id = "F-13D-TAU", valor = e13d_n_trim_cal, umbral = 0,
          metrica = "calibraciones de e08b (bloque y todos los ocupados) con trimestres distintos de TRIMESTRES_TAU",
          universo = "contrato de e08b", n = 2L)
rm(e13d_n_trim_cal)

# 📥 2. Universo de ocupados de e11a ---------------------------------------------------------------------
cat("\n── 2. Universo de ocupados de e11a ──\n")
e13d_s11 <- readRDS(PATH_SERIE_ESTIMADA)
e13d_cols_s11 <- c(ID_VAR, "periodo_id", "condicion_actividad", "pondera", "formalidad_hibrida")
hard_stop(all(e13d_cols_s11 %in% names(e13d_s11)),
          paste("e13d: a la serie de e11a le faltan", paste(setdiff(e13d_cols_s11, names(e13d_s11)), collapse = ", ")))
# La extensión con dato oficial de e11a (trimestres posteriores al panel) no tiene modelo: queda fuera
e13d_s11 <- as.data.frame(e13d_s11)[e13d_s11$condicion_actividad %in% "Ocupado" &
                                      e13d_s11$periodo_id %in% TRIMESTRES_PANEL, e13d_cols_s11]
invisible(gc(verbose = FALSE))
cat("  Ocupados de e11a en el panel:", format(nrow(e13d_s11), big.mark = "."), "\n")

# 📥 3. Panel 02 (condicion_formalidad) ------------------------------------------------------------------
cat("\n── 3. Panel 02 (condicion_formalidad) ──\n")
e13d_cf <- readRDS(PATH_02_PANEL_TAX)[, c(ID_VAR, "periodo_id", "condicion_formalidad")]
hard_stop(anyDuplicated(e13d_cf[, c(ID_VAR, "periodo_id")]) == 0, "e13d: panel 02 con claves duplicadas")
e13d_cf_clave <- paste(e13d_cf[[ID_VAR]], e13d_cf$periodo_id)
e13d_cf_val   <- as.character(e13d_cf$condicion_formalidad)
rm(e13d_cf); invisible(gc(verbose = FALSE))

# 📥 4. Panel 08 GLM: solo las columnas que hacen falta ------------------------------------------------
cat("\n── 4. Panel 08 GLM ──\n")
e13d_cols_pn <- c(ID_VAR, "periodo_id", "condicion_actividad", "tipo_estimacion_pea", "formalidad_valida",
                  "formalidad_empleo", "pondera", "categoria_ocupacional", "sexo", "edad", "region",
                  COL_PROB, COL_CLASE_CAL, COL_CLASE_CAL_OCUP, COL_HIBRIDA, COL_ORIGEN_HIBRIDA)
pn <- readRDS(PATH_08_PANEL_GLM)
hard_stop(all(e13d_cols_pn %in% names(pn)),
          paste("e13d: al panel 08 GLM le faltan", paste(setdiff(e13d_cols_pn, names(pn)), collapse = ", ")))
pn <- as.data.frame(pn)[, e13d_cols_pn]
invisible(gc(verbose = FALSE))
names(pn)[match(c(COL_PROB, COL_CLASE_CAL, COL_CLASE_CAL_OCUP, COL_HIBRIDA, COL_ORIGEN_HIBRIDA), names(pn))] <-
  c("p", "clase_cal", "clase_cal_ocup", "hib_A", "origen_A")
for (e13d_c in c("tipo_estimacion_pea", "formalidad_valida", "formalidad_empleo", "categoria_ocupacional",
                 "sexo", "region", "clase_cal", "clase_cal_ocup", "hib_A", "origen_A", "condicion_actividad"))
  pn[[e13d_c]] <- as.character(pn[[e13d_c]])
rm(e13d_c)
hard_stop(all(pn$origen_A %in% c(HIBRIDA_ORIGENES, NA_character_)),
          "e13d: el origen de la híbrida del panel trae niveles fuera de HIBRIDA_ORIGENES")
e13d_k_pn <- paste(pn[[ID_VAR]], pn$periodo_id)
hard_stop(anyDuplicated(e13d_k_pn) == 0, "e13d: panel 08 GLM con claves duplicadas")
pn$cf     <- e13d_cf_val[match(e13d_k_pn, e13d_cf_clave)]
pn$bloque <- bloque_predicho(pn$cf)
pn$obs    <- pn$tipo_estimacion_pea %in% HIBRIDA_TIPO_OBSERVADO
pn$y      <- ifelse(pn$obs, as.integer(pn$formalidad_valida == "Formal oficial"), NA_integer_)
rm(e13d_cf_clave, e13d_cf_val); invisible(gc(verbose = FALSE))

# Universo de e11a en el panel: la híbrida publicada y el ponderador son los del panel, fila por fila
e13d_j <- match(paste(e13d_s11[[ID_VAR]], e13d_s11$periodo_id), e13d_k_pn)
e13d_n_sin_fila <- sum(is.na(e13d_j)) + sum(duplicated(e13d_j[!is.na(e13d_j)]))
hard_stop(e13d_n_sin_fila == 0L,
          sprintf("e13d: %d ocupados de e11a sin fila (o con fila repetida) en el panel 08 GLM", e13d_n_sin_fila),
          id = "F-13D-SERIE", valor = e13d_n_sin_fila, umbral = 0,
          metrica = "ocupados de e11a sin fila propia en el panel 08 GLM (faltantes + repetidas)",
          universo = "ocupados de e11a en TRIMESTRES_PANEL", n = length(e13d_j))
rm(e13d_n_sin_fila)
e13d_n_dif_s11 <- sum(e13d_distinto(as.character(e13d_s11$formalidad_hibrida), pn$hib_A[e13d_j]) |
                        e13d_distinto(e13d_s11$pondera, pn$pondera[e13d_j]))
hard_stop(e13d_n_dif_s11 == 0L,
          sprintf("e13d: %d ocupados de e11a con híbrida o ponderador distintos de los del panel 08 GLM", e13d_n_dif_s11),
          id = "F-13D-SERIE", valor = e13d_n_dif_s11, umbral = 0,
          metrica = "ocupados de e11a con híbrida o ponderador distintos del panel 08",
          universo = "ocupados de e11a en TRIMESTRES_PANEL", n = length(e13d_j))
pn$en_e11a <- FALSE
pn$en_e11a[e13d_j] <- TRUE
rm(e13d_s11, e13d_j, e13d_k_pn, e13d_n_dif_s11); invisible(gc(verbose = FALSE))

# 🎯 5. τ de las dos reglas recalculados del panel GLM (F-13D-TAU) ----------------------------------------
cat("\n── 5. τ recalculados (GLM) ──\n")
e13d_m_tau <- pn$obs & pn$periodo_id %in% TRIMESTRES_TAU
e13d_tauA  <- e13d_calibrar(pn$p[e13d_m_tau & pn$bloque], pn$y[e13d_m_tau & pn$bloque],
                            pn$pondera[e13d_m_tau & pn$bloque], GRILLA_UMBRAL_CALIBRACION)
e13d_tauB  <- e13d_calibrar(pn$p[e13d_m_tau], pn$y[e13d_m_tau], pn$pondera[e13d_m_tau], GRILLA_UMBRAL_CALIBRACION)
cat(sprintf("  τ del bloque %.3f (n %d) | τ de todos los ocupados %.3f (n %d)\n",
            e13d_tauA$umbral, e13d_tauA$n, e13d_tauB$umbral, e13d_tauB$n))
e13d_cGLM <- e13d_c08$GLM
# Igualdad exacta en la grilla (DD-12): los dos τ son puntos de GRILLA_UMBRAL_CALIBRACION
e13d_ok_tau <- identical(e13d_tauA$umbral, e13d_cGLM$umbral_calibracion_regla_A) &&
  e13d_tauA$n == e13d_cGLM$calibracion_regla_A$n &&
  identical(e13d_tauB$umbral, e13d_cGLM$umbral_calibracion_regla_B) &&
  e13d_tauB$n == e13d_cGLM$calibracion_regla_B$n
hard_stop(e13d_ok_tau,
          sprintf("e13d: τ recalculados del panel (bloque %.3f, n %d; ocupados %.3f, n %d) no reproducen e08b (%.3f, n %d; %.3f, n %d)",
                  e13d_tauA$umbral, e13d_tauA$n, e13d_tauB$umbral, e13d_tauB$n,
                  e13d_cGLM$umbral_calibracion_regla_A, e13d_cGLM$calibracion_regla_A$n,
                  e13d_cGLM$umbral_calibracion_regla_B, e13d_cGLM$calibracion_regla_B$n),
          id = "F-13D-TAU",
          valor = max(abs(c(e13d_tauA$umbral - e13d_cGLM$umbral_calibracion_regla_A,
                            e13d_tauB$umbral - e13d_cGLM$umbral_calibracion_regla_B))), umbral = 0,
          metrica = "max |τ recalculado del panel − τ de e08b| (bloque y todos los ocupados, en la grilla)",
          universo = "Observado de TRIMESTRES_TAU (GLM)", n = e13d_tauB$n)
e13d_m_cc <- !is.na(pn$p) & !is.na(pn$clase_cal) & !is.na(pn$clase_cal_ocup)
e13d_n_clase <- sum((pn$p[e13d_m_cc] >= e13d_tauA$umbral) != (pn$clase_cal[e13d_m_cc] == "Formal")) +
  sum((pn$p[e13d_m_cc] >= e13d_tauB$umbral) != (pn$clase_cal_ocup[e13d_m_cc] == "Formal"))
hard_stop(e13d_n_clase == 0L,
          "e13d: las clases del panel no son p ≥ τ (columna vigente con τ del bloque, _ocup con τ de todos los ocupados)",
          id = "F-13D-TAU", valor = e13d_n_clase, umbral = 0,
          metrica = "filas cuya clase calibrada del panel no es p ≥ τ de su regla (vigente y _ocup)",
          universo = "filas del panel 08 GLM con probabilidad y clase", n = sum(e13d_m_cc))
rm(e13d_m_tau, e13d_ok_tau, e13d_m_cc, e13d_n_clase); invisible(gc(verbose = FALSE))

# 📈 6. Series de ocupados con cada regla (A publicada, B robustez) -------------------------------------
cat("\n── 6. Series de ocupados ──\n")
# B: la misma híbrida con la regla de todos los ocupados (lib/regla_hibrida.R: con regla B la clase del
# modelo es la columna _ocup, el τ de todos los ocupados)
e13d_hb <- hibrida_regla(condicion_formalidad = pn$cf, periodo_id = pn$periodo_id,
                         tipo_estimacion_pea = pn$tipo_estimacion_pea, formalidad_valida = pn$formalidad_valida,
                         clase_vigente = pn$clase_cal_ocup, clase_ocup = pn$clase_cal_ocup, regla = "B")
pn$hib_B <- e13d_hb$clase
rm(e13d_hb)
pn$vieja <- pn$cf %in% "Formal"   # medida vieja (asalariados con condicion_formalidad)

# Control interno: la fórmula de e13a (l. 141-158) sobre su universo, con los τ recalculados
e13d_u   <- pn$condicion_actividad %in% "Ocupado" & pn$tipo_estimacion_pea %in% c(HIBRIDA_TIPO_OBSERVADO, "Backcasting")
hard_stop(!anyNA(pn$p[e13d_u & pn$bloque]), "e13d: bloque no asalariado sin probabilidad")
e13d_red <- e13d_u & pn$periodo_id %in% E13D_REDIS & pn$obs
e13d_fA  <- ifelse(e13d_red, pn$y, as.numeric(ifelse(pn$bloque, pn$p >= e13d_tauA$umbral, pn$vieja)))
e13d_fB  <- as.numeric(ifelse(pn$bloque, pn$p >= e13d_tauB$umbral, pn$vieja))

serie <- do.call(rbind, lapply(TRIMESTRES_PANEL, function(t) {
  m  <- pn$en_e11a & pn$periodo_id == t
  mA <- m & !is.na(pn$hib_A); mB <- m & !is.na(pn$hib_B)
  mu <- e13d_u & pn$periodo_id == t
  mo <- m & !pn$bloque
  mr <- m & pn$obs & t %in% E13D_REDIS
  data.frame(periodo_id = t, n = sum(mA), n_B = sum(mB), n_formula = sum(mu),
             A = e13d_tasa(pn$hib_A[mA], pn$pondera[mA]), B = e13d_tasa(pn$hib_B[mB], pn$pondera[mB]),
             A_formula = 100 * e13d_wm(e13d_fA[mu], pn$pondera[mu]),
             B_formula = 100 * e13d_wm(e13d_fB[mu], pn$pondera[mu]),
             legacy = 100 * e13d_wm(pn$vieja[mo], pn$pondera[mo]),
             observada = if (t %in% E13D_REDIS) 100 * e13d_wm(pn$y[mr], pn$pondera[mr]) else NA_real_,
             pct_obs_en_rediseno = if (t %in% E13D_REDIS) 100 * sum(pn$pondera[mr]) / sum(pn$pondera[m]) else NA_real_,
             stringsAsFactors = FALSE)
}))
serie$dif_A_B    <- serie$A - serie$B
serie$serie_modelo <- serie$periodo_id %in% E13D_HIST
serie$pandemia   <- serie$periodo_id %in% TRIMESTRES_PANDEMIA
rm(e13d_u, e13d_red, e13d_fA, e13d_fB); invisible(gc(verbose = FALSE))

e13d_dif_int <- max(abs(c(serie$A - serie$A_formula, serie$B - serie$B_formula)))
e13d_ok_int  <- identical(serie$n, serie$n_formula) && identical(serie$n_B, serie$n_formula) &&
  is.finite(e13d_dif_int) && e13d_dif_int <= TOL_13D_INTERNA
hard_stop(e13d_ok_int,
          sprintf("e13d: la serie del panel (A) y la de hibrida_regla (B) no reproducen la fórmula de e13a (máx. %.3g pp; n iguales: %s)",
                  e13d_dif_int, identical(serie$n, serie$n_formula) && identical(serie$n_B, serie$n_formula)),
          id = "F-13D-SERIE", valor = e13d_dif_int, umbral = TOL_13D_INTERNA,
          metrica = "max |serie A del panel y B de hibrida_regla − fórmula de e13a| (pp)",
          universo = "ocupados de e11a, TRIMESTRES_PANEL", n = length(TRIMESTRES_PANEL))

# Fidelidad con la serie publicada (e11i, redondeada por e11d)
e13d_c11 <- readRDS(PATH_CONTRATO_E11)
e13d_sn  <- as.data.frame(campo_contrato(e13d_c11, "serie_nacional", "e11i"))
hard_stop(all(c("periodo_id", "estimada_hibrida") %in% names(e13d_sn)) && anyDuplicated(e13d_sn$periodo_id) == 0 &&
            all(TRIMESTRES_PANEL %in% e13d_sn$periodo_id),
          "e13d: serie_nacional de e11i no trae todos los trimestres del panel (o los repite)")
e13d_jj  <- match(serie$periodo_id, e13d_sn$periodo_id)
serie$e11i <- 100 * e13d_sn$estimada_hibrida[e13d_jj]
e13d_dif_e11i <- max(abs(serie$A - serie$e11i))
hard_stop(is.finite(e13d_dif_e11i) && e13d_dif_e11i <= TOL_13D_SERIE,
          sprintf("e13d: la serie A difiere de 100 · estimada_hibrida de e11i en %.4f pp (tolerancia de redondeo %.4f): diferencia de universo, se corrige (D-068)",
                  e13d_dif_e11i, TOL_13D_SERIE),
          id = "F-13D-SERIE", valor = e13d_dif_e11i, umbral = TOL_13D_SERIE,
          metrica = "max |serie A sin redondear − 100 · estimada_hibrida de serie_nacional de e11i| (pp)",
          universo = "ocupados de e11a, TRIMESTRES_PANEL", n = length(TRIMESTRES_PANEL))
rm(e13d_c11, e13d_sn, e13d_jj)

# Resumen de cada regla: histórico del modelo, brecha contra la medida vieja, rediseño
e13d_h  <- serie[serie$serie_modelo, ]
e13d_hs <- e13d_h[!e13d_h$pandemia, ]
e13d_r  <- serie[serie$periodo_id %in% E13D_REDIS, ]
e13d_salto <- function(x) x[serie$periodo_id == E13D_PRI_RED] - x[serie$periodo_id == E13D_ULT_HIST]
tab_serie <- do.call(rbind, lapply(c("A", "B"), function(rg) data.frame(
  regla = rg, n_trim_hist = nrow(e13d_h),
  media_hist = mean(e13d_h[[rg]]), media_hist_sin_pand = mean(e13d_hs[[rg]]),
  brecha_legacy = mean(e13d_h[[rg]] - e13d_h$legacy),
  brecha_legacy_sin_pand = mean(e13d_hs[[rg]] - e13d_hs$legacy),
  brecha_legacy_min = min(e13d_h[[rg]] - e13d_h$legacy), brecha_legacy_max = max(e13d_h[[rg]] - e13d_h$legacy),
  salto_entrada = e13d_salto(serie[[rg]]),
  dif_observada_rediseno = mean(e13d_r[[rg]] - e13d_r$observada),
  dif_observada_rediseno_max = max(abs(e13d_r[[rg]] - e13d_r$observada)),
  nivel_inicial = serie[[rg]][1], stringsAsFactors = FALSE)))
diferencia_A_B <- list(media_hist = mean(e13d_h$dif_A_B), media_hist_sin_pand = mean(e13d_hs$dif_A_B),
                       min_hist = min(e13d_h$dif_A_B), max_hist = max(e13d_h$dif_A_B),
                       media_rediseno = mean(e13d_r$dif_A_B))
print(tab_serie, row.names = FALSE, digits = 4)

# Salto de entrada al rediseño contra los cambios trimestrales de la medida vieja (I-SALTO-REDISENO)
# Cambios entre trimestres consecutivos de la serie del modelo; sin pandemia = los cambios cuyos dos
# extremos quedan fuera de TRIMESTRES_PANDEMIA (no el diff de la serie ya recortada, que uniría el
# trimestre anterior y el posterior a la pandemia como si fueran consecutivos)
e13d_cambios_leg    <- diff(e13d_h$legacy)
e13d_par_sp         <- !e13d_h$pandemia[-1] & !e13d_h$pandemia[-nrow(e13d_h)]
e13d_cambios_leg_sp <- e13d_cambios_leg[e13d_par_sp]
rm(e13d_par_sp)
e13d_q <- data.frame(prob = E13D_PROBS_SALTO,
                     con_pandemia = unname(quantile(e13d_cambios_leg, E13D_PROBS_SALTO)),
                     sin_pandemia = unname(quantile(e13d_cambios_leg_sp, E13D_PROBS_SALTO)))
salto_rediseno <- list(trimestre_anterior = E13D_ULT_HIST, trimestre_entrada = E13D_PRI_RED,
                       A = e13d_salto(serie$A), B = e13d_salto(serie$B), legacy = e13d_salto(serie$legacy),
                       cambios_legacy = list(con_pandemia = e13d_cambios_leg, sin_pandemia = e13d_cambios_leg_sp),
                       rango_cambios_legacy = c(min = min(e13d_cambios_leg), max = max(e13d_cambios_leg)),
                       cuantiles_cambios_legacy = e13d_q)
e13d_tramo  <- paste(per_corto(E13D_ULT_HIST), "a", per_corto(E13D_PRI_RED))
e13d_univ_s <- "ocupados de e11a (serie nacional)"
informe("I-SALTO-REDISENO", salto_rediseno$A, paste("salto de la serie con la regla del bloque,", e13d_tramo, "(pp)"),
        e13d_univ_s, n = serie$n[serie$periodo_id == E13D_PRI_RED])
informe("I-SALTO-REDISENO", salto_rediseno$B, paste("salto de la serie con la regla de todos los ocupados,", e13d_tramo, "(pp)"),
        e13d_univ_s, n = serie$n[serie$periodo_id == E13D_PRI_RED])
informe("I-SALTO-REDISENO", salto_rediseno$legacy, paste("salto de la medida vieja,", e13d_tramo, "(pp)"),
        e13d_univ_s, n = serie$n[serie$periodo_id == E13D_PRI_RED])
for (i in seq_along(E13D_PROBS_SALTO))
  informe("I-SALTO-REDISENO", e13d_q$con_pandemia[i],
          sprintf("cuantil %s de los cambios trimestrales de la medida vieja en los trimestres del modelo (pp)",
                  formatC(E13D_PROBS_SALTO[i], format = "fg", decimal.mark = ",")),
          e13d_univ_s, n = length(e13d_cambios_leg))

# Salto de entrada por categoría ocupacional (I-SALTO-REDISENO-CAT)
e13d_cats <- sort(unique(pn$categoria_ocupacional[pn$en_e11a & !is.na(pn$categoria_ocupacional)]))
serie_por_categoria <- do.call(rbind, lapply(e13d_cats, function(ct) do.call(rbind, lapply(TRIMESTRES_PANEL, function(t) {
  m  <- pn$en_e11a & pn$periodo_id == t & pn$categoria_ocupacional %in% ct
  mA <- m & !is.na(pn$hib_A); mB <- m & !is.na(pn$hib_B)
  data.frame(categoria = ct, periodo_id = t, n = sum(mA), A = e13d_tasa(pn$hib_A[mA], pn$pondera[mA]),
             B = e13d_tasa(pn$hib_B[mB], pn$pondera[mB]), stringsAsFactors = FALSE)
}))))
salto_por_categoria <- do.call(rbind, lapply(e13d_cats, function(ct) {
  s <- serie_por_categoria[serie_por_categoria$categoria == ct, ]
  data.frame(categoria = ct,
             salto_A = s$A[s$periodo_id == E13D_PRI_RED] - s$A[s$periodo_id == E13D_ULT_HIST],
             salto_B = s$B[s$periodo_id == E13D_PRI_RED] - s$B[s$periodo_id == E13D_ULT_HIST],
             n_entrada = s$n[s$periodo_id == E13D_PRI_RED], stringsAsFactors = FALSE)
}))
for (i in seq_len(nrow(salto_por_categoria)))
  informe("I-SALTO-REDISENO-CAT", salto_por_categoria$salto_A[i],
          paste0("salto de la serie con la regla del bloque, ", e13d_tramo, ", ", salto_por_categoria$categoria[i], " (pp)"),
          "ocupados de e11a por categoría ocupacional", n = salto_por_categoria$n_entrada[i])

# 🧮 7. Constancia de la descomposición de la brecha (D-093, DD-9) ----------------------------------------
# Bloques de la híbrida por condicion_formalidad (no por categoria_ocupacional). Brecha = medida vieja −
# serie; reclasificación = s_obs · (medida vieja − serie en el bloque observado); expansión =
# (1 − s_obs) · (medida vieja − serie en el bloque no asalariado). En el histórico el bloque observado es
# la medida vieja, así que la reclasificación es cero salvo redondeo: se informa su valor.
cat("\n── 7. Descomposición de la brecha ──\n")
e13d_descomp <- function(col) do.call(rbind, lapply(TRIMESTRES_PANEL, function(t) {
  m  <- pn$en_e11a & pn$periodo_id == t & !is.na(pn[[col]])
  w  <- pn$pondera
  mo <- m & !pn$bloque; mb <- m & pn$bloque
  hard_stop(any(mo) && any(mb), paste0("e13d: ", t, " sin filas en uno de los dos bloques de la híbrida (", col, ")"))
  leg <- e13d_wm(pn$vieja[mo], w[mo]); s_obs <- sum(w[mo]) / sum(w[m])
  tot <- tasa_formal(pn[[col]][m], w[m]); tob <- tasa_formal(pn[[col]][mo], w[mo]); tbl <- tasa_formal(pn[[col]][mb], w[mb])
  gap <- 100 * (leg - tot); rec <- 100 * s_obs * (leg - tob); exp_ <- 100 * (1 - s_obs) * (leg - tbl)
  data.frame(periodo_id = t, share_bloque_observado = s_obs, tasa_legacy = 100 * leg, tasa_serie = 100 * tot,
             tasa_bloque_observado = 100 * tob, tasa_bloque_predicho = 100 * tbl, brecha_pp = gap,
             reclasificacion_pp = rec, expansion_pp = exp_, residuo_pp = gap - rec - exp_,
             serie_modelo = t %in% E13D_HIST, stringsAsFactors = FALSE)
}))
descomposicion <- list(A = e13d_descomp("hib_A"), B = e13d_descomp("hib_B"))
constancia_descomposicion <- lapply(descomposicion, function(d) list(
  max_abs_reclasificacion_hist = max(abs(d$reclasificacion_pp[d$serie_modelo])),
  max_abs_residuo              = max(abs(d$residuo_pp)),
  reclasificacion_media_rediseno = mean(d$reclasificacion_pp[!d$serie_modelo]),
  expansion_media_hist         = mean(d$expansion_pp[d$serie_modelo]),
  n_trim_hist = sum(d$serie_modelo), n_trim_rediseno = sum(!d$serie_modelo)))
cat(sprintf("  Reclasificación máxima en el histórico (A): %.3g pp | residuo máximo: %.3g pp\n",
            constancia_descomposicion$A$max_abs_reclasificacion_hist, constancia_descomposicion$A$max_abs_residuo))

# 👥 8. Tabla por sexo, edad y región sobre la híbrida (D-093) -----------------------------------------
cat("\n── 8. Tabla por grupos ──\n")
pn$grupo_edad <- as.character(cut(pn$edad, breaks = GRUPOS_EDAD_BREAKS, labels = GRUPOS_EDAD_LABELS, right = TRUE))
# DD-9: sobre TRIMESTRES_SERIE_MODELO, con el rediseño aparte; sin pandemia al lado, como e09n
e13d_periodos_grupo <- list(historico = E13D_HIST, historico_sin_pandemia = setdiff(E13D_HIST, TRIMESTRES_PANDEMIA),
                            rediseno = E13D_REDIS)
tabla_grupos <- do.call(rbind, lapply(names(e13d_periodos_grupo), function(pg) {
  mp <- pn$en_e11a & pn$periodo_id %in% e13d_periodos_grupo[[pg]]
  do.call(rbind, lapply(c(sexo = "sexo", edad = "grupo_edad", region = "region"), function(v) {
    gr <- sort(unique(pn[[v]][mp & !is.na(pn[[v]])]))
    do.call(rbind, lapply(gr, function(g) {
      m  <- mp & pn[[v]] %in% g
      mA <- m & !is.na(pn$hib_A); mB <- m & !is.na(pn$hib_B); mo <- m & !pn$bloque
      leg <- 100 * e13d_wm(pn$vieja[mo], pn$pondera[mo])
      tA <- e13d_tasa(pn$hib_A[mA], pn$pondera[mA]); tB <- e13d_tasa(pn$hib_B[mB], pn$pondera[mB])
      data.frame(periodos = pg, dimension = v, grupo = g, n = sum(mA), tasa_A = tA, tasa_B = tB,
                 tasa_legacy = leg, n_legacy = sum(mo), gap_A_pp = leg - tA, gap_B_pp = leg - tB,
                 stringsAsFactors = FALSE)
    }))
  }))
}))
rownames(tabla_grupos) <- NULL

# 🧩 9. Fila del bloque de la matriz de confusión (D-093; complemento de e09n) ---------------------------
# Universo de e09n: ocupados Observado de TRIMESTRES_VALIDACION, verdad = formalidad_empleo oficial. Acá
# solo el bloque no asalariado (bloque_predicho), con la columna vigente (τ del bloque) y la _ocup al lado;
# los observados previos a la ventana van aparte.
cat("\n── 9. Matriz de confusión del bloque ──\n")
pn$gt <- oficial_a_binario(pn$formalidad_empleo)
e13d_conf <- function(trims, col, etq_tau, etq_trim) {
  m  <- pn$condicion_actividad %in% "Ocupado" & pn$obs & pn$bloque & pn$periodo_id %in% trims
  ms <- m & !is.na(pn$gt) & !is.na(pn[[col]])
  a  <- as.integer(pn$gt[ms] == "Formal"); pr <- as.integer(pn[[col]][ms] == "Formal")
  tp <- sum(pr == 1L & a == 1L); tn <- sum(pr == 0L & a == 0L); fp <- sum(pr == 1L & a == 0L); fn <- sum(pr == 0L & a == 1L)
  data.frame(trimestres = etq_trim, tau = etq_tau, n = sum(ms), n_sin_verdad = sum(m & is.na(pn$gt)),
             tp = tp, fp = fp, fn = fn, tn = tn, accuracy = (tp + tn) / sum(ms),
             precision = tp / (tp + fp), recall = tp / (tp + fn), f1 = 2 * tp / (2 * tp + fp + fn),
             tasa_obs = 100 * e13d_wm(a, pn$pondera[ms]), tasa_pred = 100 * e13d_wm(pr, pn$pondera[ms]),
             stringsAsFactors = FALSE)
}
matriz_bloque <- rbind(
  e13d_conf(TRIMESTRES_VALIDACION, "clase_cal",      "bloque", "validacion"),
  e13d_conf(TRIMESTRES_VALIDACION, "clase_cal_ocup", "ocupados", "validacion"),
  if (length(TRIMESTRES_PREVIOS)) e13d_conf(TRIMESTRES_PREVIOS, "clase_cal",      "bloque", "previos"),
  if (length(TRIMESTRES_PREVIOS)) e13d_conf(TRIMESTRES_PREVIOS, "clase_cal_ocup", "ocupados", "previos"))
print(matriz_bloque[, c("trimestres", "tau", "n", "accuracy", "precision", "recall", "f1")], row.names = FALSE, digits = 3)

# 🧱 10. Composición del bloque predicho por categoría ocupacional (A13) ------------------------------------
cat("\n── 10. Composición del bloque predicho ──\n")
e13d_m_mod <- pn$en_e11a & pn$origen_A %in% "modelo"
e13d_comp_trim <- do.call(rbind, lapply(TRIMESTRES_PANEL, function(t) {
  mt <- pn$en_e11a & pn$periodo_id == t; mm <- e13d_m_mod & pn$periodo_id == t
  w_mod <- sum(pn$pondera[mm]); n_mod <- sum(mm)
  # En los trimestres del modelo el bloque predicho existe siempre; en el rediseño puede no haber filas
  # «modelo»: entonces la fila lo dice con n_modelo_trim = 0 y el peso dentro del bloque queda sin definir
  hard_stop(n_mod > 0L || !(t %in% E13D_HIST),
            paste0("e13d: ", t, " (trimestre del modelo) sin filas con origen «modelo» en la híbrida"))
  do.call(rbind, lapply(e13d_cats, function(ct) {
    wc <- sum(pn$pondera[mm & pn$categoria_ocupacional %in% ct]); wcat <- sum(pn$pondera[mt & pn$categoria_ocupacional %in% ct])
    hard_stop(wcat > 0, paste0("e13d: la categoría ", ct, " no tiene ocupados de e11a en ", t))
    data.frame(periodo_id = t, categoria = ct, n = sum(mm & pn$categoria_ocupacional %in% ct), n_modelo_trim = n_mod,
               peso = wc,
               share_bloque_pct = if (n_mod > 0L) 100 * wc / w_mod else NA_real_,   # sin definir solo con n_modelo_trim = 0
               pct_categoria_predicha = 100 * wc / wcat,
               serie_modelo = t %in% E13D_HIST, stringsAsFactors = FALSE)
  }))
}))
e13d_pct_mod <- do.call(rbind, lapply(TRIMESTRES_PANEL, function(t) {
  mt <- pn$en_e11a & pn$periodo_id == t
  data.frame(periodo_id = t, n_modelo = sum(e13d_m_mod & mt), n_sin_categoria = sum(e13d_m_mod & mt & is.na(pn$categoria_ocupacional)),
             pct_bloque_predicho = 100 * sum(pn$pondera[e13d_m_mod & mt]) / sum(pn$pondera[mt]),
             serie_modelo = t %in% E13D_HIST, stringsAsFactors = FALSE)
}))
# Agrupada: el peso dentro del bloque y sus resúmenes por trimestre usan solo los trimestres con filas
# «modelo» (n_trim_con_modelo); sin ninguna (posible en el rediseño) quedan sin definir y la fila lo dice
# con n_modelo = 0
e13d_comp_agrup <- function(trims) {
  mm <- e13d_m_mod & pn$periodo_id %in% trims; mt <- pn$en_e11a & pn$periodo_id %in% trims
  n_mod <- sum(mm)
  do.call(rbind, lapply(e13d_cats, function(ct) {
    ct_t <- e13d_comp_trim[e13d_comp_trim$categoria == ct & e13d_comp_trim$periodo_id %in% trims &
                             e13d_comp_trim$n_modelo_trim > 0L, ]
    data.frame(categoria = ct, n = sum(mm & pn$categoria_ocupacional %in% ct), n_modelo = n_mod,
               n_trim_con_modelo = nrow(ct_t),
               share_bloque_pct = if (n_mod > 0L)
                 100 * sum(pn$pondera[mm & pn$categoria_ocupacional %in% ct]) / sum(pn$pondera[mm]) else NA_real_,
               share_bloque_media_trim = if (nrow(ct_t)) mean(ct_t$share_bloque_pct) else NA_real_,
               share_bloque_min_trim = if (nrow(ct_t)) min(ct_t$share_bloque_pct) else NA_real_,
               share_bloque_max_trim = if (nrow(ct_t)) max(ct_t$share_bloque_pct) else NA_real_,
               pct_categoria_predicha = 100 * sum(pn$pondera[mm & pn$categoria_ocupacional %in% ct]) /
                 sum(pn$pondera[mt & pn$categoria_ocupacional %in% ct]),
               stringsAsFactors = FALSE)
  }))
}
composicion_bloque_predicho <- list(
  agrupada = e13d_comp_agrup(E13D_HIST), rediseno = e13d_comp_agrup(E13D_REDIS),
  por_trimestre = e13d_comp_trim, pct_bloque_predicho = e13d_pct_mod,
  pct_bloque_predicho_hist = 100 * sum(pn$pondera[e13d_m_mod & pn$periodo_id %in% E13D_HIST]) /
    sum(pn$pondera[pn$en_e11a & pn$periodo_id %in% E13D_HIST]),
  universo = "ocupados de e11a con origen de la híbrida «modelo», ponderados por pondera",
  trimestres = E13D_HIST, trimestres_rediseno = E13D_REDIS)
print(composicion_bloque_predicho$agrupada, row.names = FALSE, digits = 3)
rm(e13d_m_mod, e13d_comp_trim, e13d_pct_mod)

# 📊 11. Figura: series A y B, medida vieja y observada (canon D-019) -------------------------------------
e13d_fig_df <- rbind(
  data.frame(periodo_id = serie$periodo_id, serie = "A", valor = serie$A),
  data.frame(periodo_id = serie$periodo_id, serie = "B", valor = serie$B),
  data.frame(periodo_id = serie$periodo_id, serie = "legacy", valor = serie$legacy),
  data.frame(periodo_id = e13d_r$periodo_id, serie = "observada", valor = e13d_r$observada))
e13d_fig_df$fecha <- periodo_a_fecha(e13d_fig_df$periodo_id)
# docs/PALETA_TESIS.md: serie titular azul oscuro; regla de robustez gris azulado; medida por aportes
# (proxy legado) verde medio; medición oficial nueva celeste. Luminancia escalonada y linetype propio.
e13d_etq <- c(A = "Regla del bloque", B = "Regla de todos los ocupados",
              legacy = "Medida vieja (aportes, asalariados)", observada = "Observada (regla dual)")
e13d_col <- c(A = COL_GLM, B = PAL_DESCRIPTIVO[4], legacy = PAL_DESCRIPTIVO[2], observada = COL_GLM_CLARO)
e13d_lty <- c(A = "solid", B = "dashed", legacy = "dotdash", observada = "solid")
e13d_fig <- ggplot(e13d_fig_df, aes(x = fecha, y = valor, colour = serie, linetype = serie, group = serie)) +
  banda_pandemia() +
  banda_observada() +
  geom_line(linewidth = 0.9) +
  geom_point(data = e13d_fig_df[e13d_fig_df$serie == "observada", ], size = 1.2, show.legend = FALSE) +
  scale_colour_manual(values = e13d_col, labels = e13d_etq, breaks = names(e13d_etq)) +
  scale_linetype_manual(values = e13d_lty, labels = e13d_etq, breaks = names(e13d_etq)) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  labs(x = NULL, y = "Tasa de formalidad de los ocupados", colour = NULL, linetype = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
e13d_ruta_fig <- guardar_figura(e13d_fig, E13D_DIR_FIG, "series", 1L, width = ANCHO_CANON, height = 4.4)
rm(e13d_fig)

rm(pn); invisible(gc(verbose = FALSE))

# 🔗 12. Selección del LASSO entre familias: Jaccard (A3) y bloques de predictores (A4) --------------------
cat("\n── 12. Selección entre familias ──\n")
e13d_c07 <- lapply(e13d_contratos_07, readRDS)
e13d_sel  <- lapply(E13D_FAMILIAS, function(f) as.character(campo_contrato(e13d_c07[[f]], "vars_seleccionadas", paste("e07", f))))
names(e13d_sel) <- E13D_FAMILIAS
e13d_cand <- lapply(E13D_FAMILIAS, function(f) as.character(campo_contrato(e13d_c07[[f]], "boot_summary", paste("e07", f))$variable))
names(e13d_cand) <- E13D_FAMILIAS
e13d_no_cierra <- vapply(E13D_FAMILIAS, function(f)
  !(length(e13d_sel[[f]]) == e13d_c07[[f]]$n_vars_sel_1se && anyDuplicated(e13d_sel[[f]]) == 0 &&
      length(e13d_cand[[f]]) == e13d_c07[[f]]$n_vars_candidatas && anyDuplicated(e13d_cand[[f]]) == 0 &&
      all(e13d_sel[[f]] %in% e13d_cand[[f]])), logical(1))
hard_stop(!any(e13d_no_cierra),
          paste("e13d: el contrato de e07 no cierra (seleccionadas o candidatas contra n_vars_sel_1se y n_vars_candidatas):",
                paste(E13D_FAMILIAS[e13d_no_cierra], collapse = ", ")),
          id = "F-13D-BLOQUES", valor = sum(e13d_no_cierra), umbral = 0,
          metrica = "familias cuyas vars_seleccionadas y candidatas no cierran con n_vars_sel_1se y n_vars_candidatas",
          universo = "contratos de e07a, e07f y e07k", n = length(E13D_FAMILIAS))
rm(e13d_no_cierra)
e13d_pares <- utils::combn(E13D_FAMILIAS, 2, simplify = FALSE)
e13d_jac <- do.call(rbind, lapply(e13d_pares, function(pr) {
  a <- e13d_sel[[pr[1]]]; b <- e13d_sel[[pr[2]]]
  i <- length(intersect(a, b)); u <- length(union(a, b))
  data.frame(par = paste(pr, collapse = "-"), familia_1 = pr[1], familia_2 = pr[2], n_1 = length(a), n_2 = length(b),
             interseccion = i, union = u, indice = i / u, stringsAsFactors = FALSE)
}))
jaccard_seleccion <- list(pares = e13d_jac, minimo = min(e13d_jac$indice), par_minimo = e13d_jac$par[which.min(e13d_jac$indice)],
                          criterio = "variables seleccionadas en lambda.1se (vars_seleccionadas de e07a/f/k)")
print(e13d_jac, row.names = FALSE, digits = 4)

# Mapa columna → variable (prefijo más largo de VARS_MODELO_LASSO: columna = variable o variable_nivel)
# → bloque (E13D_BLOQUES_PREDICTORES, §12). Los bloques son los de la tabla tab:oa-lasso-by-block del
# paper, que es la que lee este campo (A4). No son los grupos de get_grupo() de e07p (l. 313-336), que es
# un agrupamiento por regex para la tabla de coeficientes y deja buena parte de las variables en «Otras»
e13d_vars_bloque <- unlist(E13D_BLOQUES_PREDICTORES, use.names = FALSE)
e13d_n_mal_reparto <- sum(duplicated(e13d_vars_bloque)) + length(setdiff(VARS_MODELO_LASSO, e13d_vars_bloque)) +
  length(setdiff(e13d_vars_bloque, VARS_MODELO_LASSO))
hard_stop(e13d_n_mal_reparto == 0L,
          "e13d: E13D_BLOQUES_PREDICTORES no reparte VARS_MODELO_LASSO en bloques (cada variable en un solo bloque)",
          id = "F-13D-BLOQUES", valor = e13d_n_mal_reparto, umbral = 0,
          metrica = "variables repetidas, faltantes o ajenas a VARS_MODELO_LASSO en E13D_BLOQUES_PREDICTORES",
          universo = "VARS_MODELO_LASSO", n = length(VARS_MODELO_LASSO))
rm(e13d_n_mal_reparto)
e13d_bloque_de_var <- setNames(rep(names(E13D_BLOQUES_PREDICTORES), lengths(E13D_BLOQUES_PREDICTORES)), e13d_vars_bloque)
e13d_var_de_col <- function(col) {
  hit <- VARS_MODELO_LASSO[col == VARS_MODELO_LASSO | startsWith(col, paste0(VARS_MODELO_LASSO, "_"))]
  if (!length(hit)) return(NA_character_)
  lmax <- max(nchar(hit))
  if (sum(nchar(hit) == lmax) != 1L) return(NA_character_)
  hit[nchar(hit) == lmax]
}
e13d_cols_todas <- sort(unique(unlist(e13d_cand)))
mapa_bloques <- data.frame(columna = e13d_cols_todas,
                           variable = vapply(e13d_cols_todas, e13d_var_de_col, character(1), USE.NAMES = FALSE),
                           stringsAsFactors = FALSE)
hard_stop(!anyNA(mapa_bloques$variable),
          paste("e13d: columnas candidatas sin variable de VARS_MODELO_LASSO (o ambiguas):",
                paste(mapa_bloques$columna[is.na(mapa_bloques$variable)], collapse = ", ")),
          id = "F-13D-BLOQUES", valor = sum(is.na(mapa_bloques$variable)), umbral = 0,
          metrica = "columnas candidatas de e07 sin variable única de VARS_MODELO_LASSO",
          universo = "columnas candidatas de e07a, e07f y e07k", n = nrow(mapa_bloques))
mapa_bloques$bloque <- unname(e13d_bloque_de_var[mapa_bloques$variable])
for (f in E13D_FAMILIAS) {
  mapa_bloques[[paste0("candidata_", f)]] <- mapa_bloques$columna %in% e13d_cand[[f]]
  mapa_bloques[[paste0("retenida_", f)]]  <- mapa_bloques$columna %in% e13d_sel[[f]]
}
tabla_bloques <- do.call(rbind, lapply(names(E13D_BLOQUES_PREDICTORES), function(b) {
  mb <- mapa_bloques$bloque == b
  fila <- data.frame(bloque = b, n_variables = length(E13D_BLOQUES_PREDICTORES[[b]]), stringsAsFactors = FALSE)
  for (f in E13D_FAMILIAS) {
    fila[[paste0("candidatas_", f)]] <- sum(mapa_bloques[[paste0("candidata_", f)]][mb])
    fila[[paste0("retenidas_", f)]]  <- sum(mapa_bloques[[paste0("retenida_", f)]][mb])
  }
  fila
}))
e13d_dif_suma <- vapply(E13D_FAMILIAS, function(f)
  abs(sum(tabla_bloques[[paste0("candidatas_", f)]]) - e13d_c07[[f]]$n_vars_candidatas) +
    abs(sum(tabla_bloques[[paste0("retenidas_", f)]]) - e13d_c07[[f]]$n_vars_sel_1se), numeric(1))
hard_stop(all(e13d_dif_suma == 0),
          paste("e13d: tabla_bloques no suma n_vars_candidatas y n_vars_sel_1se en",
                paste(E13D_FAMILIAS[e13d_dif_suma != 0], collapse = ", ")),
          id = "F-13D-BLOQUES", valor = sum(e13d_dif_suma), umbral = 0,
          metrica = "suma por familia de |candidatas de tabla_bloques − n_vars_candidatas| + |retenidas − n_vars_sel_1se|",
          universo = "contratos de e07a, e07f y e07k (A4)", n = length(E13D_FAMILIAS))
rm(e13d_dif_suma)
e13d_n_vars <- vapply(E13D_FAMILIAS, function(f) c(candidatas = as.numeric(e13d_c07[[f]]$n_vars_candidatas),
                                                     sel_1se = as.numeric(e13d_c07[[f]]$n_vars_sel_1se)), numeric(2))
print(tabla_bloques, row.names = FALSE)
rm(e13d_c07, e13d_sel, e13d_cand, e13d_pares, e13d_jac, e13d_vars_bloque, e13d_bloque_de_var, e13d_cols_todas)

# 🧪 13. Placebo del target principal con τ de cada regla (porteo de e13a l. 174-201) --------------------
cat("\n── 13. Placebo ──\n")
e13d_c12 <- readRDS(PATH_E12C_CONTRATO(E13D_TARGET))
pl <- readRDS(PATH_E12C_PRED(E13D_TARGET))
e13d_cols_pl <- c("periodo_id", "pondera", "y_bin", "en_overlap", "pandemia", "bloque_predicho", E13D_COL_PL)
hard_stop(all(e13d_cols_pl %in% names(pl)),
          paste("e13d: a las predicciones de e12c les faltan", paste(setdiff(e13d_cols_pl, names(pl)), collapse = ", ")))
pl  <- as.data.frame(pl)
pl  <- pl[!is.na(pl[[E13D_COL_PL]]) & !is.na(pl$y_bin), e13d_cols_pl]
pp  <- pl[[E13D_COL_PL]]; ov <- pl$en_overlap
e13d_tauBp <- e13d_calibrar(pp[ov], pl$y_bin[ov], pl$pondera[ov], GRILLA_UMBRAL_PLACEBO)
e13d_mb    <- ov & pl$bloque_predicho
e13d_tauAp <- e13d_calibrar(pp[e13d_mb], pl$y_bin[e13d_mb], pl$pondera[e13d_mb], GRILLA_UMBRAL_PLACEBO)
e13d_u12   <- campo_contrato(campo_contrato(e13d_c12, "umbrales", "e12c"), E13D_VARIANTE_PL, "e12c$umbrales")
e13d_tau_c12_A <- campo_contrato(e13d_u12, "calibracion", "e12c$umbrales")
e13d_tau_c12_B <- campo_contrato(e13d_u12, "calibracion_ocupados", "e12c$umbrales")
e13d_dif_tau_pl <- max(abs(c(e13d_tauAp$umbral - e13d_tau_c12_A, e13d_tauBp$umbral - e13d_tau_c12_B)))
hard_stop(is.finite(e13d_dif_tau_pl) && e13d_dif_tau_pl <= TOL_13D_PLACEBO,
          sprintf("e13d: τ del placebo recalculados (bloque %.3f, ocupados %.3f) no reproducen e12c (%.3f, %.3f)",
                  e13d_tauAp$umbral, e13d_tauBp$umbral, e13d_tau_c12_A, e13d_tau_c12_B),
          id = "F-13D-TAU", valor = e13d_dif_tau_pl, umbral = TOL_13D_PLACEBO,
          metrica = "max |τ del placebo recalculado − e12c| (bloque y todos los ocupados)",
          universo = paste0("placebo ", E13D_TARGET, ", ", E13D_VARIANTE_PL, ", ventana"), n = sum(ov))
cat(sprintf("  τ del placebo: bloque %.3f | todos los ocupados %.3f\n", e13d_tauAp$umbral, e13d_tauBp$umbral))

e13d_pl_trims <- sort(unique(pl$periodo_id))
placebo <- do.call(rbind, lapply(e13d_pl_trims, function(t) {
  m <- pl$periodo_id == t; b <- m & pl$bloque_predicho; w <- pl$pondera
  ps <- function(tau) ifelse(pl$bloque_predicho[m], pp[m] >= tau, pl$y_bin[m])
  data.frame(periodo_id = t, serie_modelo = t %in% E13D_HIST, en_overlap = any(ov[m]), pandemia = any(pl$pandemia[m]),
             hib_obs = e13d_wm(pl$y_bin[b], w[b]), hib_prob = e13d_wm(pp[b], w[b]),
             hib_A = e13d_wm(pp[b] >= e13d_tauAp$umbral, w[b]), hib_B = e13d_wm(pp[b] >= e13d_tauBp$umbral, w[b]),
             ps_obs = e13d_wm(pl$y_bin[m], w[m]),
             ps_A = e13d_wm(ps(e13d_tauAp$umbral), w[m]), ps_B = e13d_wm(ps(e13d_tauBp$umbral), w[m]),
             stringsAsFactors = FALSE)
}))
e13d_s12 <- as.data.frame(campo_contrato(e13d_c12, "series", "e12c"))
e13d_s12 <- e13d_s12[e13d_s12$variante == E13D_VARIANTE_PL & e13d_s12$agregacion == E13C_AGREGACION_PLACEBO &
                       e13d_s12$periodo_id %in% E13D_HIST, ]
e13d_fid_pl <- function(lectura, col_pred, col_obs) {
  s <- e13d_s12[e13d_s12$lectura == lectura, ]
  j <- match(s$periodo_id, placebo$periodo_id)
  if (nrow(s) != length(E13D_HIST) || anyNA(j)) return(Inf)
  max(abs(100 * (placebo[[col_pred]][j] - placebo[[col_obs]][j]) - s$brecha_pp))
}
e13d_dif_pl <- max(e13d_fid_pl("no_asal_hibrida", "hib_A", "hib_obs"), e13d_fid_pl("pseudo_hibrida", "ps_A", "ps_obs"))
hard_stop(is.finite(e13d_dif_pl) && e13d_dif_pl <= TOL_13D_PLACEBO,
          "e13d: las brechas del placebo con τ del bloque no reproducen las series de e12c (no_asal_hibrida, pseudo_hibrida)",
          id = "F-13D-PLACEBO", valor = e13d_dif_pl, umbral = TOL_13D_PLACEBO,
          metrica = "max |brecha del placebo con τ del bloque − brecha_pp de e12c| (no_asal_hibrida y pseudo_hibrida, pp)",
          universo = paste0("placebo ", E13D_TARGET, ", ", E13D_VARIANTE_PL, ", TRIMESTRES_SERIE_MODELO"),
          n = 2L * length(E13D_HIST))
rm(pl, pp, ov, e13d_mb, e13d_s12); invisible(gc(verbose = FALSE))

e13d_resumen_pl <- function(x, muestra) data.frame(
  muestra = muestra, n_trim = nrow(x),
  hib_mae_A = mean(abs(100 * (x$hib_A - x$hib_obs))), hib_mae_B = mean(abs(100 * (x$hib_B - x$hib_obs))),
  hib_sesgo_A = mean(100 * (x$hib_A - x$hib_obs)), hib_sesgo_B = mean(100 * (x$hib_B - x$hib_obs)),
  hib_sesgo_prob = mean(100 * (x$hib_prob - x$hib_obs)),
  ps_mae_A = mean(abs(100 * (x$ps_A - x$ps_obs))), ps_mae_B = mean(abs(100 * (x$ps_B - x$ps_obs))),
  ps_sesgo_A = mean(100 * (x$ps_A - x$ps_obs)), ps_sesgo_B = mean(100 * (x$ps_B - x$ps_obs)),
  stringsAsFactors = FALSE)
e13d_ph <- placebo[placebo$serie_modelo, ]
tab_pl <- rbind(e13d_resumen_pl(e13d_ph, "con_pandemia"),
                e13d_resumen_pl(e13d_ph[!e13d_ph$pandemia, ], "sin_pandemia"),
                e13d_resumen_pl(placebo[placebo$en_overlap, ], "ventana"))
print(tab_pl, row.names = FALSE, digits = 3)
rm(e13d_ph)

# 📝 14. Reporte -------------------------------------------------------------------------------------------
e13d_tabla <- function(df, dig = 2) {
  out <- df
  for (cc in names(out)) if (is.numeric(out[[cc]]) && !is.integer(out[[cc]]))
    out[[cc]] <- formatC(out[[cc]], format = "f", digits = dig, decimal.mark = ",")
  capture.output(print(out, row.names = FALSE, right = TRUE))
}
e13d_f <- function(x, dig = 2) formatC(x, format = "f", digits = dig, decimal.mark = ",")
L <- c("e13d: robustez de la regla del umbral y campos de D-093 sobre la serie de la regla del bloque (D-100, DD-11)",
       paste("Salidas:", RUTA_OUTPUTS, "| sufijo", SUFIJO_MODELO_GLM, "| regla", REGLA_NIVEL, "| ajuste", AJUSTE_PROYECCION),
       paste0("Trimestres del modelo: ", per_corto(min(E13D_HIST)), " a ", per_corto(E13D_ULT_HIST), " (", length(E13D_HIST),
              "); rediseño: ", per_corto(E13D_PRI_RED), " a ", per_corto(max(E13D_REDIS)), " (", length(E13D_REDIS), ")."),
       "Frenos en verde: regla, τ (panel = e08b; placebo = e12c), serie (e11a = panel, fórmula de e13a, e11i), placebo (e12c).",
       sprintf("  Serie A contra e11i: máx. %s pp (tolerancia %s); control interno: máx. %s pp.",
               format(e13d_dif_e11i, digits = 3), format(TOL_13D_SERIE), format(e13d_dif_int, digits = 3)),
       "", "1. Umbrales de las dos reglas por familia (A = regla del bloque, B = regla de todos los ocupados)",
       e13d_tabla(e13d_tau_familias[, c("familia", "tau_A", "tau_B", "dif_A_B", "n_A", "n_B")], 3),
       sprintf("   Placebo (%s, %s): τ del bloque %s, τ de todos los ocupados %s", E13D_TARGET, E13D_VARIANTE_PL,
               e13d_f(e13d_tauAp$umbral, 3), e13d_f(e13d_tauBp$umbral, 3)),
       "", "2. Serie de ocupados con cada regla (en %; brechas, saltos y diferencias en pp)", e13d_tabla(tab_serie),
       sprintf("   A − B en los trimestres del modelo: media %s (sin pandemia %s), de %s a %s",
               e13d_f(diferencia_A_B$media_hist), e13d_f(diferencia_A_B$media_hist_sin_pand),
               e13d_f(diferencia_A_B$min_hist), e13d_f(diferencia_A_B$max_hist)),
       sprintf("   Salto %s: regla del bloque %s, regla de todos los ocupados %s, medida vieja %s", e13d_tramo,
               e13d_f(salto_rediseno$A), e13d_f(salto_rediseno$B), e13d_f(salto_rediseno$legacy)),
       sprintf("   Cambios trimestrales de la medida vieja en los trimestres del modelo: de %s a %s",
               e13d_f(salto_rediseno$rango_cambios_legacy[["min"]]), e13d_f(salto_rediseno$rango_cambios_legacy[["max"]])),
       e13d_tabla(e13d_q, 2),
       "", "3. Salto de entrada al rediseño por categoría ocupacional (pp)", e13d_tabla(salto_por_categoria),
       "", "4. Constancia de la descomposición de la brecha (bloques por condicion_formalidad)",
       sprintf("   Regla del bloque: reclasificación máxima en el histórico %s pp, residuo máximo %s pp, reclasificación media en el rediseño %s pp",
               format(constancia_descomposicion$A$max_abs_reclasificacion_hist, digits = 3),
               format(constancia_descomposicion$A$max_abs_residuo, digits = 3),
               e13d_f(constancia_descomposicion$A$reclasificacion_media_rediseno)),
       "", "5. Tasa por sexo, edad y región sobre la híbrida (en %; gap = medida vieja − serie)", e13d_tabla(tabla_grupos),
       "", "6. Bloque no asalariado en la matriz de confusión (verdad: formalidad_empleo oficial)", e13d_tabla(matriz_bloque, 3),
       "", "7. Composición del bloque predicho por categoría ocupacional, trimestres del modelo (en %)",
       e13d_tabla(composicion_bloque_predicho$agrupada),
       sprintf("   Peso del bloque predicho entre los ocupados, trimestres del modelo: %s %%",
               e13d_f(composicion_bloque_predicho$pct_bloque_predicho_hist)),
       "   En el rediseño (aparte):", e13d_tabla(composicion_bloque_predicho$rediseno),
       "", "8. Jaccard de las variables seleccionadas en lambda.1se entre familias", e13d_tabla(jaccard_seleccion$pares, 4),
       "", "9. Candidatas y retenidas por bloque de predictores", e13d_tabla(tabla_bloques),
       "", paste0("10. Placebo de ", E13D_TARGET, " (MAE y sesgo en pp; hib = no_asal_hibrida, ps = pseudo_hibrida)"),
       e13d_tabla(tab_pl),
       "", "11. Serie completa (en %)",
       e13d_tabla(serie[, c("periodo_id", "n", "A", "B", "dif_A_B", "legacy", "observada", "e11i")]),
       "", paste("Figura:", basename(e13d_ruta_fig)))
writeLines(L, E13D_OUT_TXT, useBytes = TRUE)

# 📦 15. Contrato --------------------------------------------------------------------------------------------
contrato_e13d <- list(
  script = "e13d_regla_umbral.R",
  decision = "D-100 (DD-11): robustez de la regla de todos los ocupados y campos de D-093 sobre la serie de la regla del bloque",
  regla_nivel = REGLA_NIVEL, ajuste_proyeccion = AJUSTE_PROYECCION, sufijo_modelo = SUFIJO_MODELO_GLM,
  # sin la carpeta de salida (l. 35): dos pasadas en carpetas distintas dan el mismo contrato (V8); la
  # carpeta queda en la línea «Salidas:» del reporte .txt
  trimestres = list(panel = TRIMESTRES_PANEL, serie_modelo = E13D_HIST, rediseno = E13D_REDIS, tau = TRIMESTRES_TAU,
                    validacion = TRIMESTRES_VALIDACION, previos = TRIMESTRES_PREVIOS, pandemia = TRIMESTRES_PANDEMIA),
  umbrales = list(familias = e13d_tau_familias,
                  glm_recalculado = list(A = e13d_tauA, B = e13d_tauB),
                  placebo = list(target = E13D_TARGET, variante = E13D_VARIANTE_PL, A = e13d_tauAp, B = e13d_tauBp)),
  serie = serie,
  series_resumen = tab_serie,
  diferencia_A_B = diferencia_A_B,
  salto_rediseno = salto_rediseno,
  serie_por_categoria = serie_por_categoria,
  salto_por_categoria = salto_por_categoria,
  descomposicion = descomposicion,
  constancia_descomposicion = constancia_descomposicion,
  tabla_grupos = tabla_grupos,
  matriz_bloque = matriz_bloque,
  composicion_bloque_predicho = composicion_bloque_predicho,
  jaccard_seleccion = jaccard_seleccion,
  tabla_bloques = tabla_bloques,
  mapa_bloques = mapa_bloques,
  n_vars_e07 = e13d_n_vars,
  placebo = list(target = E13D_TARGET, variante = E13D_VARIANTE_PL, agregacion = E13C_AGREGACION_PLACEBO,
                 por_trimestre = placebo, resumen = tab_pl),
  fidelidad = list(serie_e11i_max_abs_pp = e13d_dif_e11i, tol_serie = TOL_13D_SERIE,
                   serie_interna_max_abs_pp = e13d_dif_int, tol_interna = TOL_13D_INTERNA,
                   placebo_tau_max_abs = e13d_dif_tau_pl, placebo_brecha_max_abs_pp = e13d_dif_pl,
                   tol_placebo = TOL_13D_PLACEBO),
  figura = basename(e13d_ruta_fig))
saveRDS(contrato_e13d, E13D_OUT_CONTRATO)
cat("\nContrato:", E13D_OUT_CONTRATO, "\nReporte:", E13D_OUT_TXT, "\n")
cat(sprintf("Fin en %.1f min\n", (proc.time() - t_inicio)[["elapsed"]] / 60))
