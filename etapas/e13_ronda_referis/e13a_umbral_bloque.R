# 🌟 e13a_umbral_bloque.R 🌟 ####
# Regla del umbral para los no asalariados (D-093, adaptación del 27/11/2026): reglas B, A y
# Ecuación 1 literal sobre las tres ventanas de la prueba de D-099
#
# OBJETIVO: para cada ventana (V23, V24, V2324; GLM), con las salidas de la prueba de ventanas:
#   (a) τ vigente (calibrado sobre todos los ocupados de la ventana, regla B) y τ del bloque no
#       asalariado (regla A), este último con la ventana y con los nueve trimestres observados;
#   (b) las medidas de D-099 repetidas con τ del bloque: intercambio de años, 4T2025 y, en el placebo
#       de cobertura de salud paga, las lecturas no_asal_hibrida y pseudo_hibrida;
#   (c) la serie de ocupados de 4T2016 a 4T2025 con cada regla, su brecha contra la medida vieja
#       (legacy), el salto en la entrada al rediseño y la distancia a lo observado en el rediseño;
#   (d) el diagnóstico del bloque en cada trimestre observado (tasa observada, probabilidad media,
#       clasificada con cada τ y el τ que reproduce el bloque).
#   Sin veredicto: informa y los autores deciden (D-093).
#
# REGLAS (sobre ocupados con θ; bloque = condicion_formalidad fuera de {Formal, No formal}):
#   B   medida vieja donde existe, clase con τ vigente en el bloque, en todos los trimestres.
#   A   en el rediseño, lo observado (regla dual); en el resto, medida vieja + clase con τ del bloque.
#   Ec1 en el rediseño, lo observado; en el resto, como B.
#
# INPUTS (DIR_DATOS / DIR_CONTRATOS; <ea> = E13C_ETIQUETA_ARCHIVO de la ventana: 4T para V24, D-124):
#   08_panel_formalidad_GLM<ea>.rds, 02_panel_con_taxonomia.rds, e12c_pred_cobertura_paga_GLM<ea>.rds,
#   e08b_contrato_backcasting_GLM<ea>.rds, e12c_contrato_backcast_cobertura_paga_GLM<ea>.rds
#
# OUTPUTS:
#   PATH_13A_CONTRATO (e13a_contrato_umbral_bloque.rds; sin fecha: dos pasadas dan el mismo archivo)
#   PATH_13A_TXT      (e13a_umbral_bloque.txt)
#
# FRENOS: F-13A-VENTANA, F-13A-TAU (τ vigente y su n),
#   F-13A-HOGARES, F-13A-CLASE (clase calibrada del panel = p ≥ τ), F-13A-FM (tasas con τ vigente =
#   fuera_muestra de e08b), F-13A-TAU-PL y F-13A-SERIE-PL (placebo con τ vigente = e12c),
#   F-13A-UNIVERSO (mismo universo y misma serie legacy en todas las ventanas).
#
# USO:  etapa e13_prueba_ventanas de 00_correr_todo.R (D-124), después de ventana_V23 y ventana_V2324
# TIEMPO ESTIMADO: ~5 minutos; pico de RAM ~3 GB (un panel por vez).

suppressPackageStartupMessages(library(here))
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
if (!exists("metricas_fuera_muestra")) source(here::here("lib", "fuera_muestra.R"), encoding = "UTF-8")
if (!exists("per_corto")) per_corto <- function(p) sub("(\\d{4})_T([1-4])", "\\2T\\1", p)

t_inicio <- proc.time()
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "| salidas en", RUTA_OUTPUTS, "\n")
# D-124: sin F-13A-RUTA. Corre en la escalera canónica (etapa e13_prueba_ventanas): V24 se lee de la corrida
# canónica y V23 y V2324 de sus subcorridas; E13C_ETIQUETA_ARCHIVO da la etiqueta de los archivos de cada una.

ID_VAR        <- "id_individuo_hist"   # como e08b
E13A_VENTANAS <- E13C_VENTANAS_REGISTRADAS
E13A_CF_OBS   <- c("Formal", "No formal")
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")   # TARGETS_PLACEBO
E13A_TARGET   <- names(Filter(function(s) s$rol == "principal", TARGETS_PLACEBO))
stopifnot(length(E13A_TARGET) == 1L)
E13A_COL_PL   <- paste0("prob_", E13C_VARIANTE_PLACEBO)
E13A_COMUNES  <- TRIMESTRES_PANEL[TRIMESTRES_PANEL < PRIMER_TRIMESTRE_REDISENO]
E13A_HIST     <- E13A_COMUNES
E13A_REDIS    <- TRIMESTRES_OBSERVADOS

# τ que iguala la tasa clasificada a la observada (réplica de e08b §8e y e12b calibrar_umbral)
e13a_calibrar <- function(p, y, w, grilla) {
  tasa_obs <- weighted.mean(y, w)
  tasas    <- vapply(grilla, function(u) weighted.mean(as.integer(p >= u), w), numeric(1))
  k        <- which.min(abs(tasas - tasa_obs))
  list(n = length(y), tasa_obs = tasa_obs, umbral = grilla[k], tasa_pred = tasas[k])
}
e13a_wm <- function(x, w) if (length(x)) weighted.mean(x, w) else NA_real_

# Clave condicion_formalidad (una vez para las tres ventanas)
cat("\n── Panel 02 (condicion_formalidad) ──\n")
e13a_cf <- readRDS(PATH_02_PANEL_TAX)[, c(ID_VAR, "periodo_id", "condicion_formalidad")]
hard_stop(anyDuplicated(e13a_cf[, c(ID_VAR, "periodo_id")]) == 0, "e13a: panel 02 con claves duplicadas")
e13a_cf_clave <- paste(e13a_cf[[ID_VAR]], e13a_cf$periodo_id)
e13a_cf_val   <- as.character(e13a_cf$condicion_formalidad)
rm(e13a_cf); invisible(gc(verbose = FALSE))

res <- list(); universo_ref <- NULL; legacy_ref <- NULL

for (et in names(E13A_VENTANAS)) {
  ea  <- E13C_ETIQUETA_ARCHIVO[[et]]   # D-124: "4T" para V24 (la canónica); la propia para V23 y V2324
  cat("\n══ Ventana ", et, " (archivos GLM", ea, ") ══\n", sep = "")
  c08 <- readRDS(file.path(DIR_CONTRATOS, paste0("e08b_contrato_backcasting_GLM", ea, ".rds")))
  vo  <- c08$ventana_y_observados
  ventana <- vo$ventana
  hard_stop(identical(ventana, E13A_VENTANAS[[et]]) && identical(vo$observados, E13A_REDIS),
            paste("e13a: la ventana o los observados de e08b", et, "no son los registrados"), id = "F-13A-VENTANA")

  # Panel 08: solo las columnas que hacen falta
  col_p <- paste0("prob_formal_GLM", ea, "_pea"); col_c <- paste0("formalidad_clase_cal_GLM", ea, "_pea")
  pn <- readRDS(file.path(DIR_DATOS, paste0("08_panel_formalidad_GLM", ea, ".rds")))
  pn <- pn[, c(ID_VAR, "periodo_id", "condicion_actividad", "tipo_estimacion_pea", "formalidad_valida",
               "pondera", col_p, col_c)]
  invisible(gc(verbose = FALSE))
  names(pn)[names(pn) == col_p] <- "p"; names(pn)[names(pn) == col_c] <- "clase_cal"
  pn$cf     <- e13a_cf_val[match(paste(pn[[ID_VAR]], pn$periodo_id), e13a_cf_clave)]
  pn$bloque <- !pn$cf %in% E13A_CF_OBS
  pn$obs    <- pn$tipo_estimacion_pea %in% "Observado"
  pn$y      <- ifelse(pn$obs, as.integer(pn$formalidad_valida == "Formal oficial"), NA_integer_)
  pn$hogar  <- hogar_de_id_hist(pn[[ID_VAR]])

  # (a) τ vigente: réplica y fidelidad; τ del bloque con la ventana y con los nueve observados
  m_v  <- pn$obs & pn$periodo_id %in% ventana
  m_o  <- pn$obs & pn$periodo_id %in% E13A_REDIS
  tauB <- e13a_calibrar(pn$p[m_v], pn$y[m_v], pn$pondera[m_v], GRILLA_UMBRAL_CALIBRACION)
  tauA <- e13a_calibrar(pn$p[m_v & pn$bloque], pn$y[m_v & pn$bloque], pn$pondera[m_v & pn$bloque], GRILLA_UMBRAL_CALIBRACION)
  # D113 (7/12): la prueba puede venir corrida con la regla B (noche del 26/11) o con la A (desde D-100). Los frenos de
  # fidelidad comparan contra la regla con la que corrió e08b (regla_nivel; los contratos anteriores a D-100 no lo
  # traen y son de la B); τ de cada regla, además, contra su campo propio cuando el contrato lo trae.
  regla_prueba <- if (is.null(c08$regla_nivel)) "B" else c08$regla_nivel
  hard_stop(regla_prueba %in% c("A", "B"), paste("e13a", et, ": regla_nivel de e08b desconocida:", regla_prueba))
  tauV <- if (regla_prueba == "A") tauA else tauB
  hard_stop(isTRUE(all.equal(tauV$umbral, c08$calibracion_tau$umbral)) && tauV$n == c08$calibracion_tau$n,
            sprintf("e13a %s: τ de la regla %s %.3f (n %d) no reproduce e08b %.3f (n %d)", et, regla_prueba, tauV$umbral,
                    tauV$n, c08$calibracion_tau$umbral, c08$calibracion_tau$n), id = "F-13A-TAU")
  for (rg in c("A", "B")) {
    cr <- c08[[paste0("calibracion_regla_", rg)]]; tr <- if (rg == "A") tauA else tauB
    if (!is.null(cr))
      hard_stop(isTRUE(all.equal(tr$umbral, cr$umbral)) && tr$n == cr$n,
                sprintf("e13a %s: τ de la regla %s %.3f (n %d) no reproduce calibracion_regla_%s de e08b %.3f (n %d)",
                        et, rg, tr$umbral, tr$n, rg, cr$umbral, cr$n), id = "F-13A-TAU")
  }
  cat("  regla de la prueba (e08b):", regla_prueba, "\n")
  tauA9  <- e13a_calibrar(pn$p[m_o & pn$bloque], pn$y[m_o & pn$bloque], pn$pondera[m_o & pn$bloque], GRILLA_UMBRAL_CALIBRACION)
  cat(sprintf("  τ vigente %.3f | τ del bloque (ventana) %.3f | τ del bloque (nueve observados) %.3f\n",
              tauB$umbral, tauA$umbral, tauA9$umbral))
  m_cc <- !is.na(pn$clase_cal) & !is.na(pn$p)
  hard_stop(all((pn$p[m_cc] >= tauV$umbral) == (pn$clase_cal[m_cc] == "Formal")),
            paste("e13a", et, ": la clase calibrada del panel no es p ≥ τ de la regla", regla_prueba), id = "F-13A-CLASE")

  # (b) fuera de muestra con τ vigente (fidelidad) y con τ del bloque (en el lugar del alternativo)
  hv <- unique(pn$hogar[pn$periodo_id %in% ventana])
  hard_stop(length(hv) == c08$hogares_ventana$n_hogares, paste("e13a", et, ": hogares de la ventana ≠ e08b"),
            id = "F-13A-HOGARES")
  fm <- metricas_fuera_muestra(y = pn$y, p = pn$p, w = pn$pondera, periodo = pn$periodo_id, hogar = pn$hogar,
                               bloque = pn$bloque, umbral = tauB$umbral, umbral_alt = tauA$umbral,
                               previos = vo$previos, posteriores = vo$posteriores, hogares_ventana = hv,
                               trimestres_tau_alt = ventana, ventana = ventana)$fuera_muestra
  # Fidelidad con el τ de la regla de la prueba (con la B es el mismo cálculo de arriba)
  fm_fid <- if (regla_prueba == "B") fm else
    metricas_fuera_muestra(y = pn$y, p = pn$p, w = pn$pondera, periodo = pn$periodo_id, hogar = pn$hogar,
                           bloque = pn$bloque, umbral = tauV$umbral, umbral_alt = tauB$umbral,
                           previos = vo$previos, posteriores = vo$posteriores, hogares_ventana = hv,
                           trimestres_tau_alt = ventana, ventana = ventana)$fuera_muestra
  ref <- as.data.frame(c08$fuera_muestra)
  k   <- function(d) paste(d$periodo, d$muestra, d$universo)
  j   <- match(k(ref), k(fm_fid))
  hard_stop(!anyNA(j) && nrow(fm_fid) == nrow(ref) && all(fm_fid$n[j] == ref$n) &&
              max(abs(fm_fid$tasa_pred_cal[j] - ref$tasa_pred_cal), na.rm = TRUE) < 1e-12,
            paste("e13a", et, ": las tasas con τ de la regla", regla_prueba, "no reproducen fuera_muestra de e08b"), id = "F-13A-FM")
  rm(fm_fid)
  fm$ventana <- et

  # Dentro de muestra, por año de la ventana: bloque y ocupados, con cada τ (todos los hogares)
  kv <- indice_de_trimestre(ventana); anios <- split(ventana, (kv - kv[1]) %/% 4L)
  dentro <- do.call(rbind, lapply(anios, function(tr) do.call(rbind, lapply(c("ocupados", "bloque_predicho"), function(un) {
    m <- pn$obs & pn$periodo_id %in% tr & (un == "ocupados" | pn$bloque)
    data.frame(ventana = et, anio = paste(per_corto(min(tr)), "a", per_corto(max(tr))), universo = un,
               tasa_obs = e13a_wm(pn$y[m], pn$pondera[m]),
               delta_B_pp = 100 * (e13a_wm(pn$p[m] >= tauB$umbral, pn$pondera[m]) - e13a_wm(pn$y[m], pn$pondera[m])),
               delta_A_pp = 100 * (e13a_wm(pn$p[m] >= tauA$umbral, pn$pondera[m]) - e13a_wm(pn$y[m], pn$pondera[m])))
  }))))

  # (c) series de ocupados con cada regla
  u <- pn[pn$condicion_actividad %in% "Ocupado" & pn$tipo_estimacion_pea %in% c("Observado", "Backcasting"), ]
  hard_stop(!anyNA(u$p[u$bloque]), paste("e13a", et, ": bloque sin probabilidad"))
  red  <- u$periodo_id %in% E13A_REDIS & u$obs
  vieja <- u$cf %in% "Formal"
  claseB <- ifelse(u$bloque, u$p >= tauB$umbral, vieja)
  claseA <- ifelse(u$bloque, u$p >= tauA$umbral, vieja)
  u$B   <- as.numeric(claseB)
  u$A   <- ifelse(red, u$y, as.numeric(claseA))
  u$Ec1 <- ifelse(red, u$y, as.numeric(claseB))
  serie <- do.call(rbind, lapply(TRIMESTRES_PANEL, function(t) {
    m <- u$periodo_id == t; w <- u$pondera[m]; mo <- m & !u$bloque; mr <- m & u$obs
    data.frame(periodo_id = t, n = sum(m), B = 100 * e13a_wm(u$B[m], w), A = 100 * e13a_wm(u$A[m], w),
               Ec1 = 100 * e13a_wm(u$Ec1[m], w),
               legacy = 100 * e13a_wm(vieja[mo], u$pondera[mo]),
               observada = if (t %in% E13A_REDIS) 100 * e13a_wm(u$y[mr], u$pondera[mr]) else NA_real_,
               pct_obs_en_rediseno = if (t %in% E13A_REDIS) 100 * sum(w[u$obs[m]]) / sum(w) else NA_real_)
  }))
  if (is.null(universo_ref)) { universo_ref <- serie$n; legacy_ref <- serie$legacy } else
    hard_stop(identical(serie$n, universo_ref) && isTRUE(all.equal(serie$legacy, legacy_ref)),
              paste("e13a", et, ": universo o serie legacy distintos entre ventanas"), id = "F-13A-UNIVERSO")

  # (d) bloque en cada trimestre observado
  bloque_q <- do.call(rbind, lapply(E13A_REDIS, function(t) {
    m <- pn$obs & pn$periodo_id == t & pn$bloque
    data.frame(periodo_id = t, n = sum(m), tasa_obs = 100 * e13a_wm(pn$y[m], pn$pondera[m]),
               prob_media = 100 * e13a_wm(pn$p[m], pn$pondera[m]),
               clasif_B = 100 * e13a_wm(pn$p[m] >= tauB$umbral, pn$pondera[m]),
               clasif_A = 100 * e13a_wm(pn$p[m] >= tauA$umbral, pn$pondera[m]),
               tau_que_reproduce = e13a_calibrar(pn$p[m], pn$y[m], pn$pondera[m], GRILLA_UMBRAL_CALIBRACION)$umbral)
  }))
  rm(pn, u); invisible(gc(verbose = FALSE))

  # (b') placebo de cobertura paga: τ del placebo vigente (fidelidad) y del bloque
  c12 <- readRDS(file.path(DIR_CONTRATOS, paste0("e12c_contrato_backcast_", E13A_TARGET, "_GLM", ea, ".rds")))
  pl  <- readRDS(file.path(DIR_DATOS, paste0("e12c_pred_", E13A_TARGET, "_GLM", ea, ".rds")))
  pl  <- pl[!is.na(pl[[E13A_COL_PL]]) & !is.na(pl$y_bin), c("periodo_id", "pondera", "y_bin", "en_overlap",
                                                              "pandemia", "bloque_predicho", E13A_COL_PL)]
  pp  <- pl[[E13A_COL_PL]]; ov <- pl$en_overlap
  tauBp <- e13a_calibrar(pp[ov], pl$y_bin[ov], pl$pondera[ov], GRILLA_UMBRAL_PLACEBO)
  mb <- ov & pl$bloque_predicho
  tauAp <- e13a_calibrar(pp[mb], pl$y_bin[mb], pl$pondera[mb], GRILLA_UMBRAL_PLACEBO)
  tauVp <- if (regla_prueba == "A") tauAp else tauBp
  tau_c12 <- c12$umbrales[[E13C_VARIANTE_PLACEBO]]$calibracion
  hard_stop(isTRUE(all.equal(tauVp$umbral, tau_c12)),
            sprintf("e13a %s: τ del placebo (regla %s) %.3f no reproduce e12c %.3f", et, regla_prueba, tauVp$umbral, tau_c12),
            id = "F-13A-TAU-PL")
  placebo <- do.call(rbind, lapply(E13A_COMUNES, function(t) {
    m <- pl$periodo_id == t; b <- m & pl$bloque_predicho; w <- pl$pondera
    ps <- function(tau) ifelse(pl$bloque_predicho[m], pp[m] >= tau, pl$y_bin[m])
    data.frame(periodo_id = t, pandemia = any(pl$pandemia[m]),
               hib_obs = e13a_wm(pl$y_bin[b], w[b]),
               hib_B = e13a_wm(pp[b] >= tauBp$umbral, w[b]), hib_A = e13a_wm(pp[b] >= tauAp$umbral, w[b]),
               ps_obs = e13a_wm(pl$y_bin[m], w[m]),
               ps_B = e13a_wm(ps(tauBp$umbral), w[m]), ps_A = e13a_wm(ps(tauAp$umbral), w[m]))
  }))
  s12 <- as.data.frame(c12$series)
  s12 <- s12[s12$variante == E13C_VARIANTE_PLACEBO & s12$lectura == "no_asal_hibrida" &
               s12$agregacion == "umbral_cal" & s12$periodo_id %in% E13A_COMUNES, ]
  jj <- match(s12$periodo_id, placebo$periodo_id)
  hib_V <- if (regla_prueba == "A") placebo$hib_A else placebo$hib_B
  hard_stop(nrow(s12) == length(E13A_COMUNES) && !anyNA(jj) &&
              max(abs(100 * (hib_V[jj] - placebo$hib_obs[jj]) - s12$brecha_pp)) < 1e-9,
            paste("e13a", et, ": la serie no_asal_hibrida con τ de la regla", regla_prueba, "no reproduce e12c"),
            id = "F-13A-SERIE-PL")
  rm(pl, pp); invisible(gc(verbose = FALSE))

  res[[et]] <- list(ventana = ventana, regla_prueba = regla_prueba, tau = list(B = tauB, A_ventana = tauA, A_observados = tauA9,
                    placebo_B = tauBp, placebo_A = tauAp),
                    fuera_muestra = fm, dentro = dentro, serie = serie, bloque = bloque_q, placebo = placebo)
}

# 📊 Resúmenes ------------------------------------------------------------------
mp <- E13C_MEDIDA_PRINCIPAL
resumen_fm <- function(tramo, mu, un) do.call(rbind, lapply(names(res), function(et) {
  f <- res[[et]]$fuera_muestra; f <- f[f$tramo == tramo & f$muestra == mu & f$universo == un & f$n > 0, ]
  if (!nrow(f)) return(NULL)
  data.frame(ventana = et, tramo = tramo, muestra = mu, universo = un, n_trim = nrow(f),
             abs_B = mean(abs(f$delta_cal_pp)), sesgo_B = mean(f$delta_cal_pp),
             abs_A = mean(abs(f$delta_cal_alt_pp)), sesgo_A = mean(f$delta_cal_alt_pp),
             abs_prob = mean(abs(f$delta_pr_pp)))
}))
tab_fm <- do.call(rbind, lapply(c(mp$tramo, "control_4T2025"), function(tr)
  do.call(rbind, lapply(c("no_vistos", "todos"), function(mu)
    do.call(rbind, lapply(c("bloque_predicho", "ocupados"), function(un) resumen_fm(tr, mu, un)))))))

tab_pl <- do.call(rbind, lapply(names(res), function(et) do.call(rbind, lapply(c("con_pandemia", "sin_pandemia"), function(mu) {
  x <- res[[et]]$placebo; if (mu == "sin_pandemia") x <- x[!x$pandemia, ]
  data.frame(ventana = et, muestra = mu, n_trim = nrow(x),
             hib_mae_B = mean(abs(100 * (x$hib_B - x$hib_obs))), hib_mae_A = mean(abs(100 * (x$hib_A - x$hib_obs))),
             hib_sesgo_B = mean(100 * (x$hib_B - x$hib_obs)), hib_sesgo_A = mean(100 * (x$hib_A - x$hib_obs)),
             ps_mae_B = mean(abs(100 * (x$ps_B - x$ps_obs))), ps_mae_A = mean(abs(100 * (x$ps_A - x$ps_obs))))
}))))

ult_hist <- max(E13A_HIST); pri_red <- min(E13A_REDIS)
tab_serie <- do.call(rbind, lapply(names(res), function(et) {
  s <- res[[et]]$serie; h <- s[s$periodo_id %in% E13A_HIST, ]; hs <- h[!h$periodo_id %in% TRIMESTRES_PANDEMIA, ]
  r <- s[s$periodo_id %in% E13A_REDIS, ]
  do.call(rbind, lapply(c("B", "A", "Ec1"), function(rg) data.frame(
    ventana = et, regla = rg,
    media_hist = mean(h[[rg]]), brecha_legacy_sin_pand = mean(hs[[rg]] - hs$legacy),
    brecha_legacy_min = min(h[[rg]] - h$legacy), brecha_legacy_max = max(h[[rg]] - h$legacy),
    salto_entrada = s[[rg]][s$periodo_id == pri_red] - s[[rg]][s$periodo_id == ult_hist],
    dif_observada_rediseno = mean(r[[rg]] - r$observada),
    nivel_2016T4 = s[[rg]][1], nivel_2019T4 = s[[rg]][s$periodo_id == "2019_T4"])))
}))
leg <- res[[1]]$serie; leg <- leg[leg$periodo_id %in% E13A_HIST, ]
cambios_leg <- diff(leg$legacy)
cambios_leg_sp <- diff(leg$legacy[!leg$periodo_id %in% TRIMESTRES_PANDEMIA])
tab_tau <- do.call(rbind, lapply(names(res), function(et) with(res[[et]]$tau, data.frame(
  ventana = et, tau_B = B$umbral, tau_A_ventana = A_ventana$umbral, tau_A_observados = A_observados$umbral,
  n_bloque_ventana = A_ventana$n, tasa_obs_bloque = 100 * A_ventana$tasa_obs,
  tau_placebo_B = placebo_B$umbral, tau_placebo_A = placebo_A$umbral))))

# 📝 Reporte -------------------------------------------------------------------
f2 <- function(x) formatC(x, format = "f", digits = 2, decimal.mark = ",")
f3 <- function(x) formatC(x, format = "f", digits = 3, decimal.mark = ",")
tabla <- function(df, dig = 2) {
  out <- df; for (c in names(out)) if (is.numeric(out[[c]]) && !is.integer(out[[c]]))
    out[[c]] <- formatC(out[[c]], format = "f", digits = dig, decimal.mark = ",")
  capture.output(print(out, row.names = FALSE, right = TRUE))
}
L <- c("e13a: regla del umbral para los no asalariados sobre las tres ventanas de la prueba (D-093, adaptación del 27/11/2026)",
       paste("Corrida:", format(Sys.time(), "%Y-%m-%d %H:%M"), "| salidas:", RUTA_OUTPUTS, "| no citable"),
       "Frenos de fidelidad en verde: τ vigente, hogares, clase del panel, fuera de muestra (e08b), placebo (e12c), universo y legacy.",
       "", "1. Umbrales (τ vigente = regla B; τ del bloque = regla A)", tabla(tab_tau, 3),
       "", "2. Medidas de D-099 con cada regla (|Δ| y sesgo en puntos porcentuales; abs_prob = probabilidad media, sin umbral)",
       "   En las filas de ocupados, abs_A y sesgo_A aplican τ del bloque a todos los ocupados: no es la regla A",
       "   (que lo aplica solo al bloque); la regla A sobre ocupados se lee en la sección 5.",
       tabla(tab_fm),
       "", "3. Dentro de muestra, por año de la ventana (todos los hogares)",
       tabla(do.call(rbind, lapply(res, `[[`, "dentro"))),
       "", "4. Placebo de cobertura de salud paga, 28 trimestres comunes (MAE y sesgo en pp)", tabla(tab_pl),
       "", "5. Serie de ocupados con cada regla (en %; brechas y saltos en pp)", tabla(tab_serie),
       sprintf("   Cambios trimestrales de la legacy en el histórico: rango %s a %s (sin pandemia %s a %s); p5 %s, p95 %s",
               f2(min(cambios_leg)), f2(max(cambios_leg)), f2(min(cambios_leg_sp)), f2(max(cambios_leg_sp)),
               f2(quantile(cambios_leg, .05)), f2(quantile(cambios_leg, .95))),
       sprintf("   Salto de la legacy entre %s y %s: %s", per_corto(ult_hist), per_corto(pri_red),
               f2(res[[1]]$serie$legacy[res[[1]]$serie$periodo_id == pri_red] - res[[1]]$serie$legacy[res[[1]]$serie$periodo_id == ult_hist])),
       "", "6. Bloque no asalariado en cada trimestre observado (en %)")
for (et in names(res)) L <- c(L, paste("  Ventana", et), tabla(res[[et]]$bloque))
L <- c(L, "", "7. Series completas por ventana (en %)")
for (et in names(res)) L <- c(L, paste("  Ventana", et), tabla(res[[et]]$serie))
writeLines(L, PATH_13A_TXT, useBytes = TRUE)

contrato_e13a <- list(script = "e13a_umbral_bloque.R", decision = "D-093 (adaptación del 27/11/2026)",
                      ruta_outputs = basename(RUTA_OUTPUTS), ventanas = E13A_VENTANAS,
                      etiqueta_archivo = E13C_ETIQUETA_ARCHIVO,   # D-124: de qué archivos sale cada ventana
                      comunes = E13A_COMUNES, rediseno = E13A_REDIS,
                      umbrales = tab_tau, medidas_d099 = tab_fm, placebo = tab_pl, series_resumen = tab_serie,
                      cambios_legacy = list(con_pandemia = cambios_leg, sin_pandemia = cambios_leg_sp),
                      por_ventana = res)
saveRDS(contrato_e13a, PATH_13A_CONTRATO)
cat("\nReporte:", PATH_13A_TXT, "\n")
cat(sprintf("Fin en %.1f min\n", (proc.time() - t_inicio)[["elapsed"]] / 60))
