# 🌟 e13n_placebo_inverso.R 🌟 ####
# D-111: cuestionario o distancia. De dónde sale el sesgo del placebo de cobertura paga en el bloque no asalariado
# (diseño registrado antes de programar y de correr: docs/DECISIONES.md, D-111; umbral fijado el 9/12/2026)
#
# OBJETIVO: separar el cambio de cuestionario de 4T2023 de la distancia a la ventana, con tres piezas:
#   P3 (a) descriptivos de la canónica, sin modelo: en e12c (con θ, no_asal_hibrida) el paso de cada trimestre al
#       siguiente de la tasa observada (Δobs), de la predicha con la suma de probabilidades (Δpred) y de la
#       participación del bloque, de 3T2022→4T2022 a 3T2024→4T2024; ¿la frontera (3T2023→4T2023) supera el máximo
#       de los otros pasos?
#   P2  panel rotante, sin modelo: personas enlazadas entre trimestres consecutivos por id_individuo_hist, con el
#       mismo sexo y edad igual o una más; en cada par, tasa de enlace, cambio neto N y rotación bruta G de Y,
#       con pondera de t y sin ponderar, en los no asalariados por categoría (los que deciden), el bloque predicho
#       y los asalariados (que se informan).
#   P3 (b) solo si (a) da salto en lo predicho: diferencia estandarizada de medias, en el bloque, de cada variable
#       cruda que retiene el posterior canónico (con θ), en cada paso; lista las que en la frontera superan el
#       máximo de los otros pasos. Corre antes que P1 para usar el panel 08 ya cargado.
#   P1  placebo inverso (la única pieza que decide): el procedimiento de e12b/e12c sin cambiar nada más que la
#       ventana (E13N_VENTANA, 4T2022 a 3T2023, cuestionario viejo), sin test de fidelidad (lo reemplaza el ensayo
#       de equivalencia del cambio de código), con salidas de sufijo propio. B_atr = sesgo medio de los cuatro
#       trimestres anteriores a la ventana (h = 1 a 4, antes del rediseño); B_adel = el de los cuatro posteriores
#       (cruzan el rediseño). C = |B_adel| − |B_atr|; IC95 de C con las réplicas del bootstrap (τ fijo); C_prob con
#       la suma de probabilidades. Los tramos se eligen por período: con la ventana inversa, h se cuenta desde
#       min(ventana) y el tramo de adelante queda en h = −4 a −7.
#   Regla de lectura (D-111, umbral D111_UMBRAL_PP): cuestionario si B_adel < 0, C ≥ U, el IC95 de C excluye el
#   cero por arriba y C_prob ≥ U; distancia si el extremo superior del IC95 de C < U y C_prob < U; si no, no
#   concluyente. P2 y P3 no cambian la clasificación: si la contradicen, se informa.
#
# INPUTS:  PATH_E12C_CONTRATO / PATH_E12C_PRED / PATH_E12B_CONTRATO (canónicos, cobertura paga) · PATH_E12A_TARGETS ·
#          PATH_08_PANEL_GLM · e12b y e12c (etapas/e12_placebo, con solo_funciones) y sus insumos
# OUTPUTS: PATH_E13N_CONTRATO · PATH_E13N_TXT · e12b/e12c de la ventana inversa (sufijo E13N_SUFIJO) ·
#          DIR_E13N_CONTROLES/controles.csv (las filas de e12b/e12c inversos; la tabla canónica no se toca)
# FRENOS:  F-13N-PASOS (nueve pasos consecutivos con la frontera adentro), F-13N-TRAMOS (tramos contiguos, sin
#          pandemia, a uno y otro lado del rediseño), F-13N-VENTANA (el τ inverso se calibró en E13N_VENTANA),
#          F-13N-H (B_atr en h = 1 a 4), F-13N-DRAWS (las réplicas reproducen el punto de la serie).
# TIEMPO ESTIMADO: ~30 minutos (P1: e12b con bootstrap de 200 réplicas y e12c con bandas); pico de RAM ~3,5 GB.

suppressPackageStartupMessages(library(here))
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")   # D111_UMBRAL_PP, VARIANTES_PLACEBO, AGREGACIONES_PLACEBO, CATEGORIA_ASALARIADO

t_inicio <- proc.time()
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "| salidas en", RUTA_OUTPUTS, "\n")

# 🚦 0. Entrada --------------------------------------------------------------------------------------
for (e13n_k in c("E13N_TARGET", "E13N_VENTANA", "E13N_SUFIJO", "E13N_N_TRIM_TRAMO", "E13N_PASO_DESDE", "E13N_PASO_HASTA",
                 "E13N_ENLACE_MIN_REL", "PATH_E13N_CONTRATO", "PATH_E13N_TXT", "DIR_E13N_CONTROLES", "D111_UMBRAL_PP",
                 "PROBS_IC_PLACEBO", "TRIMESTRES_PANDEMIA", "PRIMER_TRIMESTRE_REDISENO", "PREFIJO_Y_PLACEBO"))
  hard_stop(exists(e13n_k, inherits = TRUE), paste0("e13n: falta ", e13n_k, " en config/"))
rm(e13n_k)
e13n_insumos <- c(e12c_canonica = PATH_E12C_CONTRATO(E13N_TARGET), e12c_pred_canonica = PATH_E12C_PRED(E13N_TARGET),
                  e12b_canonica = PATH_E12B_CONTRATO(E13N_TARGET), e12a = PATH_E12A_TARGETS, panel_08 = PATH_08_PANEL_GLM)
hard_stop(all(file.exists(e13n_insumos)), paste("e13n: faltan insumos:",
                                                paste(basename(e13n_insumos[!file.exists(e13n_insumos)]), collapse = ", ")))
e13n_md5 <- unname(tools::md5sum(e13n_insumos))   # antes de P1, que no escribe en ninguno de estos
ID_VAR   <- "id_individuo_hist"                    # como e08b, e12c y e13l
CLAVES   <- c(ID_VAR, "periodo_id")
V_THETA  <- VARIANTES_PLACEBO[1]                   # con θ: la que bootstrapea e12b
LECT     <- "no_asal_hibrida"   # HC documentado: la lectura de D-111 (bloque que la híbrida predice), una de LECTURAS_PLACEBO
A_TAU    <- AGREGACIONES_PLACEBO[1]                # umbral calibrado
A_PROB   <- AGREGACIONES_PLACEBO[2]                # suma de probabilidades
Y_COL    <- paste0(PREFIJO_Y_PLACEBO, E13N_TARGET)
SUF_INV  <- paste0(SUFIJO_MODELO_GLM, E13N_SUFIJO) # sufijo de las salidas inversas (familia + ventana, como e12b/e12c)
stopifnot(LECT %in% LECTURAS_PLACEBO, identical(unname(AGREGACIONES_PLACEBO), c("umbral_cal", "suma_prob")))

e13n_idx <- function(p) as.integer(substr(p, 1, 4)) * 4L + as.integer(substring(p, nchar(p)))   # "AAAA_Tq" → entero
e13n_sig <- function(p) TRIMESTRES_PANEL[match(p, TRIMESTRES_PANEL) + 1L]
wm  <- function(x, w) sum(x * w) / sum(w)
wv  <- function(x, w) { m <- wm(x, w); sum(w * (x - m)^2) / sum(w) }

# Pasos de P2 y P3: t de E13N_PASO_DESDE a E13N_PASO_HASTA, cada uno con su siguiente
PASOS_T  <- TRIMESTRES_PANEL[TRIMESTRES_PANEL >= E13N_PASO_DESDE & TRIMESTRES_PANEL <= E13N_PASO_HASTA]
PASOS_T1 <- e13n_sig(PASOS_T)
FRONTERA <- max(TRIMESTRES_PANEL[TRIMESTRES_PANEL < PRIMER_TRIMESTRE_REDISENO])   # 3T2023: último t antes del rediseño
e13n_ok_pasos <- !anyNA(PASOS_T1) && all(e13n_idx(PASOS_T1) - e13n_idx(PASOS_T) == 1L) && FRONTERA %in% PASOS_T &&
  e13n_sig(FRONTERA) == PRIMER_TRIMESTRE_REDISENO
hard_stop(e13n_ok_pasos, "e13n: los pasos de P2/P3 no son consecutivos o no contienen la frontera del rediseño",
          id = "F-13N-PASOS", valor = as.numeric(e13n_ok_pasos), umbral = 1,
          metrica = "pasos consecutivos con la frontera adentro", universo = paste(E13N_PASO_DESDE, "a", E13N_PASO_HASTA))
PER_PASOS <- sort(unique(c(PASOS_T, PASOS_T1)))
es_front  <- PASOS_T == FRONTERA
cat(sprintf("Pasos: %d (%s→%s … %s→%s); frontera %s→%s\n", length(PASOS_T), PASOS_T[1], PASOS_T1[1],
            tail(PASOS_T, 1), tail(PASOS_T1, 1), FRONTERA, e13n_sig(FRONTERA)))

# Tramos de P1: los E13N_N_TRIM_TRAMO trimestres a cada lado de la ventana inversa
i_ini <- match(min(E13N_VENTANA), TRIMESTRES_PANEL); i_fin <- match(max(E13N_VENTANA), TRIMESTRES_PANEL)
TRAMO_ATR  <- TRIMESTRES_PANEL[(i_ini - E13N_N_TRIM_TRAMO):(i_ini - 1L)]
TRAMO_ADEL <- TRIMESTRES_PANEL[(i_fin + 1L):(i_fin + E13N_N_TRIM_TRAMO)]
e13n_cont  <- function(p) all(diff(e13n_idx(p)) == 1L)
e13n_ok_tramos <- !anyNA(c(i_ini, i_fin, TRAMO_ATR, TRAMO_ADEL)) && e13n_cont(c(TRAMO_ATR, E13N_VENTANA, TRAMO_ADEL)) &&
  all(c(TRAMO_ATR, E13N_VENTANA) < PRIMER_TRIMESTRE_REDISENO) && all(TRAMO_ADEL >= PRIMER_TRIMESTRE_REDISENO) &&
  !any(c(TRAMO_ATR, TRAMO_ADEL) %in% TRIMESTRES_PANDEMIA) &&
  identical(substring(TRAMO_ATR, 6), substring(TRAMO_ADEL, 6))   # mismos trimestres del año
hard_stop(e13n_ok_tramos, "e13n: los tramos de P1 no son contiguos, tocan la pandemia o no quedan a cada lado del rediseño",
          id = "F-13N-TRAMOS", valor = as.numeric(e13n_ok_tramos), umbral = 1,
          metrica = "tramos contiguos, sin pandemia, a cada lado del rediseño", universo = paste(E13N_VENTANA, collapse = ","))
cat("Ventana inversa:", paste(E13N_VENTANA, collapse = " "), "| B_atr:", paste(TRAMO_ATR, collapse = " "),
    "| B_adel:", paste(TRAMO_ADEL, collapse = " "), "\n")

# 📊 1. P3 (a): pasos de la canónica -------------------------------------------------------------------
cat("\n── 1. P3 (a): pasos de la canónica ──\n")
c12 <- readRDS(PATH_E12C_CONTRATO(E13N_TARGET))
s12 <- c12$series[c12$series$variante == V_THETA & c12$series$lectura == LECT, ]
e13n_vec <- function(d, col, A) { z <- d[d$agregacion == A, ]; setNames(z[[col]], z$periodo_id) }
obs  <- e13n_vec(s12, "tasa_obs", A_PROB)
predp <- e13n_vec(s12, "tasa_pred", A_PROB)
predt <- e13n_vec(s12, "tasa_pred", A_TAU)
blq  <- setNames(c12$bloques$por_periodo$pct_bloque_predicho_w, c12$bloques$por_periodo$periodo_id)
hard_stop(all(PER_PASOS %in% names(obs)) && all(PER_PASOS %in% names(blq)), "e13n: a la serie canónica le faltan trimestres de los pasos")
p3a <- data.frame(t = PASOS_T, t1 = PASOS_T1, frontera = es_front,
                  d_obs_pp       = 100 * (obs[PASOS_T1] - obs[PASOS_T]),
                  d_pred_prob_pp = 100 * (predp[PASOS_T1] - predp[PASOS_T]),
                  d_pred_tau_pp  = 100 * (predt[PASOS_T1] - predt[PASOS_T]),
                  d_bloque_pp    = blq[PASOS_T1] - blq[PASOS_T], row.names = NULL)
e13n_salto <- function(x) abs(x[es_front]) > max(abs(x[!es_front]))
p3a_salto <- c(obs = e13n_salto(p3a$d_obs_pp), pred_prob = e13n_salto(p3a$d_pred_prob_pp),
               pred_tau = e13n_salto(p3a$d_pred_tau_pp), bloque = e13n_salto(p3a$d_bloque_pp))
print(p3a, row.names = FALSE, digits = 3)
cat("Salto en la frontera (|Δ| > máx. de los otros):", paste(names(p3a_salto), p3a_salto, sep = "=", collapse = " "), "\n")
rm(c12, s12, obs, predp, predt, blq)

# 🔗 2. P2: panel rotante ----------------------------------------------------------------------------
cat("\n── 2. P2: panel rotante ──\n")
a12 <- as.data.frame(readRDS(PATH_E12A_TARGETS))
a12 <- a12[a12$periodo_id %in% PER_PASOS, c(CLAVES, "pondera", "categoria_ocupacional", Y_COL)]
cb12 <- readRDS(PATH_E12B_CONTRATO(E13N_TARGET))
xv_raw <- setdiff(cb12$variantes[[V_THETA]]$x_vars, VARS_THETA_PROD)   # X crudas del modelo con θ (θ no es variable cruda)
p08 <- readRDS(PATH_08_PANEL_GLM)
e13n_cols08 <- unique(c(CLAVES, "edad", "sexo", if (p3a_salto[["pred_prob"]]) xv_raw))
hard_stop(all(e13n_cols08 %in% names(p08)), paste("e13n: al panel 08 le faltan", paste(setdiff(e13n_cols08, names(p08)), collapse = ", ")))
p08 <- as.data.frame(p08)[p08$periodo_id %in% PER_PASOS, e13n_cols08]
invisible(gc(verbose = FALSE))
pr12 <- as.data.frame(readRDS(PATH_E12C_PRED(E13N_TARGET)))
pr12 <- pr12[pr12$periodo_id %in% PER_PASOS, c(CLAVES, "bloque_predicho")]
hard_stop(!anyDuplicated(a12[, CLAVES]) && !anyDuplicated(p08[, CLAVES]) && !anyDuplicated(pr12[, CLAVES]),
          "e13n: claves duplicadas en e12a, el panel 08 o e12c_pred")
d2 <- merge(a12, p08[, c(CLAVES, "edad", "sexo")], by = CLAVES, all.x = TRUE)
d2 <- merge(d2, pr12, by = CLAVES, all.x = TRUE)
cat(sprintf("Ocupados de e12a en los pasos: %s; sin edad/sexo en el panel 08: %d; sin bloque (sin θ): %d\n",
            format(nrow(d2), big.mark = ".", decimal.mark = ","), sum(is.na(d2$edad) | is.na(d2$sexo)), sum(is.na(d2$bloque_predicho))))

e13n_grupos <- function(m) list(
  no_asal_categoria = !is.na(m$categoria_ocupacional) & m$categoria_ocupacional != CATEGORIA_ASALARIADO,   # decide
  bloque_predicho   = m$bloque_predicho %in% TRUE,                                                        # se informa
  asalariados       = m$categoria_ocupacional %in% CATEGORIA_ASALARIADO)                                  # se informa
p2 <- do.call(rbind, lapply(seq_along(PASOS_T), function(i) {
  d0 <- d2[d2$periodo_id == PASOS_T[i] & !is.na(d2[[Y_COL]]), ]
  d1 <- d2[d2$periodo_id == PASOS_T1[i] & !is.na(d2[[Y_COL]]), c(ID_VAR, "edad", "sexo", Y_COL)]
  names(d1) <- c(ID_VAR, "edad_1", "sexo_1", "y_1")
  m <- merge(d0, d1, by = ID_VAR, all.x = TRUE)
  enl <- !is.na(m$y_1) & !is.na(m$sexo) & m$sexo == m$sexo_1 & !is.na(m$edad) & (m$edad_1 - m$edad) %in% c(0, 1)
  g <- e13n_grupos(m)
  do.call(rbind, lapply(names(g), function(gn) {
    s <- g[[gn]]; e <- enl[s]; w <- m$pondera[s]
    L <- m[s, ][e, ]; y0 <- L[[Y_COL]]; y1 <- L$y_1; wl <- L$pondera
    data.frame(t = PASOS_T[i], t1 = PASOS_T1[i], frontera = es_front[i], grupo = gn, n_t = sum(s), n_enlazados = sum(e),
               enlace = mean(e), enlace_w = sum(w[e]) / sum(w),
               N_w_pp = 100 * (wm(y1, wl) - wm(y0, wl)), G_w_pp = 100 * wm(as.numeric(y0 != y1), wl),
               N_pp = 100 * (mean(y1) - mean(y0)), G_pp = 100 * mean(y0 != y1))
  }))
}))
# Regla de P2 (D-111): la condición de enlace usa la tasa sin ponderar (si el identificador enlaza o no es una
# propiedad de la muestra); el quiebre, N con pondera
e13n_veredicto_p2 <- function(tb) {
  f <- tb$frontera
  cond <- tb$enlace[f] >= E13N_ENLACE_MIN_REL * median(tb$enlace[!f])
  maxN <- max(abs(tb$N_w_pp[!f]))
  ver <- if (!cond) "sin_enlace_frontera" else if (tb$N_w_pp[f] > 0 && tb$N_w_pp[f] > maxN) "quiebre" else
    if (abs(tb$N_w_pp[f]) <= maxN) "sin_quiebre" else "no_concluyente"
  list(condicion_enlace = cond, enlace_frontera = tb$enlace[f], mediana_enlace_otros = median(tb$enlace[!f]),
       N_frontera_pp = tb$N_w_pp[f], max_abs_N_otros_pp = maxN, veredicto = ver)
}
p2_ver <- lapply(setNames(nm = unique(p2$grupo)), function(gn) e13n_veredicto_p2(p2[p2$grupo == gn, ]))
print(p2[p2$grupo == "no_asal_categoria", ], row.names = FALSE, digits = 3)
cat("Veredicto P2:", paste(names(p2_ver), vapply(p2_ver, `[[`, "", "veredicto"), sep = "=", collapse = " "), "\n")
rm(d2); invisible(gc(verbose = FALSE))

# 🔬 3. P3 (b): diferencia estandarizada de las X del posterior (solo si (a) da salto en lo predicho) --------
cat("\n── 3. P3 (b) ──\n")
p3b <- NULL
if (p3a_salto[["pred_prob"]]) {
  cp <- cb12$variantes[[V_THETA]]$coef_post
  nm <- setdiff(names(cp)[!is.na(cp)], c("(Intercept)", VARS_THETA_PROD))
  # cada coeficiente a su X cruda: el nombre exacto o el prefijo más largo seguido de "_" (edad / edad_cuadrado)
  mapa <- vapply(nm, function(k) {
    c0 <- xv_raw[k == xv_raw | startsWith(k, paste0(xv_raw, "_"))]
    if (length(c0)) c0[which.max(nchar(c0))] else NA_character_
  }, "")
  hard_stop(!anyNA(mapa), paste("e13n: coeficientes del posterior sin X cruda:", paste(nm[is.na(mapa)], collapse = ", ")))
  xr <- unique(unname(mapa))
  bq <- merge(p08[, c(CLAVES, xr)], pr12[pr12$bloque_predicho %in% TRUE, CLAVES], by = CLAVES)
  bq <- merge(bq, a12[, c(CLAVES, "pondera")], by = CLAVES)   # pondera de e12a (ocupados con Y)
  e13n_smd <- function(x0, w0, x1, w1) {
    k0 <- !is.na(x0); k1 <- !is.na(x1); x0 <- x0[k0]; w0 <- w0[k0]; x1 <- x1[k1]; w1 <- w1[k1]
    un <- function(a, b) { s <- sqrt((wv(a, w0) + wv(b, w1)) / 2); if (s > 0) (wm(b, w1) - wm(a, w0)) / s else NA_real_ }
    if (is.numeric(x0)) return(abs(un(x0, x1)))
    lv <- union(unique(as.character(x0)), unique(as.character(x1)))
    v <- vapply(lv, function(l) un(as.numeric(as.character(x0) == l), as.numeric(as.character(x1) == l)), 0)
    if (all(is.na(v))) NA_real_ else max(abs(v), na.rm = TRUE)   # la categoría que más se mueve
  }
  # Fuera las X constantes dentro de cada trimestre (p. ej. el trimestre calendario): su diferencia es de diseño
  constante <- vapply(xr, function(v) all(tapply(bq[[v]], bq$periodo_id, function(z) length(unique(z[!is.na(z)])) <= 1)), TRUE)
  xr_smd <- xr[!constante]
  p3b_tab <- do.call(rbind, lapply(seq_along(PASOS_T), function(i) {
    b0 <- bq[bq$periodo_id == PASOS_T[i], ]; b1 <- bq[bq$periodo_id == PASOS_T1[i], ]
    data.frame(variable = xr_smd, t = PASOS_T[i], t1 = PASOS_T1[i], frontera = es_front[i],
               smd_abs = vapply(xr_smd, function(v) e13n_smd(b0[[v]], b0$pondera, b1[[v]], b1$pondera), 0), row.names = NULL)
  }))
  p3b_var <- do.call(rbind, lapply(split(p3b_tab, p3b_tab$variable), function(z)
    data.frame(variable = z$variable[1], smd_frontera = z$smd_abs[z$frontera],
               max_smd_otros = suppressWarnings(max(z$smd_abs[!z$frontera], na.rm = TRUE)))))
  p3b_var$supera <- !is.na(p3b_var$smd_frontera) & p3b_var$smd_frontera > p3b_var$max_smd_otros
  p3b <- list(variables = xr, excluidas_constantes = xr[constante], tabla = p3b_tab, por_variable = p3b_var,
              variables_salto = p3b_var$variable[p3b_var$supera])
  cat("Variables con salto en la frontera:", if (length(p3b$variables_salto)) paste(p3b$variables_salto, collapse = ", ") else "ninguna", "\n")
  rm(cp, nm, mapa, bq)
} else cat("Sin salto en lo predicho: P3 (b) no corre (D-111).\n")
rm(a12, p08, pr12, cb12); invisible(gc(verbose = FALSE))

# 🔁 4. P1: e12b y e12c con la ventana inversa --------------------------------------------------------
cat("\n── 4. P1: e12b y e12c con la ventana inversa ──\n")
# HC documentado: rutas de los scripts de la etapa 12 (no hay constante de script en config; se cargan con solo_funciones)
e13n_src <- c(e12b = here::here("etapas", "e12_placebo", "e12b_placebo_lasso.R"),
              e12c = here::here("etapas", "e12_placebo", "e12c_placebo_backcast.R"))
# cada script en su propio entorno: su t_inicio y sus objetos no pisan los de e13n
env_b <- new.env(parent = globalenv())
options(e12b.solo_funciones = TRUE)
source(e13n_src[["e12b"]], local = env_b, encoding = "UTF-8")
options(e12b.solo_funciones = NULL)
env_b$correr_target_e12b(E13N_TARGET, ventana = E13N_VENTANA, exigir_fidelidad = FALSE,
                         sufijo_ventana = E13N_SUFIJO, dir_controles = DIR_E13N_CONTROLES)
rm(env_b); invisible(gc(verbose = FALSE))
env_c <- new.env(parent = globalenv())
options(e12c.solo_funciones = TRUE)
source(e13n_src[["e12c"]], local = env_c, encoding = "UTF-8")
options(e12c.solo_funciones = NULL)
env_c$correr_target_e12c(E13N_TARGET, ventana = E13N_VENTANA, exigir_fidelidad = FALSE,
                         sufijo_ventana = E13N_SUFIJO, dir_controles = DIR_E13N_CONTROLES, guardar_draws = TRUE)
rm(env_c); invisible(gc(verbose = FALSE))

cb_inv <- readRDS(PATH_E12B_CONTRATO(E13N_TARGET, SUF_INV))
c_inv  <- readRDS(PATH_E12C_CONTRATO(E13N_TARGET, SUF_INV))
e13n_ok_v <- identical(sort(as.character(cb_inv$universo_tau$trimestres)), sort(E13N_VENTANA)) &&
  identical(c_inv$sufijo_modelo, SUF_INV)
hard_stop(e13n_ok_v, "e13n: el e12b/e12c inverso no se calibró en E13N_VENTANA o no lleva el sufijo inverso",
          id = "F-13N-VENTANA", valor = as.numeric(e13n_ok_v), umbral = 1,
          metrica = "universo de τ = ventana inversa", universo = paste(E13N_VENTANA, collapse = ","))

br <- c_inv$series[c_inv$series$lectura == LECT & c_inv$series$periodo_id %in% c(TRAMO_ATR, TRAMO_ADEL),
                   c("variante", "agregacion", "periodo_id", "h", "tasa_obs", "tasa_pred", "brecha_pp")]
br$tramo <- ifelse(br$periodo_id %in% TRAMO_ADEL, "adel", "atr")
br <- br[order(br$variante, br$agregacion, br$periodo_id), ]
h_atr <- br$h[br$variante == V_THETA & br$agregacion == A_TAU & br$tramo == "atr"]
e13n_ok_h <- identical(as.integer(h_atr), rev(seq_len(E13N_N_TRIM_TRAMO))) &&
  all(table(br$variante, br$agregacion, br$tramo) == E13N_N_TRIM_TRAMO)
hard_stop(e13n_ok_h, "e13n: B_atr no está en h = 1 a 4 o a algún tramo le faltan trimestres",
          id = "F-13N-H", valor = as.numeric(e13n_ok_h), umbral = 1,
          metrica = "h de B_atr = 1 a 4 y cuatro trimestres por tramo", universo = paste(TRAMO_ATR, collapse = ","))
p1_res <- do.call(rbind, lapply(split(br, list(br$variante, br$agregacion), drop = TRUE), function(z)
  data.frame(variante = z$variante[1], agregacion = z$agregacion[1],
             B_adel = mean(z$brecha_pp[z$tramo == "adel"]), B_atr = mean(z$brecha_pp[z$tramo == "atr"]))))
p1_res$C <- abs(p1_res$B_adel) - abs(p1_res$B_atr)
rownames(p1_res) <- NULL

# IC95 de C con las réplicas (τ fijo): las tasas de cada réplica contra la misma tasa observada
dr <- c_inv$bandas$draws
obs_v <- with(br[br$variante == V_THETA & br$agregacion == A_TAU, ], setNames(tasa_obs, periodo_id))
pnt <- function(A) with(br[br$variante == V_THETA & br$agregacion == A, ], setNames(tasa_pred, periodo_id))
tb_b <- c_inv$bandas$tabla
e13n_ok_d <- !is.null(dr) && all(c(TRAMO_ATR, TRAMO_ADEL) %in% dimnames(dr)[[1]]) && all(AGREGACIONES_PLACEBO %in% dimnames(dr)[[3]]) &&
  all(vapply(AGREGACIONES_PLACEBO, function(A) {
    z <- tb_b[tb_b$lectura == LECT & tb_b$agregacion == A & tb_b$periodo_id %in% names(obs_v), ]
    isTRUE(all.equal(setNames(z$tasa_punto, z$periodo_id)[names(obs_v)], pnt(A)[names(obs_v)])) &&
      isTRUE(all.equal(setNames(z$tasa_obs, z$periodo_id)[names(obs_v)], obs_v))
  }, TRUE))
hard_stop(e13n_ok_d, "e13n: faltan las réplicas o las bandas no reproducen el punto y la observada de la serie",
          id = "F-13N-DRAWS", valor = as.numeric(e13n_ok_d), umbral = 1,
          metrica = "bandas$draws presentes; tasa_punto y tasa_obs de bandas = series", universo = paste(c(TRAMO_ATR, TRAMO_ADEL), collapse = ","))
e13n_ic <- function(A) {
  M  <- matrix(dr[, LECT, A, ], nrow = dim(dr)[1], dimnames = list(dimnames(dr)[[1]], NULL))
  g  <- (M[c(TRAMO_ADEL, TRAMO_ATR), , drop = FALSE] - obs_v[c(TRAMO_ADEL, TRAMO_ATR)]) * 100
  Cd <- abs(colMeans(g[TRAMO_ADEL, , drop = FALSE])) - abs(colMeans(g[TRAMO_ATR, , drop = FALSE]))
  list(ic95 = as.numeric(quantile(Cd, probs = PROBS_IC_PLACEBO[1:2], na.rm = TRUE)), n_draws = sum(!is.na(Cd)), C_draws = Cd)
}
ic_tau <- e13n_ic(A_TAU); ic_prob <- e13n_ic(A_PROB)

U <- D111_UMBRAL_PP
pv <- function(A, col) p1_res[[col]][p1_res$variante == V_THETA & p1_res$agregacion == A]
B_adel <- pv(A_TAU, "B_adel"); B_atr <- pv(A_TAU, "B_atr"); C <- pv(A_TAU, "C"); C_prob <- pv(A_PROB, "C")
criterios <- c(B_adel_negativo = B_adel < 0, C_mayor_igual_U = C >= U, ic95_inf_positivo = ic_tau$ic95[1] > 0,
               C_prob_mayor_igual_U = C_prob >= U, ic95_sup_menor_U = ic_tau$ic95[2] < U, C_prob_menor_U = C_prob < U)
clasificacion <- if (all(criterios[c("B_adel_negativo", "C_mayor_igual_U", "ic95_inf_positivo", "C_prob_mayor_igual_U")])) "cuestionario" else
  if (all(criterios[c("ic95_sup_menor_U", "C_prob_menor_U")])) "distancia" else "no_concluyente"
print(p1_res, row.names = FALSE, digits = 3)
cat(sprintf("P1 (con θ, τ): B_adel %.2f, B_atr %.2f, C %.2f [IC95 %.2f; %.2f], C_prob %.2f; U = %.2f → %s\n",
            B_adel, B_atr, C, ic_tau$ic95[1], ic_tau$ic95[2], C_prob, U, clasificacion))

# 📦 5. Contrato ---------------------------------------------------------------------------------------
escalares <- list(
  p1_B_adel_pp = B_adel, p1_B_atr_pp = B_atr, p1_C_pp = C, p1_C_ic95_inf_pp = ic_tau$ic95[1], p1_C_ic95_sup_pp = ic_tau$ic95[2],
  p1_C_prob_pp = C_prob, p1_C_prob_ic95_inf_pp = ic_prob$ic95[1], p1_C_prob_ic95_sup_pp = ic_prob$ic95[2],
  p1_n_draws = ic_tau$n_draws, p1_umbral_pp = U, p1_clasificacion = clasificacion,
  p1_B_adel_sin_theta_pp = p1_res$B_adel[p1_res$variante != V_THETA & p1_res$agregacion == A_TAU],
  p1_C_sin_theta_pp = p1_res$C[p1_res$variante != V_THETA & p1_res$agregacion == A_TAU],
  p2_veredicto = p2_ver$no_asal_categoria$veredicto, p2_enlace_frontera = p2_ver$no_asal_categoria$enlace_frontera,
  p2_N_frontera_pp = p2_ver$no_asal_categoria$N_frontera_pp, p2_max_abs_N_otros_pp = p2_ver$no_asal_categoria$max_abs_N_otros_pp,
  p2_veredicto_asalariados = p2_ver$asalariados$veredicto,
  p3a_salto_obs = p3a_salto[["obs"]], p3a_salto_pred = p3a_salto[["pred_prob"]],
  p3a_d_obs_frontera_pp = p3a$d_obs_pp[es_front], p3a_d_pred_frontera_pp = p3a$d_pred_prob_pp[es_front],
  p3a_d_bloque_frontera_pp = p3a$d_bloque_pp[es_front],
  p3b_n_variables_salto = if (is.null(p3b)) NA_integer_ else length(p3b$variables_salto))
contrato <- list(
  script = "e13n_placebo_inverso.R", fecha = Sys.time(), decision = "D-111",
  parametros = list(target = E13N_TARGET, ventana_inversa = E13N_VENTANA, sufijo = SUF_INV, tramo_atr = TRAMO_ATR,
                    tramo_adel = TRAMO_ADEL, umbral_pp = U, probs_ic = PROBS_IC_PLACEBO[1:2], pasos_t = PASOS_T,
                    pasos_t1 = PASOS_T1, frontera = FRONTERA, enlace_min_rel = E13N_ENLACE_MIN_REL, lectura = LECT,
                    variante = V_THETA),
  insumos = data.frame(insumo = names(e13n_insumos), archivo = basename(e13n_insumos), md5 = e13n_md5),
  p1 = list(resumen = p1_res, brechas = br, criterios = criterios, clasificacion = clasificacion,
            ic95_C = ic_tau$ic95, ic95_C_prob = ic_prob$ic95, n_draws = ic_tau$n_draws, C_draws = ic_tau$C_draws,
            umbral_tau = c_inv$bandas$umbral,
            contratos = c(e12b = basename(PATH_E12B_CONTRATO(E13N_TARGET, SUF_INV)), e12c = basename(PATH_E12C_CONTRATO(E13N_TARGET, SUF_INV)))),
  p2 = list(tabla = p2, veredictos = p2_ver),
  p3a = list(pasos = p3a, salto = p3a_salto),
  p3b = p3b,
  escalares = escalares)
saveRDS(contrato, PATH_E13N_CONTRATO)

# 📝 6. Informe de texto --------------------------------------------------------------------------------
f2 <- function(d) { for (c in names(d)) if (is.numeric(d[[c]]) && !is.integer(d[[c]])) d[[c]] <- formatC(d[[c]], format = "f", digits = 2, decimal.mark = ","); d }
tabla <- function(d) capture.output(print(f2(d), row.names = FALSE))
fx <- function(x) formatC(x, format = "f", digits = 2, decimal.mark = ",")
txt <- c("e13n: placebo inverso, panel rotante y descriptivos (D-111: cuestionario o distancia)",
         paste("Corrida:", format(Sys.time(), "%Y-%m-%d %H:%M"), "| salidas:", RUTA_OUTPUTS),
         paste("Target:", E13N_TARGET, "| lectura:", LECT, "| ventana inversa:", paste(E13N_VENTANA, collapse = " ")),
         paste("B_atr:", paste(TRAMO_ATR, collapse = " "), "| B_adel:", paste(TRAMO_ADEL, collapse = " "), "| umbral U =", fx(U), "pp"), "",
         "1. P1: sesgo medio por tramo (pp; brecha = predicha − observada) y C = |B_adel| − |B_atr|", tabla(p1_res),
         sprintf("   Con θ y τ: C = %s, IC95 [%s; %s] (%d réplicas, τ fijo); C_prob = %s, IC95 [%s; %s]",
                 fx(C), fx(ic_tau$ic95[1]), fx(ic_tau$ic95[2]), ic_tau$n_draws, fx(C_prob), fx(ic_prob$ic95[1]), fx(ic_prob$ic95[2])),
         paste("   Criterios:", paste(names(criterios), criterios, sep = "=", collapse = " ")),
         paste("   Clasificación:", clasificacion), "",
         "2. P1: brechas por trimestre", tabla(br), "",
         "3. P2: panel rotante, no asalariados por categoría (en pp; enlace en proporción)", tabla(p2[p2$grupo == "no_asal_categoria", ]),
         paste("   Veredictos:", paste(names(p2_ver), vapply(p2_ver, `[[`, "", "veredicto"), sep = "=", collapse = " ")), "",
         "4. P2: bloque predicho y asalariados (se informan)", tabla(p2[p2$grupo != "no_asal_categoria", ]), "",
         "5. P3 (a): pasos de la canónica (pp)", tabla(p3a),
         paste("   Salto en la frontera:", paste(names(p3a_salto), p3a_salto, sep = "=", collapse = " ")), "",
         "6. P3 (b)", if (is.null(p3b)) "   No corre: sin salto en lo predicho." else
           c(tabla(p3b$por_variable), paste("   Con salto:", if (length(p3b$variables_salto)) paste(p3b$variables_salto, collapse = ", ") else "ninguna")))
writeLines(txt, PATH_E13N_TXT, useBytes = TRUE)

rm(br, dr, tb_b, c_inv, cb_inv, p1_res, p2, p3a, p3b, contrato, txt, ic_tau, ic_prob); invisible(gc(verbose = FALSE))
cat("\n── Checklist ──\n")
for (f in c(PATH_E13N_CONTRATO, PATH_E13N_TXT, PATH_E12B_CONTRATO(E13N_TARGET, SUF_INV), PATH_E12B_COEF_BOOT(E13N_TARGET, SUF_INV),
            PATH_E12C_CONTRATO(E13N_TARGET, SUF_INV), PATH_E12C_PRED(E13N_TARGET, SUF_INV)))
  cat(sprintf("   [%s] %s\n", if (file.exists(f)) "✅" else "❌", basename(f)))
cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
