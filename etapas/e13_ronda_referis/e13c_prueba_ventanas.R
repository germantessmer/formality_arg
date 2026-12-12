# 🌟 e13c_prueba_ventanas.R 🌟 ####
# Prueba de ventanas de año completo (D-099): las medidas comunes sobre los contratos de las
# subcorridas de ventana
#
# OBJETIVO: con las salidas de la noche de prueba (01_subcorrida_ventana.R con V23 = 4T2023..3T2024,
#   V24 = 4T2024..3T2025 y V2324 = las dos juntas), calcular las tres medidas que D-099 registra
#   para elegir la ventana de entrenamiento:
#   (i)   el error en el trimestre de control (4T2025: ninguna ventana lo usa), por ventana y familia;
#   (ii)  el intercambio de años: V23 sobre 4T2024..3T2025 y V24 sobre 4T2023..3T2024, con todos los
#         hogares y solo con los no vistos (rotación 2-2-2), en los ocupados y en el bloque que la
#         serie predice; V2324 no tiene año fuera de muestra y sus valores van rotulados como dentro;
#   (iii) el placebo en los trimestres comunes (los anteriores al rediseño: 4T2016..3T2023 con D-098),
#         con θ, umbral calibrado, lecturas total, bloque no asalariado (híbrida) y pseudo-híbrida, los
#         tres targets (principal: cobertura paga), con y sin pandemia.
#   Aparte, fuera de la comparación entre ventanas, el error con el umbral alternativo (calibrado
#   sobre todo lo observado, que vio los trimestres evaluados): insumo de la decisión 2, no de la 1.
#   Tablas en palabras llanas, SIN veredicto: el criterio de lectura, la medida principal y la regla
#   de lectura viven en config/parametros.R §12 (E13C_*), confirmados por Germán el 24/11/2026
#   antes de correr (D-099); el informe los transcribe y la decisión es de los autores.
#
# FUENTES: solo contratos livianos (no paneles): e07a/e07f/e07k (n de entrenamiento y AUC de
#   prueba: contexto), e08a/b/c (fuera_muestra, ventana_y_observados, calibracion_tau,
#   calibracion_alternativa, hogares_ventana, comp_por_trimestre, metricas_calibracion,
#   metricas_holdout; ESPEC §5.3), e12b de fidelidad y e12c de los cuatro modos. NO lee
#   e07b/e07g/e07l: el de e07g pesa 707 MB con la ventana de 4 (~1,5 GB con la de 8).
#
# INPUTS (en DIR_CONTRATOS; con --dirs, además en las carpetas que se nombran):
#   e07a_contrato_lasso_LPM<et>.rds, e07f_contrato_lasso_GLM<et>.rds, e07k_contrato_lasso_SLS<et>.rds
#   e08a_contrato_backcasting_LPM<et>.rds, e08b_..._GLM<et>.rds, e08c_..._SLS<et>.rds
#   e12b_contrato_lasso_fidelidad_GLM<et>.rds
#   e12c_contrato_backcast_{fidelidad,cobertura_paga,subocupacion,empleo_estatal}_GLM<et>.rds
#   para cada etiqueta <et> de REPRO_E13C_VENTANAS (por defecto V23,V24,V2324). D-124: el <et> de los
#   nombres de archivo es E13C_ETIQUETA_ARCHIVO (4T para V24, la corrida canónica); en --prueba, el propio.
#
# OUTPUTS:
#   PATH_13C_CONTRATO (e13c_contrato_prueba_ventanas.rds)
#   PATH_13C_TXT      (e13c_prueba_ventanas.txt)
#
# FRENOS (antes de calcular): F-13C-CRITERIO (fuera de --prueba, el criterio de abajo tiene que
#   estar CONFIRMADO), F-13C-CONTRATOS (todos presentes), F-13C-VENTANAS (las ventanas de los
#   contratos son las registradas), F-13C-OBSERVADOS (mismos observados y mismo primer trimestre del
#   rediseño en todas, y el de config), F-13C-FIDELIDAD (e12b y e12c reproducen), F-13C-COMUNES
#   (los trimestres comunes están, y como históricos, en las series de cada e12c) y F-13C-TASA-OBS
#   (en los comunes, n y tasa observada idénticos entre ventanas para cada target, lectura,
#   variante y agregación: mismo Y de e12a y mismos ocupados con θ; si no, el placebo mezclaría
#   universos).
#
# USO: etapa e13_prueba_ventanas de 00_correr_todo.R (D-124), después de ventana_V23 y ventana_V2324.
#   Histórico (las carpetas rdos_prueba_* ya no existen): la prueba del mecanismo sobre M1 y M2 (vintage viejo, ajustes de ESPEC §0):
#     REPRO_RUTA_OUTPUTS=rdos_prueba_M2 REPRO_E13C_VENTANAS=V24,V99 ... --prueba
#       --dirs rdos_prueba_M1/contratos,rdos_prueba_M2/contratos [--alterar-tasa-obs]
#     --alterar-tasa-obs cambia en memoria una tasa observada de la segunda ventana: tiene que frenar
#   --autoprueba: las funciones sobre datos sintéticos; no lee contratos ni escribe nada.
#   --bootstrap (o REPRO_E13C_BOOTSTRAP=1, que fija la etapa de la escalera): intervalo bootstrap de la diferencia
#     V24 − V23 en la medida principal (campo bootstrap_diferencia). Análisis posterior, no registrado de antemano
#     (D-124, Tesis 40, 12/12/2026). Lee además los paneles 08 GLM de V23 y V24 y el panel 02: ~5 min, pico ~3 GB.
#   Lo lanza docs/evidencia/fase1_D098/mecanismo_M1_M2.ps1 -Modo e13c en la prueba.
#
# TIEMPO ESTIMADO: ~2 minutos.

# 📚 Librerías y configuración --------------------------------------------------

suppressPackageStartupMessages(library(here))
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")   # TARGETS_PLACEBO, VARIANTES, LECTURAS, AGREGACIONES

t_inicio <- proc.time()
e13c_args       <- commandArgs(trailingOnly = TRUE)
E13C_PRUEBA     <- "--prueba" %in% e13c_args
E13C_AUTOPRUEBA <- "--autoprueba" %in% e13c_args
E13C_ALTERAR    <- "--alterar-tasa-obs" %in% e13c_args
E13C_BOOT       <- "--bootstrap" %in% e13c_args || identical(Sys.getenv("REPRO_E13C_BOOTSTRAP"), "1")   # D-124, Tesis 40
e13c_valor_arg  <- function(op) {
  i <- match(op, e13c_args)
  if (is.na(i) || i == length(e13c_args)) "" else e13c_args[i + 1L]
}
if (E13C_ALTERAR && !E13C_PRUEBA) stop("e13c: --alterar-tasa-obs solo con --prueba", call. = FALSE)


# 🧭 Criterio de lectura de D-099 ---------------------------------------------------
# Confirmado por Germán el 24/11/2026, antes de correr (D-099: «Si, 1»). Vive en
# config/parametros.R §12 (D-065), con su registro en docs/METAPARAMETROS.md: E13C_CRITERIO_ESTADO,
# E13C_MEDIDA_PRINCIPAL, E13C_CONTEXTO, E13C_REGLA_LECTURA, E13C_VENTANAS_REGISTRADAS,
# E13C_VENTANAS_PRUEBA, E13C_VARIANTE_PLACEBO, E13C_AGREGACION_PLACEBO, E13C_LECTURAS_PLACEBO y
# E13C_TOL_TASA_OBS. Fuera de --prueba el script frena (F-13C-CRITERIO) si el estado no es CONFIRMADO.
# Acá solo se deriva el target principal (de TARGETS_PLACEBO) y se verifica que los valores de config
# existan en placebo_config.R.
E13C_TARGET_PRINCIPAL   <- names(Filter(function(s) s$rol == "principal", TARGETS_PLACEBO))
stopifnot(E13C_VARIANTE_PLACEBO %in% VARIANTES_PLACEBO, E13C_AGREGACION_PLACEBO %in% AGREGACIONES_PLACEBO,
          all(E13C_LECTURAS_PLACEBO %in% LECTURAS_PLACEBO), length(E13C_TARGET_PRINCIPAL) == 1L,
          E13C_MEDIDA_PRINCIPAL$familia %in% c("LPM", "GLM", "SLS"))

E13C_FAMILIAS <- c(LPM = "e07a", GLM = "e07f", SLS = "e07k")           # contrato de LASSO de cada familia
E13C_FAM_E08  <- c(LPM = "e08a", GLM = "e08b", SLS = "e08c")
E13C_MODOS_12 <- c(MODO_FIDELIDAD_PLACEBO, names(TARGETS_PLACEBO))
E13C_MUESTRAS_PANDEMIA <- c("con_pandemia", "sin_pandemia")


# 🧰 Funciones (puras: las prueba --autoprueba) ----------------------------------

e13c_pad <- function(s, w) paste0(s, strrep(" ", pmax(0L, w - nchar(s))))
# Tabla de texto: cols = columnas de df; etq = encabezados; dec = decimales por columna numérica
e13c_txt_tabla <- function(df, cols, etq = cols, dec = 2L) {
  if (is.null(df) || !nrow(df)) return("   (sin filas)")
  dec <- rep_len(dec, length(cols))
  m <- vapply(seq_along(cols), function(j) {
    x <- df[[cols[j]]]
    if (is.numeric(x) && !is.integer(x)) ifelse(is.na(x), "NA", num_coma(x, dec[j]))
    else if (is.logical(x)) ifelse(is.na(x), "NA", ifelse(x, "sí", "no"))
    else ifelse(is.na(x), "NA", as.character(x))
  }, character(nrow(df)))
  if (is.null(dim(m))) m <- matrix(m, nrow = 1L)
  ancho <- pmax(nchar(etq), apply(m, 2, function(cc) max(nchar(cc))))
  fila  <- function(v) paste(e13c_pad(v, ancho), collapse = "  ")
  c(paste0("   ", fila(etq)), paste0("   ", apply(m, 1, fila)))
}

e13c_df_vacio <- function(cols) as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols),
                                              stringsAsFactors = FALSE)

# Resumen de las filas por trimestre de un grupo (|Δ| medio, sesgo, máximo, AUC medio)
e13c_resumir <- function(x) {
  x <- x[order(x$periodo), , drop = FALSE]
  data.frame(lado = paste(unique(x$lado), collapse = ","), n_trimestres = nrow(x),
             trimestres = paste(per_corto(x$periodo), collapse = ","), n_medio = mean(x$n),
             media_abs_delta_cal_pp = mean(abs(x$delta_cal_pp)), sesgo_delta_cal_pp = mean(x$delta_cal_pp),
             max_abs_delta_cal_pp = max(abs(x$delta_cal_pp)),
             media_abs_delta_pr_pp = mean(abs(x$delta_pr_pp)), sesgo_delta_pr_pp = mean(x$delta_pr_pp),
             max_abs_delta_pr_pp = max(abs(x$delta_pr_pp)),
             auc_medio = mean(x$auc), stringsAsFactors = FALSE)
}

# Agrupa fm (fuera_muestra de todas las ventanas y familias, con columnas ventana y familia) por
# ventana × familia × [tramo] × muestra × universo, solo con filas con n > 0 del tramo pedido
e13c_por_grupo <- function(fm, tramos, f_resumen, con_tramo = FALSE) {
  d <- fm[fm$tramo %in% tramos & fm$n > 0, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  claves <- c("ventana", "familia", if (con_tramo) "tramo", "muestra", "universo")
  g <- unique(d[, claves, drop = FALSE])
  out <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
    sel <- Reduce(`&`, lapply(claves, function(k) d[[k]] == g[[k]][i]))
    cbind(g[i, , drop = FALSE], f_resumen(d[sel, , drop = FALSE]), row.names = NULL)
  }))
  rownames(out) <- NULL
  out
}

# (ii) intercambio de años: el tramo de la medida principal (config, D-065; hoy anio_opuesto),
# desde las filas por trimestre (nunca desde fuera_muestra_resumen)
e13c_intercambio <- function(fm) e13c_por_grupo(fm, E13C_MEDIDA_PRINCIPAL$tramo, e13c_resumir)

# (i) control: una fila por trimestre de control
e13c_control <- function(fm) {
  d <- fm[grepl("^control_", fm$tramo), c("ventana", "familia", "muestra", "universo", "periodo", "lado", "n",
                                          "n_hogares", "tasa_obs", "tasa_pred_cal", "delta_cal_pp",
                                          "delta_pr_pp", "auc", "mae"), drop = FALSE]
  rownames(d) <- NULL
  d
}

# Bloque aparte: umbral alternativo, en el año opuesto y en el control
e13c_tau_alt <- function(fm) {
  e13c_por_grupo(fm, c("anio_opuesto", unique(fm$tramo[grepl("^control_", fm$tramo)])), function(x) {
    x <- x[order(x$periodo), , drop = FALSE]
    data.frame(n_trimestres = nrow(x), trimestres = paste(per_corto(x$periodo), collapse = ","),
               media_abs_delta_cal_alt_pp = mean(abs(x$delta_cal_alt_pp)),
               sesgo_delta_cal_alt_pp = mean(x$delta_cal_alt_pp),
               max_abs_delta_cal_alt_pp = max(abs(x$delta_cal_alt_pp)),
               tau_alt_vio_trimestres = sum(x$tau_alt_ve_trimestre),
               rotulo = if (any(x$tau_alt_ve_trimestre))
                 "umbral calibrado con los trimestres evaluados: no es fuera de muestra" else
                 "umbral calibrado sin los trimestres evaluados",
               stringsAsFactors = FALSE)
  }, con_tramo = TRUE)
}

# Dentro de muestra, para la ventana sin año fuera (V2324): por cada año de la ventana (bloques de
# cuatro trimestres desde su inicio), el Δ calibrado de metricas_calibracion$comp_por_trimestre y el
# Δ de probabilidad media de comp_por_trimestre (los dos, redondeados por e08 a centésimos de pp).
# Universo: el de comp_por_trimestre (ocupados con formalidad válida, todos los hogares).
e13c_dentro_muestra <- function(c08, ventana, et, fam) {
  cal <- as.data.frame(c08$metricas_calibracion$comp_por_trimestre)
  pr  <- as.data.frame(c08$comp_por_trimestre)
  k <- indice_de_trimestre(ventana); anio <- (k - k[1]) %/% 4L
  out <- do.call(rbind, lapply(split(ventana, anio), function(tr) {
    xc <- cal[cal$periodo %in% tr, , drop = FALSE]; xp <- pr[pr$periodo %in% tr, , drop = FALSE]
    data.frame(ventana = et, familia = fam, muestra = "todos", universo = "ocupados",
               anio = paste(per_corto(min(tr)), "a", per_corto(max(tr))), n_trimestres = nrow(xc),
               media_abs_delta_cal_pp = mean(abs(xc$delta_cal_pp)), sesgo_delta_cal_pp = mean(xc$delta_cal_pp),
               max_abs_delta_cal_pp = max(abs(xc$delta_cal_pp)),
               media_abs_delta_pr_pp = mean(abs(xp$delta_pr_pp)), sesgo_delta_pr_pp = mean(xp$delta_pr_pp),
               rotulo = "dentro de muestra: la ventana entrenó con estos trimestres", stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

# (iii) placebo sobre los trimestres comunes. series_v: lista ventana → lista target → series de e12c
e13c_placebo <- function(series_v, comunes, pandemia, variante, agregacion, lecturas, principal) {
  filas <- list()
  for (v in names(series_v)) for (tg in names(series_v[[v]])) {
    s <- series_v[[v]][[tg]]
    s <- s[s$variante == variante & s$agregacion == agregacion & s$periodo_id %in% comunes, , drop = FALSE]
    for (L in lecturas) for (mu in E13C_MUESTRAS_PANDEMIA) {
      x <- s[s$lectura == L & (mu == "con_pandemia" | !s$periodo_id %in% pandemia), , drop = FALSE]
      filas[[length(filas) + 1L]] <- data.frame(
        ventana = v, target = tg, principal = tg == principal, lectura = L, muestra = mu,
        n_trimestres = nrow(x), mae_pp = mean(abs(x$brecha_pp)), sesgo_pp = mean(x$brecha_pp),
        max_abs_pp = if (nrow(x)) max(abs(x$brecha_pp)) else NA_real_,
        h_min = if (nrow(x)) min(x$h) else NA_integer_, h_max = if (nrow(x)) max(x$h) else NA_integer_,
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, filas)
}

# F-13C-COMUNES: los comunes están en cada combinación de cada serie, y como históricos
e13c_comunes_faltantes <- function(series_v, comunes) {
  out <- character(0)
  for (v in names(series_v)) for (tg in names(series_v[[v]])) {
    s <- series_v[[v]][[tg]]
    if (is.null(s) || !nrow(s)) { out <- c(out, sprintf("%s/%s: sin series", v, tg)); next }
    combos <- unique(s[, c("variante", "lectura", "agregacion")])
    for (i in seq_len(nrow(combos))) {
      x <- s[s$variante == combos$variante[i] & s$lectura == combos$lectura[i] & s$agregacion == combos$agregacion[i], ]
      falta <- setdiff(comunes, x$periodo_id)
      if (length(falta)) out <- c(out, sprintf("%s/%s/%s/%s/%s: faltan %s", v, tg, combos$variante[i],
                                               combos$lectura[i], combos$agregacion[i], paste(falta, collapse = ",")))
      mal <- x$periodo_id[x$periodo_id %in% comunes & (x$en_overlap | x$adelante)]
      if (length(mal)) out <- c(out, sprintf("%s/%s/%s/%s/%s: comunes dentro de la ventana o adelante: %s", v, tg,
                                             combos$variante[i], combos$lectura[i], combos$agregacion[i],
                                             paste(mal, collapse = ",")))
    }
  }
  out
}

# F-13C-TASA-OBS: n y tasa observada iguales entre ventanas en los comunes (contra la primera).
# Devuelve las discrepancias (0 filas = pasa) y, en el atributo "n_comparadas", cuántas se cotejaron.
e13c_chequear_tasa_obs <- function(series_v, comunes, tol) {
  vent <- names(series_v); ref <- vent[1]; out <- list(); n_comp <- 0L
  clave <- function(d) paste(d$periodo_id, d$variante, d$lectura, d$agregacion, sep = "|")
  for (tg in unique(unlist(lapply(series_v, names)))) {
    r <- series_v[[ref]][[tg]]
    for (v in vent[-1]) {
      s <- series_v[[v]][[tg]]
      if (is.null(r) || is.null(s)) {
        out[[length(out) + 1L]] <- data.frame(target = tg, clave = "(target ausente)", ventana_ref = ref, ventana = v,
                                              n_ref = NA_integer_, n = NA_integer_, tasa_obs_ref = NA_real_,
                                              tasa_obs = NA_real_, stringsAsFactors = FALSE)
        next
      }
      r2 <- r[r$periodo_id %in% comunes, , drop = FALSE]; s2 <- s[s$periodo_id %in% comunes, , drop = FALSE]
      kr <- clave(r2); ks <- clave(s2); todas <- union(kr, ks)
      i <- match(todas, kr); j <- match(todas, ks)
      malo <- is.na(i) | is.na(j)
      malo[!malo] <- r2$n[i[!malo]] != s2$n[j[!malo]] |
        !(abs(r2$tasa_obs[i[!malo]] - s2$tasa_obs[j[!malo]]) <= tol)
      n_comp <- n_comp + length(todas)
      if (any(malo))
        out[[length(out) + 1L]] <- data.frame(target = tg, clave = todas[malo], ventana_ref = ref, ventana = v,
                                              n_ref = r2$n[i[malo]], n = s2$n[j[malo]],
                                              tasa_obs_ref = r2$tasa_obs[i[malo]], tasa_obs = s2$tasa_obs[j[malo]],
                                              stringsAsFactors = FALSE)
    }
  }
  res <- if (length(out)) do.call(rbind, out) else
    e13c_df_vacio(c("target", "clave", "ventana_ref", "ventana", "n_ref", "n", "tasa_obs_ref", "tasa_obs"))
  attr(res, "n_comparadas") <- n_comp
  res
}


# 🧪 Autoprueba (datos sintéticos; no lee ni escribe nada) -------------------------
if (E13C_AUTOPRUEBA) {
  cat("── e13c --autoprueba ───────────────────────────────────────────────\n")
  fallas <- 0L
  chequeo <- function(ok, texto) {
    cat(sprintf("   [%s] %s\n", if (isTRUE(ok)) "OK" else "FALLA", texto))
    if (!isTRUE(ok)) fallas <<- fallas + 1L
  }
  comunes_s <- c("2016_T4", "2017_T1", "2017_T2")
  serie_s <- function(desplaza = 0) {
    g <- expand.grid(periodo_id = c(comunes_s, "2024_T4"), variante = c("con_theta", "sin_theta"),
                     lectura = LECTURAS_PLACEBO, agregacion = AGREGACIONES_PLACEBO, stringsAsFactors = FALSE)
    g$n <- 100L; g$tasa_obs <- 0.5 + seq_len(nrow(g)) / 1000
    g$brecha_pp <- 1 + desplaza; g$en_overlap <- g$periodo_id == "2024_T4"; g$adelante <- FALSE
    g$h <- 4L - match(g$periodo_id, c(comunes_s, "2024_T4")); g
  }
  sv <- list(VA = setNames(list(serie_s(), serie_s()), c("cobertura_paga", "subocupacion")),
             VB = setNames(list(serie_s(1), serie_s(1)), c("cobertura_paga", "subocupacion")))
  r <- e13c_chequear_tasa_obs(sv, comunes_s, E13C_TOL_TASA_OBS)
  chequeo(nrow(r) == 0 && attr(r, "n_comparadas") == 2L * length(comunes_s) * 2L * length(LECTURAS_PLACEBO) * length(AGREGACIONES_PLACEBO),
          "F-13C-TASA-OBS pasa con dos ventanas que comparten Y y ocupados (y cuenta las claves)")
  sv_alt <- sv; sv_alt$VB$cobertura_paga$tasa_obs[1] <- sv_alt$VB$cobertura_paga$tasa_obs[1] + 1e-9
  r <- e13c_chequear_tasa_obs(sv_alt, comunes_s, E13C_TOL_TASA_OBS)
  chequeo(nrow(r) == 1 && r$target == "cobertura_paga", "F-13C-TASA-OBS frena con una fila alterada (1e-9)")
  sv_alt <- sv; sv_alt$VB$subocupacion$n[2] <- 99L
  chequeo(nrow(e13c_chequear_tasa_obs(sv_alt, comunes_s, E13C_TOL_TASA_OBS)) == 1, "F-13C-TASA-OBS frena con un n distinto")
  sv_alt <- sv; sv_alt$VB$subocupacion <- sv_alt$VB$subocupacion[-1, ]
  chequeo(nrow(e13c_chequear_tasa_obs(sv_alt, comunes_s, E13C_TOL_TASA_OBS)) == 1, "F-13C-TASA-OBS frena con una fila faltante")
  sv_alt <- sv; sv_alt$VB$subocupacion <- NULL
  chequeo(any(e13c_chequear_tasa_obs(sv_alt, comunes_s, E13C_TOL_TASA_OBS)$clave == "(target ausente)"),
          "F-13C-TASA-OBS frena con un target ausente")
  chequeo(length(e13c_comunes_faltantes(sv, comunes_s)) == 0, "F-13C-COMUNES pasa con los comunes presentes")
  sv_alt <- sv; sv_alt$VA$cobertura_paga <- sv_alt$VA$cobertura_paga[sv_alt$VA$cobertura_paga$periodo_id != "2017_T1", ]
  chequeo(length(e13c_comunes_faltantes(sv_alt, comunes_s)) > 0, "F-13C-COMUNES frena con un común faltante")
  sv_alt <- sv; sv_alt$VA$cobertura_paga$en_overlap[sv_alt$VA$cobertura_paga$periodo_id == "2016_T4"] <- TRUE
  chequeo(length(e13c_comunes_faltantes(sv_alt, comunes_s)) > 0, "F-13C-COMUNES frena con un común dentro de la ventana")
  pl <- e13c_placebo(sv, comunes_s, "2017_T1", E13C_VARIANTE_PLACEBO, E13C_AGREGACION_PLACEBO,
                     E13C_LECTURAS_PLACEBO, E13C_TARGET_PRINCIPAL)
  chequeo(nrow(pl) == 2L * 2L * length(E13C_LECTURAS_PLACEBO) * 2L &&
            all(pl$n_trimestres[pl$muestra == "con_pandemia"] == 3L) && all(pl$n_trimestres[pl$muestra == "sin_pandemia"] == 2L) &&
            all(abs(pl$mae_pp[pl$ventana == "VB"] - 2) < 1e-12) && all(pl$h_min == 1L) && all(pl$h_max == 3L),
          "placebo: filas, trimestres con y sin pandemia, MAE y horizonte")
  # fuera de muestra sintético: VA con año opuesto posterior y control; VB solo con un previo «otro»
  fm_fila <- function(v, f, per, lado, tramo, mu, un, dcal, dpr, alt_ve) data.frame(
    ventana = v, familia = f, periodo = per, lado = lado, tramo = tramo, muestra = mu, universo = un, n = 10L,
    n_hogares = 5L, tasa_obs = 0.5, tasa_pred_cal = 0.5 + dcal / 100, tasa_pred_cal_alt = 0.5,
    tau_alt_ve_trimestre = alt_ve, tasa_pred_pr = 0.5 + dpr / 100, delta_cal_pp = dcal, delta_cal_alt_pp = 0.1,
    delta_pr_pp = dpr, auc = 0.8, mae = 0.3, stringsAsFactors = FALSE)
  fm <- rbind(fm_fila("VA", "GLM", "2024_T4", "posterior", "anio_opuesto", "no_vistos", "bloque_predicho", -2, 1, TRUE),
              fm_fila("VA", "GLM", "2025_T1", "posterior", "anio_opuesto", "no_vistos", "bloque_predicho", 4, 1, TRUE),
              fm_fila("VA", "GLM", "2025_T4", "posterior", "control_4T2025", "no_vistos", "bloque_predicho", 3, 2, TRUE),
              fm_fila("VB", "GLM", "2024_T4", "previo", "otro", "todos", "ocupados", 9, 9, FALSE))
  it <- e13c_intercambio(fm)
  chequeo(nrow(it) == 1 && it$ventana == "VA" && abs(it$media_abs_delta_cal_pp - 3) < 1e-12 &&
            abs(it$sesgo_delta_cal_pp - 1) < 1e-12 && it$max_abs_delta_cal_pp == 4 && it$n_trimestres == 2L,
          "intercambio: solo el tramo anio_opuesto, |Δ| medio 3, sesgo 1, máximo 4 (sin el control ni «otro»)")
  ct <- e13c_control(fm)
  chequeo(nrow(ct) == 1 && ct$delta_cal_pp == 3, "control: solo el trimestre de control")
  ta <- e13c_tau_alt(fm)
  chequeo(nrow(ta) == 2 && all(ta$tau_alt_vio_trimestres > 0) && all(grepl("no es fuera de muestra", ta$rotulo)),
          "umbral alternativo: año opuesto y control por separado, rotulados")
  c08_s <- list(metricas_calibracion = list(comp_por_trimestre = data.frame(
                  periodo = E13C_VENTANAS_REGISTRADAS$V2324, delta_cal_pp = c(1, -1, 1, -1, 2, 2, -2, -2))),
                comp_por_trimestre = data.frame(periodo = E13C_VENTANAS_REGISTRADAS$V2324, delta_pr_pp = 0.5))
  dm <- e13c_dentro_muestra(c08_s, E13C_VENTANAS_REGISTRADAS$V2324, "V2324", "GLM")
  chequeo(nrow(dm) == 2 && all(dm$n_trimestres == 4L) && all(abs(dm$media_abs_delta_cal_pp - c(1, 2)) < 1e-12) &&
            identical(dm$anio, c("4T2023 a 3T2024", "4T2024 a 3T2025")),
          "dentro de muestra de V2324: dos años de cuatro trimestres")
  chequeo(length(e13c_txt_tabla(it, c("ventana", "media_abs_delta_cal_pp"))) == 2L, "tabla de texto")
  cat(sprintf("\n[E13C AUTOPRUEBA] %s (%d fallas)\n", if (fallas == 0L) "TODO PASA" else "HAY FALLAS", fallas))
  quit(save = "no", status = if (fallas == 0L) 0L else 1L)
}


cat("===================================================================\n")
cat("e13c — PRUEBA DE VENTANAS DE AÑO COMPLETO (D-099)\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), if (E13C_PRUEBA) "| MODO PRUEBA" else "", "\n")
cat("===================================================================\n\n")

# D-124 (10/12/2026): corre en la escalera canónica (etapa e13_prueba_ventanas) y escribe en rdos/; sus
# frenos van a la tabla de controles de la corrida. Salidas: PATH_13C_CONTRATO y PATH_13C_TXT (config/parametros.R).

e13c_registro <- if (E13C_PRUEBA) E13C_VENTANAS_PRUEBA else E13C_VENTANAS_REGISTRADAS
# D-124: etiqueta de los archivos de cada ventana. Fuera de --prueba, la de E13C_ETIQUETA_ARCHIVO ("4T" para V24, que
# es la corrida canónica); en --prueba (M1, M2), la propia etiqueta, como antes.
e13c_arch <- function(et) if (E13C_PRUEBA) et else E13C_ETIQUETA_ARCHIVO[[et]]
e13c_etq <- trimws(strsplit(Sys.getenv("REPRO_E13C_VENTANAS", paste(names(E13C_VENTANAS_REGISTRADAS), collapse = ",")),
                            ",", fixed = TRUE)[[1]])
e13c_etq <- e13c_etq[nzchar(e13c_etq)]
hard_stop(length(e13c_etq) >= 2L && !anyDuplicated(e13c_etq) && all(e13c_etq %in% names(e13c_registro)),
          paste0("e13c: REPRO_E13C_VENTANAS (", paste(e13c_etq, collapse = ","), ") tiene que nombrar al menos dos ",
                 "ventanas registradas", if (E13C_PRUEBA) " de prueba" else "", ": ", paste(names(e13c_registro), collapse = ", ")))

# 🪫 1. Criterio y contratos -------------------------------------------------------
cat("── 1. Criterio y contratos ─────────────────────────────────────────\n")
cat(sprintf("   Criterio: %s | medida principal: %s, %s, %s, %s, %s\n", E13C_CRITERIO_ESTADO,
            E13C_MEDIDA_PRINCIPAL$medida, E13C_MEDIDA_PRINCIPAL$familia, E13C_MEDIDA_PRINCIPAL$muestra,
            E13C_MEDIDA_PRINCIPAL$universo, E13C_MEDIDA_PRINCIPAL$estadistico))
if (!E13C_PRUEBA)
  hard_stop(identical(E13C_CRITERIO_ESTADO, "CONFIRMADO"),
            paste("e13c: el criterio de lectura de D-099 no está CONFIRMADO. Los autores confirman la medida",
                  "principal y la regla de lectura ANTES de ver resultados (D-099): registrar la decisión y pasar",
                  "E13C_CRITERIO_ESTADO a \"CONFIRMADO\" en config/parametros.R §12."),
            id = "F-13C-CRITERIO", valor = E13C_CRITERIO_ESTADO, metrica = "estado del criterio de lectura de D-099",
            universo = "configuración de e13c")

e13c_dirs <- DIR_CONTRATOS
if (nzchar(e13c_valor_arg("--dirs"))) {
  extra <- trimws(strsplit(e13c_valor_arg("--dirs"), ",", fixed = TRUE)[[1]])
  extra <- ifelse(grepl("^([A-Za-z]:)?[/\\\\]", extra), extra, file.path(RUTA_PROYECTO, extra))
  hard_stop(all(dir.exists(extra)), paste("e13c: --dirs nombra carpetas que no existen:", paste(extra[!dir.exists(extra)], collapse = ", ")))
  e13c_dirs <- unique(c(DIR_CONTRATOS, extra))
}
e13c_ruta <- function(nombre) {
  p <- file.path(e13c_dirs, nombre); p <- p[file.exists(p)]
  if (length(p)) p[1] else NA_character_
}
e13c_nombres <- lapply(setNames(e13c_etq, e13c_etq), function(et) { ea <- e13c_arch(et); list(
  e07  = setNames(paste0(E13C_FAMILIAS, "_contrato_lasso_", names(E13C_FAMILIAS), ea, ".rds"), names(E13C_FAMILIAS)),
  e08  = setNames(paste0(E13C_FAM_E08, "_contrato_backcasting_", names(E13C_FAM_E08), ea, ".rds"), names(E13C_FAM_E08)),
  e12b = paste0("e12b_contrato_lasso_", MODO_FIDELIDAD_PLACEBO, "_GLM", ea, ".rds"),
  e12c = setNames(paste0("e12c_contrato_backcast_", E13C_MODOS_12, "_GLM", ea, ".rds"), E13C_MODOS_12)) })
e13c_todos  <- unlist(e13c_nombres, use.names = FALSE)
e13c_rutas  <- vapply(e13c_todos, e13c_ruta, "")
e13c_faltan <- e13c_todos[is.na(e13c_rutas)]
hard_stop(length(e13c_faltan) == 0,
          paste0("e13c: faltan contratos de las subcorridas de ventana: ", paste(e13c_faltan, collapse = ", "),
                 " (buscados en ", paste(e13c_dirs, collapse = ", "), ")"),
          id = "F-13C-CONTRATOS", valor = length(e13c_faltan), umbral = 0L,
          metrica = "contratos de las subcorridas de ventana que faltan", universo = "contratos de e07, e08 y e12",
          n = length(e13c_todos))
e13c_leer <- function(nombre) readRDS(e13c_rutas[[nombre]])
cat(sprintf("   %d contratos en %s\n", length(e13c_todos), paste(e13c_dirs, collapse = ", ")))

# Lectura: contexto de e07, campos de e08, fidelidades y series de e12
e13c_c08 <- list(); e13c_ctx <- list(); e13c_fid <- list(); e13c_series <- list(); e13c_ntrim <- list()
for (et in e13c_etq) {
  nm <- e13c_nombres[[et]]
  e13c_c08[[et]] <- list()
  for (fam in names(E13C_FAMILIAS)) {
    c07 <- e13c_leer(nm$e07[[fam]])
    c08 <- e13c_leer(nm$e08[[fam]])
    origen <- nm$e08[[fam]]
    for (campo in c("fuera_muestra", "ventana_y_observados", "calibracion_tau", "calibracion_alternativa",
                    "hogares_ventana", "comp_por_trimestre", "metricas_calibracion"))
      invisible(campo_contrato(c08, campo, origen, permitir_na = TRUE))
    e13c_c08[[et]][[fam]] <- c08[c("fuera_muestra", "fuera_muestra_resumen", "ventana_y_observados", "calibracion_tau",
                                    "calibracion_alternativa", "hogares_ventana", "comp_por_trimestre",
                                    "metricas_calibracion", "metricas_holdout", "umbral_calibracion")]
    e13c_ctx[[length(e13c_ctx) + 1L]] <- data.frame(
      ventana = et, familia = fam, n_train = as.integer(c07$n_train),
      auc_test = if (!is.null(c07$auc_test)) as.numeric(c07$auc_test) else NA_real_,
      n_hogares_ventana = as.integer(c08$hogares_ventana$n_hogares),
      umbral_tau = as.numeric(c08$calibracion_tau$umbral), universo_tau = as.character(c08$calibracion_tau$universo),
      umbral_tau_alt = as.numeric(c08$calibracion_alternativa$umbral),
      holdout = if (is.null(c08$metricas_holdout)) "(sin hold-out)" else paste(per_corto(c08$metricas_holdout$periodos), collapse = ","),
      auc_holdout = if (is.null(c08$metricas_holdout)) NA_real_ else as.numeric(c08$metricas_holdout$auc),
      stringsAsFactors = FALSE)
    rm(c07, c08)
  }
  # D-105 (DP-13): con el posterior, F-13C-FIDELIDAD exige también la fidelidad del posterior de e12b
  e13c_fid[[et]] <- c(e12b = local({ f <- e13c_leer(nm$e12b)$fidelidad
                                     isTRUE(f$reproduce) && (AJUSTE_PROYECCION != "posterior" || isTRUE(f$post$reproduce)) }),
                      e12c = isTRUE(e13c_leer(nm$e12c[[MODO_FIDELIDAD_PLACEBO]])$fidelidad$reproduce))
  e13c_series[[et]] <- list(); e13c_ntrim[[et]] <- list()
  for (tg in names(TARGETS_PLACEBO)) {
    c12 <- e13c_leer(nm$e12c[[tg]])
    e13c_series[[et]][[tg]] <- as.data.frame(campo_contrato(c12, "series", nm$e12c[[tg]]))
    e13c_ntrim[[et]][[tg]]  <- c12$n_trim_historicos
    rm(c12)
  }
}
invisible(gc(verbose = FALSE))
e13c_ctx <- do.call(rbind, e13c_ctx)

if (E13C_ALTERAR) {
  # Prueba del freno: una tasa observada de la segunda ventana, en un trimestre común, cambia en 1e-9
  et2 <- e13c_etq[2]; s <- e13c_series[[et2]][[E13C_TARGET_PRINCIPAL]]
  i <- which(s$periodo_id < PRIMER_TRIMESTRE_REDISENO)[1]
  s$tasa_obs[i] <- s$tasa_obs[i] + 1e-9
  e13c_series[[et2]][[E13C_TARGET_PRINCIPAL]] <- s
  cat(sprintf("   --alterar-tasa-obs: %s / %s / %s / %s / %s + 1e-9 (F-13C-TASA-OBS tiene que frenar)\n", et2,
              E13C_TARGET_PRINCIPAL, s$periodo_id[i], s$lectura[i], s$agregacion[i]))
}


# 🪫 2. Frenos -----------------------------------------------------------------------
cat("── 2. Frenos ───────────────────────────────────────────────────────\n")

# Ventanas registradas, en las tres familias, y la etiqueta del contrato
e13c_mal_ventana <- character(0)
for (et in e13c_etq) for (fam in names(E13C_FAMILIAS)) {
  vo <- e13c_c08[[et]][[fam]]$ventana_y_observados
  if (!identical(as.character(vo$ventana), e13c_registro[[et]]) || !identical(as.character(vo$etiqueta), e13c_arch(et)))
    e13c_mal_ventana <- c(e13c_mal_ventana, sprintf("%s/%s: etiqueta %s, ventana %s (registrada: %s)", et, fam,
                                                    paste(vo$etiqueta, collapse = ""), paste(vo$ventana, collapse = ","),
                                                    paste(e13c_registro[[et]], collapse = ",")))
  # D-099: la medida principal usa «el umbral calibrado de la propia ventana». Fuera de --prueba
  # (M1 calibra sobre los observados a propósito), τ tiene que estar calibrado con los trimestres de la ventana.
  tau_tr <- as.character(e13c_c08[[et]][[fam]]$calibracion_tau$trimestres)
  if (!E13C_PRUEBA && !identical(sort(tau_tr), sort(e13c_registro[[et]])))
    e13c_mal_ventana <- c(e13c_mal_ventana, sprintf("%s/%s: τ calibrado sobre %s, no sobre la ventana (D-099)", et, fam,
                                                    paste(tau_tr, collapse = ",")))
}
hard_stop(length(e13c_mal_ventana) == 0,
          paste0("e13c: ventanas que no son las registradas", if (E13C_PRUEBA) " (prueba)" else " (D-099)", ": ",
                 paste(e13c_mal_ventana, collapse = " | ")),
          id = "F-13C-VENTANAS", valor = length(e13c_mal_ventana), umbral = 0L,
          metrica = "contratos de e08 cuya ventana, etiqueta o (fuera de --prueba) universo de τ no es el registrado",
          universo = "contratos de backcasting de las subcorridas", n = length(e13c_etq) * length(E13C_FAMILIAS))

# Mismos observados y mismo inicio del rediseño en todas, y el de este proceso
e13c_vo <- lapply(unlist(e13c_c08, recursive = FALSE), `[[`, "ventana_y_observados")
e13c_obs_ref  <- as.character(e13c_vo[[1]]$observados)
e13c_red_ref  <- as.character(e13c_vo[[1]]$primer_trimestre_rediseno)
e13c_obs_ok <- all(vapply(e13c_vo, function(v) identical(as.character(v$observados), e13c_obs_ref) &&
                            identical(as.character(v$primer_trimestre_rediseno), e13c_red_ref), logical(1))) &&
  identical(e13c_obs_ref, TRIMESTRES_OBSERVADOS) && identical(e13c_red_ref, PRIMER_TRIMESTRE_REDISENO)
hard_stop(e13c_obs_ok,
          paste0("e13c: los contratos no comparten los trimestres observados o el inicio del rediseño, o no son los de ",
                 "este proceso (observados ", length(TRIMESTRES_OBSERVADOS), " desde ", PRIMER_TRIMESTRE_REDISENO,
                 "): correr e13c con el mismo entorno de datos que las subcorridas"),
          id = "F-13C-OBSERVADOS", valor = length(e13c_obs_ref), umbral = length(TRIMESTRES_OBSERVADOS),
          metrica = "trimestres observados e inicio del rediseño iguales en todas las ventanas y familias",
          universo = "ventana_y_observados de e08a/b/c")

# Fidelidades
e13c_fid_df <- data.frame(ventana = names(e13c_fid), e12b = vapply(e13c_fid, `[[`, NA, "e12b"),
                          e12c = vapply(e13c_fid, `[[`, NA, "e12c"), stringsAsFactors = FALSE)
hard_stop(all(e13c_fid_df$e12b) && all(e13c_fid_df$e12c),
          paste0("e13c: el arnés del placebo no reproduce en ", paste(e13c_fid_df$ventana[!(e13c_fid_df$e12b & e13c_fid_df$e12c)], collapse = ", ")),
          id = "F-13C-FIDELIDAD", valor = sum(!(e13c_fid_df$e12b & e13c_fid_df$e12c)), umbral = 0L,
          metrica = "ventanas cuya fidelidad de e12b o e12c no reproduce", universo = "contratos de fidelidad de e12b y e12c",
          n = nrow(e13c_fid_df))

# Trimestres comunes: los anteriores al rediseño (con D-098, 4T2016..3T2023)
e13c_comunes <- TRIMESTRES_PANEL[TRIMESTRES_PANEL < PRIMER_TRIMESTRE_REDISENO]
e13c_falt_com <- e13c_comunes_faltantes(e13c_series, e13c_comunes)
hard_stop(length(e13c_comunes) > 0 && length(e13c_falt_com) == 0,
          paste0("e13c: los ", length(e13c_comunes), " trimestres comunes no están completos, o no son históricos, en las series de e12c: ",
                 paste(head(e13c_falt_com, 10), collapse = " | ")),
          id = "F-13C-COMUNES", valor = length(e13c_falt_com), umbral = 0L,
          metrica = paste0("combinaciones de las series de e12c a las que les faltan los ", length(e13c_comunes), " comunes"),
          universo = "series de e12c (tres targets) de cada ventana", n = length(e13c_comunes))

# Mismo Y y mismos ocupados en los comunes
e13c_tasa <- e13c_chequear_tasa_obs(e13c_series, e13c_comunes, E13C_TOL_TASA_OBS)
if (nrow(e13c_tasa)) print(head(e13c_tasa, 10), row.names = FALSE)
hard_stop(nrow(e13c_tasa) == 0,
          paste0("e13c: en los trimestres comunes, n o tasa observada difieren entre ventanas (", nrow(e13c_tasa),
                 " claves; la primera: ", if (nrow(e13c_tasa)) paste(e13c_tasa$target[1], e13c_tasa$clave[1], e13c_tasa$ventana[1]) else "",
                 "): la comparación del placebo mezclaría universos"),
          id = "F-13C-TASA-OBS", valor = nrow(e13c_tasa), umbral = 0L,
          metrica = "claves (target, trimestre, variante, lectura, agregación) con n o tasa observada distintos entre ventanas",
          universo = "series de e12c en los trimestres comunes", n = attr(e13c_tasa, "n_comparadas"))
if (E13C_ALTERAR) stop("e13c --alterar-tasa-obs: F-13C-TASA-OBS NO frenó con una fila alterada", call. = FALSE)


# 🪫 3. Medidas ----------------------------------------------------------------------
cat("── 3. Medidas ──────────────────────────────────────────────────────\n")

e13c_fm <- do.call(rbind, lapply(e13c_etq, function(et) do.call(rbind, lapply(names(E13C_FAMILIAS), function(fam) {
  d <- as.data.frame(e13c_c08[[et]][[fam]]$fuera_muestra)
  if (!nrow(d)) return(NULL)
  cbind(ventana = et, familia = fam, d, stringsAsFactors = FALSE)
}))))
if (is.null(e13c_fm)) e13c_fm <- e13c_df_vacio(c("ventana", "familia", "periodo", "lado", "tramo", "muestra", "universo", "n"))

e13c_m_control <- e13c_control(e13c_fm)
e13c_m_inter   <- e13c_intercambio(e13c_fm)
# Ventanas sin año fuera de muestra (V2324; en la prueba, V24 y V99): dentro de muestra, rotulado
e13c_sin_anio <- setdiff(e13c_etq, if (is.null(e13c_m_inter)) character(0) else unique(e13c_m_inter$ventana))
e13c_m_dentro <- do.call(rbind, lapply(e13c_sin_anio, function(et) do.call(rbind, lapply(names(E13C_FAMILIAS), function(fam)
  e13c_dentro_muestra(e13c_c08[[et]][[fam]], e13c_registro[[et]], et, fam)))))
e13c_m_placebo <- e13c_placebo(e13c_series, e13c_comunes, TRIMESTRES_PANDEMIA, E13C_VARIANTE_PLACEBO,
                               E13C_AGREGACION_PLACEBO, E13C_LECTURAS_PLACEBO, E13C_TARGET_PRINCIPAL)
e13c_m_tau_alt <- e13c_tau_alt(e13c_fm)

# Medida principal (D-099), una fila por ventana (NA rotulado si la ventana no tiene año fuera)
e13c_principal <- do.call(rbind, lapply(e13c_etq, function(et) {
  x <- if (is.null(e13c_m_inter)) NULL else
    e13c_m_inter[e13c_m_inter$ventana == et & e13c_m_inter$familia == E13C_MEDIDA_PRINCIPAL$familia &
                   e13c_m_inter$muestra == E13C_MEDIDA_PRINCIPAL$muestra & e13c_m_inter$universo == E13C_MEDIDA_PRINCIPAL$universo, ]
  if (is.null(x) || !nrow(x))
    return(data.frame(ventana = et, valor = NA_real_, n_trimestres = 0L, trimestres = "", n_medio = NA_real_,
                      rotulo = "sin año fuera de muestra (NA)", stringsAsFactors = FALSE))
  data.frame(ventana = et, valor = x[[E13C_MEDIDA_PRINCIPAL$estadistico]], n_trimestres = x$n_trimestres,
             trimestres = x$trimestres, n_medio = x$n_medio, rotulo = paste("año fuera de muestra,", x$lado),
             stringsAsFactors = FALSE)
}))
# e13c_por_grupo descarta los trimestres con n = 0: sin este freno el promedio podría salir sobre
# menos trimestres que «los cuatro del año no visto» de D-099 sin que nadie lo vea
hard_stop(all(e13c_principal$n_trimestres[!is.na(e13c_principal$valor)] == 4L),
          paste0("e13c: la medida principal no cubre los cuatro trimestres del año no visto (D-099): ",
                 paste(e13c_principal$ventana, e13c_principal$n_trimestres, sep = " = ", collapse = " | ")))

# 🎲 Bootstrap de la diferencia V24 − V23 en la medida principal (--bootstrap o REPRO_E13C_BOOTSTRAP=1) -----------
# Análisis posterior, no registrado de antemano (pedido de la ronda de Bárbara, tarea 4; aprobado por Germán el
# 12/12/2026, D-124, Tesis 40). Viviendas no vistas de cada ventana (son disjuntas por construcción: cada ventana se
# remuestrea por separado), bootstrap por vivienda con N_BOOT_THETA réplicas y set.seed(SEED_GLOBAL) una vez;
# modelos, τ y pesos fijos, como e13j y D-102: el intervalo mide la variabilidad de la muestra de evaluación, no la
# de la estimación. Intervalo BC al 95 % con la mecánica de D-102 (E13J_Z_BC, E13J_PROB_IC_SIMPLE). Lee los paneles
# 08 GLM de las dos ventanas y el panel 02 (condicion_formalidad), de a uno: pico de unos 2 a 3 GB.
e13c_boot <- NULL
if (E13C_BOOT) {
  cat("── Bootstrap de la diferencia entre ventanas ─────────────────────────\n")
  source(here::here("lib", "regla_hibrida.R"))   # bloque_predicho()
  source(here::here("lib", "fuera_muestra.R"))   # hogar_de_id_hist()
  ID_VAR  <- "id_individuo_hist"   # como e08b, e13a y e13l
  e13c_bv <- c("V23", "V24")
  hard_stop(!E13C_PRUEBA && all(e13c_bv %in% e13c_etq) && all(!is.na(e13c_principal$valor[match(e13c_bv, e13c_principal$ventana)])),
            "e13c --bootstrap: necesita V23 y V24 con año fuera de muestra, y no va con --prueba")
  e13c_pc <- readRDS(PATH_02_PANEL_TAX)[, c(ID_VAR, "periodo_id", "condicion_formalidad")]
  e13c_kc <- paste(e13c_pc[[ID_VAR]], e13c_pc$periodo_id)
  e13c_bs <- list(); e13c_bhat <- c(); e13c_bfilas <- c(); e13c_bpanel <- c()
  for (et in e13c_bv) {
    c08  <- e13c_c08[[et]][[E13C_MEDIDA_PRINCIPAL$familia]]
    suf  <- paste0(E13C_MEDIDA_PRINCIPAL$familia, e13c_arch(et))   # como los nombres de contrato de arriba
    ruta <- file.path(DIR_DATOS, paste0("08_panel_formalidad_", suf, ".rds"))
    colp <- paste0("prob_formal_", suf, "_pea")
    hard_stop(file.exists(ruta), paste("e13c --bootstrap: falta", ruta))
    pn <- readRDS(ruta)
    hard_stop(all(c(ID_VAR, "periodo_id", "tipo_estimacion_pea", "formalidad_valida", "pondera", colp) %in% names(pn)),
              paste("e13c --bootstrap: al panel", basename(ruta), "le faltan columnas"))
    pn <- as.data.frame(pn)[, c(ID_VAR, "periodo_id", "tipo_estimacion_pea", "formalidad_valida", "pondera", colp)]
    invisible(gc(verbose = FALSE))
    # hogares vistos: alguna fila del panel en un trimestre de la ventana (la regla de e08b, l. 280)
    hv <- unique(hogar_de_id_hist(pn[[ID_VAR]][pn$periodo_id %in% E13C_VENTANAS_REGISTRADAS[[et]]]))
    hard_stop(length(hv) == c08$hogares_ventana$n_hogares,
              sprintf("e13c --bootstrap: %s, %d hogares vistos contra %d de e08b", et, length(hv), c08$hogares_ventana$n_hogares))
    fm <- c08$fuera_muestra
    fm <- fm[fm$tramo == E13C_MEDIDA_PRINCIPAL$tramo & fm$muestra == E13C_MEDIDA_PRINCIPAL$muestra &
               fm$universo == E13C_MEDIDA_PRINCIPAL$universo, ]
    fm <- fm[order(fm$periodo), ]
    d <- pn[pn$tipo_estimacion_pea %in% "Observado" & pn$periodo_id %in% fm$periodo, ]
    rm(pn); invisible(gc(verbose = FALSE))
    d$cf <- e13c_pc$condicion_formalidad[match(paste(d[[ID_VAR]], d$periodo_id), e13c_kc)]
    hard_stop(!anyNA(d$cf) && !anyNA(d$formalidad_valida) && !anyNA(d[[colp]]),
              sprintf("e13c --bootstrap: %s, observados sin condicion_formalidad, formalidad o probabilidad", et))
    d$hogar <- hogar_de_id_hist(d[[ID_VAR]])
    d <- d[bloque_predicho(d$cf) & !d$hogar %in% hv, ]
    y  <- as.integer(d$formalidad_valida == "Formal oficial")
    cl <- as.integer(d[[colp]] >= c08$umbral_calibracion)
    q  <- match(d$periodo_id, fm$periodo)
    viv <- factor(d$hogar)
    cols <- list()
    for (k in seq_along(fm$periodo)) {
      iq <- as.numeric(q == k)
      cols[[paste0("w_", k)]]  <- d$pondera * iq
      cols[[paste0("wy_", k)]] <- d$pondera * y * iq
      cols[[paste0("wc_", k)]] <- d$pondera * cl * iq
    }
    s <- rowsum(do.call(cbind, cols), as.integer(viv))
    # reproducción exacta de e08b (n y Δ por trimestre) y de la medida principal
    n_q   <- tabulate(q, nbins = nrow(fm))
    dl_q  <- 100 * (colSums(s)[paste0("wc_", seq_along(fm$periodo))] - colSums(s)[paste0("wy_", seq_along(fm$periodo))]) /
             colSums(s)[paste0("w_", seq_along(fm$periodo))]
    e13c_dif_fm <- max(abs(dl_q - fm$delta_cal_pp))
    hard_stop(identical(as.numeric(n_q), as.numeric(fm$n)) && e13c_dif_fm <= E13J_TOL_FM,
              sprintf("e13c --bootstrap: %s no reproduce el fuera de muestra de e08b (n o Δ; máx. %.3g)", et, e13c_dif_fm))
    e13c_bhat[et]   <- mean(abs(dl_q))
    e13c_bfilas[et] <- nrow(d)
    e13c_bpanel[et] <- basename(ruta)
    hard_stop(abs(e13c_bhat[[et]] - e13c_principal$valor[e13c_principal$ventana == et]) <= E13J_TOL_FM,
              sprintf("e13c --bootstrap: %s, la medida desde las viviendas no es la principal", et))
    e13c_bs[[et]] <- s
    rm(d, y, cl, q, viv, cols, s, fm, hv, c08); invisible(gc(verbose = FALSE))
  }
  rm(e13c_pc, e13c_kc); invisible(gc(verbose = FALSE))
  e13c_mae_tot <- function(tot) {   # tot: réplicas × columnas; MAE en pp sobre los trimestres
    nq <- ncol(tot) / 3L
    rowMeans(abs(sapply(seq_len(nq), function(k) (tot[, paste0("wc_", k)] - tot[, paste0("wy_", k)]) / tot[, paste0("w_", k)]))) * 100
  }
  set.seed(SEED_GLOBAL)   # una sola vez, inmediatamente antes del primer sorteo (como D-102 y e13j)
  e13c_brep <- list()
  for (et in e13c_bv) {
    s <- e13c_bs[[et]]; v <- nrow(s)
    cuentas <- matrix(0, nrow = N_BOOT_THETA, ncol = v)
    for (b in seq_len(N_BOOT_THETA)) cuentas[b, ] <- tabulate(sample.int(v, v, replace = TRUE), nbins = v)
    tot <- cuentas %*% s
    hard_stop(all(tot[, grep("^w_", colnames(s))] > 0), sprintf("e13c --bootstrap: una réplica de %s dejó un trimestre sin filas", et))
    e13c_brep[[et]] <- e13c_mae_tot(tot)
    rm(cuentas, tot, s); invisible(gc(verbose = FALSE))
  }
  e13c_d_rep <- e13c_brep$V24 - e13c_brep$V23
  e13c_d_hat <- e13c_bhat[["V24"]] - e13c_bhat[["V23"]]
  p0 <- mean(e13c_d_rep < e13c_d_hat) + 0.5 * mean(e13c_d_rep == e13c_d_hat)   # D-102 (comparar_ajustes_D102.R l. 501-513)
  simple <- unname(quantile(e13c_d_rep, E13J_PROB_IC_SIMPLE, type = 7))
  if (p0 <= 0 || p0 >= 1) { bc <- simple; metodo <- "percentil simple (p0 en 0 o 1: la BC no está definida; D-102)" } else {
    z0 <- qnorm(p0); bc <- unname(quantile(e13c_d_rep, pnorm(c(2 * z0 - E13J_Z_BC, 2 * z0 + E13J_Z_BC)), type = 7)); metodo <- "BC" }
  e13c_boot <- list(
    resumen = data.frame(diferencia = "V24 − V23", d_hat_pp = e13c_d_hat, mae_V23_pp = e13c_bhat[["V23"]], mae_V24_pp = e13c_bhat[["V24"]],
                         p0 = p0, bc_inf = bc[1], bc_sup = bc[2], metodo = metodo, excluye_cero = (bc[1] > 0) == (bc[2] > 0) && all(bc != 0),
                         simple_inf = simple[1], simple_sup = simple[2], sd_boot = sd(e13c_d_rep),
                         n_viviendas_V23 = nrow(e13c_bs$V23), n_viviendas_V24 = nrow(e13c_bs$V24),
                         n_filas_V23 = e13c_bfilas[["V23"]], n_filas_V24 = e13c_bfilas[["V24"]],
                         n_boot = N_BOOT_THETA, semilla = SEED_GLOBAL, stringsAsFactors = FALSE),
    paneles = e13c_bpanel,
    nota = paste("Análisis posterior, no registrado de antemano (D-124, Tesis 40, 12/12/2026). Bootstrap por vivienda de las",
                 "viviendas no vistas de cada ventana, remuestreadas por separado; modelos, τ y pesos fijos (como e13j y D-102):",
                 "el intervalo mide la variabilidad de la muestra de evaluación, no la de la estimación del modelo."))
  # sin filas en la tabla de controles: el bootstrap no cambia ninguna de las que ya registra la etapa
  cat(sprintf("   D = %s pp; IC 95 %% %s [%s; %s]; percentil simple [%s; %s]\n", num_coma(e13c_d_hat, 3), metodo,
              num_coma(bc[1], 3), num_coma(bc[2], 3), num_coma(simple[1], 3), num_coma(simple[2], 3)))
  rm(e13c_bs, e13c_brep, e13c_d_rep, p0, simple, bc, metodo); invisible(gc(verbose = FALSE))
}

e13c_calib <-do.call(rbind, lapply(e13c_etq, function(et) do.call(rbind, lapply(names(E13C_FAMILIAS), function(fam) {
  c08 <- e13c_c08[[et]][[fam]]
  rbind(data.frame(ventana = et, familia = fam, cual = "vigente", universo = as.character(c08$calibracion_tau$universo),
                   n_trimestres = length(c08$calibracion_tau$trimestres), n = as.numeric(c08$calibracion_tau$n),
                   tasa_obs = as.numeric(c08$calibracion_tau$tasa_obs), umbral = as.numeric(c08$calibracion_tau$umbral),
                   stringsAsFactors = FALSE),
        data.frame(ventana = et, familia = fam, cual = "alternativo", universo = as.character(c08$calibracion_alternativa$universo),
                   n_trimestres = length(c08$calibracion_alternativa$trimestres), n = as.numeric(c08$calibracion_alternativa$n),
                   tasa_obs = as.numeric(c08$calibracion_alternativa$tasa_obs), umbral = as.numeric(c08$calibracion_alternativa$umbral),
                   stringsAsFactors = FALSE))
}))))

cat(sprintf("   control: %d filas | intercambio: %d grupos | dentro de muestra: %d | placebo: %d | umbral alternativo: %d\n",
            nrow(e13c_m_control), if (is.null(e13c_m_inter)) 0L else nrow(e13c_m_inter),
            if (is.null(e13c_m_dentro)) 0L else nrow(e13c_m_dentro), nrow(e13c_m_placebo),
            if (is.null(e13c_m_tau_alt)) 0L else nrow(e13c_m_tau_alt)))


# 📝 4. Texto en palabras llanas -------------------------------------------------------
cat("── 4. Texto ────────────────────────────────────────────────────────\n")
e13c_rango <- function(tr) paste(per_corto(min(tr)), "a", per_corto(max(tr)))
txt <- c(
  "PRUEBA DE VENTANAS DE AÑO COMPLETO (D-099)",
  sprintf("Generado: %s%s", format(Sys.time(), "%Y-%m-%d %H:%M"), if (E13C_PRUEBA) " | MODO PRUEBA (no son las ventanas de D-099)" else ""),
  sprintf("Contratos leídos de: %s", paste(e13c_dirs, collapse = ", ")),
  "",
  "Este informe no trae veredicto. Las tablas salen de las filas por trimestre de los contratos.",
  sprintf("Criterio de lectura (%s, D-099). Medida principal: %s", E13C_CRITERIO_ESTADO, E13C_MEDIDA_PRINCIPAL$descripcion),
  E13C_CONTEXTO,
  sprintf("Regla de lectura: %s", E13C_REGLA_LECTURA),
  "",
  "VENTANAS",
  vapply(e13c_etq, function(et) sprintf("   %-6s %s (%d trimestres)", et, e13c_rango(e13c_registro[[et]]),
                                        length(e13c_registro[[et]])), ""),
  sprintf("   Trimestres con formalidad observada: %d, de %s a %s (rediseño desde %s).",
          length(TRIMESTRES_OBSERVADOS), per_corto(TRIMESTRES_OBSERVADOS[1]), per_corto(max(TRIMESTRES_OBSERVADOS)),
          per_corto(PRIMER_TRIMESTRE_REDISENO)),
  sprintf("   Trimestres comunes del placebo: %d, de %s a %s.", length(e13c_comunes),
          per_corto(e13c_comunes[1]), per_corto(max(e13c_comunes))),
  "",
  "CONTEXTO: tamaño del entrenamiento, AUC de prueba del LASSO, hogares de la ventana y umbral τ",
  e13c_txt_tabla(e13c_ctx, c("ventana", "familia", "n_train", "auc_test", "n_hogares_ventana", "universo_tau",
                             "umbral_tau", "umbral_tau_alt", "holdout", "auc_holdout"),
                 c("ventana", "familia", "n entren.", "AUC prueba", "hogares", "τ sobre", "τ", "τ alt.", "hold-out", "AUC hold-out"),
                 c(0, 0, 0, 4, 0, 0, 4, 4, 0, 4)),
  "",
  sprintf("MEDIDA PRINCIPAL (%s): intercambio de años, GLM, hogares no vistos, bloque que la serie predice",
          E13C_CRITERIO_ESTADO),
  sprintf("   (%s; valor en puntos porcentuales)", E13C_MEDIDA_PRINCIPAL$estadistico),
  e13c_txt_tabla(e13c_principal, c("ventana", "valor", "n_trimestres", "trimestres", "n_medio", "rotulo"),
                 c("ventana", "valor (pp)", "trimestres", "cuáles", "n medio", "qué es"), c(0, 2, 0, 0, 0, 0)),
  "",
  "(ii) INTERCAMBIO DE AÑOS: error en el año contiguo que la ventana no vio, por trimestre y resumido",
  "   |Δ| = diferencia absoluta entre la tasa predicha y la observada, en pp; «cal» con el umbral de la ventana,",
  "   «prob» con la probabilidad media; sesgo = Δ medio con signo; AUC medio entre los trimestres.",
  e13c_txt_tabla(e13c_m_inter, c("ventana", "familia", "muestra", "universo", "trimestres", "media_abs_delta_cal_pp",
                                 "sesgo_delta_cal_pp", "max_abs_delta_cal_pp", "media_abs_delta_pr_pp",
                                 "sesgo_delta_pr_pp", "auc_medio", "n_medio"),
                 c("ventana", "fam.", "muestra", "universo", "trimestres", "|Δ| cal", "sesgo cal", "máx |Δ| cal",
                   "|Δ| prob", "sesgo prob", "AUC", "n medio"), c(0, 0, 0, 0, 0, 2, 2, 2, 2, 2, 4, 0)),
  "",
  "   Ventanas sin año fuera de muestra: sus valores DENTRO de muestra (la ventana entrenó con estos trimestres;",
  "   todos los hogares, ocupados; e08 redondea estos Δ a centésimos):",
  e13c_txt_tabla(e13c_m_dentro, c("ventana", "familia", "anio", "media_abs_delta_cal_pp", "sesgo_delta_cal_pp",
                                  "max_abs_delta_cal_pp", "media_abs_delta_pr_pp", "sesgo_delta_pr_pp"),
                 c("ventana", "fam.", "año", "|Δ| cal", "sesgo cal", "máx |Δ| cal", "|Δ| prob", "sesgo prob"),
                 c(0, 0, 0, 2, 2, 2, 2, 2)),
  "",
  "(i) TRIMESTRE DE CONTROL: ninguna ventana lo usa",
  e13c_txt_tabla(transform(e13c_m_control, periodo = per_corto(periodo)),
                 c("ventana", "familia", "muestra", "universo", "periodo", "n", "delta_cal_pp",
                                   "delta_pr_pp", "auc"),
                 c("ventana", "fam.", "muestra", "universo", "trimestre", "n", "Δ cal (pp)", "Δ prob (pp)", "AUC"),
                 c(0, 0, 0, 0, 0, 0, 2, 2, 4)),
  "",
  sprintf("(iii) PLACEBO EN LOS %d TRIMESTRES COMUNES: variante con θ, umbral calibrado (principal: %s)",
          length(e13c_comunes), E13C_TARGET_PRINCIPAL),
  "   MAE = error medio absoluto de la tasa del target, en pp; sesgo = error medio con signo; h = trimestres",
  "   entre el evaluado y el inicio de la ventana (difieren entre ventanas por diseño: se informan, no se igualan).",
  e13c_txt_tabla(e13c_m_placebo, c("ventana", "target", "lectura", "muestra", "n_trimestres", "mae_pp", "sesgo_pp",
                                   "max_abs_pp", "h_min", "h_max"),
                 c("ventana", "target", "lectura", "muestra", "trimestres", "MAE (pp)", "sesgo (pp)", "máx (pp)", "h mín", "h máx"),
                 c(0, 0, 0, 0, 0, 2, 2, 2, 0, 0)),
  "",
  "BLOQUE APARTE (no entra en la comparación entre ventanas): umbral alternativo",
  "   El umbral alternativo se calibra sobre el otro universo (decisión 2). Cuando vio los trimestres evaluados,",
  "   su error sale cerca de 0 por construcción: es insumo de la decisión sobre el umbral, no de la ventana.",
  e13c_txt_tabla(e13c_calib, c("ventana", "familia", "cual", "universo", "n_trimestres", "n", "tasa_obs", "umbral"),
                 c("ventana", "fam.", "umbral", "calibrado sobre", "trimestres", "n", "tasa obs.", "τ"),
                 c(0, 0, 0, 0, 0, 0, 4, 4)),
  e13c_txt_tabla(e13c_m_tau_alt, c("ventana", "familia", "tramo", "muestra", "universo", "trimestres",
                                   "media_abs_delta_cal_alt_pp", "sesgo_delta_cal_alt_pp", "rotulo"),
                 c("ventana", "fam.", "tramo", "muestra", "universo", "trimestres", "|Δ| alt", "sesgo alt", "qué es"),
                 c(0, 0, 0, 0, 0, 0, 2, 2, 0)),
  "",
  sprintf("Frenos: ventanas registradas, observados, fidelidad, %d comunes y tasa observada igual en %d claves: OK.",
          length(e13c_comunes), attr(e13c_tasa, "n_comparadas")))
if (!is.null(e13c_boot)) txt <- c(txt, "",
  "Bootstrap de la diferencia en la medida principal (análisis posterior, no registrado de antemano; D-124)",
  e13c_txt_tabla(e13c_boot$resumen, c("diferencia", "d_hat_pp", "bc_inf", "bc_sup", "metodo", "simple_inf", "simple_sup",
                                      "n_viviendas_V23", "n_viviendas_V24", "n_boot"), dec = 3L),
  paste0("   ", e13c_boot$nota))
writeLines(enc2utf8(txt), PATH_13C_TXT, useBytes = TRUE)


# 💾 5. Contrato ---------------------------------------------------------------------
cat("── 5. Contrato ─────────────────────────────────────────────────────\n")
contrato <- list(
  script = "e13c_prueba_ventanas.R",
  fecha  = Sys.time(),
  prueba = E13C_PRUEBA,
  criterio = list(estado = E13C_CRITERIO_ESTADO, medida_principal = E13C_MEDIDA_PRINCIPAL, contexto = E13C_CONTEXTO,
                  regla_lectura = E13C_REGLA_LECTURA, variante_placebo = E13C_VARIANTE_PLACEBO, agregacion_placebo = E13C_AGREGACION_PLACEBO,
                  lecturas_placebo = E13C_LECTURAS_PLACEBO, target_principal = E13C_TARGET_PRINCIPAL,
                  tol_tasa_obs = E13C_TOL_TASA_OBS),
  ventanas = e13c_etq,
  registro = e13c_registro[e13c_etq],
  etiqueta_archivo = vapply(e13c_etq, e13c_arch, ""),   # D-124: de qué archivos sale cada ventana
  observados = TRIMESTRES_OBSERVADOS,
  primer_trimestre_rediseno = PRIMER_TRIMESTRE_REDISENO,
  trimestres_comunes = e13c_comunes,
  n_trim_historicos = e13c_ntrim,
  insumos = data.frame(contrato = e13c_todos, md5 = unname(tools::md5sum(e13c_rutas)), stringsAsFactors = FALSE),
  fidelidad = e13c_fid_df,
  n_claves_tasa_obs = attr(e13c_tasa, "n_comparadas"),
  contexto = e13c_ctx,
  principal = e13c_principal,
  intercambio = e13c_m_inter,
  intercambio_dentro_muestra = e13c_m_dentro,
  control = e13c_m_control,
  placebo = e13c_m_placebo,
  calibraciones = e13c_calib,
  tau_alternativo = e13c_m_tau_alt,
  fuera_muestra = e13c_fm,
  bootstrap_diferencia = e13c_boot   # NULL sin --bootstrap (D-124, Tesis 40)
)
saveRDS(contrato, PATH_13C_CONTRATO)

cat(sprintf("   [✅] %s\n   [✅] %s\n", basename(PATH_13C_CONTRATO), basename(PATH_13C_TXT)))
cat(sprintf("\nResultado: %d ventanas (%s); medida principal %s\n", length(e13c_etq), paste(e13c_etq, collapse = ", "),
            paste(sprintf("%s = %s", e13c_principal$ventana, ifelse(is.na(e13c_principal$valor), "NA",
                                                                     num_coma(e13c_principal$valor, 2))), collapse = "; ")))
cat(sprintf("Tiempo: %.1f s\n", (proc.time() - t_inicio)[["elapsed"]]))
