# ==============================================================================
# fuera_muestra.R — error fuera de la ventana de entrenamiento, por trimestre (D-098, D-099)
#
# Lo cargan e08a/b/c con source(here::here("lib", "fuera_muestra.R")) en una línea propia,
# después de funciones_comunes.R (el ensayo de equivalencia inyecta su desvío después del
# primero de esos source). Escribe los campos `fuera_muestra` y `fuera_muestra_resumen` del
# contrato de backcasting (docs/evidencia/fase1_D098/ESPEC.md §5.3), que lee e13c
# (prueba de ventanas de D-099).
#
# Universo: ocupados con θ y formalidad válida (tipo_estimacion_pea == "Observado"), predicción
# PEA (pred_clip), como el hold-out de e08. Una fila por trimestre de PREVIOS ∪ POSTERIORES ×
# muestra (todos | no_vistos) × universo (ocupados | bloque_predicho). Tasas ponderadas por
# pondera, como comp_por_trimestre; AUC sin ponderar y con la misma llamada que el hold-out de
# e08 (pROC::roc(y, p, quiet = TRUE)), como en todo el pipeline (D-084); MAE sin ponderar,
# como el del hold-out. Sin redondeo: e13c calcula sus medidas desde estas filas.
# Entrada: los vectores pueden venir enteros (todas las filas de id_cols_union) o ya filtrados;
# la función se queda con las filas de PREVIOS ∪ POSTERIORES con y no NA, así que el que llama
# pasa y = NA fuera del universo (como formalidad_valida, que es NA fuera de los observados).
# hogar sin NA en todas las filas (F-FM-INSUMOS de e08 lo frena antes; acá también frena).
#
# Tramos (por trimestre, para que e13c no mezcle):
#   control_<4T2025>  el último trimestre del panel (max(TRIMESTRES_PANEL); ninguna ventana lo usa)
#   anio_opuesto      los cuatro trimestres contiguos a la ventana de ese lado, sin el de control,
#                     cuando los cuatro están observados de ese lado (un año entero: V23 sobre
#                     4T2024..3T2025, V24 sobre 4T2023..3T2024)
#   otro              el resto (p. ej. 2024_T4 en la prueba M2, con un solo trimestre previo)
#
# Umbrales (D-100, DD-5; regla del nivel de D-093). `umbral` es el τ vigente de e08a/b/c
# (`umbral_calibracion`): con la regla A, el calibrado sobre el bloque no asalariado. Las filas
# `bloque_predicho` son las de la regla. Las filas `ocupados` aplican ese mismo τ a todos los
# ocupados y son DESCRIPTIVAS: con la regla A no son la serie (la serie usa el τ del bloque solo
# en el bloque y la medida vieja o lo observado en el resto). La ranura alternativa (`umbral_alt`,
# columnas `*_alt`) lleva el τ de LA OTRA REGLA, calibrado sobre los mismos trimestres
# (`trimestres_tau_alt = TRIMESTRES_TAU`): con A, el de todos los ocupados; con B, el del bloque
# (lo que hizo e13a, l. 118-121). Hasta D-100 llevaba la alternativa de universo de D-099
# (TRIMESTRES_TAU_ALT), que queda solo en `calibracion_alternativa` del contrato. El esquema no
# cambia.
# ==============================================================================

# Clave de hogar limpia (codusu con zap_chr de e05b:192-209) desde id_individuo_hist
# ("<codusu>_<nro_hogar>_<componente>"). No se usa la columna codusu del panel: e05b la guarda
# sin limpiar (e05b:72), y la clave no casaría con la de la ventana.
hogar_de_id_hist <- function(id_individuo_hist) sub("_[^_]+_[^_]+$", "", as.character(id_individuo_hist))

# Tramo de cada trimestre fuera de la ventana (vector con nombres = trimestre)
tramos_fuera_muestra <- function(previos, posteriores, ventana = TRIMESTRES_FORMALIDAD,
                                 trimestre_control = max(TRIMESTRES_PANEL)) {
  idx  <- function(p) as.integer(substr(p, 1, 4)) * 4L + as.integer(substr(p, 7, 7)) - 1L
  trim <- function(k) sprintf("%d_T%d", as.integer(k %/% 4L), as.integer(k %% 4L + 1L))
  etq_control <- paste0("control_", sub("(\\d{4})_T([1-4])", "\\2T\\1", trimestre_control))
  lado_tramos <- function(trims, candidatos) {
    out <- setNames(rep("otro", length(trims)), trims)
    if (length(candidatos) == 4L && all(candidatos %in% trims))
      out[setdiff(candidatos, trimestre_control)] <- "anio_opuesto"
    out[names(out) == trimestre_control] <- etq_control
    out
  }
  c(lado_tramos(sort(previos),     trim(idx(min(ventana)) - 4:1)),
    lado_tramos(sort(posteriores), trim(idx(max(ventana)) + 1:4)))
}

metricas_fuera_muestra <- function(y, p, w, periodo, hogar, bloque, umbral, umbral_alt,
                                   previos, posteriores, hogares_ventana, trimestres_tau_alt,
                                   ventana = TRIMESTRES_FORMALIDAD,
                                   trimestre_control = max(TRIMESTRES_PANEL)) {
  n_in <- length(y)
  if (!all(lengths(list(p, w, periodo, hogar, bloque)) == n_in))
    stop("metricas_fuera_muestra: y, p, w, periodo, hogar y bloque tienen que tener el mismo largo", call. = FALSE)
  if (length(umbral) != 1L || length(umbral_alt) != 1L || !is.finite(umbral) || !is.finite(umbral_alt))
    stop("metricas_fuera_muestra: umbral y umbral_alt tienen que ser un número cada uno", call. = FALSE)
  if (length(intersect(c(previos, posteriores), ventana)))
    stop("metricas_fuera_muestra: previos o posteriores se superponen con la ventana", call. = FALSE)
  if (anyNA(hogar) || anyNA(hogares_ventana))
    stop("metricas_fuera_muestra: la clave de hogar trae NA (no vistos pasaría a ser todos)", call. = FALSE)

  fuera <- c(sort(previos), sort(posteriores))
  tramo <- tramos_fuera_muestra(previos, posteriores, ventana, trimestre_control)
  sel   <- periodo %in% fuera & !is.na(y)
  y <- as.integer(y[sel]); p <- p[sel]; w <- w[sel]; periodo <- periodo[sel]
  hogar <- hogar[sel]; bloque <- as.logical(bloque[sel])
  if (any(!y %in% c(0L, 1L))) stop("metricas_fuera_muestra: y tiene que ser 0/1", call. = FALSE)
  if (anyNA(p) || anyNA(w) || anyNA(bloque))
    stop("metricas_fuera_muestra: predicción, ponderador o bloque con NA en el universo", call. = FALSE)
  no_visto <- !hogar %in% hogares_ventana

  fila <- function(m, per, mu, un) {
    yy <- y[m]; pp <- p[m]; ww <- w[m]; n <- length(yy)
    vacio <- n == 0L
    t_obs <- if (vacio) NA_real_ else weighted.mean(yy, ww)
    t_cal <- if (vacio) NA_real_ else weighted.mean(as.integer(pp >= umbral), ww)
    t_alt <- if (vacio) NA_real_ else weighted.mean(as.integer(pp >= umbral_alt), ww)
    t_pr  <- if (vacio) NA_real_ else weighted.mean(pp, ww)
    auc   <- if (n < 2L || length(unique(yy)) < 2L) NA_real_ else
      as.numeric(pROC::auc(pROC::roc(yy, pp, quiet = TRUE)))
    data.frame(periodo = per,
               lado = if (per %in% previos) "previo" else "posterior",
               tramo = unname(tramo[per]),
               muestra = mu, universo = un,
               n = n, n_hogares = length(unique(hogar[m])),
               tasa_obs = t_obs, tasa_pred_cal = t_cal, tasa_pred_cal_alt = t_alt,
               tau_alt_ve_trimestre = per %in% trimestres_tau_alt,
               tasa_pred_pr = t_pr,
               delta_cal_pp = (t_cal - t_obs) * 100, delta_cal_alt_pp = (t_alt - t_obs) * 100,
               delta_pr_pp = (t_pr - t_obs) * 100,
               auc = auc, mae = if (vacio) NA_real_ else mean(abs(pp - yy)),
               stringsAsFactors = FALSE)
  }
  filas <- list()
  for (per in fuera) for (mu in c("todos", "no_vistos")) for (un in c("ocupados", "bloque_predicho")) {
    m <- periodo == per
    if (mu == "no_vistos") m <- m & no_visto
    if (un == "bloque_predicho") m <- m & bloque
    filas[[length(filas) + 1L]] <- fila(m, per, mu, un)
  }
  tabla <- if (length(filas)) do.call(rbind, filas) else
    data.frame(periodo = character(0), lado = character(0), tramo = character(0), muestra = character(0),
               universo = character(0), n = integer(0), n_hogares = integer(0), tasa_obs = numeric(0),
               tasa_pred_cal = numeric(0), tasa_pred_cal_alt = numeric(0), tau_alt_ve_trimestre = logical(0),
               tasa_pred_pr = numeric(0), delta_cal_pp = numeric(0), delta_cal_alt_pp = numeric(0),
               delta_pr_pp = numeric(0), auc = numeric(0), mae = numeric(0), stringsAsFactors = FALSE)
  rownames(tabla) <- NULL

  # Resumen por tramo × muestra × universo (no por lado): para leer el contrato a ojo; e13c calcula
  # sus medidas desde las filas por trimestre.
  resumen <- data.frame(tramo = character(0), muestra = character(0), universo = character(0),
                        n_trimestres = integer(0), trimestres = character(0),
                        media_abs_delta_cal_pp = numeric(0), sesgo_delta_cal_pp = numeric(0), max_abs_delta_cal_pp = numeric(0),
                        media_abs_delta_pr_pp = numeric(0), sesgo_delta_pr_pp = numeric(0), max_abs_delta_pr_pp = numeric(0),
                        media_abs_delta_cal_alt_pp = numeric(0), sesgo_delta_cal_alt_pp = numeric(0),
                        max_abs_delta_cal_alt_pp = numeric(0), stringsAsFactors = FALSE)
  t_ok <- tabla[tabla$n > 0, , drop = FALSE]
  if (nrow(t_ok)) {
    grupos <- unique(t_ok[, c("tramo", "muestra", "universo")])
    for (g in seq_len(nrow(grupos))) {
      d <- t_ok[t_ok$tramo == grupos$tramo[g] & t_ok$muestra == grupos$muestra[g] & t_ok$universo == grupos$universo[g], ]
      resumen[nrow(resumen) + 1L, ] <- list(
        grupos$tramo[g], grupos$muestra[g], grupos$universo[g], nrow(d), paste(d$periodo, collapse = ","),
        mean(abs(d$delta_cal_pp)), mean(d$delta_cal_pp), max(abs(d$delta_cal_pp)),
        mean(abs(d$delta_pr_pp)), mean(d$delta_pr_pp), max(abs(d$delta_pr_pp)),
        mean(abs(d$delta_cal_alt_pp)), mean(d$delta_cal_alt_pp), max(abs(d$delta_cal_alt_pp)))
    }
  }
  list(fuera_muestra = tabla, fuera_muestra_resumen = resumen)
}
