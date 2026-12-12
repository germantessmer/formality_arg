# ==============================================================================
# posterior_lineal.R — el posterior del LPM y del SLS como funciones sobre una matriz (D-095)
# ==============================================================================
# 📌 OBJETIVO: el ajuste posterior a la selección de las dos familias lineales, escrito sobre una matriz para usarlo
#    en las réplicas bootstrap de e13i y en el placebo del LPM y del SLS (e12b). Lo cargan los scripts que lo usan,
#    después de funciones_comunes.R (no lo carga funciones_comunes.R). e07b y e07l NO se tocan (regla de porteo:
#    originales intactos); la fidelidad de estas funciones se verifica contra sus contratos en e13i
#    (F-13I-POST-FIEL: coeficientes, columnas aliasadas y, en el SLS, observaciones finales e iteraciones) y en la
#    corrida de fidelidad de e12b de cada familia (F-PLACEBO-FIDELIDAD-POST: probabilidad de prueba fila por fila).
#
#    lpm_ajustar(): el posterior de e07b (l. 153-190). MCO sin pesos y con intercepto (lm.fit, que es lo que lm()
#      llama sobre la matriz del modelo: con las mismas columnas en el mismo orden el ajuste es el mismo). Si hay
#      columnas aliasadas (combinación lineal exacta de otras), se sacan y se re-estima, como e07b (D-061).
#
#    sls_ajustar(): el recorte iterativo κ̂γ de e07l (Horrace y Oaxaca 2003, §3; e07l l. 190-267), paso por paso:
#      A. MCO sin pesos y con intercepto sobre la muestra actual.
#      B. Predicción sobre la misma muestra con las columnas estimables (las no aliasadas, en su orden), que es lo
#         que hace predict.lm() con un ajuste de rango incompleto.
#      C. κ̂γ = {i : ŷ_i ∈ [0, 1]}.
#      D. Si todas quedan adentro, convergió; si no, se recorta la muestra a κ̂γ y se vuelve a A, hasta max_iter
#         ajustes (SLS_MAX_ITER en la canónica, el de e07l).
#      Después, como e07l: si el ajuste final tiene columnas aliasadas, se sacan y se re-estima sobre la misma muestra.
#      Sin convergencia, también como e07l (l. 204-260; revisión del 1/12/2026): los coeficientes son los del último
#      ajuste, la muestra queda recortada al κ̂γ de ese ajuste (n_final), n_iter vale max_iter + 1 (el n_iteraciones de
#      e07l) y, si ese ajuste tiene columnas aliasadas, se re-estima sin ellas sobre la muestra recortada. Así un
#      posterior puntual que no converge (el del placebo de un target, que DP-13 informa y no frena) da los
#      coeficientes que daría e07l.
#
#    Lo que las dos agregan y e07b/e07l no necesitan: el coeficiente de una columna aliasada vale cero y se cuenta
#    (convención de DP-11 para las réplicas: predecir_posterior() no acepta NA), y sls_ajustar() devuelve marcado el
#    caso que no converge (converged = FALSE). Quien la llama decide: en las réplicas, una que no converge se excluye
#    y se cuenta, como un posterior que no converge en DP-11 (desvío n.º 5 del protocolo del placebo, punto 5), con
#    el tope POST_BOOT_MAX_NO_CONV.
#
#    El orden de las columnas de X no cambia las predicciones ni, por lo tanto, el recorte κ̂γ (salvo en punto
#    flotante): solo decide cuál de un grupo de columnas colineales se declara aliasada. Por eso el posterior
#    puntual va con las columnas en el orden de producción (para que las aliasadas sean las de e07b/e07l, lo que
#    exigen F-13I-POST-FIEL y la fidelidad del placebo) y en las réplicas el orden es el de la matriz.
#
# 📤 FUNCIONES EXPORTADAS:
#    · lpm_ajustar(X, y)           — list(coef, converged, n_iter, n_inicial, n_final, aliasadas, n_coef_na)
#    · sls_ajustar(X, y, max_iter) — ídem, más historial_n
#
# 📦 DEPENDENCIAS: stats (lm.fit). Sin hard_stop(): corren también adentro de los workers del bootstrap.
# ==============================================================================

.matriz_posterior <- function(X, y, quien) {
  if (!is.matrix(X) || is.null(colnames(X)) || nrow(X) != length(y))
    stop(quien, ": X tiene que ser una matriz con nombres de columna y una fila por elemento de y", call. = FALSE)
  cbind("(Intercept)" = 1, X)
}

#' Posterior del LPM (e07b): MCO sin pesos sobre las columnas de X, aliasadas fuera
#'
#' @param X matriz numérica con nombres de columna (las columnas del posterior, sin intercepto)
#' @param y resultado 0/1
#' @return list: coef (con "(Intercept)", ceros en las aliasadas), converged (TRUE: MCO no itera), n_iter (NA),
#'   n_inicial, n_final (= n), aliasadas, n_coef_na (= length(aliasadas))
lpm_ajustar <- function(X, y) {
  X1  <- .matriz_posterior(X, y, "lpm_ajustar")
  b   <- stats::lm.fit(X1, y)$coefficients
  ali <- names(b)[is.na(b)]
  if (length(ali)) {
    ok <- !is.na(b)
    b2 <- stats::lm.fit(X1[, ok, drop = FALSE], y)$coefficients   # re-estimación sin las aliasadas (D-061)
    b  <- setNames(numeric(length(b)), names(b))
    b[names(b2)] <- b2
  }
  b[is.na(b)] <- 0
  list(coef = b, converged = TRUE, n_iter = NA_integer_, n_inicial = nrow(X1), n_final = nrow(X1),
       aliasadas = ali, n_coef_na = length(ali))
}

#' Posterior del SLS (e07l): recorte iterativo κ̂γ sobre las columnas de X
#'
#' @param X        matriz numérica con nombres de columna (las columnas del posterior, sin intercepto)
#' @param y        resultado 0/1
#' @param max_iter máximo de ajustes
#' @return list: coef (con "(Intercept)", ceros en las aliasadas), converged, n_iter (como n_iteraciones de e07l:
#'   el ajuste en que convergió, o max_iter + 1 si no convergió), n_inicial, n_final (sin convergencia, la muestra
#'   recortada después del último ajuste, como e07l), historial_n (n de cada ajuste), aliasadas, n_coef_na
#'   (= length(aliasadas))
sls_ajustar <- function(X, y, max_iter) {
  X1        <- .matriz_posterior(X, y, "sls_ajustar")
  filas     <- seq_len(nrow(X1))
  iter      <- 1L
  converged <- FALSE
  historial <- integer(0)
  repeat {                                                                          # while (!converged && iter <= MAX_ITER) de e07l
    b    <- stats::lm.fit(X1[filas, , drop = FALSE], y[filas])$coefficients       # A
    ok   <- !is.na(b)
    pred <- drop(X1[filas, ok, drop = FALSE] %*% b[ok])                            # B
    keep <- pred >= 0 & pred <= 1                                                   # C
    historial <- c(historial, length(filas))
    if (all(keep)) { converged <- TRUE; break }                                    # D
    filas <- filas[keep]
    iter  <- iter + 1L
    if (iter > max_iter) break
  }
  # Sin convergencia, como e07l: los coeficientes son los del último ajuste, la muestra ya quedó recortada a su κ̂γ
  # (n_final) e iter vale max_iter + 1 (n_iteraciones de e07l); si ese ajuste tiene aliasadas, se re-estima sin ellas
  # sobre la muestra recortada (e07l l. 238-260)
  ali <- names(b)[is.na(b)]
  if (length(ali)) {
    b2 <- stats::lm.fit(X1[filas, ok, drop = FALSE], y[filas])$coefficients       # re-estimación sin las aliasadas
    b  <- setNames(numeric(length(b)), names(b))
    b[names(b2)] <- b2
  }
  b[is.na(b)] <- 0
  list(coef = b, converged = converged, n_iter = iter, n_inicial = nrow(X1), n_final = length(filas),
       historial_n = historial, aliasadas = ali, n_coef_na = length(ali))
}
