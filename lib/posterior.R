# ==============================================================================
# posterior.R — el modelo re-estimado sin penalizar (el «posterior») como ajuste que proyecta (D-105)
# ==============================================================================
# 📌 OBJETIVO: un solo camino de predicción del posterior para e07b, e07g, e08a, e08b, e09d, e12b, e12c y los
#    oráculos (DP-7), y un solo tratamiento de columnas aliasadas para e07g y e12b (DP-6). No se carga desde
#    funciones_comunes.R: lo cargan los scripts que lo usan, después de validaciones.R.
#
# 📤 FUNCIONES EXPORTADAS:
#    · predecir_posterior()  — η = Xβ alineado por nombre, intercepto por nombre, logit inverso en el GLM
#    · aliasadas_ajuste()    — columnas aliasadas de un lm o glm (combinación lineal exacta de otras), como e07b (D-061)
# ==============================================================================


#' Predicción del posterior con sus coeficientes (D-105, DP-7)
#'
#' Es la pred_lineal() de docs/evidencia/ajuste_D102/comparar_ajustes_D102.R: X[, nm] %*% beta[nm] más el
#' intercepto, con nm los nombres de beta sin "(Intercept)". Frena si un coeficiente no tiene columna en X o es NA
#' (los NA de una réplica se ponen en cero antes de llamarla, DP-11). Las columnas de X que el posterior no tiene
#' no entran (valen la categoría base).
#'
#' @param X       matriz densa, dgCMatrix o data frame (este se pasa a matriz con las columnas de beta)
#' @param beta    vector de coeficientes con nombres, con "(Intercept)"
#' @param familia "binomial" (probabilidad, logit inverso) o "gaussian" (predicción lineal, sin recorte)
predecir_posterior <- function(X, beta, familia = c("binomial", "gaussian")) {
  familia <- match.arg(familia)
  hard_stop(!is.null(names(beta)) && "(Intercept)" %in% names(beta),
            "predecir_posterior: los coeficientes no traen un intercepto con nombre")
  hard_stop(!anyNA(beta), paste("predecir_posterior: coeficientes NA:", paste(names(beta)[is.na(beta)], collapse = ", ")))
  nm <- setdiff(names(beta), "(Intercept)")
  if (is.data.frame(X)) {
    falta <- setdiff(nm, names(X))
    hard_stop(!length(falta), paste("predecir_posterior: coeficientes sin columna en X:", paste(falta, collapse = ", ")))
    X <- as.matrix(X[, nm, drop = FALSE])
  }
  falta <- setdiff(nm, colnames(X))
  hard_stop(!length(falta), paste("predecir_posterior: coeficientes sin columna en X:", paste(falta, collapse = ", ")))
  eta <- as.vector(X[, nm, drop = FALSE] %*% beta[nm]) + unname(beta["(Intercept)"])
  if (familia == "binomial") stats::binomial()$linkinv(eta) else eta
}


#' Ajuste con que se hizo un contrato (D-105, DP-4): un contrato sin el campo cuenta como penalizado
ajuste_de <- function(contrato) {
  if (is.null(contrato$ajuste_proyeccion)) "penalizado" else contrato$ajuste_proyeccion
}

#' F-AJUSTE-COHERENTE (D-105, DP-4): frena si el contrato de un productor de CONTRATOS_AJUSTE se hizo con otro ajuste
#' que el del script que lo lee. Con el penalizado frena sin id, para que controles.csv no gane filas (DP-3).
verificar_ajuste <- function(contrato, productor) {
  hard_stop(productor %in% CONTRATOS_AJUSTE, paste("verificar_ajuste:", productor, "no está en CONTRATOS_AJUSTE"))
  a <- ajuste_de(contrato)
  hard_stop(a == AJUSTE_PROYECCION,
            sprintf("F-AJUSTE-COHERENTE: el contrato de %s se hizo con el ajuste '%s' y este script corre con '%s' (D-105, DP-4)",
                    productor, a, AJUSTE_PROYECCION),
            id = if (AJUSTE_PROYECCION == "posterior") "F-AJUSTE-COHERENTE" else NULL,
            metrica = paste("ajuste del contrato de", productor, "igual al del script (1 = sí)"),
            valor = as.numeric(a == AJUSTE_PROYECCION), umbral = 1)
  invisible(a)
}


#' Columnas aliasadas de un ajuste lm o glm (D-061, como e07b)
#'
#' Devuelve los nombres de las columnas que son combinación lineal exacta de otras (alias()$Complete). El script
#' que la llama las saca de la fórmula y re-estima; los coeficientes restantes y las predicciones no cambian.
aliasadas_ajuste <- function(modelo, vars) {
  al <- stats::alias(modelo)
  if (is.null(al$Complete) || nrow(al$Complete) == 0) return(character(0))
  a <- rownames(al$Complete)
  hard_stop(all(a %in% vars), paste("aliasadas_ajuste: coeficientes aliasados que no son columnas de la selección:",
                                    paste(setdiff(a, vars), collapse = ", ")))
  a
}
