# ==============================================================================
# criterio_theta.R
# Criterio de D-052, común con el paper (formalidad_rev copia este archivo igual)
# ==============================================================================
# 📌 OBJETIVO:
#    Comparar dos conjuntos de predicciones sobre la MISMA muestra de prueba por el
#    error medio absoluto de la tasa por probabilidad media en cada trimestre, con
#    un intervalo del 95% de la diferencia por bootstrap pareado por hogar.
#    Lo usan e07r (elección del modelo de θ: A contra B, decide el GLM) y e09o
#    (contraste del GLM con el random forest, con la misma medida).
#    Prueba sintética: docs/evidencia/test_criterio_theta_D052.R
#
# 📦 DEPENDENCIAS: hard_stop() (validaciones.R)
# ==============================================================================

# prueba_A, prueba_B: data.frame con una fila por observación de la muestra de
#   prueba y las columnas id_individuo_hist, periodo_id, codusu (hogar), y (0/1),
#   pondera y pred (probabilidad que predice el GLM con los θ de ese modelo).
# Devuelve la decisión y lo que la sostiene. El orden de los hogares y de los
#   trimestres no depende de la configuración regional (orden "radix").
criterio_theta <- function(prueba_A, prueba_B, n_boot, semilla) {
  cols <- c("id_individuo_hist", "periodo_id", "codusu", "y", "pondera", "pred")
  hard_stop(all(cols %in% names(prueba_A)) && all(cols %in% names(prueba_B)),
            paste0("criterio_theta: faltan columnas; se esperan ", paste(cols, collapse = ", ")))

  ids_iguales <- nrow(prueba_A) == nrow(prueba_B) &&
    identical(as.character(prueba_A$id_individuo_hist), as.character(prueba_B$id_individuo_hist)) &&
    identical(as.character(prueba_A$periodo_id), as.character(prueba_B$periodo_id))
  hard_stop(ids_iguales,
            "criterio_theta: A y B no tienen las mismas observaciones de prueba en el mismo orden")
  hard_stop(identical(as.numeric(prueba_A$y), as.numeric(prueba_B$y)) &&
              identical(as.numeric(prueba_A$pondera), as.numeric(prueba_B$pondera)) &&
              identical(as.character(prueba_A$codusu), as.character(prueba_B$codusu)),
            "criterio_theta: con las mismas claves, A y B difieren en y, pondera o codusu")
  hard_stop(all(prueba_A$y %in% c(0, 1)) && all(is.finite(prueba_A$pondera)) &&
              all(prueba_A$pondera > 0),
            "criterio_theta: y debe ser 0/1 y pondera positiva")
  hard_stop(all(is.finite(prueba_A$pred)) && all(is.finite(prueba_B$pred)),
            "criterio_theta: hay predicciones no finitas")

  y  <- as.numeric(prueba_A$y)
  w  <- as.numeric(prueba_A$pondera)
  pA <- as.numeric(prueba_A$pred)
  pB <- as.numeric(prueba_B$pred)
  periodo  <- as.character(prueba_A$periodo_id)
  periodos <- sort(unique(periodo), method = "radix")
  g        <- match(periodo, periodos)

  # Tasas por trimestre, en %, sobre las filas idx (con repeticiones en el bootstrap):
  # columnas observada, predicha por A y predicha por B.
  tasas <- function(idx) {
    s <- rowsum(cbind(w[idx], w[idx] * y[idx], w[idx] * pA[idx], w[idx] * pB[idx]),
                g[idx], reorder = TRUE)
    hard_stop(nrow(s) == length(periodos),
              "criterio_theta: una muestra se quedó sin observaciones de algún trimestre")
    100 * s[, 2:4, drop = FALSE] / s[, 1]
  }
  error_medio <- function(t) c(A = mean(abs(t[, 2] - t[, 1])), B = mean(abs(t[, 3] - t[, 1])))

  t0 <- tasas(seq_along(y))
  e0 <- error_medio(t0)

  # Bootstrap pareado por hogar: cada réplica remuestrea hogares con reposición y
  # toma todas sus filas; A y B se evalúan sobre la misma réplica.
  hogar     <- as.character(prueba_A$codusu)
  idx_hogar <- split(seq_along(hogar), factor(hogar, levels = sort(unique(hogar), method = "radix")))
  set.seed(semilla)
  dif_boot <- vapply(seq_len(n_boot), function(b) {
    idx_b <- unlist(idx_hogar[sample.int(length(idx_hogar), replace = TRUE)], use.names = FALSE)
    e_b   <- error_medio(tasas(idx_b))
    e_b[["B"]] - e_b[["A"]]
  }, numeric(1))
  ic95 <- quantile(dif_boot, probs = c(0.025, 0.975), names = FALSE, type = 7)

  dif    <- e0[["B"]] - e0[["A"]]
  gana_B <- dif < 0 && ic95[2] < 0

  list(
    modelo_elegido   = if (gana_B) "B" else "A",
    mae_A            = e0[["A"]],
    mae_B            = e0[["B"]],
    dif_B_menos_A    = dif,
    ic95_dif         = ic95,
    n_boot           = as.integer(n_boot),
    semilla          = semilla,
    n_test           = length(y),
    n_hogares_test   = length(idx_hogar),
    ids_test_iguales = ids_iguales,
    por_trimestre    = data.frame(
      periodo     = periodos,
      n_test      = tabulate(g, nbins = length(periodos)),
      tasa_obs    = unname(t0[, 1]),
      tasa_pred_A = unname(t0[, 2]),
      tasa_pred_B = unname(t0[, 3]),
      stringsAsFactors = FALSE
    )
  )
}
