# ==============================================================================
# particion.R
# Partición entrenamiento/prueba del LASSO y del post-LASSO (D-082)
# ==============================================================================
# 📌 OBJETIVO:
#    Una sola función para el sorteo 80/20 de los seis scripts que corre el test
#    prerregistrado de partición por hogar (e07a/b/f/g/k/l), y las piezas con que
#    e07s lo lee.
#    · "observacion" (canónica): el texto que estaba escrito en los seis scripts,
#      literal. Mismos índices y mismo .Random.seed, bit a bit (T1 y T6 de D-082).
#    · "hogar" (01_subcorrida_H.R): ningún codusu queda partido entre entrenamiento
#      y prueba en los trimestres de la ventana. Estratos por la composición del
#      hogar en la ventana (todo formal, todo informal, mixto, en ese orden); en cada
#      uno, floor(prop · n) hogares a entrenamiento. Depende solo de {(codusu, y)} y
#      de la semilla: no del orden de las filas, de la configuración regional, de θ
#      ni de la familia, así que sale igual en los seis scripts y en A y B.
#    Las otras 8 copias del sorteo (e07c/d/h/i/m/n, e09e, e12b) no la usan todavía;
#    la guarda de config/parametros.R §5 les impide correr con la partición por hogar.
#    Prueba: docs/evidencia/particion_D082/test_particion_D082.R (T1).
#
# 📤 FUNCIONES EXPORTADAS:
#    · particion_80_20()      — índices de entrenamiento (rama observación u hogar)
#    · particion_hogares()    — estrato de cada hogar en la ventana
#    · particion_huella()     — sha256 de los codusu de prueba (PARTICION_H_HUELLA, §12)
#    · auc_rangos()           — AUC sin ponderar, por rangos (Mann-Whitney)
#    · bootstrap_hogar()      — réplicas de un estadístico remuestreando hogares enteros
#    · estado_materialidad()  — material / inmaterial / no concluyente (U2 de D-082)
#
# 📦 DEPENDENCIAS: hard_stop() y .dir_controles() (validaciones.R); digest (rama hogar)
# ==============================================================================

PARTICION_ESTRATOS <- c("formal", "informal", "mixto")   # orden fijo del sorteo por hogar (D-082)


#' Estrato de cada hogar en la ventana
#'
#' @param y      Formalidad 0/1 de cada fila
#' @param codusu Hogar de cada fila
#' @return data.frame con un hogar por fila, en orden "radix" (no depende de la
#'   configuración regional): codusu, n (filas), estrato (formal si todas sus filas
#'   valen 1, informal si todas valen 0, mixto si no)
particion_hogares <- function(y, codusu) {
  cod  <- as.character(codusu)
  cods <- sort(unique(cod), method = "radix")
  g    <- match(cod, cods)
  n    <- tabulate(g, nbins = length(cods))
  s    <- vapply(split(as.integer(y), factor(g, levels = seq_along(cods))), sum, integer(1))
  data.frame(codusu  = cods,
             n       = n,
             estrato = ifelse(s == n, "formal", ifelse(s == 0L, "informal", "mixto")),
             stringsAsFactors = FALSE, row.names = NULL)
}


#' Huella de una partición por hogar
#'
#' sha256 de los codusu de prueba, únicos y ordenados en "radix", unidos por saltos de
#' línea. Es lo que queda fijado en PARTICION_H_HUELLA (§12) antes de correr.
particion_huella <- function(codusu_test) {
  cods <- sort(unique(as.character(codusu_test)), method = "radix")
  digest::digest(paste(cods, collapse = "\n"), algo = "sha256", serialize = FALSE)
}


#' Partición entrenamiento/prueba 80/20
#'
#' @param y               Formalidad 0/1 de cada fila del universo de entrenamiento
#' @param codusu          Hogar de cada fila (solo lo usa la rama hogar)
#' @param unidad          "observacion" (canónica) u "hogar" (PARTICION_UNIDAD, §5)
#' @param prop            Proporción a entrenamiento (LASSO_PROP_ENTRENAMIENTO)
#' @param semilla         SEED_GLOBAL
#' @param huella_esperada PARTICION_H_HUELLA (§12); NULL solo en el preflight (T3), que la calcula
#' @param n_test_esperado PARTICION_H_N_TEST (§12)
#' @return Índices de las filas de entrenamiento (el resto es la prueba)
particion_80_20 <- function(y, codusu, unidad, prop, semilla, huella_esperada, n_test_esperado) {
  hard_stop(length(unidad) == 1L && unidad %in% c("observacion", "hogar"),
            paste0("particion_80_20: unidad desconocida '", paste(unidad, collapse = ","), "'"))

  if (unidad == "observacion") {
    # Texto literal de los seis scripts hasta D-082: la corrida canónica depende de estos
    # índices y del estado del generador que dejan. Sin frenos ni filas de controles.
    set.seed(semilla)
    idx_train <- c(
      sample(which(y == 1),
             floor(prop * sum(y == 1))),
      sample(which(y == 0),
             floor(prop * sum(y == 0)))
    )
    return(idx_train)
  }

  # ── Rama hogar ──
  # hard_stop() con id busca DIR_CONTROLES desde su entorno de llamada: se toma el del
  # script que llama (el ensayo de equivalencia lo desvía en el entorno del script).
  DIR_CONTROLES <- .dir_controles(parent.frame())
  cod <- as.character(codusu)
  hard_stop(length(cod) == length(y) && !anyNA(cod) && all(y %in% c(0, 1)),
            "particion_80_20 (hogar): codusu con NA, de otro largo que y, o y fuera de 0/1")

  hog <- particion_hogares(y, cod)
  set.seed(semilla)
  tr <- unlist(lapply(PARTICION_ESTRATOS, function(e) {
    cs <- hog$codusu[hog$estrato == e]
    cs[sample.int(length(cs), floor(prop * length(cs)))]
  }), use.names = FALSE)
  en_train  <- cod %in% tr
  idx_train <- which(en_train)

  hard_stop(!any(cod[!en_train] %in% cod[en_train]),
            "particion_80_20 (hogar): hay hogares con filas en entrenamiento y en prueba")

  if (!is.null(huella_esperada)) {
    huella <- particion_huella(cod[!en_train])
    n_test <- sum(!en_train)
    hard_stop(identical(huella, huella_esperada) && identical(as.integer(n_test), as.integer(n_test_esperado)),
              paste0("particion_80_20 (hogar): la partición no es la registrada en §12 (huella ", huella,
                     ", n de prueba ", n_test, "; registradas ", huella_esperada, ", ", n_test_esperado, ")"),
              id = "F-PART-HUELLA", valor = paste(huella, n_test), umbral = paste(huella_esperada, n_test_esperado),
              metrica = "huella sha256 de los codusu de prueba y n de prueba",
              universo = "universo de entrenamiento (ocupados con formalidad observada en la ventana)",
              n = length(cod))
  }
  idx_train
}


#' AUC sin ponderar, por rangos (Mann-Whitney)
#'
#' Probabilidad de que una fila con y = 1 tenga mayor predicción que una con y = 0
#' (empates a la mitad). Es lo que calcula pROC sobre la prueba (los contratos
#' citan ese AUC, sin ponderar), sin construir la curva.
auc_rangos <- function(y, p) {
  y <- as.numeric(y)
  hard_stop(length(y) == length(p) && all(y %in% c(0, 1)) && all(is.finite(p)),
            "auc_rangos: y fuera de 0/1, largos distintos o predicciones no finitas")
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  hard_stop(n1 > 0 && n0 > 0, "auc_rangos: hace falta al menos una fila de cada clase")
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * n0)
}


#' Bootstrap por hogar
#'
#' Cada réplica remuestrea hogares con reposición y toma todas sus filas, como
#' criterio_theta() (lib/criterio_theta.R): mismo orden de hogares ("radix") y misma
#' secuencia de sorteos para la misma semilla y los mismos hogares.
#'
#' @param hogar       codusu de cada fila
#' @param estadistico function(idx) que devuelve un vector numérico con nombres
#' @return Matriz n_boot × estadísticos
bootstrap_hogar <- function(hogar, estadistico, n_boot, semilla) {
  hog       <- as.character(hogar)
  idx_hogar <- split(seq_along(hog), factor(hog, levels = sort(unique(hog), method = "radix")))
  plantilla <- estadistico(seq_along(hog))
  set.seed(semilla)
  res <- vapply(seq_len(n_boot), function(b) {
    estadistico(unlist(idx_hogar[sample.int(length(idx_hogar), replace = TRUE)], use.names = FALSE))
  }, plantilla)
  matrix(as.vector(res), nrow = n_boot, byrow = TRUE, dimnames = list(NULL, names(plantilla)))
}


#' Estado de una diferencia frente a un umbral de materialidad (U2 de D-082)
#'
#' Material si delta >= umbral y delta - z·ee > 0; inmaterial si delta + z·ee < umbral;
#' no concluyente en el resto (TOST unilateral con el z de §12).
estado_materialidad <- function(delta, ee, umbral, z) {
  hard_stop(is.finite(delta) && is.finite(ee) && ee >= 0,
            "estado_materialidad: delta o error estándar no finitos")
  if (delta >= umbral && delta - z * ee > 0) "material"
  else if (delta + z * ee < umbral) "inmaterial"
  else "no concluyente"
}

# ── Fin ───────────────────────────────────────────────────────────────────────
