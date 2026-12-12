# ==============================================================================
# validaciones.R
# Funciones de validación, hard stops y contract checks
# ==============================================================================
# 📌 OBJETIVO:
#    Proveer funciones de validación reutilizables para asegurar integridad
#    de datos a lo largo del pipeline. Se carga DESPUÉS de helpers.R.
#
# 📦 DEPENDENCIAS (deben estar cargadas en el script principal):
#    dplyr
#
# 📤 FUNCIONES EXPORTADAS:
#    · hard_stop()                   — stop condicional con mensaje formateado (freno; con id, registra la fila)
#    · control()                     — aviso del ciclo de controles (D-068): umbral calibrado, registra, no frena
#    · informe()                     — informe del ciclo de controles (D-068): valor sin juicio, registra
#    · soft_warn()                   — warning condicional (queda para lib/ y ensayos; ningún script de etapa lo llama desde D-068)
#    · validate_ids_unique()         — hard stop si hay IDs duplicados
#    · validate_completitud()        — reporte de NA% con warning si supera umbral
#    · contract_check()              — valida campos requeridos en objeto de contrato
#    · campo_contrato()              — un campo de un contrato, o hard stop si falta (D-054)
#    · validate_valores_esperados()  — hard stop si hay valores fuera del set esperado
#    · validate_cobertura_temporal() — verifica rango de periodo_num
# ==============================================================================


#' Hard stop condicional
#'
#' Stop con mensaje formateado si la condición no se cumple.
#'
#' @param cond Condición lógica (debe ser TRUE para continuar)
#' @param msg  Mensaje de error
#'
#' @examples
#' hard_stop(nrow(datos) > 0, "Dataset vacío")
hard_stop <- function(cond, msg, id = NULL, valor = NA, umbral = NA, metrica = NA_character_,
                      universo = NA_character_, n = NA_integer_) {
  ok <- isTRUE(cond)
  if (!is.null(id)) {
    # D-068: un freno con id deja su fila en la tabla de controles (tipo "freno").
    # Si cond es falsa frena como siempre; la fila queda con veredicto "FRENO".
    dir <- .dir_controles(parent.frame())
    .registrar_control(id, "freno", metrica, universo, valor, umbral, NA, if (ok) "OK" else "FRENO", n, dir)
    if (ok) cat(sprintf("   [OK] %s%s\n", id,
                        if (!is.na(metrica)) paste0(": ", metrica, " = ", .fmt_control(valor)) else ""))
  }
  if (!ok) {
    stop(paste0("❌ ", msg), call. = FALSE)
  }
}


# ── Ciclo de controles (D-068, 27/10/2026) ────────────────────────────────────
# Tres tipos y nada más: freno (hard_stop: invariante, frena donde se produce el
# dato), aviso (control(): métrica con umbral DIAG_* calibrado en config/parametros.R
# §12; la corrida sigue y el veredicto va a la tabla) e informe (informe(): valor
# sin juicio). Cada llamada agrega una fila a rdos/controles/controles.csv
# (DIR_CONTROLES; separador ";", UTF-8). El script lo fija el runner en REPRO_SCRIPT
# antes de cada source(); el proceso (principal / subcorrida_B / subcorrida_T5) viene
# en REPRO_PROCESO; la etiqueta de la corrida en REPRO_ETIQUETA (la fija el
# lanzador). Doctrina: docs/CICLO_CONTROLES.md; registro de cada id con su tipo,
# universo, observado y motivo: docs/METAPARAMETROS.md, "Controles de la corrida".
# Un control nunca cambia el camino de la estimación (D-061, D-066).

COLUMNAS_CONTROLES <- c("id", "tipo", "script", "proceso", "metrica", "universo", "valor",
                        "umbral", "sentido", "veredicto", "n", "etiqueta_corrida", "fecha")

# valor/umbral/n a texto: 15 dígitos significativos, sin notación científica, para que la
# comparación entre corridas (99_verificar.R) sea exacta; vectores separados por coma.
.fmt_control <- function(x) {
  if (is.null(x) || length(x) == 0) return("")
  if (all(is.na(x))) return("NA")
  if (is.numeric(x)) x <- format(x, digits = 15, trim = TRUE, scientific = FALSE)
  paste(as.character(x), collapse = ",")
}

# DIR_CONTROLES se busca desde el entorno del script que llama (el ensayo de
# equivalencia lo redirige en el entorno local del script; el runner lo deja en el global).
.dir_controles <- function(env) {
  d <- get0("DIR_CONTROLES", envir = env, inherits = TRUE, ifnotfound = NULL)
  if (is.null(d)) d <- file.path(get("RUTA_OUTPUTS", envir = globalenv()), "controles")
  d
}

.registrar_control <- function(id, tipo, metrica, universo, valor, umbral, sentido, veredicto, n, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(dir, "controles.csv")
  fila <- c(id, tipo, Sys.getenv("REPRO_SCRIPT", ""), Sys.getenv("REPRO_PROCESO", "principal"),
            metrica, universo, .fmt_control(valor), .fmt_control(umbral), sentido, veredicto,
            .fmt_control(n), Sys.getenv("REPRO_ETIQUETA", ""), format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  fila <- as.character(fila)
  fila[is.na(fila)] <- "NA"
  fila <- gsub("[;\r\n]", " ", fila)
  nuevo <- !file.exists(path)
  con <- file(path, open = "a", encoding = "UTF-8")
  on.exit(close(con))
  if (nuevo) writeLines(paste(COLUMNAS_CONTROLES, collapse = ";"), con)
  writeLines(paste(fila, collapse = ";"), con)
  invisible(path)
}


#' Aviso del ciclo de controles (D-068)
#'
#' Evalúa una métrica contra su umbral calibrado (config/parametros.R §12), imprime
#' el veredicto, registra la fila y sigue: nunca frena ni cambia nada.
#'
#' @param id       Identificador del control (tabla de docs/METAPARAMETROS.md), ej. "A-COB-THETA"
#' @param valor    Valor observado (numérico)
#' @param umbral   Umbral (un número; para "entre", c(min, max))
#' @param sentido  ">=", "<=", "==" o "entre"
#' @param metrica  Qué se mide (texto corto)
#' @param universo Sobre quiénes se mide (panel entero, ocupados, muestra de prueba...)
#' @param n        Tamaño del universo, si se conoce
#' @return invisible(TRUE) si el veredicto es OK
control <- function(id, valor, umbral, sentido = c(">=", "<=", "==", "entre"), metrica,
                    universo = NA_character_, n = NA_integer_) {
  sentido <- match.arg(sentido)
  dir <- .dir_controles(parent.frame())
  v <- suppressWarnings(as.numeric(valor))[1]
  ok <- if (is.na(v)) NA else switch(sentido,
    ">="    = v >= umbral[[1]],
    "<="    = v <= umbral[[1]],
    "=="    = isTRUE(all.equal(v, as.numeric(umbral[[1]]))),
    "entre" = v >= umbral[[1]] && v <= umbral[[2]])
  veredicto <- if (is.na(ok)) "SIN DATO" else if (ok) "OK" else "FUERA DE RANGO"
  cat(sprintf("   [%s] %s: %s = %s (%s %s)\n", veredicto, id, metrica, .fmt_control(valor),
              sentido, .fmt_control(umbral)))
  .registrar_control(id, "aviso", metrica, universo, valor, umbral, sentido, veredicto, n, dir)
  invisible(identical(veredicto, "OK"))
}


#' Informe del ciclo de controles (D-068)
#'
#' Registra un valor sin juicio (un hecho conocido del método) y lo imprime.
informe <- function(id, valor, metrica, universo = NA_character_, n = NA_integer_) {
  dir <- .dir_controles(parent.frame())
  cat(sprintf("   [i] %s: %s = %s\n", id, metrica, .fmt_control(valor)))
  .registrar_control(id, "informe", metrica, universo, valor, NA, NA, NA, n, dir)
  invisible(valor)
}


#' Silenciar un aviso ya diagnosticado (D-078)
#'
#' Evalúa expr y calla solo los avisos cuyo mensaje contiene todos los `patrones`
#' (texto fijo). Para avisos cosméticos con causa conocida y sin efecto en los
#' resultados; cualquier otro aviso sale igual.
#'
#' @param expr     Expresión a evaluar
#' @param patrones Vector de textos que el mensaje del aviso debe contener, todos
#' @return El valor de expr
silenciar_aviso <- function(expr, patrones) {
  withCallingHandlers(expr, warning = function(w) {
    m <- conditionMessage(w)
    if (all(vapply(patrones, function(p) grepl(p, m, fixed = TRUE), logical(1))))
      invokeRestart("muffleWarning")
  })
}


#' Soft warning condicional
#'
#' Warning con mensaje formateado si la condición no se cumple.
#'
#' @param cond Condición lógica
#' @param msg  Mensaje de warning
soft_warn <- function(cond, msg) {
  if (!isTRUE(cond)) {
    warning(paste0("⚠️ ", msg), call. = FALSE)
  }
}


#' Validar unicidad de IDs
#'
#' Hard stop si hay IDs duplicados en la columna especificada.
#'
#' @param df     Data frame
#' @param id_col Nombre de columna de ID (character)
#'
#' @examples
#' validate_ids_unique(datos, "id_individuo")
validate_ids_unique <- function(df, id_col) {
  if (!id_col %in% names(df)) {
    hard_stop(FALSE, paste0("Columna '", id_col, "' no existe en el dataset."))
  }

  n_dup <- sum(duplicated(df[[id_col]]))

  hard_stop(
    n_dup == 0,
    paste0("IDs duplicados en '", id_col, "': ", n_dup, " duplicados encontrados.")
  )

  cat("✅ IDs únicos en '", id_col, "': OK\n", sep = "")
}


#' Validar completitud de variables críticas
#'
#' Reporta NA% de cada variable y genera warning si alguna supera el umbral.
#'
#' @param df            Data frame
#' @param vars_criticas Vector character con nombres de columnas a chequear
#' @param umbral_warn   Umbral de NA% para warning (default: 10)
#'
#' @examples
#' validate_completitud(datos, c("seccion", "calificacion", "ingreso_real_final"))
validate_completitud <- function(df, vars_criticas, umbral_warn = 10) {
  cat("\n📊 Completitud de variables críticas:\n")

  for (v in vars_criticas) {
    if (!v %in% names(df)) {
      cat(sprintf("   %-35s: 🛑 FALTA EN DATASET\n", v))
      next
    }

    n_nas   <- sum(is.na(df[[v]]))
    pct_ok  <- round(100 * (1 - n_nas / nrow(df)), 1)
    pct_na  <- 100 - pct_ok
    simbolo <- if (pct_na > umbral_warn) "⚠️" else "✅"

    cat(sprintf("   %s %-35s: %5.1f%% completo (%s NAs)\n",
                simbolo, v, pct_ok, format(n_nas, big.mark = ".", decimal.mark = ",")))

    if (pct_na > umbral_warn) {
      warning(paste0("Variable '", v, "' tiene ", pct_na,
                     "% NAs (umbral: ", umbral_warn, "%)"),
              call. = FALSE)
    }
  }
  cat("\n")
}


#' Validar estructura de un objeto de contrato
#'
#' Hard stop si el contrato (lista) no tiene todos los campos requeridos.
#'
#' @param contrato        Lista (objeto de contrato)
#' @param required_fields Vector character con campos obligatorios
#' @param contract_name   Nombre del contrato (para mensajes)
#'
#' @examples
#' contract_check(contrato_03b, c("timestamp", "N_total", "vars_M"), "contrato_03b")
contract_check <- function(contrato, required_fields, contract_name = "contrato") {
  missing <- setdiff(required_fields, names(contrato))

  if (length(missing) > 0) {
    hard_stop(
      FALSE,
      paste0("Contrato '", contract_name, "' incompleto. Faltan campos: ",
             paste(missing, collapse = ", "))
    )
  }

  cat("✅ Contrato '", contract_name, "': campos requeridos OK\n", sep = "")
}


#' Leer un campo obligatorio de un contrato
#'
#' Devuelve contrato[[campo]]; hard stop si falta, es NULL, tiene largo cero o
#' (salvo permitir_na = TRUE) es todo NA. Reemplaza los valores de respaldo
#' escritos a mano (`x %||% 10.14`) y las cadenas de nombres alternativos: un
#' reporte no puede imprimir un número que no calculó ninguna etapa (D-046, D-054).
#'
#' @param contrato    Lista (objeto de contrato)
#' @param campo       Nombre del campo
#' @param origen      Nombre del contrato, para el mensaje
#' @param permitir_na Si TRUE, acepta un valor NA (pero no un campo ausente)
#'
#' @examples
#' val_pct_fuera <- campo_contrato(c07b, "pct_fuera_01", "e07b")
campo_contrato <- function(contrato, campo, origen = deparse(substitute(contrato)),
                           permitir_na = FALSE) {
  v <- contrato[[campo]]
  hard_stop(!is.null(v) && length(v) > 0,
            paste0("Falta el campo '", campo, "' en el contrato ", origen))
  if (!permitir_na && is.atomic(v)) {
    hard_stop(!all(is.na(v)),
              paste0("El campo '", campo, "' del contrato ", origen, " está vacío (NA)"))
  }
  v
}


#' Validar que una variable no tiene valores fuera del set esperado
#'
#' Hard stop si aparecen valores inesperados (máx. 10 mostrados en el mensaje).
#'
#' @param x                Vector a validar
#' @param valores_esperados Vector con valores permitidos
#' @param var_name          Nombre de la variable (para mensajes)
#' @param allow_na          Permitir NAs sin error (default: TRUE)
#'
#' @examples
#' validate_valores_esperados(datos$sexo, c("Varones", "Mujeres"), "sexo")
validate_valores_esperados <- function(x, valores_esperados, var_name, allow_na = TRUE) {
  x_clean     <- if (allow_na) na.omit(x) else x
  x_unique    <- unique(as.character(x_clean))
  inesperados <- setdiff(x_unique, valores_esperados)

  if (length(inesperados) > 0) {
    hard_stop(
      FALSE,
      paste0("Variable '", var_name, "' tiene valores inesperados: ",
             paste(head(inesperados, 10), collapse = ", "),
             ifelse(length(inesperados) > 10, " ...", ""))
    )
  }

  cat("✅ Variable '", var_name, "': valores esperados OK\n", sep = "")
}


#' Validar cobertura temporal del panel
#'
#' Hard stop si el rango de periodo_num no coincide con el esperado.
#' Usada al final de cada script de datos base para garantizar integridad.
#'
#' @param df                    Data frame con columna periodo_num
#' @param periodo_min_esperado  Entero con periodo mínimo esperado (ej: 20164)
#' @param periodo_max_esperado  Entero con periodo máximo esperado (ej: 20252)
#'
#' @examples
#' validate_cobertura_temporal(datos, PERIODO_INI, PERIODO_FIN)
validate_cobertura_temporal <- function(df, periodo_min_esperado, periodo_max_esperado) {
  if (!"periodo_num" %in% names(df)) {
    hard_stop(FALSE, "Dataset no tiene columna 'periodo_num'.")
  }

  periodo_min_obs <- min(df$periodo_num, na.rm = TRUE)
  periodo_max_obs <- max(df$periodo_num, na.rm = TRUE)

  hard_stop(
    periodo_min_obs == periodo_min_esperado,
    paste0("Periodo mínimo observado (", periodo_min_obs,
           ") != esperado (", periodo_min_esperado, ")")
  )

  hard_stop(
    periodo_max_obs == periodo_max_esperado,
    paste0("Periodo máximo observado (", periodo_max_obs,
           ") != esperado (", periodo_max_esperado, ")")
  )

  cat("✅ Cobertura temporal OK: ", periodo_min_obs, " → ", periodo_max_obs, "\n", sep = "")
}

# ── Fin ───────────────────────────────────────────────────────────────────────
