# ==============================================================================
# comparar_contratos.R — comparador de contratos y de la tabla de controles
#
# Lo usan 99_verificar.R (corrida contra referencia/), 00_correr_todo.R (resumen de
# controles al cerrar) y docs/evidencia/refactor_D068/ensayo_equivalencia.R (un
# script tocado contra la corrida canónica o contra su versión anterior). Hasta
# D-068 el comparador vivía adentro de 99_verificar.R. No lo carga
# funciones_comunes.R: cada consumidor hace source() de este archivo.
# ==============================================================================

es_ruta_absoluta <- function(x) {
  # D-078: una columna de rutas puede traer NA (en e12d, los mosaicos que no tienen PDF)
  is.character(x) && length(x) > 0 && any(!is.na(x)) && all(is.na(x) | grepl("^[A-Za-z]:[/\\\\]", x))
}

# Tolera fechas, script generador, rutas absolutas (como valores, y como nombres de un
# vector desde D-098) y la duración de la estimación
normalizar <- function(x) {
  if (is.list(x)) {
    x[["fecha"]] <- NULL; x[["fecha_generacion"]] <- NULL
    x[["timestamp"]] <- NULL; x[["fecha_creacion"]] <- NULL
    x[["script"]] <- NULL   # D-022: el repro registra su propio nombre de script
    # D-051 (2026-10-24): duración de la estimación en minutos (e06c, modelos$A/$B).
    # Mide la carga de la máquina, no un resultado: dos corridas idénticas la difieren.
    # Es el único campo de ese tipo en los 66 contratos (relevado sobre la corrida 4).
    x[["tiempo_min"]] <- NULL
    # rutas absolutas (path_*, input, output...): cada proyecto guarda las suyas
    # 1/12/2026: por posición y, en un data.table, con with = FALSE. Con una máscara lógica,
    # `[<-.data.table` la toma como índice de FILAS y frena cuando el número de columnas no es el de
    # filas: pasó con la primera tabla así en un contrato (e13e, D-103) al verificar contra la
    # referencia de V9. Lo que se saca es lo mismo de antes; solo cambia cómo se saca.
    rutas <- which(vapply(x, es_ruta_absoluta, logical(1)))
    if (length(rutas)) {
      if (inherits(x, "data.table")) x <- x[, -rutas, with = FALSE] else x[rutas] <- NULL
    }
    lapply(x, normalizar)
  } else if (is.atomic(x) && length(x) > 0 && !is.null(names(x)) &&
             all(grepl("^[A-Za-z]:[/\\\\]", names(x)))) {
    # D-098 (fase 1, 24/11/2026): un vector cuyos NOMBRES son todos rutas absolutas se nombra por
    # basename(). e07q guarda md5_diccionarios = tools::md5sum(c(PATH_DIC_CAPA1, PATH_DIC_CAPA2)),
    # nombrado por la ruta absoluta: con REPRO_RUTA_DICCIONARIO los valores son los mismos y solo
    # cambia la carpeta de los nombres. Es el único campo de ese tipo en los contratos de rdos/
    # (relevado sobre la corrida 10); los valores se siguen comparando.
    names(x) <- basename(names(x))
    x
  } else if (is.function(x)) {
    # D-051 (2026-10-24): una función se compara por su código, no por su entorno. e06e
    # guarda en tabla_comparativa las reglas `ok` como funciones, y cada una arrastra el
    # entorno del script (116 objetos, entre ellos su hora de arranque): dos corridas
    # idénticas difieren ahí. Verificado sobre la corrida 5: con las funciones comparadas
    # por su código, e06e es idéntico a la referencia.
    paste(deparse(x), collapse = "\n")
  } else x
}

# Campos presentes en `nuevo` y ausentes en `ref` (recursivo, por nombre): se listan y
# se sacan de la comparación. D-068: una tanda neutra puede AGREGAR campos a un
# contrato (p. ej. cobertura_por_condicion en e06c), nunca cambiar los que había.
podar_campos_nuevos <- function(ref, nuevo, ruta = "") {
  nuevos <- character(0)
  if (is.list(ref) && is.list(nuevo) && !is.null(names(nuevo)) && !is.null(names(ref))) {
    extra <- setdiff(names(nuevo), names(ref))
    extra <- extra[nzchar(extra)]
    if (length(extra)) {
      nuevos <- paste0(ruta, extra)
      nuevo[extra] <- NULL
    }
    for (nm in intersect(names(nuevo), names(ref))) {
      if (!nzchar(nm)) next
      r <- podar_campos_nuevos(ref[[nm]], nuevo[[nm]], paste0(ruta, nm, "$"))
      if (length(r$nuevos)) {
        nuevo[[nm]] <- r$nuevo
        nuevos <- c(nuevos, r$nuevos)
      }
    }
  }
  list(nuevo = nuevo, nuevos = nuevos)
}

comparar_objetos <- function(ref, nuevo, tolerancia = 1e-12) {
  ref   <- normalizar(ref)
  nuevo <- normalizar(nuevo)
  p   <- podar_campos_nuevos(ref, nuevo)
  cmp <- all.equal(ref, p$nuevo, tolerance = tolerancia)
  list(ok = isTRUE(cmp), detalle = if (isTRUE(cmp)) character(0) else cmp, campos_nuevos = p$nuevos)
}

# Interfaz de 99_verificar.R: "OK", "OK (campos nuevos: ...)", "FALTA" o el detalle
comparar <- function(path_ref, path_nuevo) {
  if (!file.exists(path_nuevo)) return("FALTA")
  r <- comparar_objetos(readRDS(path_ref), readRDS(path_nuevo))
  if (!r$ok) return(r$detalle)
  if (length(r$campos_nuevos)) paste0("OK (campos nuevos: ", paste(r$campos_nuevos, collapse = ", "), ")") else "OK"
}

# ── Tabla de controles (D-068) ────────────────────────────────────────────────

# rdos/controles/controles.csv: separador ";", UTF-8, todo como texto (los "NA" son
# literales). La escribe .registrar_control() de lib/validaciones.R.
leer_controles <- function(path) {
  if (!file.exists(path)) return(NULL)
  read.table(path, sep = ";", header = TRUE, quote = "", comment.char = "",
             stringsAsFactors = FALSE, colClasses = "character", na.strings = character(0),
             fileEncoding = "UTF-8", strip.white = FALSE)
}

# Compara dos tablas de controles sin fecha ni etiqueta_corrida, por clave
# (id, script, proceso, metrica) y orden de aparición dentro de la clave. Columnas
# por tipo: aviso → valor, umbral, sentido, veredicto, n; informe → valor, n;
# freno → veredicto, umbral (su valor suele ser de máquina: RAM libre, una
# diferencia numérica de verosimilitud). Los ids de máquina (I-MAQUINA) no se
# comparan. Números con tolerancia relativa 1e-12; el resto, idénticos.
comparar_controles <- function(path_ref, path_nuevo, tolerancia = 1e-12, excluir = "I-MAQUINA") {
  a <- leer_controles(path_ref); b <- leer_controles(path_nuevo)
  if (is.null(a)) return(list(estado = "SIN_REFERENCIA"))
  if (is.null(b)) return(list(estado = "FALTA"))
  a <- a[!a$id %in% excluir, , drop = FALSE]; b <- b[!b$id %in% excluir, , drop = FALSE]
  clave <- function(d) paste(d$id, d$script, d$proceso, d$metrica, sep = " | ")
  a$clave <- clave(a); b$clave <- clave(b)
  a$k <- ave(seq_len(nrow(a)), a$clave, FUN = seq_along)
  b$k <- ave(seq_len(nrow(b)), b$clave, FUN = seq_along)
  a$cl <- paste(a$clave, a$k); b$cl <- paste(b$clave, b$k)
  faltan  <- setdiff(a$cl, b$cl)
  sobran  <- setdiff(b$cl, a$cl)
  comunes <- intersect(a$cl, b$cl)
  igual <- function(x, y) {
    nx <- suppressWarnings(as.numeric(x)); ny <- suppressWarnings(as.numeric(y))
    if (!is.na(nx) && !is.na(ny)) return(abs(nx - ny) <= tolerancia * max(1, abs(nx)))
    identical(x, y)
  }
  dif <- character(0)
  for (cl in comunes) {
    ra <- a[a$cl == cl, , drop = FALSE][1, ]; rb <- b[b$cl == cl, , drop = FALSE][1, ]
    if (!identical(ra$tipo, rb$tipo)) { dif <- c(dif, paste0(cl, ": tipo ", ra$tipo, " -> ", rb$tipo)); next }
    cols <- switch(ra$tipo,
                   aviso   = c("valor", "umbral", "sentido", "veredicto", "n"),
                   informe = c("valor", "n"),
                   freno   = c("veredicto", "umbral"),
                   c("valor", "veredicto"))
    for (cc in cols) {
      va <- ra[[cc]]; vb <- rb[[cc]]
      es_vector <- grepl(",", va, fixed = TRUE) || grepl(",", vb, fixed = TRUE)   # umbral de "entre"
      if (if (es_vector) !identical(va, vb) else !igual(va, vb))
        dif <- c(dif, paste0(cl, ": ", cc, " ", va, " -> ", vb))
    }
  }
  list(estado = if (!length(faltan) && !length(sobran) && !length(dif)) "OK" else "DIFF",
       n_ref = nrow(a), n_nuevo = nrow(b), faltan = faltan, sobran = sobran, diferencias = dif)
}

# ── Fin ───────────────────────────────────────────────────────────────────────
