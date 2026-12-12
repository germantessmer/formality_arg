# 🌟 e13b_disponibilidad_variables.R 🌟 ####
# Disponibilidad histórica de las 319 variables de la EPH y constancia de la
# republicación del INDEC (D-096, ronda de referís; reprogramado el 1/12/2026 para el vintage D-098)
#
# OBJETIVO: para cada una de las 319 variables de la EPH del recorrido de e07q (capa 0:
#   origin == "original" en el diccionario de capa 1), el primer y el último trimestre
#   con dato entre el primero y el último del panel (TRIMESTRES_PANEL, 2016_T4 a 2025_T4), de dos maneras:
#   (a) existencia: la columna está en la base del trimestre (la métrica de D-096);
#   (b) contenido: la columna está y tiene al menos una celda no vacía (ni NA, ni "",
#       ni "NA"; cualquier código cuenta como dato, también 0 o "No corresponde"); complemento.
#   Cuenta cuántas están en todos los trimestres históricos, en ninguno y en una parte
#   (disponibilidad parcial: la métrica de D-096), con dos definiciones de histórico:
#   - principal: los anteriores a PRIMER_TRIMESTRE_REDISENO (28 con D-098: 2016_T4 a 2023_T3),
#     donde la serie usa el modelo con la regla A (D-098, D-108);
#   - secundaria (*_antes_ventana): los anteriores a la ventana de entrenamiento (32: 2016_T4 a
#     2024_T3), la de D-096 con el vintage D-087. Con el D-098 da como parciales las 77 variables
#     del rediseño, que la capa 2 trae en 2023_T4 a 2024_T3 por la republicación: es un artefacto
#     de la definición y no se cita.
#   Reconcilia 319 − 76 (regla C1) = 243 contra las 242 disponibles en ambas metodologías.
#   Aparte, en un bloque rotulado como hecho externo, deja constancia de la republicación de
#   2023_T4 a 2024_T3 (TRIMESTRES_PREVIOS) con el cuestionario rediseñado: fechas de los zips,
#   columnas de los archivos, variables del rediseño con dato y cuánto de eso trae la capa 2
#   vigente, que con el vintage D-098 ya incorpora la republicación.
#   Etapa terminal: no modifica e07q ni ningún otro contrato.
#
# FUENTES: todo sale de insumos congelados del proyecto, con su SHA-256 verificado contra
#   MANIFEST.md, y de los productos de e07q. La parte de las 319 lee insumos/capa2
#   (vintage D-098) y el diccionario de capa 1: la capa 2 conserva las variables de la EPH
#   con el nombre del diccionario (columna `name`), así que la correspondencia con el
#   código del INDEC (`original_var`) sale del diccionario, como en e07q. La republicación
#   lee insumos/indec: la copia del manifiesto de descargas de eph_full del 23/11/2026 y la
#   tabla de columnas de los cuatro trimestres republicados, que generó
#   docs/evidencia/ronda_referis_D096/generar_insumo_republicacion.py. No entra en ninguna
#   cifra de las 319.
#
# INPUTS:
#   MANIFEST.md                                        (SHA-256 de los insumos)
#   insumos/capa2/EPH<trimestre>.RData                 (37 trimestres, uno por vez)
#   insumos/diccionario/eph_dict_capa1__variables.csv  (código del INDEC y base)
#   insumos/indec/MANIFEST_INDEC_20261123.csv          (fechas de los zips, columnas, filas)
#   insumos/indec/republicacion_columnas_2023T4_2024T3.csv (celdas no vacías por columna)
#   DIR_CONTRATOS/e07q_contrato_recorrido.rds          (n_eph, n_eph_ambas, por_regla)
#   DIR_DATOS/e07q_inventario_variables.csv            (las 319 y su regla)
#
# OUTPUTS (sin fecha: dos pasadas dan el mismo archivo):
#   DIR_CONTRATOS/e13b_contrato_disponibilidad.rds
#   DIR_DATOS/e13b_disponibilidad_variables.csv        (una fila por variable, 319)
#
# FRENOS (D-068, registrados en docs/METAPARAMETROS.md):
#   F-13B-HIST       el histórico son 28 trimestres, ninguno observado; antes de la ventana, 32 = histórico + previos
#   F-13B-SHA        los insumos leídos tienen el SHA-256 de MANIFEST.md y la sección de capa 2 es la del vintage D-098
#   F-13B-UNIVERSO   las 319 del inventario de e07q son las originales del diccionario y cuentan lo que dice su contrato
#   F-13B-CONTEOS    las clases (todos, ninguno, parcial) suman las 319 en cada criterio y definición
#   F-13B-RECONCILIA 319 − C1 = las de ambas metodologías + las del rediseño fuera de C1
#   F-13B-INDEC      el manifiesto del INDEC tiene una fila por archivo y trimestre, ningún histórico tiene el esquema
#                    del rediseño, la tabla de columnas cubre exactamente los republicados y coincide con el manifiesto,
#                    y los republicados son TRIMESTRES_PREVIOS (la condición de la fila con id)
# Solo corre con la especificación canónica: REPRO_RUTA_BASES a otro vintage, REPRO_PRIMER_REDISENO o la ventana
# T5 en el proceso principal lo frenan (F-13B-SHA o F-13B-HIST), a propósito.
# INFORME: I-13B-DISPONIBILIDAD (conteos en las dos definiciones, contenido y si las «ninguno» son las del rediseño).
#
# TIEMPO ESTIMADO: ~3 minutos, pico de 1 a 1,5 GB (37 bases de capa 2, 605 MB en disco, una por vez).

# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages(library(digest))

# 🔧 Configuración -------------------------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

t_inicio <- proc.time()
cat("===================================================================\n")
cat("e13b — DISPONIBILIDAD HISTÓRICA DE LAS 319 VARIABLES (D-096)\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

# Salidas (desde DIR_*; el ensayo en sandbox las desvía con REPRO_RUTA_OUTPUTS)
PATH_13B_CONTRATO       <- file.path(DIR_CONTRATOS, "e13b_contrato_disponibilidad.rds")
PATH_13B_DISPONIBILIDAD <- file.path(DIR_DATOS,     "e13b_disponibilidad_variables.csv")

# Insumos del proyecto (los de insumos/indec, congelados el 23/11/2026 por D-096)
PATH_13B_MANIFEST       <- file.path(RUTA_PROYECTO, "MANIFEST.md")
PATH_13B_MANIFEST_INDEC <- file.path(RUTA_PROYECTO, "insumos", "indec", "MANIFEST_INDEC_20261123.csv")
PATH_13B_REPUBLICACION  <- file.path(RUTA_PROYECTO, "insumos", "indec", "republicacion_columnas_2023T4_2024T3.csv")

# Vintage de la capa 2 que se lee (sección «insumos\capa2\» de MANIFEST.md; F-13B-SHA lo ata a sus hashes)
VINTAGE_13B <- "D-098"

# Criterio de la métrica (texto que va al contrato; precedente de IMPLEMENTACION.md l. 683: el texto del
# criterio vive en el script, como CRITERIO_13B desde el 23/11)
CRITERIO_13B <- paste(
  "La métrica de D-096 es la existencia de la columna en los trimestres históricos (los anteriores al",
  "rediseño). El contenido sobre capa 2 mezcla los vacíos del INDEC con recodificaciones de la capa 2;",
  "se informa como complemento.")

# Diferencias conocidas del contenido sobre capa 2 contra los crudos del INDEC, en los trimestres históricos.
# Se verificaron el 23/11/2026 contra los crudos sobre el vintage D-087 y valen para el D-098 en el histórico: el
# comparador de D-098 (docs/evidencia/vintage_D098/comparacion_20261123_2044, INFORME C3 a) da 0 celdas distintas
# entre los dos vintages en 2016_T4 a 2023_T3, estas cuatro columnas son iguales en los 37 trimestres
# (c2_columnas_consumidas_por_trimestre.csv) y el INDEC no republicó esos crudos. Revisado el 1/12/2026: sale la
# fila de estabilidad_trabajo_desocupado, que hablaba de 2023_T4 a 2024_T3 (fuera del histórico) y que con el
# D-098 cambia (hasta 3,1 % de celdas distintas, «A EXPLICAR» en el mismo INFORME); la de ingreso_menores ya no
# cuenta trimestres a mano (los trae vacias_en_historico).
DIFERENCIAS_CONTENIDO_13B <- data.frame(
  variable = c("mas_500", "otro_lugar_nacimiento", "otro_lugar_residencia", "ingreso_menores"),
  motivo = c(
    "El INDEC la publicó vacía en 2020_T1 y 2020_T2; la capa 2 la imputa desde el aglomerado: en capa 2 no es parcial",
    "En 2016_T4 el crudo trae códigos alfabéticos (BUE, SAN, ...) y capa 2 los deja en NA: parcial solo en capa 2",
    "En 2016_T4 el crudo trae códigos alfabéticos (BUE, SAN, ...) y capa 2 los deja en NA: parcial solo en capa 2",
    "En los trimestres en que capa 2 la deja vacía (vacias_en_historico), el crudo trae 0 en todas las filas y capa 2 pasa el 0 a NA: parcial solo en capa 2"),
  stringsAsFactors = FALSE)
FECHA_VERIFICACION_DIFERENCIAS_13B <- "2026-11-23"
VIGENCIA_DIFERENCIAS_13B <- paste(
  "Verificadas el 23/11/2026 contra los crudos del INDEC sobre el vintage D-087; valen para el D-098 en los",
  "trimestres históricos porque el comparador de D-098 da 0 celdas distintas en 2016_T4 a 2023_T3 y esos",
  "crudos no se republicaron. Revisadas el 1/12/2026: se retiró la fila de estabilidad_trabajo_desocupado",
  "(2023_T4 a 2024_T3, fuera del histórico; con D-098 «A EXPLICAR»). No cubren la definición antes_ventana.")

# Trimestres: el panel, el histórico (principal) y los anteriores a la ventana (secundario)
e13b_trimestres    <- TRIMESTRES_PANEL
e13b_hist          <- TRIMESTRES_PANEL[TRIMESTRES_PANEL < PRIMER_TRIMESTRE_REDISENO]
e13b_antes_ventana <- TRIMESTRES_PANEL[TRIMESTRES_PANEL < min(TRIMESTRES_FORMALIDAD)]
hard_stop(length(e13b_hist) == 28 && !any(e13b_hist %in% TRIMESTRES_OBSERVADOS) &&
            length(e13b_antes_ventana) == 32 && identical(e13b_antes_ventana, c(e13b_hist, TRIMESTRES_PREVIOS)),
          paste0("El histórico de D-096 tiene que ser de 28 trimestres sin observados (D-098) y los anteriores a la ",
                 "ventana, 32 = histórico + TRIMESTRES_PREVIOS: hay ", length(e13b_hist), " y ", length(e13b_antes_ventana)),
          id = "F-13B-HIST", metrica = "trimestres del histórico y de antes de la ventana",
          valor = c(length(e13b_hist), length(e13b_antes_ventana)), umbral = c(28, 32), n = length(TRIMESTRES_PANEL))
DEFINICION_HISTORICO_13B <- sprintf(paste(
  "Histórico: los %d trimestres del panel anteriores a PRIMER_TRIMESTRE_REDISENO (%s a %s), donde la serie usa",
  "el modelo con la regla A (D-098, D-108)."), length(e13b_hist), e13b_hist[1], tail(e13b_hist, 1))
DEFINICION_ANTES_VENTANA_13B <- sprintf(paste(
  "Antes de la ventana (secundaria): los %d trimestres anteriores a la ventana de entrenamiento (%s a %s), la",
  "definición de D-096 con el vintage D-087. Con el D-098 marca como parciales las variables del rediseño, que",
  "la capa 2 trae en %s a %s por la republicación del INDEC: artefacto de la definición, no se cita."),
  length(e13b_antes_ventana), e13b_antes_ventana[1], tail(e13b_antes_ventana, 1),
  TRIMESTRES_PREVIOS[1], tail(TRIMESTRES_PREVIOS, 1))
e13b_archivos <- file.path(RUTA_BASES, sprintf("EPH%s.RData", e13b_trimestres))

for (f in c(PATH_13B_MANIFEST, PATH_DIC_CAPA1, PATH_07Q_CONTRATO, PATH_07Q_INVENTARIO,
            PATH_13B_MANIFEST_INDEC, PATH_13B_REPUBLICACION, e13b_archivos)) {
  hard_stop(file.exists(f), paste("Falta el insumo:", f))
}
cat(sprintf("   %d trimestres (%s a %s); %d históricos (%s a %s); %d antes de la ventana (hasta %s)\n",
            length(e13b_trimestres), e13b_trimestres[1], tail(e13b_trimestres, 1),
            length(e13b_hist), e13b_hist[1], tail(e13b_hist, 1),
            length(e13b_antes_ventana), tail(e13b_antes_ventana, 1)))


# 🪫 1. Integridad de los insumos congelados -------------------------------------
# Cada archivo de insumos/ que se lee tiene que tener el SHA-256 de MANIFEST.md, en la
# sección de su carpeta. Un insumo distinto del congelado frena la corrida.
cat("── 1. Integridad (SHA-256 contra MANIFEST.md) ──────────────────────\n")

sha_manifest <- function(lineas, seccion) {
  i <- grep(paste0("^## ", seccion), lineas)
  hard_stop(length(i) == 1, paste("MANIFEST.md: no hay una sola sección", seccion))
  fin <- grep("^## ", lineas)
  fin <- c(fin[fin > i], length(lineas) + 1L)[1]
  filas <- lineas[(i + 1L):(fin - 1L)]
  pat <- "^\\| *([^ |]+) *\\|.*\\| *([0-9A-Fa-f]{64}) *\\|\\s*$"
  filas <- filas[grepl(pat, filas)]
  setNames(toupper(sub(pat, "\\2", filas)), sub(pat, "\\1", filas))
}
manifest <- readLines(PATH_13B_MANIFEST, encoding = "UTF-8", warn = FALSE)
sha_capa2 <- sha_manifest(manifest, "insumos\\\\capa2\\\\ ")
sha_dic   <- sha_manifest(manifest, "insumos\\\\diccionario\\\\ ")
sha_indec <- sha_manifest(manifest, "insumos\\\\indec\\\\ ")
# La sección de capa 2 tiene que ser la del vintage VINTAGE_13B: entra en la condición de F-13B-SHA (su registro lo dice)
vintage_ok_13b <- length(grep(paste0("^## insumos\\\\capa2\\\\ .*vintage ", VINTAGE_13B), manifest)) == 1

rutas_sha <- c(e13b_archivos, PATH_DIC_CAPA1, PATH_13B_MANIFEST_INDEC, PATH_13B_REPUBLICACION)
sha_esp   <- c(unname(sha_capa2[basename(e13b_archivos)]), unname(sha_dic[basename(PATH_DIC_CAPA1)]),
               unname(sha_indec[basename(c(PATH_13B_MANIFEST_INDEC, PATH_13B_REPUBLICACION))]))
sha_leidos <- setNames(toupper(vapply(rutas_sha, function(f) digest::digest(file = f, algo = "sha256"), "")),
                       basename(rutas_sha))
sha_ok <- !is.na(sha_esp) & sha_leidos == sha_esp
hard_stop(all(sha_ok) && vintage_ok_13b,
          paste0(if (!vintage_ok_13b) paste("La sección insumos\\capa2\\ de MANIFEST.md no es la del vintage", VINTAGE_13B, "| ") else "",
                 "Sin SHA-256 en MANIFEST.md o distinto del de MANIFEST.md: ",
                 paste(basename(rutas_sha)[!sha_ok], collapse = ", ")),
          id = "F-13B-SHA",
          metrica = paste("insumos con SHA-256 igual a MANIFEST.md y sección de capa 2 del vintage", VINTAGE_13B, "(1 = sí)"),
          valor = c(sum(sha_ok), as.integer(vintage_ok_13b)), umbral = c(length(rutas_sha), 1L), n = length(rutas_sha))
cat(sprintf("   %d archivos de capa 2 (vintage %s), el diccionario de capa 1 y los 2 de insumos/indec: SHA-256 igual a MANIFEST.md\n",
            length(e13b_archivos), VINTAGE_13B))


# 🪫 2. Universo: las 319 variables de la EPH del recorrido de e07q -----------------
cat("── 2. Universo (recorrido de e07q) ─────────────────────────────────\n")

c07q <- readRDS(PATH_07Q_CONTRATO)
inv  <- read.csv(PATH_07Q_INVENTARIO, fileEncoding = "UTF-8", stringsAsFactors = FALSE,
                 na.strings = character(0))
d1   <- read.csv(PATH_DIC_CAPA1, fileEncoding = "UTF-8", stringsAsFactors = FALSE)
for (k in c("n_eph", "n_eph_ambas", "n_eph_solo_rediseno", "por_regla")) {
  hard_stop(!is.null(c07q[[k]]), paste("Falta el campo", k, "en el contrato de e07q"))
}
hard_stop("C1" %in% names(c07q$por_regla), "El contrato de e07q no cuenta la regla C1")

inv <- inv[inv$origen == "EPH original", ]
orig <- d1[d1$origin == "original", ]
chk_universo <- c(
  "el inventario de e07q cuenta lo que dice su contrato" = nrow(inv) == c07q$n_eph,
  "sin variables repetidas en el inventario"             = !anyDuplicated(inv$variable),
  "las del inventario son las originales del diccionario de capa 1" = setequal(inv$variable, orig$name),
  "inventario y contrato cuentan lo mismo de las solo del rediseño" =
    sum(inv$metodologia == "solo rediseño") == c07q$n_eph_solo_rediseno)
hard_stop(all(chk_universo), paste("Universo de e07q:", paste(names(chk_universo)[!chk_universo], collapse = "; "), "NO se cumple"),
          id = "F-13B-UNIVERSO", metrica = "chequeos del universo de e07q que se cumplen", valor = sum(chk_universo),
          umbral = length(chk_universo), n = nrow(inv))

# Orden del diccionario; código del INDEC y base desde el diccionario (como e07q)
i_inv <- match(orig$name, inv$variable)
tabla <- data.frame(variable     = orig$name,
                    codigo_indec = orig$original_var,
                    base         = orig$base,
                    metodologia  = inv$metodologia[i_inv],
                    regla_e07q   = inv$regla[i_inv],
                    stringsAsFactors = FALSE)
n_var <- nrow(tabla)
cat(sprintf("   %d variables de la EPH (%d en ambas metodologías, %d solo del rediseño)\n",
            n_var, c07q$n_eph_ambas, c07q$n_eph_solo_rediseno))


# 🪫 3. Columnas y contenido, trimestre por trimestre ------------------------------
# Una base por vez: se cargan, se cuentan las 319 columnas y se suelta la memoria.
cat("── 3. Columnas y contenido por trimestre ───────────────────────────\n")

con_dato <- function(x) {
  if (is.numeric(x) || is.logical(x)) return(sum(!is.na(x)))
  ch <- trimws(as.character(x))
  sum(!is.na(ch) & ch != "" & ch != "NA")
}
existe    <- matrix(FALSE, n_var, length(e13b_trimestres), dimnames = list(tabla$variable, e13b_trimestres))
contenido <- existe
filas     <- setNames(integer(length(e13b_trimestres)), e13b_trimestres)
for (j in seq_along(e13b_trimestres)) {
  e  <- new.env()
  nm <- load(e13b_archivos[j], envir = e)
  hard_stop(length(nm) == 1, paste("La base", basename(e13b_archivos[j]), "no trae un solo objeto"))
  d  <- get(nm, envir = e); rm(e)
  hard_stop(is.data.frame(d), paste("La base", basename(e13b_archivos[j]), "no es un data.frame"))
  esta <- tabla$variable %in% names(d)
  existe[, j]          <- esta
  contenido[esta, j]   <- vapply(tabla$variable[esta], function(v) con_dato(d[[v]]), numeric(1)) > 0
  filas[j] <- nrow(d)
  cat(sprintf("   %s: %s filas, %d columnas | de las %d: %d existen, %d con dato\n", e13b_trimestres[j],
              format(nrow(d), big.mark = ".", decimal.mark = ","), ncol(d), n_var, sum(esta), sum(contenido[, j])))
  rm(d); invisible(gc())
}


# 🪫 4. Primer y último trimestre, y clase en las dos definiciones del histórico ---
cat("── 4. Resumen por criterio ─────────────────────────────────────────\n")

clasificar <- function(m, trims) {
  n <- rowSums(m[, trims, drop = FALSE])
  list(n = n, clase = ifelse(n == length(trims), "todos", ifelse(n == 0, "ninguno", "parcial")))
}
resumir <- function(m, pref) {
  primero <- apply(m, 1, function(r) if (any(r)) e13b_trimestres[min(which(r))] else "")
  ultimo  <- apply(m, 1, function(r) if (any(r)) e13b_trimestres[max(which(r))] else "")
  huecos  <- apply(m, 1, function(r) {
    if (!any(r)) return("")
    rango <- min(which(r)):max(which(r))
    paste(e13b_trimestres[rango][!r[rango]], collapse = " ")
  })
  h  <- clasificar(m, e13b_hist)
  av <- clasificar(m, e13b_antes_ventana)
  out <- data.frame(primero, ultimo, n_trim = rowSums(m), n_hist = h$n, clase_hist = h$clase,
                    n_antes_ventana = av$n, clase_antes_ventana = av$clase,
                    sin_dato_intermedio = huecos, stringsAsFactors = FALSE)
  names(out) <- paste0(pref, "_", names(out))
  out
}
tabla <- cbind(tabla, resumir(existe, "existencia"), resumir(contenido, "contenido"))
rownames(tabla) <- NULL

conteos <- function(clase) c(todos = sum(clase == "todos"), ninguno = sum(clase == "ninguno"),
                             parcial = sum(clase == "parcial"))
conteo_existencia    <- conteos(tabla$existencia_clase_hist)
conteo_contenido     <- conteos(tabla$contenido_clase_hist)
conteo_existencia_av <- conteos(tabla$existencia_clase_antes_ventana)
conteo_contenido_av  <- conteos(tabla$contenido_clase_antes_ventana)
sumas_conteos <- c(sum(conteo_existencia), sum(conteo_contenido), sum(conteo_existencia_av), sum(conteo_contenido_av))
hard_stop(all(sumas_conteos == n_var), "Los conteos de alguna clase no suman las variables",
          id = "F-13B-CONTEOS", metrica = "suma de todos, ninguno y parcial (existencia y contenido, histórico y antes de la ventana)",
          valor = sumas_conteos, umbral = rep(n_var, length(sumas_conteos)), n = n_var)
parciales_existencia    <- tabla$variable[tabla$existencia_clase_hist == "parcial"]
parciales_contenido     <- tabla$variable[tabla$contenido_clase_hist == "parcial"]
parciales_existencia_av <- tabla$variable[tabla$existencia_clase_antes_ventana == "parcial"]
# Columnas presentes y vacías en algún trimestre histórico: la diferencia entre los dos criterios
vacias_hist <- tabla[tabla$existencia_n_hist > tabla$contenido_n_hist,
                     c("variable", "codigo_indec", "existencia_n_hist", "contenido_n_hist")]
vacias_hist$trimestres_vacios <- vapply(vacias_hist$variable, function(v)
  paste(e13b_hist[existe[v, e13b_hist] & !contenido[v, e13b_hist]], collapse = " "), "")
rownames(vacias_hist) <- NULL

for (k in c("existencia", "contenido")) {
  cn <- get(paste0("conteo_", k)); ca <- get(paste0("conteo_", k, "_av"))
  cat(sprintf("   %-10s en los %d históricos: %d | en ninguno: %d | parciales: %d   (antes de la ventana, %d: %d / %d / %d)\n",
              k, length(e13b_hist), cn[["todos"]], cn[["ninguno"]], cn[["parcial"]],
              length(e13b_antes_ventana), ca[["todos"]], ca[["ninguno"]], ca[["parcial"]]))
}
if (length(parciales_existencia)) cat("      existencia parcial en el histórico:", paste(parciales_existencia, collapse = ", "), "\n")
if (length(parciales_contenido)) {
  for (r in which(tabla$contenido_clase_hist == "parcial")) {
    cat(sprintf("      contenido parcial: %-28s %-9s %2d de %d; vacía en %s\n", tabla$variable[r],
                tabla$codigo_indec[r], tabla$contenido_n_hist[r], length(e13b_hist),
                vacias_hist$trimestres_vacios[match(tabla$variable[r], vacias_hist$variable)]))
  }
}
ninguno_es_rediseno <- setequal(tabla$variable[tabla$existencia_clase_hist == "ninguno"],
                                tabla$variable[tabla$metodologia == "solo rediseño"])
cat(sprintf("   Las que no existen en ningún histórico son las %d solo del rediseño: %s\n",
            c07q$n_eph_solo_rediseno, if (ninguno_es_rediseno) "sí" else "NO"))

# Informe D-068: los conteos que se citan y los de la definición secundaria (sin juicio: un cambio es un hallazgo)
universo_13b <- "variables de la EPH del recorrido de e07q"
informe("I-13B-DISPONIBILIDAD", unname(conteo_existencia),
        sprintf("existencia de la columna en los %d históricos (todos, ninguno, parcial)", length(e13b_hist)),
        universo_13b, n = n_var)
informe("I-13B-DISPONIBILIDAD", unname(conteo_existencia_av),
        sprintf("existencia de la columna en los %d anteriores a la ventana (todos, ninguno, parcial)", length(e13b_antes_ventana)),
        universo_13b, n = n_var)
informe("I-13B-DISPONIBILIDAD", unname(conteo_contenido),
        sprintf("contenido no vacío en los %d históricos (todos, ninguno, parcial; complemento)", length(e13b_hist)),
        universo_13b, n = n_var)
informe("I-13B-DISPONIBILIDAD", as.integer(ninguno_es_rediseno),
        "las que no existen en ningún histórico son las solo del rediseño de e07q (1 = sí)", universo_13b, n = n_var)


# 🪫 5. Reconciliación 243 contra 242 ---------------------------------------------
# 319 − (regla C1) = 243, y no 242, porque C1 excluye al resultado (rol == "resultado"):
# la variable 77 del rediseño cae en otra regla.
cat("── 5. Reconciliación con e07q ──────────────────────────────────────\n")

n_c1 <- c07q$por_regla[["C1"]]
rediseno_fuera_c1 <- tabla[tabla$metodologia == "solo rediseño" & tabla$regla_e07q != "C1",
                           c("variable", "codigo_indec", "regla_e07q")]
rownames(rediseno_fuera_c1) <- NULL
hard_stop(n_var - n_c1 == c07q$n_eph_ambas + nrow(rediseno_fuera_c1),
          "319 − C1 no se reconcilia con las disponibles en ambas metodologías más las del rediseño fuera de C1",
          id = "F-13B-RECONCILIA", metrica = "variables de la EPH menos C1 y ambas más rediseño fuera de C1",
          valor = c(n_var - n_c1, c07q$n_eph_ambas + nrow(rediseno_fuera_c1)),
          umbral = rep(n_var - n_c1, 2), n = n_var)
reconciliacion <- list(
  n_eph = n_var, n_regla_c1 = n_c1, n_eph_menos_c1 = n_var - n_c1,
  n_eph_ambas = c07q$n_eph_ambas, n_eph_solo_rediseno = c07q$n_eph_solo_rediseno,
  rediseno_fuera_c1 = rediseno_fuera_c1,
  n_existencia_todos = conteo_existencia[["todos"]],
  # Igualdad de conjuntos (no de conteos): las «todos» del histórico son las de ambas metodologías de e07q
  existencia_todos_igual_ambas = setequal(tabla$variable[tabla$existencia_clase_hist == "todos"],
                                          tabla$variable[tabla$metodologia == "ambas"])
)
cat(sprintf("   %d − %d (C1) = %d = %d en ambas + %d del rediseño fuera de C1 (%s)\n",
            n_var, n_c1, n_var - n_c1, c07q$n_eph_ambas, nrow(rediseno_fuera_c1),
            paste0(rediseno_fuera_c1$variable, " [", rediseno_fuera_c1$codigo_indec, ", ",
                   rediseno_fuera_c1$regla_e07q, "]", collapse = "; ")))


# 🪫 6. Hecho externo: la republicación del INDEC ---------------------------------
# De la copia congelada del manifiesto de descargas de eph_full (23/11/2026) y de la
# tabla de columnas de los archivos republicados (insumos/indec). No es insumo de
# ninguna cifra de las secciones 3 a 5. Candidatos: TRIMESTRES_PREVIOS (los observados
# antes de la ventana, 2023_T4 a 2024_T3). Republicado: el candidato cuyo archivo de
# individuos tiene el esquema del rediseño (al menos tantas columnas como el más chico de
# la ventana de entrenamiento); ningún trimestre histórico puede tenerlo. Con el vintage
# D-098 la capa 2 ya trae la republicación: la sección deja constancia de cuánto de las
# variables del rediseño tiene la capa 2 en esos trimestres (columnas y celdas con dato) y de
# qué trae el INDEC.
cat("── 6. Republicación del INDEC (hecho externo) ──────────────────────\n")

mi <- read.csv(PATH_13B_MANIFEST_INDEC, fileEncoding = "UTF-8", stringsAsFactors = FALSE,
               colClasses = "character")
for (k in c("periodo", "tipo", "zip", "last_modified", "columnas", "filas")) {
  hard_stop(k %in% names(mi), paste("MANIFEST_INDEC.csv no tiene la columna", k))
}
mi <- mi[mi$periodo %in% e13b_trimestres & mi$tipo %in% c("individual", "hogar"),
         c("periodo", "tipo", "zip", "last_modified", "columnas", "filas")]
hard_stop(nrow(mi) == 2L * length(e13b_trimestres) && !anyDuplicated(mi[, c("periodo", "tipo")]),
          "MANIFEST_INDEC.csv no tiene una fila por archivo (individuos y hogares) y trimestre del panel")
mi$columnas <- as.integer(mi$columnas); mi$filas <- as.integer(mi$filas)
hard_stop(!anyNA(mi$columnas) && !anyNA(mi$filas), "MANIFEST_INDEC.csv: columnas o filas no numéricas")
# Fecha del zip en el servidor del INDEC ("Wed, 26 Nov 2025 22:25:04 GMT"), sin depender del locale
fecha_zip <- function(x) {
  p <- regmatches(x, regexec("([0-9]{1,2}) ([A-Za-z]{3}) ([0-9]{4})", x))
  vapply(p, function(z) if (length(z) == 4)
    sprintf("%s-%02d-%02d", z[4], match(z[3], month.abb), as.integer(z[2])) else NA_character_, "")
}
mi$fecha_zip <- fecha_zip(mi$last_modified)
hard_stop(!anyNA(mi$fecha_zip), "MANIFEST_INDEC.csv: fecha de zip ilegible")
mi <- mi[order(mi$periodo, mi$tipo), c("periodo", "tipo", "zip", "fecha_zip", "columnas", "filas")]
rownames(mi) <- NULL

ind <- mi[mi$tipo == "individual", ]
col_rediseno <- min(ind$columnas[ind$periodo %in% TRIMESTRES_FORMALIDAD])
republicados <- ind$periodo[ind$periodo %in% TRIMESTRES_PREVIOS & ind$columnas >= col_rediseno]
hist_esquema_rediseno <- ind$periodo[ind$periodo %in% e13b_hist & ind$columnas >= col_rediseno]
hard_stop(length(hist_esquema_rediseno) == 0,
          paste("Trimestres históricos con el esquema del rediseño en el manifiesto del INDEC:",
                paste(hist_esquema_rediseno, collapse = ", ")))
no_rep_hist  <- ind[ind$periodo %in% e13b_hist, ]
previo       <- if (length(republicados)) tail(no_rep_hist$periodo[no_rep_hist$periodo < min(republicados)], 1) else character(0)
# Lo que la capa 2 vigente trae de las variables del rediseño en esos trimestres: celdas variable × trimestre
# con la columna (existencia) y con al menos un dato (contenido, el criterio de la sección 3)
rediseno <- tabla$variable[tabla$metodologia == "solo rediseño"]
capa2_rep_rediseno      <- if (length(republicados)) sum(existe[rediseno, republicados, drop = FALSE]) else 0L
capa2_rep_rediseno_dato <- if (length(republicados)) sum(contenido[rediseno, republicados, drop = FALSE]) else 0L

# Variables del rediseño con dato en los archivos republicados (celdas no vacías por
# columna; criterio de t4_05/t4_02: ni "", ni "NA", ni "NAN", ni ".")
rc <- read.csv(PATH_13B_REPUBLICACION, fileEncoding = "UTF-8", stringsAsFactors = FALSE,
               colClasses = c("character", "character", "character", "integer", "integer"))
hard_stop(identical(names(rc), c("trimestre", "tipo", "columna", "filas", "no_vacias")),
          "La tabla de columnas de la republicación no tiene las columnas esperadas")
hard_stop(length(republicados) > 0 && setequal(unique(rc$trimestre), republicados),
          "La tabla de columnas no cubre exactamente los trimestres republicados del manifiesto")
for (p in republicados) for (tp in c("individual", "hogar")) {
  s <- rc[rc$trimestre == p & rc$tipo == tp, ]
  m <- mi[mi$periodo == p & mi$tipo == tp, ]
  hard_stop(nrow(s) == m$columnas && all(s$filas == m$filas) && !anyDuplicated(s$columna),
            sprintf("La tabla de columnas no coincide con el manifiesto en %s %s", p, tp))
}
# Llegó hasta acá: el manifiesto y la tabla de columnas son coherentes (los frenos de arriba, sin id, cortan antes).
# La fila con id sostiene lo que dice su registro: los republicados son exactamente TRIMESTRES_PREVIOS.
hard_stop(identical(republicados, TRIMESTRES_PREVIOS),
          paste0("Los republicados del manifiesto del INDEC (", paste(republicados, collapse = ", "),
                 ") no son TRIMESTRES_PREVIOS (", paste(TRIMESTRES_PREVIOS, collapse = ", "), ")"),
          id = "F-13B-INDEC",
          metrica = "manifiesto del INDEC por archivo, históricos sin el esquema del rediseño y tabla de columnas de los republicados = TRIMESTRES_PREVIOS",
          valor = length(republicados), umbral = length(TRIMESTRES_PREVIOS), n = nrow(mi))
con_dato_rep <- function(cod, base, p) {
  tipos <- if (base == "Individuos") "individual" else if (base == "Hogar") "hogar" else c("individual", "hogar")
  v <- rc$no_vacias[rc$trimestre == p & rc$tipo %in% tipos & rc$columna == toupper(cod)]
  length(v) > 0 && max(v) > 0
}
tr <- tabla[tabla$metodologia == "solo rediseño", c("variable", "codigo_indec", "base")]
rep_dato <- matrix(vapply(seq_len(nrow(tr) * length(republicados)), function(k) {
  i <- (k - 1L) %% nrow(tr) + 1L; j <- (k - 1L) %/% nrow(tr) + 1L
  con_dato_rep(tr$codigo_indec[i], tr$base[i], republicados[j])
}, logical(1)), nrow(tr), dimnames = list(tr$variable, republicados))
rediseno_con_dato   <- tr$variable[rowSums(rep_dato) == length(republicados)]
rediseno_dato_parte <- tr$variable[rowSums(rep_dato) > 0 & rowSums(rep_dato) < length(republicados)]
rediseno_sin_dato   <- tr[rowSums(rep_dato) == 0, c("variable", "codigo_indec")]
rownames(rediseno_sin_dato) <- NULL
rediseno_sin_dato$columna_en_archivos <- rediseno_sin_dato$codigo_indec %in% rc$columna

republicacion <- list(
  rotulo = paste("Hecho externo: archivos que publicaba el INDEC el 23/11/2026, según la copia congelada del manifiesto",
                 "de descargas de eph_full. La capa 2 vigente (vintage", VINTAGE_13B, ") trae las columnas del rediseño en",
                 "esos trimestres (capa2_celdas_rediseno_en_republicados) y con dato en capa2_celdas_rediseno_con_dato_en_republicados,",
                 "que se lee junto a n_rediseno_con_dato de los archivos del INDEC. No es insumo de las cifras de las 319",
                 "variables en el histórico."),
  fuentes = c("insumos/indec/MANIFEST_INDEC_20261123.csv", "insumos/indec/republicacion_columnas_2023T4_2024T3.csv"),
  fecha_congelamiento = "2026-11-23",
  criterio = paste("republicado: trimestre de TRIMESTRES_PREVIOS (observado antes de la ventana) cuyo archivo de individuos",
                   "tiene al menos tantas columnas como el más chico de la ventana de entrenamiento; ningún trimestre",
                   "histórico lo cumple (freno)"),
  trimestres_candidatos = TRIMESTRES_PREVIOS,
  trimestres_republicados = republicados,
  fechas_zip_republicados = setNames(ind$fecha_zip[match(republicados, ind$periodo)], republicados),
  columnas_individuos_republicados = setNames(ind$columnas[match(republicados, ind$periodo)], republicados),
  columnas_hogares_republicados = setNames(mi$columnas[mi$tipo == "hogar"][match(republicados, mi$periodo[mi$tipo == "hogar"])], republicados),
  # «Antes»: el último trimestre histórico, que es lo que el manifiesto registra; la versión
  # anterior de los mismos archivos republicados no figura en él
  trimestre_previo = previo,
  columnas_individuos_previo = if (length(previo)) ind$columnas[ind$periodo == previo] else NA_integer_,
  columnas_individuos_historico_no_republicado = table(no_rep_hist$columnas),
  columnas_individuos_ventana = setNames(ind$columnas[match(TRIMESTRES_FORMALIDAD, ind$periodo)], TRIMESTRES_FORMALIDAD),
  # Celdas variable × trimestre de las solo del rediseño que la capa 2 vigente trae en los republicados: con la
  # columna (existencia) y con al menos un dato (contenido). El booleano habla solo de las columnas.
  capa2_celdas_rediseno_en_republicados = capa2_rep_rediseno,
  capa2_celdas_rediseno_con_dato_en_republicados = capa2_rep_rediseno_dato,
  capa2_celdas_rediseno_posibles = length(rediseno) * length(republicados),
  capa2_trae_columnas_republicacion = capa2_rep_rediseno == length(rediseno) * length(republicados),
  # Variables del rediseño (las solo del rediseño) con dato en los archivos republicados
  n_rediseno = nrow(tr),
  n_rediseno_con_dato = length(rediseno_con_dato),
  rediseno_con_dato = rediseno_con_dato,
  n_rediseno_dato_en_parte = length(rediseno_dato_parte),
  rediseno_dato_en_parte = rediseno_dato_parte,
  rediseno_sin_dato = rediseno_sin_dato,
  rediseno_dato_por_trimestre = rep_dato,
  por_archivo = mi
)
cat(sprintf("   Republicados: %s (zips del %s); individuos: %s columnas (antes, %s: %s)\n",
            paste(republicados, collapse = ", "), paste(unique(republicacion$fechas_zip_republicados), collapse = ", "),
            paste(unique(republicacion$columnas_individuos_republicados), collapse = "/"),
            paste(previo, collapse = ""), paste(republicacion$columnas_individuos_previo, collapse = "")))
cat(sprintf("   En la capa 2 vigente (vintage %s), celdas de las %d del rediseño en esos trimestres: %d de %d con la columna%s, %d con dato\n",
            VINTAGE_13B, length(rediseno), capa2_rep_rediseno, length(rediseno) * length(republicados),
            if (republicacion$capa2_trae_columnas_republicacion) " (la capa 2 trae las columnas de la republicación)" else "",
            capa2_rep_rediseno_dato))
cat(sprintf("   En los archivos republicados, de las %d del rediseño: %d con dato en los %d trimestres, %d en parte, %d sin dato (%s)\n",
            nrow(tr), length(rediseno_con_dato), length(republicados), length(rediseno_dato_parte),
            nrow(rediseno_sin_dato), paste0(rediseno_sin_dato$variable, " [", rediseno_sin_dato$codigo_indec,
                                             ifelse(rediseno_sin_dato$columna_en_archivos, "", ", sin columna en los archivos"),
                                             "]", collapse = "; ")))


# 💾 7. Guardado ---------------------------------------------------------------
cat("── 7. Guardado ─────────────────────────────────────────────────────\n")

write.csv(tabla, PATH_13B_DISPONIBILIDAD, row.names = FALSE, fileEncoding = "UTF-8", na = "")

contrato <- list(
  script = "e13b_disponibilidad_variables.R",
  vintage = VINTAGE_13B,
  sha256_insumos = sha_leidos,
  trimestres = e13b_trimestres,
  primer_trimestre_rediseno = PRIMER_TRIMESTRE_REDISENO,
  definicion_historico = DEFINICION_HISTORICO_13B,
  trimestres_historicos = e13b_hist,
  definicion_antes_ventana = DEFINICION_ANTES_VENTANA_13B,
  trimestres_antes_ventana = e13b_antes_ventana,
  filas_por_trimestre = filas,
  criterio_contenido = "al menos una celda no vacía (ni NA, ni \"\", ni \"NA\"); cualquier código cuenta como dato",
  metrica_d096 = CRITERIO_13B,
  diferencias_contenido_vs_crudos = DIFERENCIAS_CONTENIDO_13B,
  diferencias_verificadas_el = FECHA_VERIFICACION_DIFERENCIAS_13B,
  diferencias_vigencia = VIGENCIA_DIFERENCIAS_13B,
  n_variables = n_var,
  # Por existencia de la columna, en el histórico (la métrica de D-096)
  n_existencia_todos = conteo_existencia[["todos"]], n_existencia_ninguno = conteo_existencia[["ninguno"]],
  n_existencia_parcial = conteo_existencia[["parcial"]], parciales_existencia = parciales_existencia,
  ninguno_es_solo_rediseno = ninguno_es_rediseno,
  # Por existencia de la columna, antes de la ventana (secundaria; no se cita)
  n_existencia_todos_antes_ventana = conteo_existencia_av[["todos"]],
  n_existencia_ninguno_antes_ventana = conteo_existencia_av[["ninguno"]],
  n_existencia_parcial_antes_ventana = conteo_existencia_av[["parcial"]],
  parciales_existencia_antes_ventana = parciales_existencia_av,
  # Por contenido, en el histórico (complemento)
  n_contenido_todos = conteo_contenido[["todos"]], n_contenido_ninguno = conteo_contenido[["ninguno"]],
  n_contenido_parcial = conteo_contenido[["parcial"]], parciales_contenido = parciales_contenido,
  vacias_en_historico = vacias_hist,
  tabla = tabla,
  existe = existe, contenido = contenido,
  reconciliacion = reconciliacion,
  republicacion = republicacion
)
saveRDS(contrato, PATH_13B_CONTRATO)

cat(sprintf("   [✅] %s\n   [✅] %s (%d filas)\n", basename(PATH_13B_CONTRATO),
            basename(PATH_13B_DISPONIBILIDAD), nrow(tabla)))
cat(sprintf("\nResultado: existencia %d/%d/%d y contenido %d/%d/%d (todos/ninguno/parcial en %d trimestres históricos)\n",
            conteo_existencia[["todos"]], conteo_existencia[["ninguno"]], conteo_existencia[["parcial"]],
            conteo_contenido[["todos"]], conteo_contenido[["ninguno"]], conteo_contenido[["parcial"]],
            length(e13b_hist)))
cat(sprintf("Tiempo: %.1f s\n", (proc.time() - t_inicio)[["elapsed"]]))
