# ==============================================================================
# 01_subcorrida_ventana.R — subcorrida de una ventana de entrenamiento distinta de la canónica (D-005, D-099)
#
# Una sola versión de código para las subcorridas de ventana (regla 4 de D-123; antes, T5 tenía su
# propio script, 01_subcorrida_T5.R, borrado al unificar). Dos casos, según el entorno:
#
#  (a) Ventana T5 (D-002/D-005, cap. 9; etapa t5_ventana): REPRO_VENTANA_T=5, sin REPRO_VENTANA.
#      parametros.R suma 2025_T4 a la ventana canónica y los sufijos pasan a LPM5T/GLM5T/SLS5T.
#      Re-corre el modelado completo (e07a-d, e07f-i, e07k-n: con las variantes de tiempo e
#      interacciones) y el backcasting (e08a → e08b → e08c). Sin placebo ni reportes: 15 contratos
#      *5T, los que lee e09p_comp_ventanas.R.
#  (b) Ventana explícita (D-099; etapas ventana_V23 y ventana_V2324): REPRO_VENTANA + etiqueta.
#      Re-corre el modelado (e07a/b, e07f/g, e07k/l), el backcasting de las tres familias (e08a →
#      e08b → e08c, en cadena) y el placebo (e12a → e12b → e12c). Sin variantes de tiempo e
#      interacciones (e07c/d/h/i/m/n) y sin reportes (e07e/j/o, e08d-k, e12d).
# Todo lo que escribe lleva la etiqueta de la ventana en el sufijo (LPM5T, LPMV23, GLMV24,
# SLSV2324…; e12a con "_GLMV24"): coexiste con la canónica (*4T) y con las otras ventanas.
#
# Entrada (por entorno; la fija quien la lanza, nunca este script):
#   REPRO_VENTANA_T         "5" en el caso (a); sin fijar (o "4") en el (b)
#   REPRO_VENTANA           caso (b): trimestres de la ventana, "AAAA_Tq,..." (contigua, con formalidad observada)
#   REPRO_VENTANA_ETIQUETA  caso (b): "V<dígitos>" (V23, V24, V2324; V99 en la prueba M2 del mecanismo)
#   REPRO_TAU_UNIVERSO      ventana | observados: explícito (en la noche de D-099, ventana)
#   REPRO_REGLA_NIVEL       A | B: explícita desde D-100 (regla del nivel de D-093; la noche de D-099
#                           corrió con la regla de entonces, que es la B)
#   REPRO_RUTA_OUTPUTS      (opcional) carpeta de salida; por defecto rdos/. Desde D-124 (10/12/2026) la
#                           lanza la escalera (etapas ventana_V23 y ventana_V2324) y escribe en rdos/.
#   REPRO_LOG_AVISOS        (opcional) archivo de avisos de R del que la lanza
#   REPRO_PLACEBO_SECUENCIAL (opcional) e12b sin cv.glmnet en paralelo (mismo resultado, e12b:322-326)
#
# Frenos propios: F-SUBCORRIDA (etiqueta, sufijo, Modelo A, partición por observación, ventana
# del caso: 5 trimestres sin REPRO_VENTANA en el (a), explícita en el (b)), F-ENTORNO (OPENBLAS_NUM_THREADS) y, al final, también si un
# script falló, F-VENTANA-AISLAMIENTO: ningún archivo de RUTA_OUTPUTS que existía antes de empezar
# y no lleva la etiqueta en el nombre cambió (fuera de logs/ y controles/). La etiqueta se casa con
# límite ("(LPM|GLM|SLS)<et>" seguido de ".", "_" o fin): V23 es prefijo de V2324 y un archivo
# …GLMV2324… no cuenta como de V23.
#
# Salto: si todos los contratos esperados existen y son legibles, no corre nada.
#
# Uso:
#   Rscript 01_subcorrida_ventana.R              corre (o saltea) la subcorrida
#   Rscript 01_subcorrida_ventana.R --chequear   solo lee los contratos esperados; sale con 3 si falta alguno
#                                                 (con 1 si no hay memoria para leerlos: no concluyente)
#   Rscript 01_subcorrida_ventana.R --listar     escribe "CONTRATO_ESPERADO: <nombre>" por contrato y sale
# La lanza 00_correr_todo.R (etapas t5_ventana, ventana_V23 y ventana_V2324, D-124), con el entorno de la etapa.
# Antes la lanzaron docs/evidencia/fase1_D098/noche_prueba_ventanas.ps1 (noche de D-099) y
# docs/evidencia/fase1_D098/comparar_mecanismo_V24.R (pruebas M1 y M2). Diseño:
# docs/evidencia/fase1_D098/ESPEC.md §5.2.
# ==============================================================================

ARGS_VENTANA <- commandArgs(trailingOnly = TRUE)
MODO_VENTANA <- if ("--chequear" %in% ARGS_VENTANA) "chequear" else if ("--listar" %in% ARGS_VENTANA) "listar" else "correr"
CASO_T5      <- identical(trimws(Sys.getenv("REPRO_VENTANA_T", "")), "5")   # caso (a); la combinación con
                                                                           # REPRO_VENTANA la frena parametros.R
ET_VENTANA   <- if (CASO_T5) "5T" else Sys.getenv("REPRO_VENTANA_ETIQUETA", "")
if (!CASO_T5 && (!nzchar(trimws(Sys.getenv("REPRO_VENTANA", ""))) || !grepl("^V[0-9]+$", ET_VENTANA)))
  stop("01_subcorrida_ventana.R: fijar REPRO_VENTANA_T=5 (ventana T5) o REPRO_VENTANA (\"AAAA_Tq,...\") con ",
       "REPRO_VENTANA_ETIQUETA (V<dígitos>) antes de lanzarla; vienen '", Sys.getenv("REPRO_VENTANA", ""),
       "' y '", ET_VENTANA, "'", call. = FALSE)
if (!nzchar(Sys.getenv("REPRO_TAU_UNIVERSO", "")))
  stop("01_subcorrida_ventana.R: REPRO_TAU_UNIVERSO tiene que venir explícito (ventana | observados): ",
       "el universo de calibración de τ lo decide quien la lanza (D-099)", call. = FALSE)
if (!nzchar(Sys.getenv("REPRO_REGLA_NIVEL", "")))
  stop("01_subcorrida_ventana.R: REPRO_REGLA_NIVEL tiene que venir explícita (A | B): ",
       "la regla del nivel la decide quien la lanza (D-100)", call. = FALSE)
# El proceso de T5 conserva el nombre de siempre (subcorrida_T5): es el que llevan sus filas de controles y sus logs
PROCESO_VENTANA <- if (CASO_T5) "subcorrida_T5" else paste0("subcorrida_", ET_VENTANA)
Sys.setenv(REPRO_PROCESO = PROCESO_VENTANA, REPRO_SCRIPT = "01_subcorrida_ventana.R")

suppressPackageStartupMessages(library(here))
source(file.path(here::here(), "config", "parametros.R"))
if (!nzchar(Sys.getenv("REPRO_AJUSTE_PROYECCION", "")))   # D-105 (DP-4), como REPRO_REGLA_NIVEL
  stop("01_subcorrida_ventana.R: REPRO_AJUSTE_PROYECCION tiene que venir explícita (penalizado | posterior)", call. = FALSE)
source(file.path(here::here(), "lib", "validaciones.R"))   # hard_stop() con id (D-068)
# Solo el caso (b) corre el placebo. En el (a) el entorno global queda como lo tenía T5 (los scripts
# corren en new.env(parent = globalenv()) y no tienen por qué ver la paleta ni la configuración del placebo).
if (!CASO_T5) {
  source(file.path(here::here(), "lib", "funciones_comunes.R"))   # placebo_config.R usa la paleta de theme_paper.R
  source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")                   # TARGETS_CORRIDA_PLACEBO (fidelidad + 3 targets)
}

# ── Contratos esperados (el salto, --chequear, --listar y la noche de D-099) ──
FAMILIAS_VENTANA  <- c("LPM", "GLM", "SLS")
CONTRATOS_VENTANA <- c(
  paste0(c("e07a", "e07f", "e07k"), "_contrato_lasso_",       FAMILIAS_VENTANA, ET_VENTANA, ".rds"),
  paste0(c("e07b", "e07g", "e07l"), "_contrato_postlasso_",   FAMILIAS_VENTANA, ET_VENTANA, ".rds"),
  if (CASO_T5) c(
    paste0(c("e07c", "e07h", "e07m"), "_contrato_tiempo_",        FAMILIAS_VENTANA, ET_VENTANA, ".rds"),
    paste0(c("e07d", "e07i", "e07n"), "_contrato_interacciones_", FAMILIAS_VENTANA, ET_VENTANA, ".rds")),
  paste0(c("e08a", "e08b", "e08c"), "_contrato_backcasting_", FAMILIAS_VENTANA, ET_VENTANA, ".rds"),
  if (!CASO_T5) c(
    basename(PATH_E12A_CONTRATO),
    vapply(TARGETS_CORRIDA_PLACEBO, function(t) basename(PATH_E12B_CONTRATO(t)), ""),
    vapply(TARGETS_CORRIDA_PLACEBO, function(t) basename(PATH_E12C_CONTRATO(t)), "")))
CONTRATOS_VENTANA <- unname(CONTRATOS_VENTANA)

if (MODO_VENTANA == "listar") {
  cat(paste0("CONTRATO_ESPERADO: ", CONTRATOS_VENTANA, "\n"), sep = "")
  quit(save = "no", status = 0)
}

# ── Frenos de configuración (también en --chequear: lee la carpeta de la ventana correcta) ──
# D-124 (10/12/2026): la subcorrida de ventana escribe también en rdos/, como etapa de la escalera
# (ventana_V23, ventana_V2324). Lo que protege a la canónica es la etiqueta en el sufijo y
# F-VENTANA-AISLAMIENTO; sus filas de controles van a la tabla de la corrida con proceso subcorrida_<et>.
# Caso (a): 5 trimestres sin ventana explícita (la canónica más 2025_T4); caso (b): ventana explícita
ventana_del_caso <- if (CASO_T5) N_TRIMESTRES_TRAINING == 5L && !nzchar(VENTANA_EXPLICITA) else nzchar(VENTANA_EXPLICITA)
hard_stop(ETIQUETA_VENTANA == ET_VENTANA && SUFIJO_MODELO_GLM == paste0("GLM", ET_VENTANA) &&
            MODELO_HETEROFACTOR == "A" && PARTICION_UNIDAD == "observacion" && ventana_del_caso,
          paste0("01_subcorrida_ventana.R: la configuración del proceso no es ventana ",
                 if (CASO_T5) "T5 de 5 trimestres " else "explícita ", ET_VENTANA,
                 ", sufijo GLM", ET_VENTANA, ", Modelo A, partición por observación (",
                 "etiqueta ", ETIQUETA_VENTANA, ", sufijo ", SUFIJO_MODELO_GLM, ", modelo ", MODELO_HETEROFACTOR,
                 ", partición ", PARTICION_UNIDAD, ", ", N_TRIMESTRES_TRAINING, " trimestres, salida ", RUTA_OUTPUTS, ")"),
          id = "F-SUBCORRIDA",
          valor = paste(ETIQUETA_VENTANA, SUFIJO_MODELO_GLM, MODELO_HETEROFACTOR, PARTICION_UNIDAD,
                        basename(RUTA_OUTPUTS)),
          metrica = "etiqueta, sufijo, modelo, partición y carpeta de salida de la subcorrida de ventana",
          universo = "configuración")
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)),
          "01_subcorrida_ventana.R: OPENBLAS_NUM_THREADS no vale BLAS_HILOS; el proceso heredó otro entorno de cómputo (D-074)",
          id = "F-ENTORNO", valor = Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"),
          metrica = "OPENBLAS_NUM_THREADS heredado por la subcorrida de ventana", universo = "entorno de cómputo")

.ts <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
stamp      <- format(Sys.time(), "%Y%m%d_%H%M%S")
log_v      <- file.path(DIR_LOGS, paste0(PROCESO_VENTANA, "_", stamp, ".log"))
# D-068: los avisos de R van al archivo de quien la lanza (REPRO_LOG_AVISOS) o a uno propio
log_avisos <- Sys.getenv("REPRO_LOG_AVISOS", file.path(DIR_LOGS, paste0("avisos_", PROCESO_VENTANA, "_", stamp, ".log")))
registrar_aviso <- function(s) function(w) {
  cat(sprintf("[%s] %s: %s\n", .ts(), s, conditionMessage(w)), file = log_avisos, append = TRUE)
  tryCatch(invokeRestart("muffleWarning"), error = function(e) NULL)
}
logline <- function(...) {
  msg <- paste0("[", .ts(), "] ", ...)
  cat(msg, "\n"); cat(msg, "\n", file = log_v, append = TRUE)
}
# D-105 (DP-4): un contrato de un productor de CONTRATOS_AJUSTE hecho con otro ajuste no cuenta como hecho
ajuste_ok <- function(p, r) {
  if (!sub("^(e[0-9]{2}[a-z]).*$", "\\1", basename(p)) %in% CONTRATOS_AJUSTE) return(TRUE)
  identical(if (is.null(r$ajuste_proyeccion)) "penalizado" else r$ajuste_proyeccion, AJUSTE_PROYECCION)
}
contrato_ok <- function(f) {
  p <- file.path(DIR_CONTRATOS, f)
  if (!file.exists(p)) return(FALSE)
  r <- try(readRDS(p), silent = TRUE)
  # Sin memoria para leerlo NO es «contrato ilegible»: se corta con un error propio (exit 1, no 3),
  # para que ni el SKIP, ni el cierre, ni el paso 8 de la noche informen un contrato faltante falso.
  if (inherits(r, "try-error") && grepl("allocate|ubicar|asignar|memoria|memory", as.character(r), ignore.case = TRUE))
    stop("01_subcorrida_ventana.R: sin memoria para leer ", f, " al chequear contratos (", trimws(as.character(r)),
         "); el chequeo no es concluyente: repetir con más RAM libre", call. = FALSE)
  ok <- !inherits(r, "try-error") && ajuste_ok(p, r)   # D-105 (DP-4)
  rm(r); gc(verbose = FALSE)   # los de e07g/l pesan cientos de MB en disco: uno por vez
  ok
}

if (MODO_VENTANA == "chequear") {
  faltan <- CONTRATOS_VENTANA[!vapply(CONTRATOS_VENTANA, contrato_ok, logical(1))]
  logline("Chequeo de la subcorrida ", ET_VENTANA, " en ", RUTA_OUTPUTS, ": ",
          length(CONTRATOS_VENTANA) - length(faltan), " de ", length(CONTRATOS_VENTANA), " contratos presentes y legibles",
          if (length(faltan)) paste0("; FALTAN: ", paste(faltan, collapse = ", ")) else "")
  quit(save = "no", status = if (length(faltan)) 3L else 0L)
}

# Orden: el de las etapas e07/e08/e12 del runner, sin reportes; las variantes de tiempo e interacciones
# solo en el caso (a), el placebo solo en el (b). Los paneles 08 van en cadena (e08b lee el de e08a,
# e08c el de e08b): corren las tres familias.
SCRIPTS_VENTANA <- if (CASO_T5) c(
  "e07_modelos/e07a_lasso_LPM.R",  "e07_modelos/e07b_postlasso_LPM.R",
  "e07_modelos/e07c_lasso_tiempo_LPM.R", "e07_modelos/e07d_lasso_interacciones_LPM.R",
  "e07_modelos/e07f_lasso_GLM.R",  "e07_modelos/e07g_postlasso_GLM.R",
  "e07_modelos/e07h_lasso_tiempo_GLM.R", "e07_modelos/e07i_lasso_interacciones_GLM.R",
  "e07_modelos/e07k_lasso_SLS.R",  "e07_modelos/e07l_postlasso_SLS.R",
  "e07_modelos/e07m_lasso_tiempo_SLS.R", "e07_modelos/e07n_lasso_interacciones_SLS.R",
  "e08_backcasting/e08a_backcasting_LPM.R",
  "e08_backcasting/e08b_backcasting_GLM.R",
  "e08_backcasting/e08c_backcasting_SLS.R"
) else c(
  "e07_modelos/e07a_lasso_LPM.R",  "e07_modelos/e07b_postlasso_LPM.R",
  "e07_modelos/e07f_lasso_GLM.R",  "e07_modelos/e07g_postlasso_GLM.R",
  "e07_modelos/e07k_lasso_SLS.R",  "e07_modelos/e07l_postlasso_SLS.R",
  "e08_backcasting/e08a_backcasting_LPM.R",
  "e08_backcasting/e08b_backcasting_GLM.R",
  "e08_backcasting/e08c_backcasting_SLS.R",
  "e12_placebo/e12a_placebo_targets.R",
  "e12_placebo/e12b_placebo_lasso.R",
  "e12_placebo/e12c_placebo_backcast.R"
)

if (all(vapply(CONTRATOS_VENTANA, contrato_ok, logical(1)))) {
  logline("SKIP subcorrida ", ET_VENTANA, " — los ", length(CONTRATOS_VENTANA),
          " contratos esperados ya existen y son legibles.")
  quit(save = "no", status = 0)
}

# ── Foto de RUTA_OUTPUTS antes de empezar (nombre, tamaño y fecha de cada archivo) ──
# logs/ y controles/ quedan afuera: los escriben esta subcorrida y quien la lanza.
foto_salida <- function() {
  rel <- list.files(RUTA_OUTPUTS, recursive = TRUE, all.files = TRUE)
  rel <- rel[!grepl("^(logs|controles)/", rel)]
  fi  <- file.info(file.path(RUTA_OUTPUTS, rel))
  data.frame(rel = rel, size = fi$size, mtime = as.numeric(fi$mtime), stringsAsFactors = FALSE)
}
es_de_la_ventana <- function(rel) grepl(paste0("(LPM|GLM|SLS)", ET_VENTANA, "([._]|$)"), basename(rel))
foto0 <- foto_salida()
sin_dato0 <- foto0$rel[is.na(foto0$size) | is.na(foto0$mtime)]
hard_stop(!anyNA(foto0$size) && !anyNA(foto0$mtime),
          paste0("01_subcorrida_ventana.R: file.info() no leyó el tamaño o la fecha de archivos de la salida en la foto inicial: ",
                 paste(head(sin_dato0, 10), collapse = ", "), if (length(sin_dato0) > 10) ", ..." else ""))

logline("Subcorrida ", ET_VENTANA, if (CASO_T5) " (D-005)" else " (D-099)", ": ventana ", paste(TRIMESTRES_FORMALIDAD, collapse = ", "),
        " | sufijos ", SUFIJO_MODELO_LPM, "/", SUFIJO_MODELO_GLM, "/", SUFIJO_MODELO_SLS,
        " | observados ", length(TRIMESTRES_OBSERVADOS), " desde ", PRIMER_TRIMESTRE_REDISENO,
        " (previos ", length(TRIMESTRES_PREVIOS), ", posteriores ", length(TRIMESTRES_POSTERIORES), ")",
        " | τ sobre '", TAU_UNIVERSO, "' (", length(TRIMESTRES_TAU), " trimestres, población '", TAU_POBLACION, "')",
        " | regla ", REGLA_NIVEL, " | salida ", RUTA_OUTPUTS, " | foto: ", nrow(foto0), " archivos",
        if (nzchar(Sys.getenv("REPRO_PLACEBO_SECUENCIAL", ""))) paste0(" | REPRO_PLACEBO_SECUENCIAL=", Sys.getenv("REPRO_PLACEBO_SECUENCIAL")) else "")
if (length(AJUSTES_NO_CANONICOS))
  logline("  ajustes no canónicos: ", paste(names(AJUSTES_NO_CANONICOS), AJUSTES_NO_CANONICOS, sep = " = ", collapse = " | "))
t0 <- Sys.time()

# ── Scripts (un error corta la cadena; el aislamiento se verifica igual) ──
fallo <- tryCatch({
  for (s in SCRIPTS_VENTANA) {
    logline("  corre ", s)
    t_s <- Sys.time()
    Sys.setenv(REPRO_SCRIPT = s)
    withCallingHandlers(
      source(file.path(RUTA_SCRIPTS, s), local = new.env(parent = globalenv()), encoding = "UTF-8"),
      warning = registrar_aviso(s))
    gc()
    logline("  fin   ", s, " (", round(difftime(Sys.time(), t_s, units = "mins"), 1), " min)")
  }
  NULL
}, error = function(e) e)
script_fallo <- basename(Sys.getenv("REPRO_SCRIPT"))
if (!is.null(fallo)) logline("  ERROR en ", script_fallo, ": ", conditionMessage(fallo))

# ── Aislamiento: nada preexistente sin la etiqueta cambió ──
foto1 <- foto_salida()
pre   <- foto0[!es_de_la_ventana(foto0$rel), ]
m     <- match(pre$rel, foto1$rel)
# which() con los NA tratados: el archivo que desapareció o que file.info() no leyó en la foto final
# cuenta como cambiado y con su nombre (como en 01_subcorrida_H.R)
cambiados <- pre$rel[which(is.na(m) | is.na(foto1$size[m]) | is.na(foto1$mtime[m]) |
                             foto1$size[m] != pre$size | foto1$mtime[m] != pre$mtime)]
nuevos_sin_etiqueta <- setdiff(foto1$rel[!es_de_la_ventana(foto1$rel)], foto0$rel)
if (length(nuevos_sin_etiqueta))
  logline("  Archivos nuevos sin la etiqueta ", ET_VENTANA, " en el nombre (no pisan nada ahora; ",
          "pisarían los de otra ventana en la misma carpeta): ", paste(nuevos_sin_etiqueta, collapse = ", "))
Sys.setenv(REPRO_SCRIPT = "01_subcorrida_ventana.R")
hard_stop(length(cambiados) == 0,
          paste0("01_subcorrida_ventana.R: la subcorrida ", ET_VENTANA, " cambió archivos de la salida que no son suyos: ",
                 paste(head(cambiados, 10), collapse = ", "), if (length(cambiados) > 10) ", ..." else ""),
          id = "F-VENTANA-AISLAMIENTO", valor = length(cambiados), umbral = 0L,
          metrica = paste0("archivos preexistentes de la salida sin ", ET_VENTANA, " en el nombre que cambiaron"),
          universo = "RUTA_OUTPUTS (sin logs ni controles)", n = nrow(pre))

if (!is.null(fallo)) stop("Subcorrida ", ET_VENTANA, " fallida en ", script_fallo,
                          ": ", conditionMessage(fallo), call. = FALSE)
# Cierre: los post-LASSO (e07b/g/l; el e07g de V2324 ronda 1,5 GB en disco) no se leen en este
# proceso, que acaba de correr doce scripts: un error de memoria daría «FALLO» con todo escrito.
# Acá basta que existan y no estén vacíos; la lectura completa es la de --chequear, en un proceso
# nuevo (paso 8 de la noche, después de esperar RAM).
contrato_cierre <- function(f) {
  if (!grepl("^e07[bgl]_", f)) return(contrato_ok(f))
  p <- file.path(DIR_CONTRATOS, f)
  file.exists(p) && isTRUE(file.size(p) > 0)
}
faltan <- CONTRATOS_VENTANA[!vapply(CONTRATOS_VENTANA, contrato_cierre, logical(1))]
if (length(faltan)) stop("Subcorrida ", ET_VENTANA, " incompleta; faltan contratos: ", paste(faltan, collapse = ", "))
logline("Subcorrida ", ET_VENTANA, " terminada en ", round(difftime(Sys.time(), t0, units = "mins"), 1),
        " min: ", length(CONTRATOS_VENTANA), " contratos (e07b/g/l presentes; se leen con --chequear), aislamiento OK.")
