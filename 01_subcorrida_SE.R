# ==============================================================================
# 01_subcorrida_SE.R — GLM sin la entropía de estabilidad entre las candidatas (D-097)
#
# Pregunta 7 de los referís: cuánto del efecto marginal de θ_B depende de que una de sus propias
# proxies, la entropía de estabilidad, entre además como predictor. Re-corre la selección y la
# re-estimación del GLM (e07f, e07g) con REPRO_CANDIDATAS=sin_entropia → parametros.R saca
# VARS_EXCLUIDAS_SE de las candidatas de e07f (VARS_CANDIDATAS_07F) y suma "SE" al sufijo del GLM
# (GLM4TSE): todo lo que escribe coexiste con lo canónico (*4T) y con las subcorridas B, H y T5.
# Mismo procedimiento que la canónica: la misma partición y los mismos pliegues por hogar (dependen
# de las filas y de la semilla, no de las columnas), λ.1se elegido de nuevo por validación cruzada.
# Como REPRO_PROCESO empieza con "subcorrida_", CORRIDA_PRINCIPAL es FALSE y e07f no corre el
# bootstrap del posterior (lo lee solo e09d, que no corre acá). La comparación con y sin la entropía
# la hace e13k_sin_entropia.R en el proceso principal.
#
# Calcada de 01_subcorrida_B.R (entorno, F-SUBCORRIDA, F-ENTORNO, checkpoint por contrato), con el
# freno de aislamiento de 01_subcorrida_H.R (F-SE-AISLAMIENTO: ningún archivo de rdos/ que existía
# antes y no lleva 4TSE en el nombre cambió, fuera de logs/ y controles/).
#
# Uso:   Rscript 01_subcorrida_SE.R            (desde C:\formality_doc; con REPRO_AJUSTE_PROYECCION y
#        OPENBLAS_NUM_THREADS fijadas, como las pone el runner)
#        o vía 00_correr_todo.R (etapa "se_candidatas": proceso hijo aislado, para que la lista sin la
#        entropía jamás toque la corrida canónica).
# ==============================================================================
Sys.setenv(REPRO_CANDIDATAS = "sin_entropia", REPRO_MODELO_HETERO = "A",
           REPRO_PROCESO = "subcorrida_SE", REPRO_SCRIPT = "01_subcorrida_SE.R")
suppressPackageStartupMessages(library(here))
source(file.path(here::here(), "config", "parametros.R"))
if (!nzchar(Sys.getenv("REPRO_AJUSTE_PROYECCION", "")))   # D-105 (DP-4)
  stop("01_subcorrida_SE.R: REPRO_AJUSTE_PROYECCION tiene que llegar explícita (penalizado | posterior)", call. = FALSE)
source(file.path(here::here(), "lib", "validaciones.R"))   # hard_stop() con id (D-068)
hard_stop(CANDIDATAS_07F == "sin_entropia" && MODELO_HETEROFACTOR == "A" && N_TRIMESTRES_TRAINING == 4L &&
            PARTICION_UNIDAD == "observacion" && SUFIJO_MODELO_GLM == SUFIJO_MODELO_GLM_SE &&
            identical(VARS_CANDIDATAS_07F, setdiff(VARS_MODELO_LASSO, VARS_EXCLUIDAS_SE)) &&
            !VARS_EXCLUIDAS_SE %in% VARS_CANDIDATAS_07F,
          "01_subcorrida_SE.R: la configuración del proceso hijo no es candidatas sin la entropía, Modelo A, ventana 4T, partición por observación, sufijo GLM4TSE",
          id = "F-SUBCORRIDA", valor = paste(CANDIDATAS_07F, MODELO_HETEROFACTOR, N_TRIMESTRES_TRAINING, PARTICION_UNIDAD, SUFIJO_MODELO_GLM,
                                             length(VARS_CANDIDATAS_07F), length(VARS_MODELO_LASSO)),
          metrica = "candidatas, modelo, ventana, partición, sufijo y largo de las listas (variante y base) del proceso hijo",
          universo = "configuración")
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)),
          "01_subcorrida_SE.R: OPENBLAS_NUM_THREADS no vale BLAS_HILOS; el proceso hijo heredó otro entorno de cómputo (D-074)",
          id = "F-ENTORNO", valor = Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"),
          metrica = "OPENBLAS_NUM_THREADS heredado por el proceso hijo", universo = "entorno de cómputo")
.ts <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
log_se <- file.path(DIR_LOGS, paste0("subcorrida_SE_", stamp, ".log"))
# D-068: los avisos de R van al archivo de la corrida (REPRO_LOG_AVISOS, lo fija el runner)
log_avisos <- Sys.getenv("REPRO_LOG_AVISOS", file.path(DIR_LOGS, paste0("avisos_subcorrida_SE_", stamp, ".log")))
registrar_aviso <- function(s) function(w) {
  cat(sprintf("[%s] %s: %s\n", .ts(), s, conditionMessage(w)), file = log_avisos, append = TRUE)
  tryCatch(invokeRestart("muffleWarning"), error = function(e) NULL)
}
logline <- function(...) {
  msg <- paste0("[", .ts(), "] ", ...)
  cat(msg, "\n"); cat(msg, "\n", file = log_se, append = TRUE)
}
# Solo el GLM: la pregunta 7 es sobre los efectos marginales del GLM, que es la familia de la serie
SCRIPTS_SE <- c("e07_modelos/e07f_lasso_GLM.R", "e07_modelos/e07g_postlasso_GLM.R")
hard_stop(all(basename(SCRIPTS_SE) %in% SCRIPTS_CANDIDATAS_SE),
          "01_subcorrida_SE.R: corre un script que no está en SCRIPTS_CANDIDATAS_SE (§5)")
# D-105 (DP-4): un contrato de un productor de CONTRATOS_AJUSTE hecho con otro ajuste no cuenta como hecho
ajuste_ok <- function(p, r) {
  if (!sub("^(e[0-9]{2}[a-z]).*$", "\\1", basename(p)) %in% CONTRATOS_AJUSTE) return(TRUE)
  identical(if (is.null(r$ajuste_proyeccion)) "penalizado" else r$ajuste_proyeccion, AJUSTE_PROYECCION)
}
contrato_ok <- function(f) {
  p <- file.path(DIR_CONTRATOS, f)
  if (!file.exists(p)) return(FALSE)
  r <- try(readRDS(p), silent = TRUE)
  !inherits(r, "try-error") && ajuste_ok(p, r)
}
if (all(vapply(CONTRATOS_SIN_ENTROPIA, contrato_ok, logical(1)))) {
  logline("SKIP subcorrida SE — los ", length(CONTRATOS_SIN_ENTROPIA), " contratos *", SUFIJO_MODELO_GLM_SE,
          " ya existen y son legibles.")
} else {
  # ── Foto de rdos/ antes de empezar (nombre, tamaño y fecha de cada archivo; como 01_subcorrida_H.R) ──
  # logs/ y controles/ quedan afuera: los escriben esta subcorrida y el runner.
  foto_rdos <- function() {
    rel <- list.files(RUTA_OUTPUTS, recursive = TRUE, all.files = TRUE)
    rel <- rel[!grepl("^(logs|controles)/", rel)]
    fi  <- file.info(file.path(RUTA_OUTPUTS, rel))
    data.frame(rel = rel, size = fi$size, mtime = as.numeric(fi$mtime), stringsAsFactors = FALSE)
  }
  foto0 <- foto_rdos()
  sin_dato0 <- foto0$rel[is.na(foto0$size) | is.na(foto0$mtime)]
  hard_stop(!anyNA(foto0$size) && !anyNA(foto0$mtime),
            paste0("01_subcorrida_SE.R: file.info() no leyó el tamaño o la fecha de archivos de rdos/ en la foto inicial: ",
                   paste(head(sin_dato0, 10), collapse = ", "), if (length(sin_dato0) > 10) ", ..." else ""))
  logline("Subcorrida SE (D-097): candidatas sin ", paste(VARS_EXCLUIDAS_SE, collapse = ", "), " (",
          length(VARS_CANDIDATAS_07F), " de ", length(VARS_MODELO_LASSO), " nombres), sufijo ", SUFIJO_MODELO_GLM,
          ", ajuste ", AJUSTE_PROYECCION, " | foto de rdos/: ", nrow(foto0), " archivos")
  t0 <- Sys.time()
  for (s in SCRIPTS_SE) {
    logline("  corre ", s)
    Sys.setenv(REPRO_SCRIPT = s)
    withCallingHandlers(
      source(file.path(RUTA_SCRIPTS, s), local = new.env(parent = globalenv()),
             encoding = "UTF-8"),
      warning = registrar_aviso(s))
    gc()
  }

  # ── Aislamiento: nada preexistente sin 4TSE cambió ──
  foto1 <- foto_rdos()
  pre   <- foto0[!grepl(SUFIJO_MODELO_GLM_SE, basename(foto0$rel), fixed = TRUE), ]
  m     <- match(pre$rel, foto1$rel)
  cambiados <- pre$rel[which(is.na(m) | is.na(foto1$size[m]) | is.na(foto1$mtime[m]) |
                               foto1$size[m] != pre$size | foto1$mtime[m] != pre$mtime)]
  nuevos_sin_sufijo <- setdiff(foto1$rel[!grepl(SUFIJO_MODELO_GLM_SE, basename(foto1$rel), fixed = TRUE)], foto0$rel)
  if (length(nuevos_sin_sufijo))
    logline("  Archivos nuevos sin ", SUFIJO_MODELO_GLM_SE, " en el nombre (no pisan nada): ", paste(nuevos_sin_sufijo, collapse = ", "))
  Sys.setenv(REPRO_SCRIPT = "01_subcorrida_SE.R")
  hard_stop(length(cambiados) == 0,
            paste0("01_subcorrida_SE.R: la subcorrida cambió archivos de rdos/ que no son suyos: ",
                   paste(head(cambiados, 10), collapse = ", "), if (length(cambiados) > 10) ", ..." else ""),
            id = "F-SE-AISLAMIENTO", valor = length(cambiados), umbral = 0L,
            metrica = "archivos preexistentes de rdos/ sin 4TSE en el nombre que cambiaron",
            universo = "rdos/ (sin logs ni controles)", n = nrow(pre))

  faltan <- CONTRATOS_SIN_ENTROPIA[!vapply(CONTRATOS_SIN_ENTROPIA, contrato_ok, logical(1))]
  if (length(faltan)) stop("Subcorrida SE incompleta; faltan contratos: ", paste(faltan, collapse = ", "))
  logline("Subcorrida SE terminada en ", round(difftime(Sys.time(), t0, units = "mins"), 1),
          " min: ", length(CONTRATOS_SIN_ENTROPIA), " contratos, aislamiento OK.")
}
