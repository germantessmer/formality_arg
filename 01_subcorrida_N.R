# ==============================================================================
# 01_subcorrida_N.R — benchmark sin factores latentes (D-094, referí 3, c. 3)
#
# Re-corre el modelado (e07a/f/k + post-LASSO e07b/g/l) y el backcasting (e08a/b/c)
# SIN θ_A ni θ_B entre las candidatas del LASSO: REPRO_SIN_FACTORES=1 → parametros.R
# saca VARS_THETA_LASSO de VARS_MODELO_LASSO (§12) y agrega "N" al sufijo (LPM4TN,
# GLM4TN, SLS4TN), de modo que todo lo que escribe coexiste con lo canónico (*4T),
# con la subcorrida B (*4TB), con la H (*4TH) y con la T5 (*5T). Mecánica de
# 01_subcorrida_B.R: los mismos nueve scripts, en el mismo orden, con checkpoint por
# los nueve contratos (CONTRATOS_SIN_FACTORES, §5).
# Lo que no cambia: el universo (θ sigue en el panel y define «Sin_theta» en e08a/b/c),
# la partición 80/20 (depende de y, codusu y la semilla), los pliegues, el Modelo A,
# la ventana 4T, la regla del bloque y el ajuste que proyecta (posterior, D-105).
# Cada familia recalibra su τ del bloque con la regla A en la ventana. Como toda
# subcorrida, e07f no calcula el bootstrap del posterior (CORRIDA_PRINCIPAL, §12).
# Lo lee e13h_sin_factores.R, en el proceso principal: nada más consume *4TN.
#
# Frenos propios: F-SUBCORRIDA (configuración del proceso hijo), F-ENTORNO y, al
# final, F-N-AISLAMIENTO: ningún archivo de la salida que existía antes de empezar y
# no lleva 4TN en el nombre cambió (fuera de logs/ y controles/, que escriben las
# corridas). Como F-PART-AISLAMIENTO de la subcorrida H (D-082): la subcorrida N
# escribe en rdos/ sobre la salida de V9.
#
# Uso:   Rscript 01_subcorrida_N.R            (desde C:\formality_doc, con
#        OPENBLAS_NUM_THREADS = BLAS_HILOS y REPRO_AJUSTE_PROYECCION explícita)
#        o vía 00_correr_todo.R (etapa "n_sin_factores": proceso hijo aislado, para
#        que la lista sin θ jamás toque la corrida canónica).
# Receta de la corrida de D-094: docs/evidencia/D094/CORRIDA_D094.md
# ==============================================================================
Sys.setenv(REPRO_SIN_FACTORES = "1", REPRO_MODELO_HETERO = "A",
           REPRO_PROCESO = "subcorrida_N", REPRO_SCRIPT = "01_subcorrida_N.R")
suppressPackageStartupMessages(library(here))
source(file.path(here::here(), "config", "parametros.R"))
if (!nzchar(Sys.getenv("REPRO_AJUSTE_PROYECCION", "")))   # D-105 (DP-4)
  stop("01_subcorrida_N.R: REPRO_AJUSTE_PROYECCION tiene que llegar explícita (penalizado | posterior)", call. = FALSE)
source(file.path(here::here(), "lib", "validaciones.R"))   # hard_stop() con id (D-068)
# La configuración del hijo: sin factores, Modelo A, ventana 4T, partición por observación, sufijo LPM4TN,
# lista de candidatas sin θ y ningún otro ajuste no canónico (fuera de la salida, que el ensayo de
# determinismo desvía a un sandbox): la regla del bloque, τ en la ventana y el ajuste por defecto (posterior)
n_cfg_ajustes <- length(setdiff(names(AJUSTES_NO_CANONICOS), "RUTA_OUTPUTS"))
cfg_ok <- SIN_FACTORES && !THETA_EN_MODELO && MODELO_HETEROFACTOR == "A" && N_TRIMESTRES_TRAINING == 4L &&
  ETIQUETA_VENTANA == "4T" && PARTICION_UNIDAD == "observacion" && SUFIJO_MODELO_LPM == "LPM4TN" &&
  !any(VARS_THETA_LASSO %in% VARS_MODELO_LASSO) && n_cfg_ajustes == 0L
hard_stop(cfg_ok,
          paste0("01_subcorrida_N.R: la configuración del proceso hijo no es sin factores, Modelo A, ventana 4T, partición ",
                 "por observación, sufijo LPM4TN, candidatas sin θ y sin ajustes no canónicos (",
                 paste(setdiff(names(AJUSTES_NO_CANONICOS), "RUTA_OUTPUTS"), collapse = ", "), ")"),
          id = "F-SUBCORRIDA", valor = paste(SIN_FACTORES, MODELO_HETEROFACTOR, N_TRIMESTRES_TRAINING, PARTICION_UNIDAD,
                                             SUFIJO_MODELO_LPM, sum(VARS_THETA_LASSO %in% VARS_MODELO_LASSO), n_cfg_ajustes),
          metrica = "sin factores, modelo, ventana, partición, sufijo, θ en las candidatas y ajustes no canónicos del proceso hijo",
          universo = "configuración")
rm(n_cfg_ajustes, cfg_ok)
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)),
          "01_subcorrida_N.R: OPENBLAS_NUM_THREADS no vale BLAS_HILOS; el proceso hijo heredó otro entorno de cómputo (D-074)",
          id = "F-ENTORNO", valor = Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"),
          metrica = "OPENBLAS_NUM_THREADS heredado por el proceso hijo", universo = "entorno de cómputo")
.ts <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
log_n <- file.path(DIR_LOGS, paste0("subcorrida_N_", stamp, ".log"))
# D-068: los avisos de R van al archivo de la corrida (REPRO_LOG_AVISOS, lo fija el runner)
log_avisos <- Sys.getenv("REPRO_LOG_AVISOS", file.path(DIR_LOGS, paste0("avisos_subcorrida_N_", stamp, ".log")))
registrar_aviso <- function(s) function(w) {
  cat(sprintf("[%s] %s: %s\n", .ts(), s, conditionMessage(w)), file = log_avisos, append = TRUE)
  tryCatch(invokeRestart("muffleWarning"), error = function(e) NULL)
}
logline <- function(...) {
  msg <- paste0("[", .ts(), "] ", ...)
  cat(msg, "\n"); cat(msg, "\n", file = log_n, append = TRUE)
}
# Orden: el de la subcorrida B (el de las etapas e07/e08 del runner, sin variantes de tiempo e
# interacciones, sin reportes ni comparativos): e13h solo necesita el modelado y el backcasting
SCRIPTS_N <- c(
  "e07_modelos/e07a_lasso_LPM.R", "e07_modelos/e07b_postlasso_LPM.R",
  "e07_modelos/e07f_lasso_GLM.R", "e07_modelos/e07g_postlasso_GLM.R",
  "e07_modelos/e07k_lasso_SLS.R", "e07_modelos/e07l_postlasso_SLS.R",
  "e08_backcasting/e08a_backcasting_LPM.R",
  "e08_backcasting/e08b_backcasting_GLM.R",
  "e08_backcasting/e08c_backcasting_SLS.R"
)
hard_stop(all(basename(SCRIPTS_N) %in% SCRIPTS_SIN_FACTORES),
          "01_subcorrida_N.R: corre un script que no está en SCRIPTS_SIN_FACTORES (§5); la guarda lo frenaría a mitad de camino")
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

if (all(vapply(CONTRATOS_SIN_FACTORES, contrato_ok, logical(1)))) {
  logline("SKIP subcorrida N — los 9 contratos *4TN ya existen y son legibles.")
} else {
  # ── Foto de la salida antes de empezar (nombre, tamaño y fecha de cada archivo; como la subcorrida H) ──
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
            paste0("01_subcorrida_N.R: file.info() no leyó el tamaño o la fecha de archivos de la salida en la foto inicial: ",
                   paste(head(sin_dato0, 10), collapse = ", "), if (length(sin_dato0) > 10) ", ..." else ""))
  logline("Subcorrida N (D-094): sin factores latentes, Modelo ", MODELO_HETEROFACTOR, ", sufijos ",
          SUFIJO_MODELO_LPM, "/", SUFIJO_MODELO_GLM, "/", SUFIJO_MODELO_SLS, " | candidatas: ",
          length(VARS_MODELO_LASSO), " nombres (sin ", paste(VARS_THETA_LASSO, collapse = ", "), ") | ajuste ",
          AJUSTE_PROYECCION, " | foto de la salida: ", nrow(foto0), " archivos")
  t0 <- Sys.time()
  for (s in SCRIPTS_N) {
    logline("  corre ", s)
    Sys.setenv(REPRO_SCRIPT = s)
    withCallingHandlers(
      source(file.path(RUTA_SCRIPTS, s), local = new.env(parent = globalenv()),
             encoding = "UTF-8"),
      warning = registrar_aviso(s))
    gc()
  }

  # ── Aislamiento: nada preexistente sin 4TN cambió ──
  foto1 <- foto_rdos()
  pre   <- foto0[!grepl("4TN", basename(foto0$rel)), ]
  m     <- match(pre$rel, foto1$rel)
  cambiados <- pre$rel[which(is.na(m) | is.na(foto1$size[m]) | is.na(foto1$mtime[m]) |
                               foto1$size[m] != pre$size | foto1$mtime[m] != pre$mtime)]
  nuevos_sin_sufijo <- setdiff(foto1$rel[!grepl("4TN", basename(foto1$rel))], foto0$rel)
  if (length(nuevos_sin_sufijo))
    logline("  Archivos nuevos sin 4TN en el nombre (no pisan nada): ", paste(nuevos_sin_sufijo, collapse = ", "))
  Sys.setenv(REPRO_SCRIPT = "01_subcorrida_N.R")
  hard_stop(length(cambiados) == 0,
            paste0("01_subcorrida_N.R: la subcorrida cambió archivos de la salida que no son suyos: ",
                   paste(head(cambiados, 10), collapse = ", "), if (length(cambiados) > 10) ", ..." else ""),
            id = "F-N-AISLAMIENTO", valor = length(cambiados), umbral = 0L,
            metrica = "archivos preexistentes de la salida sin 4TN en el nombre que cambiaron",
            universo = "salida de la corrida (sin logs ni controles)", n = nrow(pre))

  faltan <- CONTRATOS_SIN_FACTORES[!vapply(CONTRATOS_SIN_FACTORES, contrato_ok, logical(1))]
  if (length(faltan)) stop("Subcorrida N incompleta; faltan contratos: ", paste(faltan, collapse = ", "))
  logline("Subcorrida N terminada en ", round(difftime(Sys.time(), t0, units = "mins"), 1),
          " min: ", length(CONTRATOS_SIN_FACTORES), " contratos, aislamiento OK.")
}
