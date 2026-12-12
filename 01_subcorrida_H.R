# ==============================================================================
# 01_subcorrida_H.R — test prerregistrado de partición por hogar (D-082)
#
# Re-corre el modelado que el test necesita con la partición entrenamiento/prueba
# POR HOGAR (codusu) en lugar de por observación: REPRO_PARTICION=hogar →
# parametros.R fija PARTICION_UNIDAD = "hogar" y agrega "H" al sufijo, de modo que
# todo lo que escribe coexiste con lo canónico (*4T) y con la subcorrida B (*4TB).
#   - Pasada A (θ del Modelo A): e07a, e07b, e07f, e07g, e07k, e07l → LPM4TH,
#     GLM4TH, SLS4TH (~22 min). e07k usa la receta de e07a_H, como en la canónica.
#   - Pasada B (θ del Modelo B): solo e07f → GLM4TBH (~5 min); la necesita la regla
#     de D-052 con hogares enteros (U1 del test).
# La partición la arma particion_80_20() (lib/particion.R) y es la misma en los seis
# scripts y en las dos pasadas: depende de {(codusu, y)} y de la semilla, y cada
# script frena (F-PART-HUELLA) si no coincide con la registrada en §12.
# Lo lee e07s_particion_hogar.R, en el proceso principal: no se re-corren e06, e08,
# e09, e10, e11, e12 ni las variantes e07c/d/h/i/m/n (diseño, sección 1.2).
#
# Frenos propios: F-SUBCORRIDA (configuración de cada pasada), F-ENTORNO y, al final,
# F-PART-AISLAMIENTO: ningún archivo de rdos/ que existía antes de empezar y no lleva
# 4TH/4TBH en el nombre cambió (fuera de rdos/logs y rdos/controles, que escriben las
# corridas). Sin salto interno: corre siempre entera (no reusa un intento anterior).
#
# Uso:   Rscript 01_subcorrida_H.R            (desde C:\formality_doc)
#        o vía 00_correr_todo.R (etapa "h_particion": proceso hijo aislado, para que
#        la partición por hogar jamás toque la corrida canónica).
# Diseño: docs/evidencia/particion_D082/DISENO_D082.md
# ==============================================================================
Sys.setenv(REPRO_PARTICION = "hogar", REPRO_MODELO_HETERO = "A",
           REPRO_PROCESO = "subcorrida_H", REPRO_SCRIPT = "01_subcorrida_H.R")
suppressPackageStartupMessages(library(here))
source(file.path(here::here(), "config", "parametros.R"))
if (!nzchar(Sys.getenv("REPRO_AJUSTE_PROYECCION", "")))   # D-105 (DP-4)
  stop("01_subcorrida_H.R: REPRO_AJUSTE_PROYECCION tiene que llegar explícita (penalizado | posterior)", call. = FALSE)
source(file.path(here::here(), "lib", "validaciones.R"))   # hard_stop() con id (D-068)
hard_stop(PARTICION_UNIDAD == "hogar" && MODELO_HETEROFACTOR == "A" && N_TRIMESTRES_TRAINING == 4L &&
            SUFIJO_MODELO_LPM == "LPM4TH",
          "01_subcorrida_H.R: la configuración del proceso hijo no es partición por hogar, Modelo A, ventana 4T, sufijo LPM4TH",
          id = "F-SUBCORRIDA", valor = paste(PARTICION_UNIDAD, MODELO_HETEROFACTOR, N_TRIMESTRES_TRAINING, SUFIJO_MODELO_LPM),
          metrica = "partición, modelo, ventana y sufijo del proceso hijo (pasada A)", universo = "configuración")
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)),
          "01_subcorrida_H.R: OPENBLAS_NUM_THREADS no vale BLAS_HILOS; el proceso hijo heredó otro entorno de cómputo (D-074)",
          id = "F-ENTORNO", valor = Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"),
          metrica = "OPENBLAS_NUM_THREADS heredado por el proceso hijo", universo = "entorno de cómputo")
.ts <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
log_h <- file.path(DIR_LOGS, paste0("subcorrida_H_", stamp, ".log"))
# D-068: los avisos de R van al archivo de la corrida (REPRO_LOG_AVISOS, lo fija el runner)
log_avisos <- Sys.getenv("REPRO_LOG_AVISOS", file.path(DIR_LOGS, paste0("avisos_subcorrida_H_", stamp, ".log")))
registrar_aviso <- function(s) function(w) {
  cat(sprintf("[%s] %s: %s\n", .ts(), s, conditionMessage(w)), file = log_avisos, append = TRUE)
  tryCatch(invokeRestart("muffleWarning"), error = function(e) NULL)
}
logline <- function(...) {
  msg <- paste0("[", .ts(), "] ", ...)
  cat(msg, "\n"); cat(msg, "\n", file = log_h, append = TRUE)
}
correr <- function(s) {
  logline("  corre ", s)
  Sys.setenv(REPRO_SCRIPT = s)
  withCallingHandlers(
    source(file.path(RUTA_SCRIPTS, s), local = new.env(parent = globalenv()),
           encoding = "UTF-8"),
    warning = registrar_aviso(s))
  gc()
}
# Orden: el de las etapas e07 del runner, sin variantes ni reportes (como la subcorrida B)
SCRIPTS_H_A <- c(
  "e07_modelos/e07a_lasso_LPM.R", "e07_modelos/e07b_postlasso_LPM.R",
  "e07_modelos/e07f_lasso_GLM.R", "e07_modelos/e07g_postlasso_GLM.R",
  "e07_modelos/e07k_lasso_SLS.R", "e07_modelos/e07l_postlasso_SLS.R"
)
SCRIPTS_H_B <- "e07_modelos/e07f_lasso_GLM.R"
hard_stop(all(basename(c(SCRIPTS_H_A, SCRIPTS_H_B)) %in% SCRIPTS_PARTICION_HOGAR),
          "01_subcorrida_H.R: corre un script que no usa particion_80_20() (SCRIPTS_PARTICION_HOGAR, §5)")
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

# ── Foto de rdos/ antes de empezar (nombre, tamaño y fecha de cada archivo) ──
# logs/ y controles/ quedan afuera: los escriben esta subcorrida y el runner.
foto_rdos <- function() {
  rel <- list.files(RUTA_OUTPUTS, recursive = TRUE, all.files = TRUE)
  rel <- rel[!grepl("^(logs|controles)/", rel)]
  fi  <- file.info(file.path(RUTA_OUTPUTS, rel))
  data.frame(rel = rel, size = fi$size, mtime = as.numeric(fi$mtime), stringsAsFactors = FALSE)
}
foto0 <- foto_rdos()
# file.info() da NA si no puede leer un archivo (uno que desaparece entre list.files() y file.info(),
# una ruta que el sistema no admite): con un NA en la foto inicial, la comparación del final no vería
# ese archivo. Condición previa sin id: no deja fila en la tabla de controles
sin_dato0 <- foto0$rel[is.na(foto0$size) | is.na(foto0$mtime)]
hard_stop(!anyNA(foto0$size) && !anyNA(foto0$mtime),
          paste0("01_subcorrida_H.R: file.info() no leyó el tamaño o la fecha de archivos de rdos/ en la foto inicial: ",
                 paste(head(sin_dato0, 10), collapse = ", "), if (length(sin_dato0) > 10) ", ..." else ""))
logline("Subcorrida H (D-082): partición ", PARTICION_UNIDAD, " | huella registrada ", substr(PARTICION_H_HUELLA, 1, 16),
        "… | n de prueba ", PARTICION_H_N_TEST, " | foto de rdos/: ", nrow(foto0), " archivos")
t0 <- Sys.time()

# ── Pasada A: θ del Modelo A ──
logline("Pasada A: Modelo ", MODELO_HETEROFACTOR, ", sufijos ", SUFIJO_MODELO_LPM, "/", SUFIJO_MODELO_GLM, "/", SUFIJO_MODELO_SLS)
for (s in SCRIPTS_H_A) correr(s)

# ── Pasada B: θ del Modelo B, solo el GLM ──
# Cada script vuelve a cargar parametros.R en el entorno global: alcanza con cambiar la
# variable. Antes de correr, la configuración de B se verifica en un entorno aparte.
Sys.setenv(REPRO_MODELO_HETERO = "B", REPRO_SCRIPT = "01_subcorrida_H.R")
cfg_B <- local({
  e <- new.env()
  invisible(capture.output(source(file.path(here::here(), "config", "parametros.R"), local = e, encoding = "UTF-8")))
  c(unidad = e$PARTICION_UNIDAD, modelo = e$MODELO_HETEROFACTOR, glm = e$SUFIJO_MODELO_GLM,
    particion = basename(e$PATH_07_PARTICION_GLM))
})
hard_stop(identical(unname(cfg_B), c("hogar", "B", "GLM4TBH", basename(PATH_07S_PARTICION_B_H))),
          "01_subcorrida_H.R: la configuración de la pasada B no es partición por hogar, Modelo B, sufijo GLM4TBH",
          id = "F-SUBCORRIDA", valor = paste(cfg_B, collapse = " "),
          metrica = "partición, modelo, sufijo y artefacto del proceso hijo (pasada B)", universo = "configuración")
logline("Pasada B: Modelo B, sufijo ", cfg_B[["glm"]])
correr(SCRIPTS_H_B)

# ── Aislamiento: nada preexistente sin 4TH/4TBH cambió ──
foto1 <- foto_rdos()
pre   <- foto0[!grepl("4TB?H", basename(foto0$rel)), ]
m     <- match(pre$rel, foto1$rel)
# which() con los NA tratados: el archivo que desapareció o que file.info() no leyó en la foto final
# cuenta como cambiado y con su nombre (un índice NA lo contaría como "NA"). La foto inicial no tiene
# NA (freno de arriba): ninguna comparación queda en NA y which() no descarta ningún archivo
cambiados <- pre$rel[which(is.na(m) | is.na(foto1$size[m]) | is.na(foto1$mtime[m]) |
                             foto1$size[m] != pre$size | foto1$mtime[m] != pre$mtime)]
nuevos_sin_sufijo <- setdiff(foto1$rel[!grepl("4TB?H", basename(foto1$rel))], foto0$rel)
if (length(nuevos_sin_sufijo))
  logline("  Archivos nuevos sin 4TH/4TBH en el nombre (no pisan nada): ", paste(nuevos_sin_sufijo, collapse = ", "))
Sys.setenv(REPRO_SCRIPT = "01_subcorrida_H.R")
hard_stop(length(cambiados) == 0,
          paste0("01_subcorrida_H.R: la subcorrida cambió archivos de rdos/ que no son suyos: ",
                 paste(head(cambiados, 10), collapse = ", "), if (length(cambiados) > 10) ", ..." else ""),
          id = "F-PART-AISLAMIENTO", valor = length(cambiados), umbral = 0L,
          metrica = "archivos preexistentes de rdos/ sin 4TH/4TBH en el nombre que cambiaron",
          universo = "rdos/ (sin logs ni controles)", n = nrow(pre))

faltan <- CONTRATOS_PARTICION_H[!vapply(CONTRATOS_PARTICION_H, contrato_ok, logical(1))]
if (length(faltan)) stop("Subcorrida H incompleta; faltan contratos: ", paste(faltan, collapse = ", "))
logline("Subcorrida H terminada en ", round(difftime(Sys.time(), t0, units = "mins"), 1),
        " min: ", length(CONTRATOS_PARTICION_H), " contratos, aislamiento OK.")
