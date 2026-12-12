# ==============================================================================
# 01_subcorrida_B.R — comparación A/B del cap. 6 dentro del pipeline (D-046)
#
# Re-corre el modelado (e07a/f/k + post-LASSO e07b/g/l) y el backcasting
# (e08a/b/c) con los θ del MODELO B del heterofactor: REPRO_MODELO_HETERO=B →
# parametros.R fija MODELO_HETEROFACTOR = "B" y los sufijos pasan a
# LPM4TB/GLM4TB/SLS4TB, de modo que todos los outputs coexisten con los
# canónicos (*4T, Modelo A, D-007). Lo que el cap. 6 compara (desvío entre la
# probabilidad media predicha y la tasa observada, con los factores de uno y
# otro modelo) sale de los contratos e08*_contrato_backcasting_*4TB.
#
# Reemplaza al insumo congelado insumos/archivo_thetaB (R5), que era una
# corrida vieja no reproducible: desde D-046 nada entra al cap. 6 que no haya
# producido esta corrida.
#
# Uso:   Rscript 01_subcorrida_B.R            (desde C:\formality_doc)
#        o vía 00_correr_todo.R (etapa "b_modelo": proceso hijo aislado, para
#        que el override del modelo jamás toque la corrida canónica).
# ==============================================================================
Sys.setenv(REPRO_MODELO_HETERO = "B", REPRO_PROCESO = "subcorrida_B", REPRO_SCRIPT = "01_subcorrida_B.R")
suppressPackageStartupMessages(library(here))
source(file.path(here::here(), "config", "parametros.R"))
if (!nzchar(Sys.getenv("REPRO_AJUSTE_PROYECCION", "")))   # D-105 (DP-4)
  stop("01_subcorrida_B.R: REPRO_AJUSTE_PROYECCION tiene que llegar explícita (penalizado | posterior)", call. = FALSE)
source(file.path(here::here(), "lib", "validaciones.R"))   # hard_stop() con id (D-068)
hard_stop(MODELO_HETEROFACTOR == "B" && N_TRIMESTRES_TRAINING == 4L && SUFIJO_MODELO_LPM == "LPM4TB",
          "01_subcorrida_B.R: la configuración del proceso hijo no es Modelo B, ventana 4T, sufijo LPM4TB",
          id = "F-SUBCORRIDA", valor = paste(MODELO_HETEROFACTOR, N_TRIMESTRES_TRAINING, SUFIJO_MODELO_LPM),
          metrica = "modelo, ventana y sufijo del proceso hijo", universo = "configuración")
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)),
          "01_subcorrida_B.R: OPENBLAS_NUM_THREADS no vale BLAS_HILOS; el proceso hijo heredó otro entorno de cómputo (D-074)",
          id = "F-ENTORNO", valor = Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"),
          metrica = "OPENBLAS_NUM_THREADS heredado por el proceso hijo", universo = "entorno de cómputo")
.ts <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
log_b <- file.path(DIR_LOGS, paste0("subcorrida_B_", stamp, ".log"))
# D-068: los avisos de R van al archivo de la corrida (REPRO_LOG_AVISOS, lo fija el runner)
log_avisos <- Sys.getenv("REPRO_LOG_AVISOS", file.path(DIR_LOGS, paste0("avisos_subcorrida_B_", stamp, ".log")))
registrar_aviso <- function(s) function(w) {
  cat(sprintf("[%s] %s: %s\n", .ts(), s, conditionMessage(w)), file = log_avisos, append = TRUE)
  tryCatch(invokeRestart("muffleWarning"), error = function(e) NULL)
}
logline <- function(...) {
  msg <- paste0("[", .ts(), "] ", ...)
  cat(msg, "\n"); cat(msg, "\n", file = log_b, append = TRUE)
}
# Orden: idéntico al de las etapas e07/e08 del runner, sin variantes de tiempo e
# interacciones (e07c/d, h/i, m/n), sin reportes ni comparativos: el cap. 6 solo
# necesita el backcasting con los θ del B.
SCRIPTS_B <- c(
  "e07_modelos/e07a_lasso_LPM.R", "e07_modelos/e07b_postlasso_LPM.R",
  "e07_modelos/e07f_lasso_GLM.R", "e07_modelos/e07g_postlasso_GLM.R",
  "e07_modelos/e07k_lasso_SLS.R", "e07_modelos/e07l_postlasso_SLS.R",
  "e08_backcasting/e08a_backcasting_LPM.R",
  "e08_backcasting/e08b_backcasting_GLM.R",
  "e08_backcasting/e08c_backcasting_SLS.R"
)
CONTRATOS_B <- c(
  paste0(c("e07a", "e07f", "e07k"), "_contrato_lasso_",       c("LPM", "GLM", "SLS"), "4TB.rds"),
  paste0(c("e07b", "e07g", "e07l"), "_contrato_postlasso_",   c("LPM", "GLM", "SLS"), "4TB.rds"),
  paste0(c("e08a", "e08b", "e08c"), "_contrato_backcasting_", c("LPM", "GLM", "SLS"), "4TB.rds")
)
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
if (all(vapply(CONTRATOS_B, contrato_ok, logical(1)))) {
  logline("SKIP subcorrida B — los 9 contratos *4TB ya existen y son legibles.")
} else {
  logline("Subcorrida B: Modelo ", MODELO_HETEROFACTOR, ", sufijos ",
          SUFIJO_MODELO_LPM, "/", SUFIJO_MODELO_GLM, "/", SUFIJO_MODELO_SLS)
  t0 <- Sys.time()
  for (s in SCRIPTS_B) {
    logline("  corre ", s)
    Sys.setenv(REPRO_SCRIPT = s)
    withCallingHandlers(
      source(file.path(RUTA_SCRIPTS, s), local = new.env(parent = globalenv()),
             encoding = "UTF-8"),
      warning = registrar_aviso(s))
    gc()
  }
  faltan <- CONTRATOS_B[!vapply(CONTRATOS_B, contrato_ok, logical(1))]
  if (length(faltan)) stop("Subcorrida B incompleta; faltan contratos: ",
                           paste(faltan, collapse = ", "))
  logline("Subcorrida B terminada en ",
          round(difftime(Sys.time(), t0, units = "mins"), 1), " min.")
}
