# ==============================================================================
# _common.R — Generador de la capa de presentación del paper (D-071, 28/10/2026)
# Lee los contratos del pipeline único (la tesis, formality_repro) y define las macros
# que consume el manuscrito LaTeX de Bárbara (RESTATSubmission.tex, \input{dynamic-macros.tex}).
# Lo invoca _pre-render.R; los .qmd archivados también lo cargan en su setup chunk.
# Provides: contract loading, defensive access, figure path resolution, formatters
# Diseño y estado: paper/CAPA_PRESENTACION.md
# ==============================================================================

suppressPackageStartupMessages({
  library(here)
  library(knitr)
  library(kableExtra)
})

# ── 1. PATHS ─────────────────────────────────────────────────────────────────
# here::here() detects paper/ as root (because of _quarto.yml).
# The actual project root is one level up.
PAPER_DIR     <- here::here()
PROJECT_ROOT  <- normalizePath(file.path(PAPER_DIR, ".."), winslash = "/")

# Raíz de contratos (D-071: pipeline único en la tesis). Orden de resolución, sin fallback
# silencioso y sin rutas absolutas (D-049):
#   1. FORMALITY_CONTRATOS: un directorio de contratos (p. ej. rdos/contratos de la tesis, para
#      mirar una corrida todavía no aceptada);
#   2. PROJECT_ROOT/rdos/contratos si contiene contratos con nombres D-022 (replication package);
#   3. PROJECT_ROOT/../formality_doc/referencia/contratos: el checkout hermano de la tesis, con
#      la corrida aceptada (verificada a 1e-12 por su 99_verificar.R);
#   4. error con las tres rutas probadas.
# HC documentado: el centinela es un contrato D-022 que todo pipeline de la tesis produce, y
# "formality_doc" es el nombre convenido del checkout hermano.
.CENTINELA_D022 <- "e05e_contrato_ich.rds"
resolver_dir_contratos <- function() {
  env     <- Sys.getenv("FORMALITY_CONTRATOS", unset = "")
  propio  <- file.path(PROJECT_ROOT, "rdos", "contratos")
  hermano <- normalizePath(file.path(PROJECT_ROOT, "..", "formality_doc", "referencia", "contratos"),
                           winslash = "/", mustWork = FALSE)
  tiene <- function(d) nzchar(d) && dir.exists(d) && file.exists(file.path(d, .CENTINELA_D022))
  if (nzchar(env)) {
    if (!tiene(env)) stop("FORMALITY_CONTRATOS no contiene ", .CENTINELA_D022, ": ", env, call. = FALSE)
    return(list(dir = normalizePath(env, winslash = "/"), origen = "entorno",
                raiz_tesis = normalizePath(file.path(env, "..", ".."), winslash = "/", mustWork = FALSE)))
  }
  if (tiene(propio))  return(list(dir = propio,  origen = "propio",  raiz_tesis = NA_character_))
  if (tiene(hermano)) return(list(dir = hermano, origen = "hermano",
                                  raiz_tesis = normalizePath(file.path(hermano, "..", ".."), winslash = "/")))
  stop("No encuentro contratos con nombres D-022 (centinela ", .CENTINELA_D022, "). Probé:\n",
       "  FORMALITY_CONTRATOS = '", env, "'\n  ", propio, "\n  ", hermano, call. = FALSE)
}
.res_contratos   <- resolver_dir_contratos()
DIR_CONTRATOS    <- .res_contratos$dir
ORIGEN_CONTRATOS <- .res_contratos$origen
RAIZ_TESIS       <- .res_contratos$raiz_tesis
rm(.res_contratos)
DIR_FIGURAS   <- file.path(PROJECT_ROOT, "rdos", "figuras")
DIR_REPORTES  <- file.path(PROJECT_ROOT, "rdos", "reportes")
DIR_DATOS     <- file.path(PROJECT_ROOT, "rdos", "datos")

# Figuras en inglés (paso 4, D-078; figuras_en.R): los objetos ggplot que la tesis congeló en
# referencia/figuras/, su tabla de SHA-256 y tamaño de página en MANIFEST.md, y los PDF de su corrida en
# rdos/figuras/ (solo para el control de reimpresión). NA si los contratos no vienen de un checkout de la
# tesis. El diccionario es el del paper, congelado en script/ (se lee, no se edita).
DIR_FIGURAS_TESIS     <- if (is.na(RAIZ_TESIS)) NA_character_ else file.path(RAIZ_TESIS, "referencia", "figuras")
DIR_FIGURAS_PDF_TESIS <- if (is.na(RAIZ_TESIS)) NA_character_ else file.path(RAIZ_TESIS, "rdos", "figuras")
PATH_MANIFEST_TESIS   <- if (is.na(RAIZ_TESIS)) NA_character_ else file.path(RAIZ_TESIS, "MANIFEST.md")
PATH_DICCIONARIO      <- file.path(PROJECT_ROOT, "script", "config", "diccionario_presentacion.R")
# Suplemento curado del diccionario para las figuras (textos nuevos de la tesis; script/ está congelado)
PATH_DICC_FIGURAS     <- file.path(PAPER_DIR, "diccionario_figuras.csv")
# Canon visual del paper (opción B, «Canon del paper», Germán, 30/10): su theme_paper(), congelado en script/
PATH_TEMA_CANON       <- file.path(PROJECT_ROOT, "script", "funciones", "theme_paper.R")
# Funciones públicas del puente de la EPH (reconstrucción de los agregados que el INDEC dejó de publicar). Viven en el
# repositorio del diccionario, fuera de la tesis y del paper; se leen, no se editan. NA si no está en esta máquina.
# HC documentado: ruta a un tercer repositorio que ningún contrato contiene; se mueve con la variable de entorno EPH_FULL.
PATH_BRIDGE_EPH       <- local({
  p <- file.path(Sys.getenv("EPH_FULL", "C:/oes/eph_full"), "dataverse", "scripts_publicos", "bridge_eph.R")
  if (file.exists(p)) p else NA_character_
})
DIR_FIGURAS_EN        <- file.path(PAPER_DIR, "figuras_en")

# ── 1b. MODEL SUFFIXES ──────────────────────────────────────────────
# Ventana principal de entrenamiento. Espejo D-065 de la regla de la tesis
# (formality_doc/config/parametros.R l. 70, docs/METAPARAMETROS.md):
#   REPRO_VENTANA_T <- as.integer(Sys.getenv("REPRO_VENTANA_T", "4"))
# HC documentado: el default 4 es el mismo metaparámetro, anotado en los dos proyectos.
VENTANA_T <- as.integer(Sys.getenv("REPRO_VENTANA_T", "4"))
SUF_LPM <- paste0("LPM", VENTANA_T, "T")
SUF_GLM <- paste0("GLM", VENTANA_T, "T")
SUF_SLS <- paste0("SLS", VENTANA_T, "T")
if (!file.exists(file.path(DIR_CONTRATOS, paste0("e07f_contrato_lasso_", SUF_GLM, ".rds")))) {
  stop("No existe e07f_contrato_lasso_", SUF_GLM, ".rds en ", DIR_CONTRATOS,
       " (REPRO_VENTANA_T = ", VENTANA_T, ")", call. = FALSE)
}

# ── 1c. QUARTER FORMATTER ─────────────────────────────────────────────────
#' Format quarter strings for display: any variant → YYYYQ#
#' Handles: "2024_T4" → "2024Q4", "T4_2024" → "2024Q4", "2024_Q4" → "2024Q4"
fmt_qtr <- function(x) {
  x <- gsub("^T([1-4])[_](\\d{4})$", "\\2Q\\1", x)   # T4_2016 → 2016Q4
  x <- gsub("(\\d{4})[_]T([1-4])", "\\1Q\\2", x)      # 2016_T4 → 2016Q4
  x <- gsub("(\\d{4})[_]Q([1-4])", "\\1Q\\2", x)      # 2016_Q4 → 2016Q4
  x
}

# ── 2. LAZY CONTRACT LOADER ─────────────────────────────────────────────────
# Contracts are .rds files (some up to 84 MB). Load on first access only.

.contract_cache <- new.env(parent = emptyenv())

#' Load a contract by name (without extension or directory)
#' @param name Character. E.g. paste0("e07g_contrato_postlasso_", SUF_GLM)
#' @param required Logical. If FALSE, return NULL silently when not found.
#' @return The contract object (typically a named list), or NULL if not found and not required
get_contract <- function(name, required = TRUE) {
  if (!exists(name, envir = .contract_cache)) {
    path <- file.path(DIR_CONTRATOS, paste0(name, ".rds"))
    if (!file.exists(path)) {
      if (required) {
        stop("Contract not found: ", path,
             "\nAvailable: ", paste(list.files(DIR_CONTRATOS, pattern = "\\.rds$"), collapse = ", "))
      } else {
        message("  Contract not yet generated: ", name, ".rds — run its script first")
        return(NULL)
      }
    }
    assign(name, readRDS(path), envir = .contract_cache)
  }
  get(name, envir = .contract_cache)
}

# ── 3. DEFENSIVE ACCESS ─────────────────────────────────────────────────────
# Ported from script/auxiliar/00_validar_notas_vs_contratos.R (lines 40-74)

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0 && !is.na(a[1])) a else b

#' Load an .rds file with informative error if not found
safe_load <- function(path, nombre = NULL) {
  n <- nombre %||% basename(path)
  tryCatch(readRDS(path), error = function(e) {
    message("  Warning: not found: ", n, " (", path, ")")
    NULL
  })
}

#' Defensive nested access to list fields
#' @param obj A named list (contract)
#' @param ... Character keys for nested access: safe_get(obj, "level1", "level2")
#' @return Scalar numeric, or NA_real_ if any level is missing
safe_get <- function(obj, ...) {
  keys <- c(...)
  r    <- obj
  for (k in keys) {
    if (is.null(r))                           return(NA_real_)
    if (is.list(r) && k %in% names(r))        r <- r[[k]]
    else                                       return(NA_real_)
  }
  if (is.numeric(r) && length(r) == 1)        r
  else if (length(r) == 1) suppressWarnings(as.numeric(r))
  else NA_real_
}

#' Try multiple field paths, return first non-NA
#' @param obj A named list (contract)
#' @param ... Each argument is a character vector of keys to try
safe_get_try <- function(obj, ...) {
  paths <- list(...)
  for (keys in paths) {
    val <- do.call(safe_get, c(list(obj), as.list(keys)))
    if (!is.na(val)) return(val)
  }
  NA_real_
}

#' Print top-level field names of a contract (for debugging)
campos_disponibles <- function(obj, prefijo = "") {
  if (is.null(obj)) return(paste0(prefijo, ": contract NULL"))
  nms <- names(obj)
  if (length(nms) == 0) return(paste0(prefijo, ": no names"))
  paste0(prefijo, ": ", paste(nms, collapse = ", "))
}

# ── 4. FIGURE PATH RESOLVER ─────────────────────────────────────────────────
# LaTeX used bare filenames; Quarto needs full relative paths from paper/

.fig_index <- NULL

#' Resolve a figure basename to its full path relative to paper/
#' @param fname Character. The bare filename, e.g. "09a_comp_modelado_roc_pr_01.pdf"
#' @return Character. Relative path from paper/, e.g. "../rdos/figuras/09a_comp_modelado/..."
fig_path <- function(fname) {
  if (is.null(.fig_index)) {
    # Scan figuras/ and reportes/ for all PDFs and PNGs
    figs <- list.files(DIR_FIGURAS, pattern = "\\.(pdf|png)$",
                       recursive = TRUE, full.names = TRUE)
    reps <- list.files(DIR_REPORTES, pattern = "\\.(pdf|png)$",
                       full.names = TRUE)
    all_files <- c(figs, reps)
    # Build lookup: basename -> full path
    .fig_index <<- setNames(all_files, basename(all_files))
  }
  path <- .fig_index[[fname]]
  if (is.null(path)) stop("Figure not found: ", fname,
                          "\nSearched in: ", DIR_FIGURAS, " and ", DIR_REPORTES)
  # Return path relative to paper/ directory
  # Full paths are like C:/formalidad_rev/rdos/figuras/...
  # From paper/, that's ../rdos/figuras/...
  sub(paste0("^", gsub("\\\\", "/", PROJECT_ROOT), "/?"), "../", gsub("\\\\", "/", path))
}

# ── 5. FORMATTING HELPERS ────────────────────────────────────────────────────
# For inline R expressions in the paper text

#' Format a number with fixed decimal places
fmt_num <- function(x, digits = 3) {
  if (is.na(x)) return("\\textbf{??}")
  formatC(x, format = "f", digits = digits)
}

#' Format as percentage (appends \%)
fmt_pct <- function(x, digits = 1) {
  if (is.na(x)) return("\\textbf{??\\%}")
  paste0(formatC(x, format = "f", digits = digits), "\\%")
}

#' Format integer with dot as thousands separator (Argentine convention)
fmt_int <- function(x) {
  if (is.na(x)) return("\\textbf{??}")
  format(round(x), big.mark = ".", decimal.mark = ",")
}

#' Format correlation coefficient (4 decimal places)
fmt_cor <- function(x, digits = 4) {
  if (is.na(x)) return("\\textbf{??}")
  formatC(x, format = "f", digits = digits)
}

#' Format a number for siunitx \num{} command
fmt_si <- function(x, digits = 0) {
  if (is.na(x)) return("\\textbf{??}")
  paste0("\\num{", formatC(round(x), format = "d", big.mark = ""), "}")
}

# ── 6. KNITR OPTIONS ────────────────────────────────────────────────────────
knitr::opts_chunk$set(
  echo    = FALSE,
  warning = FALSE,
  message = FALSE,
  fig.pos = "H"
)

# ── 7. DYNAMIC LATEX MACROS ──────────────────────────────────────────────────
# Generate \newcommand definitions from contracts. Called once in index.qmd setup.
# Usage in LaTeX: \pctObserved instead of 68.6\%

define_paper_macros <- function() {
  # Helper: define a LaTeX macro
  mac <- function(name, value) {
    paste0("\\gdef\\", name, "{", value, "}")
  }

  # Helper formatters for macros — NA produces \textbf{??} placeholder
  na_placeholder <- "\\textbf{??}"
  f4 <- function(x) if (is.na(x)) na_placeholder else formatC(x, format = "f", digits = 4)
  f3 <- function(x) if (is.na(x)) na_placeholder else formatC(x, format = "f", digits = 3)
  f2 <- function(x) if (is.na(x)) na_placeholder else formatC(x, format = "f", digits = 2)
  f1 <- function(x) if (is.na(x)) na_placeholder else formatC(x, format = "f", digits = 1)
  f0 <- function(x) if (is.na(x)) na_placeholder else formatC(round(x), format = "d", big.mark = ",")
  fpct <- function(x) if (is.na(x)) na_placeholder else paste0(f1(x), "\\%")
  as_char <- function(x) if (is.na(x)) na_placeholder else as.character(x)

  # --- Load contracts ---
  c10m_obj <- get_contract("e09m_contrato_sparsity", required = FALSE)
  sp_tbl <- if (!is.null(c10m_obj)) c10m_obj$sparsity_table else NULL
  c10n <- get_contract("e09n_contrato_subgroup", required = FALSE)
  # Brechas por subgrupo de la serie puente (decisión de Germán del 1/12/2026: «Sí, rehacela»). Salen de
  # e13d$tabla_grupos, regla A, trimestres históricos sin pandemia. e09n clasifica a todos los ocupados con el umbral
  # de todos los ocupados y su columna híbrida no es la serie puente: queda para las matrices de confusión y el error
  # de calibración. `cgp` lleva los mismos nombres de campo que e09n, así las macros de abajo no cambian de forma.
  cgp <- local({
    e13 <- get_contract("e13d_contrato_regla_umbral", required = FALSE)
    tg <- as.data.frame(e13$tabla_grupos)
    if (!all(c("periodos", "dimension", "grupo", "tasa_A", "tasa_legacy", "gap_A_pp") %in% names(tg))) return(NULL)
    tg <- tg[tg$periodos == "historico_sin_pandemia", , drop = FALSE]
    de <- function(dimension, nombre) {
      d <- tg[tg$dimension == dimension, , drop = FALSE]
      setNames(data.frame(as.character(d$grupo), d$tasa_A, d$tasa_legacy, d$gap_A_pp, stringsAsFactors = FALSE),
               c(nombre, "tasa_hybrid", "tasa_legacy", "gap_pp"))
    }
    reg <- de("region", "region"); edad <- de("grupo_edad", "grupo_edad"); sexo <- de("sexo", "sexo")
    if (nrow(reg) != 6 || nrow(edad) != 5 || !setequal(sexo$sexo, c("Varones", "Mujeres"))) return(NULL)
    list(tab_region = reg, tab_edad = edad[order(edad$grupo_edad), ], tab_sexo = sexo,
         gap_sexo = c(sexo$gap_pp[sexo$sexo == "Varones"], sexo$gap_pp[sexo$sexo == "Mujeres"]),
         gap_region_min = min(reg$gap_pp), gap_region_max = max(reg$gap_pp),
         n_trim = length(setdiff(e13$trimestres$serie_modelo, e13$trimestres$pandemia)))
  })

  c10d  <- get_contract("e09e_contrato_calibracion", required = FALSE)
  c07d_glm <- get_contract(paste0("e07i_contrato_interacciones_", SUF_GLM), required = FALSE)
  c07d_lpm <- get_contract(paste0("e07d_contrato_interacciones_", SUF_LPM), required = FALSE)
  c07d_sls <- get_contract(paste0("e07n_contrato_interacciones_", SUF_SLS), required = FALSE)
  c09c  <- get_contract("e08k_contrato_comp_hibrido")
  # Decisión n.º 17 (Germán, 1/12/2026): las series híbridas por familia, sus correlaciones, sus RMSE y la diferencia
  # entre agregar por umbral y por suma de probabilidades se leen sobre ocupados, el universo de la serie puente. La
  # tesis las guarda en e08k$ocupados (D-109), con los mismos nombres de campo que sobre la PEA. Los campos del
  # primer nivel de e08k siguen siendo los de la PEA y quedan para la extensión con desocupados.
  c09o  <- c09c$ocupados
  # Decisión n.º 18 (Germán, 1/12/2026): Youden medido sobre el bloque no asalariado (e08k$youden_bloque, D-110)
  c09y  <- c09c$youden_bloque
  # Serie puente del paper: la híbrida sobre ocupados de la tesis (decisión de Germán del 17/11/2026, grupo A de
  # proyecto/evidencia/paquete_barbara_20261117/PLAN_serie_ocupados.md). Se arma con los nombres de columna de
  # e08k$series_trimestrales (quarter, old_measure, glm_hybrid, en por ciento), así los bloques que leen la serie
  # no cambian de forma. e08k queda para las híbridas por modelo y para la extensión con desocupados.
  c11i  <- get_contract("e11i_contrato_capitulo_argentina")
  c13d  <- get_contract("e13d_contrato_regla_umbral")
  st_puente <- local({
    sn <- c11i$serie_nacional
    if (!is.data.frame(sn) || !all(c("periodo_id", "estimada_hibrida", "oficial_condform") %in% names(sn))) return(NULL)
    data.frame(quarter = as.character(sn$periodo_id), old_measure = 100 * sn$oficial_condform,
               glm_hybrid = 100 * sn$estimada_hibrida, stringsAsFactors = FALSE)
  })
  # Tamaño de los bloques de la serie puente, sobre ocupados (e09d): observado (medida anterior y observado con la
  # regla dual) y predicho por el modelo. Vector con nombres; NA si el contrato no trae n_por_origen.
  n_puente <- local({
    vacio <- setNames(rep(NA_real_, 5), c("medida_vieja", "observado_dual", "predicho", "observado", "total"))
    po <- get_contract("e09d_contrato_ci_bootstrap")$n_por_origen
    if (!is.data.frame(po) || !all(c("origen", "Freq") %in% names(po))) return(vacio)
    n <- setNames(as.numeric(po$Freq), as.character(po$origen))
    if (!all(c("medida_vieja", "modelo", "observado_dual") %in% names(n)) || length(n) != 3) return(vacio)
    setNames(c(n[["medida_vieja"]], n[["observado_dual"]], n[["modelo"]], n[["medida_vieja"]] + n[["observado_dual"]], sum(n)),
             names(vacio))
  })
  # Primer trimestre del cuestionario rediseñado, leído del contrato (D-098: 2023_T4). "AAAA_TN" ordena como texto.
  trim_rediseno <- local({
    v <- c11i$primer_trimestre_rediseno
    if (is.character(v) && length(v) == 1) v else NA_character_
  })
  c07b_glm <- get_contract(paste0("e07g_contrato_postlasso_", SUF_GLM))
  c07b_lpm <- get_contract(paste0("e07b_contrato_postlasso_", SUF_LPM))
  c07b_sls <- get_contract(paste0("e07l_contrato_postlasso_", SUF_SLS))
  c07a_glm <- get_contract(paste0("e07f_contrato_lasso_", SUF_GLM))
  c07a_lpm <- get_contract(paste0("e07a_contrato_lasso_", SUF_LPM))
  c07a_sls <- get_contract(paste0("e07k_contrato_lasso_", SUF_SLS))
  c08_glm  <- get_contract(paste0("e08b_contrato_backcasting_", SUF_GLM))
  c08_lpm  <- get_contract(paste0("e08a_contrato_backcasting_", SUF_LPM))
  c08_sls  <- get_contract(paste0("e08c_contrato_backcasting_", SUF_SLS))
  c09b     <- get_contract("e08j_contrato_comp_retropredictivo")
  c06      <- get_contract("e06c_contrato_heterofactor")
  c06b     <- get_contract("e06d_contrato_diagnostico_theta")
  c05      <- get_contract("e06b_contrato_proxies")
  c03b     <- get_contract("e05e_contrato_ich")
  # Agregado 5 (D-075): la elección entre los modelos A y B. Criterio prerregistrado (e07r), chequeos externos (e06e),
  # subcorrida B del LASSO y del backcasting (sufijo GLM4TB), reproducción de las cargas (e09a, e09b). Los nombres
  # c10a/c10b siguen el mapa de CAPA §5 (10a → e09a, 10b → e09b).
  c07r       <- get_contract("e07r_contrato_seleccion_theta")
  c06e       <- get_contract("e06e_contrato_comparativo")
  c07a_glm_b <- get_contract(paste0("e07f_contrato_lasso_", SUF_GLM, "B"))
  c08_glm_b  <- get_contract(paste0("e08b_contrato_backcasting_", SUF_GLM, "B"))
  c10a       <- get_contract("e09a_contrato_robustness_hetero")
  c10b       <- get_contract("e09b_contrato_comparacion_modeloA")
  # Lector de cargas por proxy y columna del data.frame e06c$loadings (NA si la proxy no está)
  ab_carga <- function(proxy, col) { ld <- c06$loadings; v <- ld[[col]][ld$proxy == proxy]; if (length(v) == 1) v else NA_real_ }
  # Varianza de una proxy explicada por theta_B en el Modelo A, en %: alpha^2 / (alpha^2 + sigma^2) (proxies estandarizadas)
  ab_var_share <- function(proxy) { a <- ab_carga(proxy, "alpha_B_mA"); s <- ab_carga(proxy, "sigma_mA"); 100 * a^2 / (a^2 + s^2) }
  # Umbral de |d| del chequeo 2 de e06e, leído del texto de la regla («> 0 y |d|≥0.30»): el contrato no lo trae como número
  ab_umbral_d <- suppressWarnings(as.numeric(sub("^.*?([0-9]+\\.[0-9]+)\\s*$", "\\1", as.character(c06e$tabla_comparativa$umbral[2]))))
  # T5-17 del chequeo general (Paper 20, 4/12/2026): los umbrales del ΔR² (fila «formalidad ~ θ_AB», «> 0.02») y de
  # la correlación con el decil (filas «decil_ing», «pos y < 0.80» y «< 0.80»), leídos del mismo texto de la regla.
  # Las filas se eligen por su rótulo, no por posición. Frenos: el ΔR² queda en ?? si algún modelo deja de cumplirlo
  # (la nota dice que los dos fallan solo los dos chequeos del decil); el del decil, si las dos filas dejan de tener el
  # mismo umbral, si alguno de los dos modelos deja de fallarlas o si alguna de las cuatro correlaciones deja de
  # superar el umbral (la nota dice que los dos las fallan con la correlación por encima de él).
  ab_umbral_fila <- function(patron) {
    tc <- as.data.frame(c06e$tabla_comparativa)
    i  <- grep(patron, tc$metrica, fixed = TRUE)
    v  <- suppressWarnings(as.numeric(sub("^.*?([0-9]+\\.[0-9]+).*$", "\\1", as.character(tc$umbral[i]))))
    list(v = v, ok = as.matrix(tc[i, c("ok_a", "ok_b"), drop = FALSE]),
         val = suppressWarnings(as.numeric(as.matrix(tc[i, c("val_a", "val_b"), drop = FALSE]))))
  }
  ab_umbral_r2 <- local({
    u <- ab_umbral_fila("formalidad ~")
    if (length(u$v) == 1 && !is.na(u$v) && isTRUE(all(u$ok))) u$v else NA_real_
  })
  ab_umbral_decil <- local({
    u <- ab_umbral_fila("decil_ing")
    # la nota dice «above»: además de fallar, las cuatro correlaciones tienen que quedar por encima del umbral
    if (length(u$v) == 2 && !anyNA(u$v) && u$v[1] == u$v[2] && isTRUE(!any(u$ok)) &&
        length(u$val) == 4 && !anyNA(u$val) && all(u$val > u$v[1])) u$v[1] else NA_real_
  })
  # D-082 (partición por hogar, e07s). Las macros hh* son espejo de cap7.h_* de la tesis.
  # D-090 (5/11/2026): e06h (robustez de la cuadratura, D-083) y la subcorrida E (e07f GLM4TE) se retiraron de la tesis;
  # el heterofactor canónico se estima por la verosimilitud exacta y la referencia ya no trae esos contratos.
  c07s     <- get_contract("e07s_contrato_particion_hogar")
  ex_txt   <- function(x) if (length(x) != 1 || is.na(x)) na_placeholder else as.character(x)
  # Rótulos ingleses de las proxies (los del manuscrito), para nombrar la proxy de referencia de θ_B; NA si falta
  ab_proxy_en <- c(rezago_escolar_cohorte = "school delay", clima_educativo_hogar = "household educational climate",
                   emparejamiento_selectivo = "assortative matching", calificacion_norm = "occupational qualification",
                   entropia_estabilidad = "labour-stability entropy", residual_vivienda = "housing residual",
                   busqueda_formal = "formal search intensity")
  # Rótulos ingleses del estimador del heterofactor (e06c$estimador y $puntaje son strings en castellano del pipeline)
  hetero_en <- c(exacta = "exact marginal likelihood (closed form)", `media posterior exacta` = "exact posterior mean")
  hetero_lbl <- function(x) { x <- as.character(x); if (length(x) != 1 || is.na(x) || !x %in% names(hetero_en)) na_placeholder else unname(hetero_en[x]) }
  # Criterio de base_core (e06c$config$base_core_criterio, "n_cog >= 3 AND n_socio >= 2") escrito en LaTeX matemático
  hetero_criterio_tex <- function(x) {
    if (length(x) != 1 || is.na(x)) return(na_placeholder)
    x <- gsub("n_([a-z]+)\\s*>=\\s*([0-9]+)", "$n_{\\\\mathrm{\\1}} \\\\geq \\2$", x)
    x <- gsub("n_([a-z]+)\\s*<=\\s*([0-9]+)", "$n_{\\\\mathrm{\\1}} \\\\leq \\2$", x)
    gsub("\\s+AND\\s+", " and ", x)
  }
  # Paso 5 (D-071): ventana de entrenamiento 4T vs 5T (e09p) y recorrido de selección de variables (e07q)
  c09p     <- get_contract("e09p_contrato_ventanas")
  c07q     <- get_contract("e07q_contrato_recorrido")
  # Ronda GT (1/12/2026, decisión n.º 4 de los autores): prueba de neutralidad temporal en la ventana de robustez,
  # la que e09p compara con la principal (hoy, la de cinco trimestres, que suma 2025Q4). Su etiqueta se lee de
  # e09p$metricas$ventana; queda NA si e09p no trae exactamente una ventana distinta de la principal.
  vent_ppal <- paste0(VENTANA_T, "T")
  vent_rob  <- local({
    v <- setdiff(unique(as.character(c09p$metricas$ventana)), vent_ppal)
    if (length(v) == 1 && !is.na(v)) v else NA_character_
  })
  # boot_temporal del contrato de tiempo de una familia en la ventana de robustez (una fila por término agregado:
  # variable, seleccion_pct, coef_media_cond, ...). NULL si no hay ventana de robustez o el contrato no lo trae.
  bt_rob <- function(prefijo, suf) {
    if (is.na(vent_rob)) return(NULL)
    bt <- get_contract(paste0(prefijo, sub(paste0(vent_ppal, "$"), vent_rob, suf)))$boot_temporal
    if (is.data.frame(bt) && all(c("variable", "seleccion_pct", "coef_media_cond") %in% names(bt))) bt else NULL
  }
  bt_rob_lpm <- bt_rob("e07c_contrato_tiempo_", SUF_LPM)
  bt_rob_glm <- bt_rob("e07h_contrato_tiempo_", SUF_GLM)
  bt_rob_sls <- bt_rob("e07m_contrato_tiempo_", SUF_SLS)
  # Tasa de inclusión bootstrap, en %, de las filas de boot_temporal cuyo nombre cumple el patrón (el máximo si hay
  # más de una). NA si no hay ninguna.
  # HC documentado: «periodo_num» y «anio_» son los nombres con que e07c, e07h y e07m guardan los dos términos de la
  # prueba en boot_temporal$variable (cols_temporales_recipe: periodo_num y anio_X2025); ningún campo los rotula.
  temp_sel <- function(bt, patron) {
    v <- if (is.null(bt)) numeric(0) else bt$seleccion_pct[grepl(patron, as.character(bt$variable))]
    if (length(v) == 0 || anyNA(v)) NA_real_ else max(v)
  }
  # Control sin macro. El texto dice que el coeficiente del índice de período es negativo en promedio en las
  # muestras donde entra (boot_temporal$coef_media_cond; bloques NEU-02 y NEU-07 de la ronda). Si una corrida lo
  # desmiente en alguna familia, avisa para corregir el texto.
  local({
    cm <- vapply(list(bt_rob_lpm, bt_rob_glm, bt_rob_sls), function(bt) {
      v <- if (is.null(bt)) numeric(0) else bt$coef_media_cond[as.character(bt$variable) == "periodo_num"]
      if (length(v) == 1) v else NA_real_
    }, numeric(1))
    if (anyNA(cm) || any(cm >= 0)) {
      message("  Warning: neutralidad temporal, ventana ", vent_rob, ": coef_media_cond de periodo_num no es negativo ",
              "en las tres familias; revisar «negative on average» en JAEsubmission.tex (bloques NEU-02 y NEU-07)")
    }
  })
  # Paso c (D-071): validación placebo por pseudo-retropredicción (e12a targets, e12b LASSO y e12c retropredicción
  # por target, más los contratos de fidelidad del arnés); e12d aporta las figuras y el umbral de n de la Figura F.1
  c12a     <- get_contract("e12a_contrato_targets")
  c12b_cob <- get_contract(paste0("e12b_contrato_lasso_cobertura_paga_", SUF_GLM))
  c12b_sub <- get_contract(paste0("e12b_contrato_lasso_subocupacion_", SUF_GLM))
  c12b_est <- get_contract(paste0("e12b_contrato_lasso_empleo_estatal_", SUF_GLM))
  c12b_fid <- get_contract(paste0("e12b_contrato_lasso_fidelidad_", SUF_GLM))
  c12c_cob <- get_contract(paste0("e12c_contrato_backcast_cobertura_paga_", SUF_GLM))
  c12c_sub <- get_contract(paste0("e12c_contrato_backcast_subocupacion_", SUF_GLM))
  c12c_est <- get_contract(paste0("e12c_contrato_backcast_empleo_estatal_", SUF_GLM))
  c12c_fid <- get_contract(paste0("e12c_contrato_backcast_fidelidad_", SUF_GLM))
  c12d     <- get_contract(paste0("e12d_contrato_reporte_", SUF_GLM))

  # Derivados de campos del contrato (paso 1, D-071): aritmética documentada, no estadísticos nuevos.
  # glmPctInactivos: "about X% of the full panel" (RESTAT) = 100 * n_inactivos_pred / n_panel_total.
  # calNtrimOverlap: trimestres del solapamiento validados contra la tasa observada (comp_por_trimestre).
  # glmProbAggOverlapBetter: "probability aggregation is closer to the ground truth by X pp on average"
  #   = media |delta_cal_pp| - media |delta_pr_pp| sobre esos trimestres. El RESTAT (l. 4426) clasifica con τ,
  #   el umbral de calibración: delta_cal_pp sale de metricas_calibracion$comp_por_trimestre. delta_cl_pp
  #   clasifica con el de Youden y no corresponde (corregido el 30/10 con el OK de Germán).
  pct_de <- function(num, den) if (is.na(num) || is.na(den) || den == 0) NA_real_ else 100 * num / den
  cpt_glm   <- c08_glm$comp_por_trimestre
  cpt_cal   <- c08_glm$metricas_calibracion$comp_por_trimestre
  n_overlap <- if (is.data.frame(cpt_glm)) nrow(cpt_glm) else NA_real_
  ventaja_prob_agg <- if (is.data.frame(cpt_glm) && is.data.frame(cpt_cal) && "delta_pr_pp" %in% names(cpt_glm) &&
                          "delta_cal_pp" %in% names(cpt_cal) && setequal(cpt_glm$periodo, cpt_cal$periodo))
    mean(abs(cpt_cal$delta_cal_pp)) - mean(abs(cpt_glm$delta_pr_pp)) else NA_real_
  # glmProbAggMaxDiff y glmHybridProbMaxDiff: el "maximum" de la frase (RESTAT l. 4426) es el máximo absoluto
  #   de la diferencia por trimestre (e08k$ocupados$prob_agg_por_trimestre desde la decisión n.º 17; aprobado por
  #   Germán el 30/10 como máximo absoluto). Sobre ocupados la diferencia media es positiva.
  pat_k        <- c09o$prob_agg_por_trimestre
  max_abs_trim <- function(d, col) if (is.data.frame(d) && is.numeric(d[[col]]) && !anyNA(d[[col]])) max(abs(d[[col]])) else NA_real_
  # Ronda GT (1/12/2026, decisiones n.º 17, 14 y 24): controles sin macro de los bloques SER, DES y TBL de
  # paper/ronda_gt/reemplazos/99e_series_descomposicion_tabla.txt. Cada uno vigila una afirmación en palabras que
  # ninguna macro lleva al texto. Si una corrida la desmiente, avisa para corregir el texto. No frenan.
  local({
    aviso <- function(ok, que) if (!isTRUE(ok)) message("  Warning: ronda GT, ", que)
    # SER-01 y SER-04: «the threshold-based rate lies above the probability-aggregated rate» y «the gap would be
    # larger». Valen mientras las dos medias con signo del GLM sean positivas.
    aviso(safe_get(c09o, "prob_agg_mean_diff_pp") > 0 && safe_get(c09o, "hybrid_prob_mean_diff_pp") > 0,
          "la tasa por umbral del GLM ya no queda por encima de la de suma de probabilidades (bloque SER-01)")
    # SER-02: «The LPM backcast is the one that departs from the other two». Vale mientras la correlación entre las
    # retropredicciones puras del GLM y del SLS sea la mayor de las tres.
    cb <- c(safe_get(c09o, "corr_back_lpm_glm"), safe_get(c09o, "corr_back_lpm_sls"), safe_get(c09o, "corr_back_glm_sls"))
    aviso(!anyNA(cb) && cb[3] > max(cb[1:2]),
          "la retropredicción pura que se aparta de las otras dos ya no es la del LPM (bloque SER-02)")
    # SER-06: hybridMaxDiffPp es el máximo de los 37 trimestres y el texto lo cita también para los anteriores al
    # rediseño. Vale mientras los dos máximos del contrato coincidan.
    dh <- c(safe_get(c09o, "dif_max_hib_pp"), safe_get(c09o, "dif_max_hib_pp_todos"))
    aviso(!anyNA(dh) && isTRUE(all.equal(dh[1], dh[2])),
          "la mayor diferencia entre las tres híbridas ya no cae en un trimestre anterior al rediseño (bloque SER-06)")
    # SER-05: «the GLM and the SLS backcasts follow the legacy series less closely than the LPM backcast» (e08j,
    # asalariados, 37 trimestres): correlación mayor y error absoluto medio menor en el LPM.
    ch <- c(safe_get(c09b, "corr_hist_total_lpm"), safe_get(c09b, "corr_hist_total_glm"), safe_get(c09b, "corr_hist_total_sls"))
    mh <- c(safe_get(c09b, "mae_hist_total_pp_lpm"), safe_get(c09b, "mae_hist_total_pp_glm"), safe_get(c09b, "mae_hist_total_pp_sls"))
    # Paper 21 (D-113): el SLS pasó a tener el menor error absoluto medio y el texto (bloque D113-10) lo dice; el
    # aviso controla ahora que el LPM siga con la mayor correlación y el SLS con el menor error.
    aviso(!anyNA(c(ch, mh)) && ch[1] > max(ch[2:3]) && mh[3] < min(mh[1:2]),
          "entre los asalariados el LPM ya no tiene la mayor correlación o el SLS el menor error con la medida anterior (bloques SER-05, SER-05c y D113-10)")
    # DES-01 a DES-16: «zero by construction». Vale mientras la reclasificación sea cero en todos los trimestres.
    # HC documentado: 1e-9 es tolerancia de coma flotante (el residuo de e13d es del orden de 1e-14), no un umbral.
    dA <- c13d$descomposicion$A
    aviso(is.data.frame(dA) && is.numeric(dA$reclasificacion_pp) && !anyNA(dA$reclasificacion_pp) &&
            max(abs(dA$reclasificacion_pp)) < 1e-9,
          "el componente de reclasificación de e13d$descomposicion$A ya no es cero en todos los trimestres (bloques DES)")
    # TBL-03, nota de tab:oa-lasso-by-block, contra e13d$mapa_bloques (una fila por columna candidata).
    # Los nombres retenida_LPM, retenida_GLM y retenida_SLS son columnas del contrato (familias, no sufijos de
    # corrida), como en paper/tablas_tex.R:439-449.
    # HC documentado: los nombres de variable (edad, categoria_ocupacional, residual_vivienda, clima_educativo_hogar,
    # busqueda_formal) son los de VARS_MODELO_LASSO de la tesis; la nota los nombra en palabras y ningún campo del
    # contrato los rotula.
    mb  <- c13d$mapa_bloques
    ret <- paste0("retenida_", c("LPM", "GLM", "SLS"))
    if (is.data.frame(mb) && all(c("variable", "bloque", ret) %in% names(mb))) {
      r_lpm <- mb[[ret[1]]]; r_glm <- mb[[ret[2]]]; r_sls <- mb[[ret[3]]]
      # «The LPM and the SLS retain the same columns, and the GLM retains those and further columns in the
      # demographic and labour-status blocks»
      bloque_de <- function(v) unique(as.character(mb$bloque[mb$variable == v]))
      # Paper 21 (D-113): las columnas que suma el GLM están ahora también en el bloque de educación (bloque D113-11).
      aviso(identical(r_lpm, r_sls) && all(r_glm[r_lpm]) &&
              setequal(unique(as.character(mb$bloque[r_glm & !r_lpm])),
                       c(bloque_de("edad"), bloque_de("categoria_ocupacional"), bloque_de("nivel_educ_obtenido2"))),
            "la nota de tab:oa-lasso-by-block ya no describe qué columnas comparten los tres modelos (bloque TBL-03)")
      # «No model retains the housing residual or the household educational climate» (las dos son candidatas)
      fuera <- mb$variable %in% c("residual_vivienda", "clima_educativo_hogar")
      aviso(sum(fuera) == 2 && !any(r_lpm[fuera] | r_glm[fuera] | r_sls[fuera]),
            "algún modelo retiene el residuo de vivienda o el clima educativo del hogar, o no son candidatas (bloque TBL-03)")
      # «formal job-search intensity is not a candidate column»
      aviso(!"busqueda_formal" %in% mb$variable,
            "la búsqueda formal es columna candidata: borrar esa oración de la nota de tab:oa-lasso-by-block (bloque TBL-03)")
    } else {
      aviso(FALSE, "e13d$mapa_bloques no trae las columnas esperadas: la nota de tab:oa-lasso-by-block queda sin controlar")
    }
  })

  lines <- c(
    "% === DYNAMIC MACROS -- generadas desde los contratos de la tesis (D-071); procedencia en la cabecera ===",

    # --- Coverage & composition ---
    # Grupo B del plan de la serie: los bloques se cuentan sobre ocupados, el universo de la serie puente (e09d),
    # y no sobre la PEA de e08k. Observado = medida anterior + observado con la regla dual desde el rediseño.
    mac("pctObserved",   fpct(100 * n_puente["observado"] / n_puente["total"])),
    mac("pctPredicted",  fpct(100 * n_puente["predicho"] / n_puente["total"])),
    # T3-02 (decisión n.º 55): parte de las observaciones predichas que son patrones, cuentapropistas y familiares
    # de los trimestres anteriores al rediseño (filas sin ponderar, como pctPredicted). Queda en ?? si las filas
    # de origen «modelo» no suman las predichas de n_puente.
    # HC documentado: «modelo», «antes_rediseno» y las categorías son las etiquetas del contrato.
    mac("pctPredNonwagePre", f1(local({
      pc <- as.data.frame(get_contract("e09d_contrato_ci_bootstrap")$n_por_origen_categoria)
      if (!all(c("origen", "tramo", "categoria", "n") %in% names(pc))) return(NA_real_)
      m <- pc[pc$origen == "modelo", ]
      if (!isTRUE(sum(m$n) == n_puente["predicho"])) return(NA_real_)
      100 * sum(m$n[m$tramo == "antes_rediseno" & m$categoria %in% c("Cuenta Propia", "Patrón", "Familiar")]) / sum(m$n)
    }))),
    mac("hybridNobserved",   f0(n_puente["observado"])),
    mac("hybridNpredicted",  f0(n_puente["predicho"])),
    mac("hybridNobsLegacy",  f0(n_puente["medida_vieja"])),
    mac("hybridNobsDual",    f0(n_puente["observado_dual"])),
    # Cuántas observaciones más clasifica la serie puente que la medida vieja, con los conteos que la tabla
    # tab:hybrid-key-indicators pone al lado: total de la serie (\backUnivPeaGlm) sobre las que clasifica la medida vieja
    # (\hybridNold), menos uno. El texto dice «classifies X% more observations». Antes era el promedio ponderado de
    # (1 - s)/s en los trimestres del modelo (e13d), que no es lo que dice el texto (C6-U09, Paper 31, 12/12/2026).
    mac("pctExpansion",  fpct(local({
      n_old <- safe_get(c09c, "n_comparados_glm")
      if (is.na(n_old) || !isTRUE(n_old > 0)) return(NA_real_)
      100 * (unname(n_puente["total"]) / n_old - 1)
    }))),
    # Participación media del bloque predicho en los trimestres históricos (ponderada)
    mac("pctPredictedHist", fpct(safe_get(c13d, "composicion_bloque_predicho", "pct_bloque_predicho_hist"))),
    # Fila 16 de la ronda GT: mayor participación trimestral, ponderada, de los ocupados que clasifica el modelo en
    # los trimestres con el cuestionario rediseñado (serie_modelo FALSE), sobre el universo de la serie puente
    # (e08k$ocupados$cob_trim, D-109). Dos decimales y redondeo hacia arriba, porque el texto dice «at most». Con el
    # signo de porcentaje incluido, como \pctPredictedHist. Control cruzado: el mismo máximo desde el contrato de
    # \pctPredictedHist (e13d); si los dos universos no dan la misma cifra impresa, la macro queda sin valor.
    mac("pctPredictedRedesignMax", local({
      ct <- c09o$cob_trim
      pb <- c13d$composicion_bloque_predicho$pct_bloque_predicho
      if (!is.data.frame(ct) || !all(c("pct_pred_pond", "serie_modelo") %in% names(ct)) ||
          !is.data.frame(pb) || !all(c("pct_bloque_predicho", "serie_modelo") %in% names(pb))) return(na_placeholder)
      a <- ct$pct_pred_pond[!ct$serie_modelo]
      b <- pb$pct_bloque_predicho[!pb$serie_modelo]
      if (length(a) == 0 || length(a) != length(b) || anyNA(a) || anyNA(b)) return(na_placeholder)
      techo <- function(x) ceiling(round(100 * max(x), 6)) / 100   # hacia arriba; el round evita ruido de coma flotante
      if (!isTRUE(all.equal(techo(a), techo(b)))) return(na_placeholder)
      paste0(f2(techo(a)), "\\%")
    })),
    mac("nComparados",   f0(safe_get(c09c, "n_comparados_glm"))),

    # --- Model AUC-ROC (07b test set) ---
    mac("aucGLM",  f4(safe_get(c07b_glm, "auc_roc"))),
    mac("aucLPM",  f4(safe_get(c07b_lpm, "auc_roc"))),
    mac("aucSLS",  f4(safe_get(c07b_sls, "auc_roc"))),

    # --- Model AUC-PR (07b test set) ---
    mac("aucprGLM", f4(safe_get(c07b_glm, "auc_pr"))),
    mac("aucprLPM", f4(safe_get(c07b_lpm, "auc_pr"))),
    mac("aucprSLS", f4(safe_get(c07b_sls, "auc_pr"))),

    # --- Pseudo-R2 / R2 ---
    mac("pseudoRsqGLM", f4(safe_get(c07b_glm, "glm_pseudo_r2"))),

    # --- Variables selected (07a) ---
    mac("nVarsLPM",  as_char(safe_get(c07a_lpm, "n_vars_sel_1se"))),
    mac("nVarsGLM",  as_char(safe_get(c07a_glm, "n_vars_sel_1se"))),
    mac("nVarsSLS",  as_char(safe_get(c07a_sls, "n_vars_sel_1se"))),
    mac("nVarsCandidatas", as_char(safe_get(c07a_glm, "n_vars_candidatas"))),
    mac("nVarsSLSpost", as_char(safe_get(c07b_sls, "n_vars_ols"))),

    # --- Calibration thresholds ---
    mac("threshGLM", f3(safe_get(c08_glm, "umbral_calibracion"))),
    mac("threshLPM", f3(safe_get(c08_lpm, "umbral_calibracion"))),
    mac("threshSLS", f3(safe_get(c08_sls, "umbral_calibracion"))),
    # Umbral calibrado sobre todos los ocupados (regla B), el que usan las retroproyecciones puras de D.1 y OA-D.1 y la
    # comparación de asalariados de D.3 (ítems 104 y 35 de la revisión v4, 14/12/2026)
    mac("threshAllGLM", f3(safe_get(c08_glm, "umbral_calibracion_regla_B"))),
    mac("threshAllLPM", f3(safe_get(c08_lpm, "umbral_calibracion_regla_B"))),
    mac("threshAllSLS", f3(safe_get(c08_sls, "umbral_calibracion_regla_B"))),
    # Ocupados sin puntaje de factores (sin θ): se excluyen de la serie, de ahí 795.385 del panel contra 795.365 de la serie
    # (ítems 149 y 47 de la revisión v4, 14/12/2026). Fuente: e08b, que arma la serie (Tesis 43, 93e4f24); antes, e12c
    mac("nNoTheta", f0(safe_get(c08_glm, "n_sin_theta_ocup"))),

    # --- Youden thresholds ---
    mac("youdenGLM", f4(safe_get(c07b_glm, "umbral_youden"))),
    mac("youdenLPM", f4(safe_get(c07b_lpm, "umbral_youden"))),
    mac("youdenSLS", f4(safe_get(c07b_sls, "umbral_youden"))),

    # --- Backcasting metrics (08) ---
    mac("aucBackGLM", f4(safe_get(c08_glm, "auc_global_train"))),
    mac("aucBackLPM", f4(safe_get(c08_lpm, "auc_global_train"))),
    mac("aucBackSLS", f4(safe_get(c08_sls, "auc_global_train"))),
    mac("fOneBackGLM", f4(safe_get(c08_glm, "f1_train"))),
    mac("fOneBackLPM", f4(safe_get(c08_lpm, "f1_train"))),
    mac("fOneBackSLS", f4(safe_get(c08_sls, "f1_train"))),
    mac("mccBackGLM", f4(safe_get(c08_glm, "mcc_train"))),
    mac("mccBackLPM", f4(safe_get(c08_lpm, "mcc_train"))),
    mac("mccBackSLS", f4(safe_get(c08_sls, "mcc_train"))),

    # --- Series correlations (09c) ---
    mac("corrLpmGlm",  f4(safe_get(c09o, "corr_back_lpm_glm"))),
    mac("corrLpmSls",  f4(safe_get(c09o, "corr_back_lpm_sls"))),
    mac("corrGlmSls",  f4(safe_get(c09o, "corr_back_glm_sls"))),

    # --- SLS sample loss ---
    mac("pctLossSLS", fpct(safe_get(c07b_sls, "pct_loss"))),

    # --- Training sample ---
    mac("nTrain", f0(safe_get(c07a_glm, "n_train"))),
    mac("nTest",  f0(safe_get(c07a_glm, "n_test"))),
    mac("nPanelTotal", f0(safe_get(c08_glm, "n_panel_total"))),

    # --- Bootstrap ---
    mac("nBoot", as_char(safe_get(c07a_glm, "n_boot"))),

    # --- Robustness contracts (10_) ---
    # These contracts are generated by individual 10_ scripts.
    # If not yet generated, safe_get returns NA → macro shows \textbf{??}
    "",
    "% --- 10c: Bootstrap CI bands ---",
    mac("ciAvgWidth",    f1(safe_get(get_contract("e09d_contrato_ci_bootstrap", required = FALSE), "avg_ci95_width_pp"))),
    mac("ciMaxWidth",    f1(safe_get(get_contract("e09d_contrato_ci_bootstrap", required = FALSE), "max_ci95_width_pp"))),
    mac("ciMaxQuarter",  {
      ctr <- get_contract("e09d_contrato_ci_bootstrap", required = FALSE)
      q <- if (!is.null(ctr)) ctr[["max_ci95_quarter"]] else NULL
      if (is.null(q) || is.na(q)) na_placeholder else gsub("_T", "Q", as.character(q))
    }),
    mac("ciMinWidth",    f1(safe_get(get_contract("e09d_contrato_ci_bootstrap", required = FALSE), "min_ci95_width_pp"))),
    # Decisión n.º 50 con D-113 (Paper 21, 6/12/2026): mayor distancia, en pp, entre el promedio de las réplicas
    # (tasa_media, la línea punteada de la figura) y la serie (tasa_punto) en los trimestres que predice el modelo.
    # Queda en ?? si falta alguna columna o si algún trimestre de trimestres_serie_modelo no está en la serie.
    mac("ciMeanShiftMax", local({
      ctr <- get_contract("e09d_contrato_ci_bootstrap", required = FALSE)
      s <- if (!is.null(ctr)) as.data.frame(ctr$serie) else NULL
      tq <- if (!is.null(ctr)) ctr$trimestres_serie_modelo else NULL
      if (is.null(s) || !all(c("periodo_id", "tasa_punto", "tasa_media") %in% names(s)) || length(tq) == 0 ||
          !all(tq %in% s$periodo_id)) return(na_placeholder)
      s <- s[s$periodo_id %in% tq, ]
      if (nrow(s) != ctr$n_quarters_serie_modelo || anyNA(s$tasa_media)) na_placeholder else
        f2(max(abs(s$tasa_media - s$tasa_punto)))
    })),

    "% --- 10d: Calibration & Brier ---",
    mac("brierGLM", f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "brier_glm"))),
    mac("brierLPM", f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "brier_lpm"))),
    mac("brierSLS", f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "brier_sls"))),
    mac("bssGLM",   f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "bss_glm"))),
    mac("bssLPM",   f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "bss_lpm"))),
    mac("bssSLS",   f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "bss_sls"))),
    mac("calSlopeGLM",     f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "cal_slope_glm"))),
    mac("calSlopeLPM",     f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "cal_slope_lpm"))),
    mac("calSlopeSLS",     f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "cal_slope_sls"))),
    mac("calIntGLM",       f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "cal_intercept_glm"))),
    mac("calIntLPM",       f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "cal_intercept_lpm"))),
    mac("calIntSLS",       f3(safe_get(get_contract("e09e_contrato_calibracion", required = FALSE), "cal_intercept_sls"))),
    # Decisión n.º 48 (Germán, 4/12/2026, «A, las dos pendientes»): la Tabla 2 informa también la pendiente lineal
    # de calibración (OLS ponderado del resultado sobre la probabilidad predicha, sin logit; e09e l. 129-134, campos
    # cal_slope_ols_*). La pendiente sobre el logit del LPM y del SLS depende de la cota (1e-6) a la que entran las
    # predicciones fuera del intervalo unitario. El texto pone las dos lado a lado para esos dos modelos: las tres
    # macros quedan en ?? si la lineal del LPM o del SLS deja de superar a la del logit, o si alguna de las tres
    # lineales sale del rango (0,5; 1,5).
    # HC documentado: el rango (0,5; 1,5) es un control de cordura de una pendiente cuyo valor de referencia es 1.
    local({
      cc <- get_contract("e09e_contrato_calibracion", required = FALSE)
      mods <- c("glm", "lpm", "sls")
      lg <- setNames(vapply(mods, function(m) as.numeric(safe_get(cc, paste0("cal_slope_", m)))[1], numeric(1)), mods)
      ln <- setNames(vapply(mods, function(m) as.numeric(safe_get(cc, paste0("cal_slope_ols_", m)))[1], numeric(1)), mods)
      ok <- !anyNA(c(lg, ln)) && isTRUE(ln[["lpm"]] > lg[["lpm"]]) && isTRUE(ln[["sls"]] > lg[["sls"]]) &&
        all(ln > 0.5) && all(ln < 1.5)
      c(mac("calSlopeLinGLM", if (ok) f3(ln[["glm"]]) else na_placeholder),
        mac("calSlopeLinLPM", if (ok) f3(ln[["lpm"]]) else na_placeholder),
        mac("calSlopeLinSLS", if (ok) f3(ln[["sls"]]) else na_placeholder))
    }),

    "% --- 10f: LOCO quarter ---",
    mac("locoQaucMin",  f3(safe_get(get_contract("e09g_contrato_loco_quarter", required = FALSE), "auc_min"))),
    mac("locoQaucMax",  f3(safe_get(get_contract("e09g_contrato_loco_quarter", required = FALSE), "auc_max"))),
    mac("locoQaucMean", f3(safe_get(get_contract("e09g_contrato_loco_quarter", required = FALSE), "auc_mean"))),
    mac("locoQaucSd",   f3(safe_get(get_contract("e09g_contrato_loco_quarter", required = FALSE), "auc_sd"))),

    # --- Ronda GT, números de abril: campos que agregó la corrida canónica (D-106 §3.13 de la tesis) ---
    # F07 y F23: mayor desvío de calibración entre los pliegues del ejercicio que deja un trimestre afuera
    mac("locoQcalDeltaMax", f2(safe_get(get_contract("e09g_contrato_loco_quarter", required = FALSE), "cal_delta_max"))),
    # F37: tamaños y trimestres de borde de la prueba de invarianza
    mac("invNpre",   f0(safe_get(get_contract("e09l_contrato_invariance", required = FALSE), "n_pre"))),
    mac("invNpost",  f0(safe_get(get_contract("e09l_contrato_invariance", required = FALSE), "n_post"))),
    mac("invQpre",   local({ v <- get_contract("e09l_contrato_invariance", required = FALSE)$trimestre_pre
                             if (is.character(v) && length(v) == 1) fmt_qtr(v) else na_placeholder })),
    mac("invQpost",  local({ v <- get_contract("e09l_contrato_invariance", required = FALSE)$trimestre_post
                             if (is.character(v) && length(v) == 1) fmt_qtr(v) else na_placeholder })),
    # F38: menor índice de Jaccard entre las selecciones de las tres familias, en por ciento
    mac("lassoJaccardMin", f1(100 * safe_get(c13d, "jaccard_seleccion", "minimo"))),
    # F43 y F44: predicciones fuera de [0,1] en la extensión a inactivos de 18 a 60
    mac("supportLPMinact", f2(safe_get(c08_lpm, "universo_edad", "pct_fuera_inactivos"))),
    mac("supportSLSinact", f2(safe_get(c08_sls, "universo_edad", "pct_fuera_inactivos"))),
    # F45, F46, F59 y F60: probabilidad media de formalidad que el GLM predice a los desocupados, por trimestre
    {
      dq <- c08_glm$universo_pea$desocupados_por_trimestre
      ok <- is.data.frame(dq) && "prob_formal_media_pond" %in% names(dq)
      c(mac("unempProbGlmMean", f2(safe_get(c08_glm, "universo_pea", "prob_formal_media_desocupados_pond"))),
        mac("unempProbGlmMin",  f2(if (ok) min(dq$prob_formal_media_pond) else NA_real_)),
        mac("unempProbGlmMax",  f2(if (ok) max(dq$prob_formal_media_pond) else NA_real_)))
    },
    # F48: mayor diferencia entre las tasas de las tres familias en el universo de 18 a 60, trimestres históricos
    # Paper 22 (6/12): el texto dice que en 18 a 60 la dispersión es similar a la de los otros dos universos de e08j
    # (ocupados y PEA), que son retropredicciones puras con el τ de todos los ocupados. Freno: la distancia entre el
    # mayor y el menor de los tres máximos tiene que ser menor que el ancho medio de las bandas bootstrap de la serie
    # (e09d$avg_ci95_width_pp), la incertidumbre de muestreo de la serie del paper; si no, las tres quedan en ??.
    local({
      mx <- vapply(c("ocupados", "pea", "edad"), function(u) as.numeric(safe_get(c09b, "rango_modelos", u, "max_pp")), 0)
      an <- as.numeric(safe_get(get_contract("e09d_contrato_ci_bootstrap", required = FALSE), "avg_ci95_width_pp"))
      similar <- all(is.finite(mx)) && is.finite(an) && (max(mx) - min(mx)) < an
      v <- function(u) if (similar) f1(mx[[u]]) else na_placeholder
      c(mac("ageRangeModelsMax", v("edad")),
        mac("empRangeModelsMax", v("ocupados")),
        mac("eapRangeModelsMax", v("pea")))
    }),
    mac("ageRangeModelsMean", f1(safe_get(c09b, "rango_modelos", "edad", "media_pp"))),
    # F50 a F52: RMSE entre pares de series híbridas (e08k$ocupados desde la decisión n.º 17, trimestres históricos)
    mac("hybridRmseLpmGlm", f2(safe_get(c09o, "rmse_hib_lpm_glm"))),
    mac("hybridRmseLpmSls", f2(safe_get(c09o, "rmse_hib_lpm_sls"))),
    mac("hybridRmseGlmSls", f2(safe_get(c09o, "rmse_hib_glm_sls"))),
    # Decisión n.º 17: mayor diferencia entre las tres híbridas en un mismo trimestre, sobre los 37 trimestres del panel
    # (el texto dice «in every quarter»), y el trimestre en que ocurre
    mac("hybridMaxDiffPp",      f2(safe_get(c09o, "dif_max_hib_pp_todos"))),
    mac("hybridMaxDiffQuarter", local({ v <- c09o$dif_max_hib_trimestre_todos
                                        if (is.character(v) && length(v) == 1) fmt_qtr(v) else na_placeholder })),
    # Decisión n.º 17 y nota F49: la misma diferencia entre agregar por umbral y por suma de probabilidades, en las
    # híbridas del LPM y del SLS, sobre ocupados y sobre los trimestres en que la serie usa el modelo. La media, con
    # signo, es la del contrato. El máximo es el máximo ABSOLUTO por trimestre, calculado con max_abs_trim() sobre
    # e08k$ocupados$prob_agg_por_trimestre_lpm y _sls, igual que glmHybridProbMaxDiff y glmProbAggMaxDiff. Los campos
    # *_max_diff_pp_* del contrato son el máximo con signo (max(dif)) y no sirven para «maximum absolute difference».
    mac("lpmHybridProbMeanDiff", f2(safe_get(c09o, "hybrid_prob_mean_diff_pp_lpm"))),
    mac("lpmHybridProbMaxDiff",  f2(max_abs_trim(c09o$prob_agg_por_trimestre_lpm, "dif_hibrida_pp"))),
    # (el SLS da una media de milésimas: sin el signo de un cero redondeado)
    mac("slsHybridProbMeanDiff", sub("^-(0\\.0+)$", "\\1", f2(safe_get(c09o, "hybrid_prob_mean_diff_pp_sls")))),
    mac("slsHybridProbMaxDiff",  f2(max_abs_trim(c09o$prob_agg_por_trimestre_sls, "dif_hibrida_pp"))),
    mac("lpmProbAggMeanDiff",    f2(safe_get(c09o, "prob_agg_mean_diff_pp_lpm"))),
    mac("lpmProbAggMaxDiff",     f2(max_abs_trim(c09o$prob_agg_por_trimestre_lpm, "dif_predicho_pp"))),
    mac("slsProbAggMeanDiff",    sub("^-(0\\.0+)$", "\\1", f2(safe_get(c09o, "prob_agg_mean_diff_pp_sls")))),
    mac("slsProbAggMaxDiff",     f2(max_abs_trim(c09o$prob_agg_por_trimestre_sls, "dif_predicho_pp"))),
    # Decisión n.º 18: Youden sobre el bloque no asalariado. Discrepancia máxima por trimestre entre tasa predicha y
    # observada del bloque en los trimestres de validación (la ventana más 2025Q4), el trimestre en que ocurre, y las
    # tasas agrupadas de la ventana: observada y predicha clasificando con Youden
    mac("youdenBlockDeltaLPM", f2(safe_get(c09y, "LPM", "delta_max_pp_youden"))),
    mac("youdenBlockDeltaGLM", f2(safe_get(c09y, "GLM", "delta_max_pp_youden"))),
    mac("youdenBlockDeltaSLS", f2(safe_get(c09y, "SLS", "delta_max_pp_youden"))),
    mac("youdenBlockDeltaQuarter", local({
      v <- unique(vapply(c("LPM", "GLM", "SLS"), function(f) as.character(c09y[[f]]$trimestre_delta_max_youden %||% NA_character_), ""))
      if (length(v) == 1 && !is.na(v)) fmt_qtr(v) else na_placeholder })),
    mac("youdenBlockRateLPM", f1(100 * safe_get(c09y, "LPM", "tasa_pred_agrupada_ventana_youden"))),
    mac("youdenBlockRateGLM", f1(100 * safe_get(c09y, "GLM", "tasa_pred_agrupada_ventana_youden"))),
    mac("youdenBlockRateSLS", f1(100 * safe_get(c09y, "SLS", "tasa_pred_agrupada_ventana_youden"))),
    mac("blockObsRateWindow", f1(100 * safe_get(c09y, "GLM", "tasa_obs_agrupada_ventana"))),
    mac("calNtrimValidation", as_char(length(c09y$trimestres_validacion))),
    # F54 a F58: composición del bloque que clasifica el modelo, por categoría ocupacional, trimestres históricos
    {
      ag <- c13d$composicion_bloque_predicho$agrupada
      de <- function(cat, col) if (is.data.frame(ag) && all(c("categoria", col) %in% names(ag)) && sum(ag$categoria == cat) == 1)
        ag[[col]][ag$categoria == cat] else NA_real_
      c(mac("predShareEmployer",   f1(de("Patrón", "share_bloque_pct"))),
        mac("predShareSelfEmp",    f1(de("Cuenta Propia", "share_bloque_pct"))),
        mac("predShareFamily",     f1(de("Familiar", "share_bloque_pct"))),
        mac("predShareSelfEmpMin", f1(de("Cuenta Propia", "share_bloque_min_trim"))),
        mac("predShareSelfEmpMax", f1(de("Cuenta Propia", "share_bloque_max_trim"))))
    },
    # --- Trabajadores familiares y la regla (corrida 1 de la revisión v4; Germán, 14/12/2026): e13l ---
    # famNpred: familiares del bloque predicho (2016Q4 a 2023Q3, sin ponderar), suma de e13l$serie$n del tramo histórico;
    # famNobs: familiares observados en los nueve trimestres rediseñados (e13l$validacion_observados, modelo, observados).
    # El texto dice que el GLM los clasifica a todos como informales, como haría la regla: si la tasa ponderada de la serie
    # de algún trimestre histórico o la tasa predicha en los observados no es cero, las dos quedan en ??.
    local({
      z <- get_contract("e13l_contrato_proxy_maurizio", required = FALSE)
      s <- if (is.null(z$serie)) NULL else as.data.frame(z$serie)
      v <- if (is.null(z$validacion_observados)) NULL else as.data.frame(z$validacion_observados)
      if (!is.data.frame(s) || !is.data.frame(v) || !all(c("grupo", "tramo", "n", "serie") %in% names(s)) ||
          !all(c("grupo", "tramo", "clasificador", "n", "tasa_pred") %in% names(v)))
        return(c(mac("famNpred", na_placeholder), mac("famNobs", na_placeholder)))
      FAM <- "Familiar"   # HC documentado: rótulo del grupo en e13l (categoría ocupacional)
      fs <- s[s$grupo == FAM & s$tramo == "historico", ]
      fv <- v[v$grupo == FAM & v$tramo == "observados" & v$clasificador == "modelo", ]
      ok <- nrow(fs) > 0L && !anyNA(fs$serie) && all(fs$serie == 0) && nrow(fv) == 1L && isTRUE(fv$tasa_pred == 0)
      c(mac("famNpred", if (ok) f0(sum(fs$n)) else na_placeholder),
        mac("famNobs",  if (ok) f0(fv$n) else na_placeholder))
    }),
    # --- Ronda GT, nota F42: coeficientes del LPM y del SLS contra los efectos marginales del GLM ---
    # Predictores comunes a las dos tablas de coeficientes. La diferencia va en puntos porcentuales.
    {
      am <- as.data.frame(get_contract(paste0("e07g_contrato_postlasso_", SUF_GLM), required = FALSE)$ames)
      cl <- as.data.frame(get_contract(paste0("e07b_contrato_postlasso_", SUF_LPM), required = FALSE)$comp_coefs)
      cs <- as.data.frame(get_contract(paste0("e07l_contrato_postlasso_", SUF_SLS), required = FALSE)$comp_coefs)
      ok <- all(c("variable", "ame") %in% names(am)) && all(c("variable", "coef_ols") %in% names(cl)) &&
        all(c("variable", "coef_sls") %in% names(cs))
      ml <- if (ok) merge(am[, c("variable", "ame")], cl[, c("variable", "coef_ols")], by = "variable") else NULL
      ms <- if (ok) merge(am[, c("variable", "ame")], cs[, c("variable", "coef_sls")], by = "variable") else NULL
      c(mac("lpmAmeDiffMedian", f2(if (ok) median(100 * abs(ml$coef_ols - ml$ame)) else NA_real_)),
        mac("slsAmeLargerN",    f0(if (ok) sum(abs(ms$coef_sls) > abs(ms$ame)) else NA_real_)),
        mac("slsAmeCommonN",    f0(if (ok) nrow(ms) else NA_real_)))
    },
    # --- Ronda GT, D-103 y D-104: no respuesta de los asalariados (e13e) y regla reconstruida frente a EMPLEO (e13f) ---
    # Ventana = los cuatro trimestres que el paper llama «overlap» (grupos$ventana del contrato). La regla reconstruida
    # va con la lectura (i) del indicador de facturación, que es la de e02a (la del análisis de sensibilidad del paper).
    {
      ce <- get_contract("e13e_contrato_no_respuesta", required = FALSE)
      cf <- get_contract("e13f_contrato_regla_vs_empleo", required = FALSE)
      vent <- cf$grupos$ventana
      li <- as.data.frame(cf$medidas_lectura_i); li <- li[li$trimestre %in% vent, , drop = FALSE]
      fn <- as.data.frame(cf$f_no_asalariados);  fn <- fn[fn$trimestre %in% vent & fn$categoria == "no_asalariados", , drop = FALSE]
      de <- function(d, col, cat = NULL) {
        if (!is.data.frame(d) || !col %in% names(d)) return(NA_real_)
        v <- if (is.null(cat)) d[[col]] else d[[col]][d$categoria == cat]
        if (length(v) == length(vent) && all(is.finite(v))) v else NA_real_
      }
      e3 <- de(li, "e3", "patrones_y_cuentapropistas"); e4 <- de(li, "e4_pp", "todos")
      a_w <- safe_get(ce, "resumen", "anteriores", "a_w", "valor"); a_nr <- safe_get(ce, "resumen", "anteriores", "a_nr_w", "valor")
      # No asalariados con DJA (PP07H) en los trimestres anteriores al rediseño, sin ponderar (informativas de e13e, desde
      # Tesis 43). La oración del apéndice de la clasificación legada dice que ninguno responde «Sí» y que los que responden
      # «No» son todos cuentapropistas: el conteo solo vale si se cumplen las dos cosas y hay al menos uno.
      ant <- ce$grupos$anteriores
      ie  <- as.data.frame(ce$informativas)
      ok_ie <- length(ant) > 0 && all(c("trimestre", "noasal_n", "noasal_pp07h_1", "noasal_pp07h_2", "cprop_pp07h_2") %in% names(ie))
      if (ok_ie) ie <- ie[ie$trimestre %in% ant, , drop = FALSE]
      ok_ie <- ok_ie && nrow(ie) == length(ant) && !anyDuplicated(ie$trimestre)
      ok_no <- ok_ie && sum(ie$noasal_pp07h_1) == 0 && sum(ie$cprop_pp07h_2) == sum(ie$noasal_pp07h_2) && sum(ie$cprop_pp07h_2) > 0
      c(mac("legacyNoSelfEmpN",      f0(if (ok_no) sum(ie$cprop_pp07h_2) else NA_real_)),
        mac("legacyNonwageN",        f0(if (ok_ie) sum(ie$noasal_n) else NA_real_)),
        mac("ruleAgreeNonwageMin",   f1(100 * min(e3))),
        mac("ruleAgreeNonwageMax",   f1(100 * max(e3))),
        mac("ruleDiscordantOverlap", f0(sum(de(li, "disc", "todos")))),
        # la oración dice que la tasa de la regla supera a la oficial en cada trimestre: solo vale con mínimo positivo
        mac("ruleRateDiffMin",       f2(if (isTRUE(min(e4) > 0)) min(e4) else NA_real_)),
        mac("ruleRateDiffMax",       f2(if (isTRUE(min(e4) > 0)) max(e4) else NA_real_)),
        mac("empleoUnclassPctMax",   f2(100 * max(de(fn, "f_w")))),
        mac("empleoUnclassN",        f0(sum(de(fn, "num")))),
        # la oración dice que todos son no respuesta: solo vale si (a) y su parte de no respuesta coinciden
        mac("withholdNoAnswerPctMax", f3(if (isTRUE(all.equal(a_w, a_nr))) 100 * a_w else NA_real_)))
    },
    # Decisión n.º 13 (grupo CLO): las reglas del INDEC replican el campo oficial EMPLEO. Cantidad de trimestres con el
    # cuestionario rediseñado (grupos$ventana y grupos$otros del contrato) con réplica exacta entre todos los ocupados.
    # Queda en ?? si falta algún trimestre, si alguno tiene discordantes o si algún ocupado queda sin comparar
    # (con_ambas < n). «Ignorado» se compara con EMPLEO = 9 como una clase más (medidas_secuencia_indec de e13f).
    mac("officialRuleExactQuarters", local({
      cf  <- get_contract("e13f_contrato_regla_vs_empleo", required = FALSE)
      obs <- unlist(cf$grupos, use.names = FALSE)
      si  <- as.data.frame(cf$medidas_secuencia_indec)
      ok  <- length(obs) > 0 && !anyDuplicated(obs) &&
        all(c("trimestre", "categoria", "n", "con_ambas", "disc") %in% names(si))
      if (ok) si <- si[si$trimestre %in% obs & si$categoria == "todos", , drop = FALSE]
      ok  <- ok && nrow(si) == length(obs) && !anyDuplicated(si$trimestre) &&
        isTRUE(all(si$n > 0 & si$disc == 0 & si$con_ambas == si$n))
      f0(if (ok) length(obs) else NA_real_)
    })),

    "% --- 10j: LOCO geographic (extended) ---",
    mac("locoGeoMedian", f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "auc_median"))),
    mac("locoGeoIqr",    f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "auc_iqr"))),
    mac("locoGeoNabove",  as_char(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "n_above_80"))),
    mac("locoGeoNfolds",  as_char(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "n_folds"))),
    mac("locoGeoMean",    f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "auc_mean"))),
    mac("locoGeoSd",      f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "auc_sd"))),
    mac("locoGeoMin",     f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "auc_min"))),
    mac("locoGeoMax",     f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "auc_max"))),
    mac("locoGeoFoneMedian", f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "f1_median"))),
    mac("locoGeoMccMedian",  f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "mcc_median"))),
    mac("locoGeoCalDeltaMedian", f1(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "cal_delta_median"))),
    mac("locoGeoCalDeltaMax",    f1(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "cal_delta_max"))),
    mac("locoGeoAucFull", f3(safe_get(get_contract("e09j_contrato_loco_geo", required = FALSE), "auc_full_sample"))),

    "% --- 10k: Coefficient stability ---",
    mac("coefRmean",       f3(safe_get(get_contract("e09k_contrato_coef_stability", required = FALSE), "r_mean"))),
    mac("coefRtwelve",    f3(safe_get(get_contract("e09k_contrato_coef_stability", required = FALSE), "r_12"))),
    mac("coefRthirteen",  f3(safe_get(get_contract("e09k_contrato_coef_stability", required = FALSE), "r_13"))),
    mac("coefRtwothree",  f3(safe_get(get_contract("e09k_contrato_coef_stability", required = FALSE), "r_23"))),
    mac("coefNallThree",   as_char(safe_get(get_contract("e09k_contrato_coef_stability", required = FALSE), "n_vars_all3"))),
    mac("coefNsignOk",     as_char(safe_get(get_contract("e09k_contrato_coef_stability", required = FALSE), "n_sign_consistent"))),

    "% --- 10l: Measurement invariance ---",
    mac("invNnegligible",  as_char(safe_get(get_contract("e09l_contrato_invariance", required = FALSE), "n_negligible_d"))),
    mac("invNproxies",     as_char(safe_get(get_contract("e09l_contrato_invariance", required = FALSE), "n_proxies"))),
    mac("invDmax",         f2(safe_get(get_contract("e09l_contrato_invariance", required = FALSE), "d_max"))),
    mac("invKsBoundaryMax", f3(safe_get(get_contract("e09l_contrato_invariance", required = FALSE), "ks_max_boundary"))),
    # Paper 21 (D-113, decisión n.º 47): con el rezago escolar estandarizado por cohorte y año de encuesta, ningún
    # proxy queda como excepción y el texto (l. 2307) dice que todos tienen |d| < 0,20. Queda en ?? si no es así.
    # (Reemplaza a invKsBoundarySchool, de T5-22, que citaba el KS de frontera del rezago como excepción.)
    mac("invNproxiesAll", local({
      inv <- get_contract("e09l_contrato_invariance", required = FALSE)
      n_neg <- safe_get(inv, "n_negligible_d"); n_tot <- safe_get(inv, "n_proxies")
      if (isTRUE(n_neg == n_tot)) as_char(n_tot) else na_placeholder
    })),

    "% --- 10m: Sparsity sensitivity ---",
    mac("sparNpruned",    as_char(safe_get(get_contract("e09m_contrato_sparsity", required = FALSE), "n_vars_pruned"))),
    mac("sparRpruned",    f3(safe_get(get_contract("e09m_contrato_sparsity", required = FALSE), "r_1se_pruned"))),
    mac("sparRmin",       f3(safe_get(get_contract("e09m_contrato_sparsity", required = FALSE), "r_1se_min"))),
    # Paper 32 (12/12/2026, C8-N02): el conteo de la especificación λ_min que va con sparRmin sale del mismo contrato
    # (e09m reestima λ_min y deja 108 variables; e07f, 109). Antes la oración usaba \nVarsSelMinGlm de e07f.
    mac("sparNmin",       as_char(safe_get(get_contract("e09m_contrato_sparsity", required = FALSE), "n_vars_min"))),
    mac("sparBaseAuc",    if (!is.null(sp_tbl)) f3(sp_tbl$auc_roc[1]) else na_placeholder),
    mac("sparBaseBrier",  if (!is.null(sp_tbl)) f3(sp_tbl$brier[1]) else na_placeholder),
    mac("sparBaseDelta",  if (!is.null(sp_tbl)) f1(sp_tbl$cal_delta_pp[1]) else na_placeholder),
    mac("sparMinAuc",     if (!is.null(sp_tbl)) f3(sp_tbl$auc_roc[2]) else na_placeholder),
    mac("sparMinBrier",   if (!is.null(sp_tbl)) f3(sp_tbl$brier[2]) else na_placeholder),
    mac("sparMinDelta",   if (!is.null(sp_tbl)) f1(sp_tbl$cal_delta_pp[2]) else na_placeholder),
    mac("sparPrunedAuc",  if (!is.null(sp_tbl)) f3(sp_tbl$auc_roc[3]) else na_placeholder),
    mac("sparPrunedBrier", if (!is.null(sp_tbl)) f3(sp_tbl$brier[3]) else na_placeholder),
    mac("sparDeltaMaxPruned", f1(safe_get(c10m_obj, "delta_1se_pruned"))),
    mac("sparDeltaMaxMin",    f1(safe_get(c10m_obj, "delta_1se_min"))),
    # D-112 de la tesis (decisión n.º 29 de Germán, 3/12/2026): e09m compara la serie híbrida publicada con las de
    # λ mínima y podada, armadas con el mismo procedimiento (ajuste posterior y umbral del bloque), en los trimestres
    # del modelo. El campo bloque repite las medidas solo en el bloque predicho. El texto dice que la penalización
    # mueve la serie menos que el ancho medio de las bandas y que la ventana son los trimestres anteriores al
    # rediseño: si alguna de las dos cosas deja de cumplirse, o falta el bloque, las macros quedan en ??.
    local({
      bl    <- c10m_obj$bloque
      n_mod <- length(c09c$trimestres_serie_modelo)
      anc   <- safe_get(get_contract("e09d_contrato_ci_bootstrap", required = FALSE), "avg_ci95_width_pp")
      d_min <- safe_get(c10m_obj, "delta_1se_min"); d_pru <- safe_get(c10m_obj, "delta_1se_pruned")
      ok    <- !is.null(c10m_obj) && is.list(bl) && n_mod > 0 && isTRUE(safe_get(c10m_obj, "ventana_n") == n_mod) &&
        isTRUE(d_min < anc) && isTRUE(d_pru < anc) &&
        all(c("r_1se_pruned", "r_1se_min", "delta_1se_pruned", "delta_1se_min") %in% names(bl))
      v     <- function(x, f) if (ok) f(as.numeric(x)) else na_placeholder
      c(mac("sparDeltaMaxMinBand",     v(d_min, f1)),
        mac("sparRprunedBlock",        v(bl$r_1se_pruned, f3)),
        mac("sparRminBlock",           v(bl$r_1se_min, f3)),
        mac("sparDeltaMaxPrunedBlock", v(bl$delta_1se_pruned, f1)),
        mac("sparDeltaMaxMinBlock",    v(bl$delta_1se_min, f1)))
    }),

    "% --- 10i: Backcast with restricted factors ---",
    mac("backRestrCor",       f3(safe_get(get_contract("e09c_contrato_backcast_restr", required = FALSE), "cor_restr"))),
    # Cantidad de trimestres sobre los que e09c compara las tasas (nota de la tabla OA-B.12; ítem 33 de la revisión v4)
    mac("backRestrNtrim",     f0(safe_get(get_contract("e09c_contrato_backcast_restr", required = FALSE), "n_trimestres"))),
    mac("backRestrRmse",      f2(safe_get(get_contract("e09c_contrato_backcast_restr", required = FALSE), "rmse_restr"))),
    mac("backRestrMaxDelta",  f2(safe_get(get_contract("e09c_contrato_backcast_restr", required = FALSE), "max_delta_restr"))),
    mac("backNoTaCor",        f3(safe_get(get_contract("e09c_contrato_backcast_restr", required = FALSE), "cor_no_tA"))),
    mac("backNoTaRmse",       f2(safe_get(get_contract("e09c_contrato_backcast_restr", required = FALSE), "rmse_no_tA"))),
    mac("backNoTaMaxDelta",   f2(safe_get(get_contract("e09c_contrato_backcast_restr", required = FALSE), "max_delta_no_tA"))),
    mac("backNmatchedOcc",    f0(safe_get(get_contract("e09c_contrato_backcast_restr", required = FALSE), "n_matched_occupied"))),

    "% --- Ronda de los referis, congelada el 3/12/2026 (tesis e1a4a85): e13b, e13h, e13k y e13j ---",
    # F03 (referí 3, mayor 2; D-096): disponibilidad de las variables de la EPH en los trimestres anteriores al
    # rediseño. El texto dice que ninguna variable está en una parte sola de esa historia: si el contrato trae alguna
    # parcial por existencia, o si las que faltan no son solo las del rediseño, las macros quedan en ??.
    local({
      b  <- get_contract("e13b_contrato_disponibilidad", required = FALSE)
      ok <- !is.null(b) && isTRUE(safe_get(b, "n_existencia_parcial") == 0) && isTRUE(b$ninguno_es_solo_rediseno) &&
        isTRUE(safe_get(b, "n_existencia_todos") + safe_get(b, "n_existencia_ninguno") == safe_get(b, "n_variables"))
      v  <- function(x) if (ok) f0(x) else na_placeholder
      c(mac("availNvars",     v(safe_get(b, "n_variables"))),
        mac("availNall",      v(safe_get(b, "n_existencia_todos"))),
        mac("availNnone",     v(safe_get(b, "n_existencia_ninguno"))),
        mac("availNquarters", v(length(b$trimestres_historicos))))
    }),
    # F04 (referí 3, menor 3; D-094): las tres familias reestimadas sin los dos factores. Serie híbrida del GLM
    # contra la publicada en los trimestres del modelo, AUC de prueba del ajuste posterior a la selección con y sin
    # factores, y error de calibración esperado de ese mismo ajuste (CORp-03 y -04: reemplaza en el texto al del
    # LASSO penalizado, \benchEceGlm, que sigue en la tabla del benchmark).
    local({
      h  <- get_contract("e13h_contrato_sin_factores", required = FALSE)
      pr <- if (is.null(h)) NULL else as.data.frame(h$prueba)
      una <- function(version, campo) {
        if (!is.data.frame(pr) || !all(c("familia", "version", campo) %in% names(pr))) return(NA_real_)
        x <- pr[[campo]][pr$familia == "GLM" & pr$version == version]
        if (length(x) == 1) x else NA_real_
      }
      # El texto dice que sin los factores el LASSO retiene dos de sus proxies (clima educativo del hogar y residuo
      # de vivienda): si no es así en el GLM, el AUC sin factores queda en ??. Paper 21 (D-113): el freno ya no exige
      # que no salga ninguna variable, porque el texto no lo dice (con D-113 entra y sale un aglomerado).
      entran <- !is.null(h) && all(c("clima_educativo_hogar", "residual_vivienda") %in% h$vars_entran$GLM)
      # Paper 22 (6/12): el texto agrega que los dos AUC «differ only in the sixth decimal». Freno: iguales hasta el
      # quinto decimal y distintos en el sexto (truncando); si no, el AUC sin factores queda en ??.
      a_con <- una("con", "auc_post"); a_sin <- una("sin", "auc_post")
      sexto <- isTRUE(floor(a_con * 1e5) == floor(a_sin * 1e5) && floor(a_con * 1e6) != floor(a_sin * 1e6))
      entran <- entran && sexto
      c(mac("noThetaCorHib",    f3(safe_get(h, "glm_cor_hib"))),
        mac("noThetaRmseHib",   f3(safe_get(h, "glm_rmse_hib_pp"))),
        mac("noThetaMaxDifHib", f2(safe_get(h, "glm_dif_max_hib_pp"))),
        mac("noThetaAucCon",    f4(una("con", "auc_post"))),
        mac("noThetaAucSin",    if (entran) f4(una("sin", "auc_post")) else na_placeholder),
        mac("postEceGlm",       f1(100 * una("con", "ece_post"))))
    }),
    # F41 (Q7; D-097): GLM sin la entropía de estabilidad entre las candidatas. Efectos marginales en puntos
    # porcentuales por desvío estándar, con signo (en el texto van en modo matemático). El texto dice que el efecto
    # de θ_B cambia de signo sin la entropía: si no cambia, esa macro queda en ??.
    local({
      k  <- get_contract("e13k_contrato_sin_entropia", required = FALSE)
      a  <- if (is.null(k)) NULL else as.data.frame(k$ame)
      rs <- if (is.null(k)) NULL else as.data.frame(k$resumen)
      ame <- function(variante, variable) {
        if (!is.data.frame(a) || !all(c("variante", "variable", "ame") %in% names(a))) return(NA_real_)
        x <- a$ame[a$variante == variante & a$variable == variable]
        if (length(x) == 1) x else NA_real_
      }
      auc <- function(variante) {
        if (!is.data.frame(rs) || !all(c("variante", "auc_test_post") %in% names(rs))) return(NA_real_)
        x <- rs$auc_test_post[rs$variante == variante]
        if (length(x) == 1) x else NA_real_
      }
      pp <- function(x) if (is.na(x)) na_placeholder else formatC(100 * x, format = "f", digits = 2, flag = "+")
      b_con <- ame("con", "theta_B_mA"); b_sin <- ame("sin", "theta_B_mA")
      cambia <- !is.na(b_con) && !is.na(b_sin) && sign(b_con) != sign(b_sin)
      c(mac("noEntAmeThetaB",  if (cambia) pp(b_sin) else na_placeholder),
        mac("noEntAmeThetaA",  pp(ame("sin", "theta_A_mA"))),
        mac("noEntAmeEntropy", pp(ame("con", "entropia_estabilidad"))),
        mac("noEntAucCon",     f4(auc("con"))),
        mac("noEntAucSin",     f4(auc("sin"))))
    }),
    # F01 (referí 2, comentario 3; D-095 y desvío n.º 3 del protocolo): la regla del paper (R0) contra el promedio
    # simple (R3) y la varianza inversa (R4) de las tres familias, en la medida registrada (cuatro trimestres
    # observados anteriores a la ventana, viviendas no vistas, bloque predicho) y en el placebo de cobertura paga
    # (bloque no asalariado, históricos sin pandemia). El texto dice que ninguna combinación mejora a R0 y que las
    # tres familias erran con el mismo signo: si algún intervalo excluye el cero, las diferencias quedan en ??, y si
    # los signos difieren, quedan en ?? los tres errores.
    local({
      j  <- get_contract("e13j_contrato_combinacion", required = FALSE)
      nombres <- c("combMaeBase", "combMaeAvg", "combMaeIvw", "combDavg", "combDavgLo", "combDavgHi", "combDivw",
                   "combDivwLo", "combDivwHi", "combNboot", "combPlMaeBase", "combPlMaeAvg", "combPlMaeIvw")
      if (is.null(j)) return(vapply(nombres, mac, character(1), value = na_placeholder, USE.NAMES = FALSE))
      mp <- j$medida_principal
      pe <- as.data.frame(j$perdidas); mg <- as.data.frame(j$margen); pm <- as.data.frame(j$placebo$metricas)
      uno <- function(x) if (length(x) == 1 && is.numeric(x) && is.finite(x)) x else NA_real_
      de_pe <- function(regla, campo) uno(pe[[campo]][pe$tramo == mp$tramo & pe$muestra == mp$muestra & pe$regla == regla])
      de_mg <- function(regla, campo) uno(mg[[campo]][mg$regla == regla & mg$contra == "R0"])
      de_pm <- function(regla) uno(pm$mae_pp[pm$target == "cobertura_paga" & pm$variante == "con_theta" &
                                              pm$lectura == "no_asal_hibrida" & pm$muestra == "sin_pandemia" & pm$regla == regla])
      sg <- vapply(c("R0", "R1", "R2"), de_pe, numeric(1), campo = "sesgo_pp")
      mismo_signo <- !anyNA(sg) && all(sg != 0) && length(unique(sign(sg))) == 1
      empate <- is.logical(mg$excluye_cero) && nrow(mg) == 2 && !any(mg$excluye_cero)
      m2 <- function(x) if (mismo_signo) f2(x) else na_placeholder
      d2 <- function(x) if (empate) f2(x) else na_placeholder
      c(mac("combMaeBase",   m2(de_pe("R0", "mae_pp"))),
        mac("combMaeAvg",    m2(de_pe("R3", "mae_pp"))),
        mac("combMaeIvw",    m2(de_pe("R4", "mae_pp"))),
        mac("combDavg",      d2(de_mg("R3", "D_hat_pp"))),
        mac("combDavgLo",    d2(de_mg("R3", "bc_inf"))),
        mac("combDavgHi",    d2(de_mg("R3", "bc_sup"))),
        mac("combDivw",      d2(de_mg("R4", "D_hat_pp"))),
        mac("combDivwLo",    d2(de_mg("R4", "bc_inf"))),
        mac("combDivwHi",    d2(de_mg("R4", "bc_sup"))),
        mac("combNboot",     f0(uno(unique(mg$n_boot)))),
        mac("combPlMaeBase", f2(de_pm("R0"))),
        mac("combPlMaeAvg",  f2(de_pm("R3"))),
        mac("combPlMaeIvw",  f2(de_pm("R4"))))
    }),

    "% --- Control fuera de la ventana de estimación (decisión n.º 31 de Germán, 3/12/2026): e08b, fuera_muestra ---",
    # Error del GLM con el umbral vigente del bloque en los cinco trimestres con el cuestionario nuevo que quedan
    # fuera de la ventana: los cuatro anteriores (tramo anio_opuesto) y el de control (2025Q4), sobre el bloque que la
    # serie predice, con las viviendas que la muestra de estimación no contiene y con todas. Las medias salen de
    # fuera_muestra_resumen. El texto dice que la regla queda por debajo de lo observado en los cuatro trimestres
    # anteriores y por encima en el de control: si algún signo de fuera_muestra no se cumple, quedan en ??.
    local({
      nombres <- c("oowBackMae", "oowBackMaeAll", "oowFwdErr", "oowFwdErrAll")
      fm <- if (is.null(c08_glm) || is.null(c08_glm$fuera_muestra)) NULL else as.data.frame(c08_glm$fuera_muestra)
      rs <- if (is.null(c08_glm) || is.null(c08_glm$fuera_muestra_resumen)) NULL else as.data.frame(c08_glm$fuera_muestra_resumen)
      campos <- c("tramo", "muestra", "universo")
      if (!is.data.frame(fm) || !is.data.frame(rs) || !all(c(campos, "delta_cal_pp") %in% names(fm)) ||
          !all(c(campos, "media_abs_delta_cal_pp") %in% names(rs)))
        return(vapply(nombres, mac, character(1), value = na_placeholder, USE.NAMES = FALSE))
      bloque <- function(x) x$universo == "bloque_predicho"
      d_fm <- function(es_tramo, muestra) fm$delta_cal_pp[es_tramo & fm$muestra == muestra & bloque(fm)]
      atras_fm <- fm$tramo == "anio_opuesto"; control_fm <- grepl("^control_", fm$tramo)
      deltas_atras <- c(d_fm(atras_fm, "no_vistos"), d_fm(atras_fm, "todos"))
      deltas_ctrl  <- c(d_fm(control_fm, "no_vistos"), d_fm(control_fm, "todos"))
      ok <- length(deltas_atras) == 8L && length(deltas_ctrl) == 2L &&
        all(deltas_atras < 0) && all(deltas_ctrl > 0)
      de_rs <- function(es_tramo, muestra) {
        x <- rs$media_abs_delta_cal_pp[es_tramo & rs$muestra == muestra & bloque(rs)]
        if (isTRUE(ok) && length(x) == 1L) f2(x) else na_placeholder
      }
      atras_rs <- rs$tramo == "anio_opuesto"; control_rs <- grepl("^control_", rs$tramo)
      c(mac("oowBackMae",    de_rs(atras_rs, "no_vistos")),
        mac("oowBackMaeAll", de_rs(atras_rs, "todos")),
        mac("oowFwdErr",     de_rs(control_rs, "no_vistos")),
        mac("oowFwdErrAll",  de_rs(control_rs, "todos")))
    }),

    "% --- Tasa constante de la ventana contra el GLM fuera de la ventana (ítem 7 de la revisión v4; Germán, 14/12/2026): e08b ---",
    # La tasa constante predice en cada trimestre fuera de la ventana la tasa observada del bloque no asalariado en la
    # ventana (calibracion_tau$tasa_obs, la de \blockObsRateWindow). MAE de la tasa trimestral del bloque predicho, en pp,
    # con las viviendas no vistas y con todas: en los cuatro trimestres anteriores (anio_opuesto, junto a \oowBackMae y
    # \oowBackMaeAll) y en los cinco (más el de control, 2025Q4), para el GLM con el umbral vigente y para la constante.
    # El texto dice que la constante tiene menor error que el GLM en las cuatro lecturas: si alguna no se cumple, o si
    # falta un trimestre, todas quedan en ??.
    local({
      nombres <- c("oowBackMaeConst", "oowBackMaeAllConst", "oowFiveMae", "oowFiveMaeAll", "oowFiveMaeConst",
                   "oowFiveMaeAllConst")
      fm  <- if (is.null(c08_glm) || is.null(c08_glm$fuera_muestra)) NULL else as.data.frame(c08_glm$fuera_muestra)
      tau <- if (is.null(c08_glm)) NA_real_ else safe_get(c08_glm, "calibracion_tau", "tasa_obs")
      if (!is.data.frame(fm) || !all(c("tramo", "muestra", "universo", "tasa_obs", "tasa_pred_cal") %in% names(fm)) ||
          !is.numeric(tau) || length(tau) != 1L || is.na(tau))
        return(vapply(nombres, mac, character(1), value = na_placeholder, USE.NAMES = FALSE))
      fm <- fm[fm$universo == "bloque_predicho", ]
      atras <- fm$tramo == "anio_opuesto"
      cinco <- atras | grepl("^control_", fm$tramo)
      mae <- function(sel, muestra, pred) {
        x <- fm[sel & fm$muestra == muestra, ]
        if (nrow(x) == 0L) NA_real_ else 100 * mean(abs(pred(x) - x$tasa_obs))
      }
      glm <- function(x) x$tasa_pred_cal
      cte <- function(x) rep(tau, nrow(x))
      v <- c(gA  = mae(atras, "no_vistos", glm), cA  = mae(atras, "no_vistos", cte),
             gAa = mae(atras, "todos", glm),     cAa = mae(atras, "todos", cte),
             g5  = mae(cinco, "no_vistos", glm), c5  = mae(cinco, "no_vistos", cte),
             g5a = mae(cinco, "todos", glm),     c5a = mae(cinco, "todos", cte))
      n_ok <- all(vapply(c("no_vistos", "todos"), function(m)
        sum(atras & fm$muestra == m) == 4L && sum(cinco & fm$muestra == m) == 5L, logical(1)))
      ok <- n_ok && !anyNA(v) && v[["cA"]] < v[["gA"]] && v[["cAa"]] < v[["gAa"]] &&
        v[["c5"]] < v[["g5"]] && v[["c5a"]] < v[["g5a"]]
      val <- function(k) if (isTRUE(ok)) f2(v[[k]]) else na_placeholder
      c(mac("oowBackMaeConst",    val("cA")),
        mac("oowBackMaeAllConst", val("cAa")),
        mac("oowFiveMae",         val("g5")),
        mac("oowFiveMaeAll",      val("g5a")),
        mac("oowFiveMaeConst",    val("c5")),
        mac("oowFiveMaeAllConst", val("c5a")))
    }),

    "% --- Prueba de tres ventanas con D-113 (decisión n.º 59 de Germán, 7/12/2026): e13c, sexto desvío ---",
    # Tres ventanas de estimación del GLM: Prev = 2023Q4 a 2024Q3 (V23), Cur = 2024Q4 a 2025Q3 (V24, la de la serie)
    # y Both = las dos (V2324). Medida registrada (e13c$criterio$medida_principal): intercambio de años, viviendas no
    # vistas, bloque predicho; la ventana de dos años no la tiene. Controles: 2025Q4 (no vistas y todas) y placebo de
    # cobertura paga (lectura no_asal_hibrida, históricos sin pandemia). El texto dice que la medida registrada
    # favorece a Prev y que Cur tiene el menor error en los dos controles con viviendas no vistas: si alguno de esos
    # órdenes no se cumple, o si la medida registrada de Cur no coincide con \oowBackMae (e08b, la misma cuenta con
    # la serie vigente), todas quedan en ??. Las «no vistas» dependen de la ventana: se informan sus n.
    local({
      sufijos <- c(V23 = "Prev", V24 = "Cur", V2324 = "Both")
      nombres <- c("twMainPrev", "twMainCur", paste0("twFwdUnseen", sufijos), paste0("twFwdUnseenN", sufijos),
                   paste0("twFwdAll", sufijos), paste0("twPlac", sufijos))
      w  <- get_contract("e13c_contrato_prueba_ventanas", required = FALSE)
      pr <- if (is.null(w)) NULL else as.data.frame(w$principal)
      ct <- if (is.null(w)) NULL else as.data.frame(w$control)
      pl <- if (is.null(w)) NULL else as.data.frame(w$placebo)
      mp <- if (is.null(w)) NULL else w$criterio$medida_principal
      if (!is.data.frame(pr) || !is.data.frame(ct) || !is.data.frame(pl) || is.null(mp) ||
          !identical(mp$familia, "GLM") || !identical(mp$muestra, "no_vistos") || !identical(mp$universo, "bloque_predicho") ||
          !all(c("ventana", "valor") %in% names(pr)) ||
          !all(c("ventana", "familia", "muestra", "universo", "periodo", "delta_cal_pp", "n") %in% names(ct)) ||
          !all(c("ventana", "target", "lectura", "muestra", "mae_pp") %in% names(pl)))
        return(vapply(nombres, mac, character(1), value = na_placeholder, USE.NAMES = FALSE))
      uno <- function(x) if (length(x) == 1 && is.numeric(x) && is.finite(x)) x else NA_real_
      v   <- names(sufijos)
      prin <- setNames(vapply(v, function(k) uno(pr$valor[pr$ventana == k]), numeric(1)), v)
      ctl  <- function(muestra, campo) setNames(vapply(v, function(k) uno(as.numeric(ct[[campo]][
        ct$ventana == k & ct$familia == "GLM" & ct$universo == "bloque_predicho" & ct$periodo == "2025_T4" &
          ct$muestra == muestra])), numeric(1)), v)   # HC documentado: 2025_T4 es el trimestre de control fuera de todas las ventanas
      fwd_nv <- ctl("no_vistos", "delta_cal_pp"); fwd_n <- ctl("no_vistos", "n"); fwd_all <- ctl("todos", "delta_cal_pp")
      plac <- setNames(vapply(v, function(k) uno(pl$mae_pp[pl$ventana == k & pl$target == "cobertura_paga" &
        pl$lectura == "no_asal_hibrida" & pl$muestra == "sin_pandemia"]), numeric(1)), v)
      # Paridad con la serie vigente: \oowBackMae sale de e08b$fuera_muestra_resumen (anio_opuesto, no vistas, bloque)
      rs <- if (is.null(c08_glm$fuera_muestra_resumen)) NULL else as.data.frame(c08_glm$fuera_muestra_resumen)
      de_oow <- function(es_tramo, muestra) if (is.data.frame(rs)) uno(rs$media_abs_delta_cal_pp[es_tramo & rs$muestra == muestra &
                                                                     rs$universo == "bloque_predicho"]) else NA_real_
      # Paper 23: la fila de la serie (V24) tiene que dar también \oowFwdErr y \oowFwdErrAll, que el texto ya publica
      oow <- c(atras = de_oow(rs$tramo == "anio_opuesto", "no_vistos"),
               nv = de_oow(grepl("^control_", rs$tramo), "no_vistos"), todos = de_oow(grepl("^control_", rs$tramo), "todos"))
      ok <- !anyNA(c(prin[c("V23", "V24")], fwd_nv, fwd_n, fwd_all, plac, oow)) &&
        prin[["V23"]] < prin[["V24"]] &&
        which.min(abs(fwd_nv)) == which(v == "V24") && which.min(plac) == which(v == "V24") &&
        # HC documentado: paridad a la segunda cifra decimal, la que se imprime
        all(abs(c(prin[["V24"]], fwd_nv[["V24"]], fwd_all[["V24"]]) - oow) < 0.005)
      g2 <- function(x) if (isTRUE(ok)) f2(x) else na_placeholder
      g0 <- function(x) if (isTRUE(ok)) f0(x) else na_placeholder
      c(mac("twMainPrev", g2(prin[["V23"]])), mac("twMainCur", g2(prin[["V24"]])),
        unlist(lapply(v, function(k) c(
          mac(paste0("twFwdUnseen",  sufijos[[k]]), g2(fwd_nv[[k]])),
          mac(paste0("twFwdUnseenN", sufijos[[k]]), g0(fwd_n[[k]])),
          mac(paste0("twFwdAll",     sufijos[[k]]), g2(fwd_all[[k]])),
          mac(paste0("twPlac",       sufijos[[k]]), g2(plac[[k]]))))))
    }),

    "% --- Intervalo bootstrap de la diferencia V24 - V23 de la prueba de ventanas (tarea 4 de Bárbara, Paper 29, 12/12/2026): e13c ---",
    # Análisis posterior, no registrado de antemano (Germán lo aprobó en Tesis 40 el 12/12; formality_doc fc3d173).
    # e13c$bootstrap_diferencia$resumen: bootstrap por vivienda de las no vistas de cada ventana, modelos, τ y pesos
    # fijos, intervalo BC al 95 %. El texto dice que el intervalo incluye el cero y que la prueba no distingue las dos
    # ventanas: si lo excluye, si el método no es BC o si la diferencia y los dos errores no cuadran con la medida
    # registrada (e13c$principal, la de \twMainPrev y \twMainCur), todas quedan en ??.
    local({
      nombres <- c("twDiff", "twDiffLo", "twDiffHi", "twDiffNboot")
      w  <- get_contract("e13c_contrato_prueba_ventanas", required = FALSE)
      bd <- if (is.null(w) || is.null(w$bootstrap_diferencia)) NULL else as.data.frame(w$bootstrap_diferencia$resumen)
      pr <- if (is.null(w)) NULL else as.data.frame(w$principal)
      if (!is.data.frame(bd) || nrow(bd) != 1 || !is.data.frame(pr) ||
          !all(c("d_hat_pp", "mae_V23_pp", "mae_V24_pp", "bc_inf", "bc_sup", "metodo", "excluye_cero", "n_boot") %in% names(bd)))
        return(vapply(nombres, mac, character(1), value = na_placeholder, USE.NAMES = FALSE))
      uno <- function(x) if (length(x) == 1 && is.numeric(x) && is.finite(x)) x else NA_real_
      v23 <- uno(pr$valor[pr$ventana == "V23"]); v24 <- uno(pr$valor[pr$ventana == "V24"])
      num <- vapply(bd[c("d_hat_pp", "mae_V23_pp", "mae_V24_pp", "bc_inf", "bc_sup", "n_boot")], function(x) uno(as.numeric(x)), numeric(1))
      ok <- !anyNA(c(num, v23, v24)) && identical(bd$metodo, "BC") && isFALSE(bd$excluye_cero) &&
        num[["bc_inf"]] < 0 && num[["bc_sup"]] > 0 &&
        # HC documentado: paridad con la medida registrada hasta el redondeo de la segunda cifra decimal, la que se imprime
        all(abs(c(num[["mae_V23_pp"]] - v23, num[["mae_V24_pp"]] - v24, num[["d_hat_pp"]] - (v24 - v23))) < 0.005)
      g2 <- function(x) if (isTRUE(ok)) f2(x) else na_placeholder
      c(mac("twDiff", g2(num[["d_hat_pp"]])), mac("twDiffLo", g2(num[["bc_inf"]])), mac("twDiffHi", g2(num[["bc_sup"]])),
        mac("twDiffNboot", if (isTRUE(ok)) f0(num[["n_boot"]]) else na_placeholder))
    }),

    "% --- Proxy productivo de Maurizio y Monsalvo (2021, Box 1) contra la serie (pedido de Germán, 7/12/2026): e13l ---",
    # Independientes (patrón, cuenta propia, familiar). Tasas y precisión en los cinco trimestres con el cuestionario
    # nuevo fuera de la ventana (tramo fuera_ventana: fuera de muestra para el modelo; el proxy no usa la ventana);
    # medias en los históricos sin pandemia; salto 3T2023 → 4T2023. El texto dice que el proxy queda por debajo de lo
    # observado en los nueve trimestres con el cuestionario nuevo, que el modelo tiene menor error y mayor MCC que el
    # proxy, que en los patrones el modelo sobreestima lo observado y que en la entrada la serie sube más que el
    # proxy, y los dos suben: si algo de eso no se cumple, todas quedan en ??.
    local({
      nombres <- c("mzObsRate", "mzProxyRate", "mzModelRate", "mzMaeProxy", "mzMaeModel", "mzMccProxy", "mzMccModel",
                   "mzHistSeries", "mzHistProxy", "mzCorChanges", "mzEmpObs", "mzEmpProxy", "mzEmpModel",
                   "mzJumpSeries", "mzJumpProxy")
      z  <- get_contract("e13l_contrato_proxy_maurizio", required = FALSE)
      va <- if (is.null(z)) NULL else as.data.frame(z$validacion_observados)
      rs <- if (is.null(z)) NULL else as.data.frame(z$resumen)
      se <- if (is.null(z)) NULL else as.data.frame(z$serie)
      sa <- if (is.null(z)) NULL else as.data.frame(z$salto_entrada)
      if (!is.data.frame(va) || !is.data.frame(rs) || !is.data.frame(se) || !is.data.frame(sa) ||
          !all(c("grupo", "tramo", "clasificador", "tasa_obs", "tasa_pred", "mae_trim_pp", "mcc") %in% names(va)) ||
          !all(c("grupo", "tramo", "media_serie", "media_proxy", "cor_cambios") %in% names(rs)) ||
          !all(c("grupo", "tramo", "brecha_pp") %in% names(se)) ||
          !all(c("grupo", "salto_serie", "salto_proxy") %in% names(sa)))
        return(vapply(nombres, mac, character(1), value = na_placeholder, USE.NAMES = FALSE))
      uno <- function(x) if (length(x) == 1 && is.numeric(x) && is.finite(x)) x else NA_real_
      IND <- "Independientes"; EMP <- "Patrón"   # HC documentado: grupos del contrato e13l (categoría ocupacional)
      de_va <- function(grupo, clf, campo) uno(va[[campo]][va$grupo == grupo & va$tramo == "fuera_ventana" & va$clasificador == clf])
      de_rs <- function(campo) uno(rs[[campo]][rs$grupo == IND & rs$tramo == "historico_sin_pandemia"])
      obs <- de_va(IND, "proxy", "tasa_obs"); prx <- de_va(IND, "proxy", "tasa_pred"); mdl <- de_va(IND, "modelo", "tasa_pred")
      mae_p <- de_va(IND, "proxy", "mae_trim_pp"); mae_m <- de_va(IND, "modelo", "mae_trim_pp")
      mcc_p <- de_va(IND, "proxy", "mcc"); mcc_m <- de_va(IND, "modelo", "mcc")
      e_obs <- de_va(EMP, "proxy", "tasa_obs"); e_prx <- de_va(EMP, "proxy", "tasa_pred"); e_mdl <- de_va(EMP, "modelo", "tasa_pred")
      j_s <- uno(sa$salto_serie[sa$grupo == IND]); j_p <- uno(sa$salto_proxy[sa$grupo == IND])
      br_red <- se$brecha_pp[se$grupo == IND & se$tramo == "rediseno"]
      todos <- c(obs, prx, mdl, mae_p, mae_m, mcc_p, mcc_m, e_obs, e_prx, e_mdl, j_s, j_p,
                 de_rs("media_serie"), de_rs("media_proxy"), de_rs("cor_cambios"))
      ok <- !anyNA(todos) && length(br_red) == 9L && all(br_red < 0) &&   # HC documentado: nueve trimestres con el cuestionario nuevo (4T2023 a 4T2025)
        mae_m < mae_p && mcc_m > mcc_p && e_mdl > e_obs && j_s > j_p && j_p > 0
      g <- function(x, f) if (isTRUE(ok)) f(x) else na_placeholder
      c(mac("mzObsRate",    g(obs, f1)),   mac("mzProxyRate", g(prx, f1)),   mac("mzModelRate", g(mdl, f1)),
        mac("mzMaeProxy",   g(mae_p, f1)), mac("mzMaeModel",  g(mae_m, f2)),
        mac("mzMccProxy",   g(mcc_p, f2)), mac("mzMccModel",  g(mcc_m, f2)),
        mac("mzHistSeries", g(de_rs("media_serie"), f1)), mac("mzHistProxy", g(de_rs("media_proxy"), f1)),
        mac("mzCorChanges", g(de_rs("cor_cambios"), f2)),
        mac("mzEmpObs",     g(e_obs, f1)), mac("mzEmpProxy", g(e_prx, f1)), mac("mzEmpModel", g(e_mdl, f1)),
        mac("mzJumpSeries", g(j_s, f1)),   mac("mzJumpProxy", g(j_p, f1)))
    }),

    # Sesgo del GLM por categoría y su causa (punto 26 de ronda_gt/pendientes_proxima_tanda.md; decisión de Germán
    # del 11/12, «Con las medias»). Fuente: e13l$validacion_observados, clasificador «modelo», tramos «ventana» (Win)
    # y «fuera_ventana» (Out). Por grupo: tasa observada (Obs), probabilidad media predicha (Mean), tasa clasificada
    # con el umbral (Clf) y los desvíos contra lo observado, en pp y en valor absoluto: de la media (DevMean) y de la
    # clasificada (DevClf). Emp = patrones; Own = cuentapropistas; Block = bloque de los independientes. La tasa
    # observada y la clasificada de los patrones fuera de la ventana ya son \mzEmpObs y \mzEmpModel.
    # El texto dice: (1) en los patrones el desvío al clasificar es hacia arriba y mayor que el de la media, en los dos
    # tramos (la causa es el umbral); (2) en los cuentapropistas la media ya queda por debajo de lo observado, en los
    # dos tramos (la causa es sobre todo el modelo); (3) en el bloque los errores se compensan: su desvío clasificado
    # es menor que el de cada categoría, en los dos tramos. Si algo de eso no se cumple, todas quedan en ??.
    local({
      nombres <- c(paste0("mzEmp", c("ObsWin", "MeanWin", "ClfWin", "DevMeanWin", "DevClfWin",
                                     "MeanOut", "DevMeanOut", "DevClfOut")),
                   paste0("mzOwn", c("ObsWin", "MeanWin", "ClfWin", "DevMeanWin", "DevClfWin",
                                     "ObsOut", "MeanOut", "ClfOut", "DevMeanOut", "DevClfOut")),
                   "mzBlockDevClfWin", "mzBlockDevClfOut")
      z  <- get_contract("e13l_contrato_proxy_maurizio", required = FALSE)
      va <- if (is.null(z)) NULL else as.data.frame(z$validacion_observados)
      if (!is.data.frame(va) ||
          !all(c("grupo", "tramo", "clasificador", "tasa_obs", "prob_media", "tasa_pred", "delta_prob_pp", "delta_pp")
               %in% names(va)))
        return(vapply(nombres, mac, character(1), value = na_placeholder, USE.NAMES = FALSE))
      uno <- function(x) if (length(x) == 1 && is.numeric(x) && is.finite(x)) x else NA_real_
      # HC documentado: grupos y tramos del contrato e13l (categoría ocupacional; ventana de estimación y fuera de ella)
      GR <- c(Emp = "Patrón", Own = "Cuenta Propia", Block = "Independientes")
      TR <- c(Win = "ventana", Out = "fuera_ventana")
      v <- function(gr, tr, campo) uno(va[[campo]][va$grupo == GR[[gr]] & va$tramo == TR[[tr]] & va$clasificador == "modelo"])
      x <- list()
      for (gr in names(GR)) for (tr in names(TR)) for (campo in c("tasa_obs", "prob_media", "tasa_pred", "delta_prob_pp", "delta_pp"))
        x[[paste(gr, tr, campo)]] <- v(gr, tr, campo)
      d  <- function(gr, tr, campo) x[[paste(gr, tr, campo)]]
      ok <- !anyNA(unlist(x)) && all(vapply(names(TR), function(tr)
        d("Emp", tr, "delta_pp") > 0 && abs(d("Emp", tr, "delta_prob_pp")) < d("Emp", tr, "delta_pp") &&
        d("Own", tr, "delta_prob_pp") < 0 &&
        abs(d("Block", tr, "delta_pp")) < min(abs(d("Emp", tr, "delta_pp")), abs(d("Own", tr, "delta_pp"))),
        logical(1)))
      g <- function(val) if (isTRUE(ok)) f1(val) else na_placeholder
      c(mac("mzEmpObsWin",      g(d("Emp", "Win", "tasa_obs"))),   mac("mzEmpMeanWin",   g(d("Emp", "Win", "prob_media"))),
        mac("mzEmpClfWin",      g(d("Emp", "Win", "tasa_pred"))),
        mac("mzEmpDevMeanWin",  g(abs(d("Emp", "Win", "delta_prob_pp")))), mac("mzEmpDevClfWin", g(abs(d("Emp", "Win", "delta_pp")))),
        mac("mzEmpMeanOut",     g(d("Emp", "Out", "prob_media"))),
        mac("mzEmpDevMeanOut",  g(abs(d("Emp", "Out", "delta_prob_pp")))), mac("mzEmpDevClfOut", g(abs(d("Emp", "Out", "delta_pp")))),
        mac("mzOwnObsWin",      g(d("Own", "Win", "tasa_obs"))),   mac("mzOwnMeanWin",   g(d("Own", "Win", "prob_media"))),
        mac("mzOwnClfWin",      g(d("Own", "Win", "tasa_pred"))),
        mac("mzOwnDevMeanWin",  g(abs(d("Own", "Win", "delta_prob_pp")))), mac("mzOwnDevClfWin", g(abs(d("Own", "Win", "delta_pp")))),
        mac("mzOwnObsOut",      g(d("Own", "Out", "tasa_obs"))),   mac("mzOwnMeanOut",   g(d("Own", "Out", "prob_media"))),
        mac("mzOwnClfOut",      g(d("Own", "Out", "tasa_pred"))),
        mac("mzOwnDevMeanOut",  g(abs(d("Own", "Out", "delta_prob_pp")))), mac("mzOwnDevClfOut", g(abs(d("Own", "Out", "delta_pp")))),
        mac("mzBlockDevClfWin", g(abs(d("Block", "Win", "delta_pp")))),
        mac("mzBlockDevClfOut", g(abs(d("Block", "Out", "delta_pp")))))
    }),

    "% --- 10a: Full re-estimation robustness (Model FINAL orig vs FINAL restr) ---",
    mac("thetaBpearsonFull",  f4(safe_get(get_contract("e09a_contrato_robustness_hetero", required = FALSE), "cor_B_pearson"))),
    mac("thetaApearsonFull",  f2(safe_get(get_contract("e09a_contrato_robustness_hetero", required = FALSE), "cor_A_pearson"))),

    "% --- 10b: Model A restricted vs Model A original (same spec, diff window) ---",
    "% These are the values cited in the paper body (apples-to-apples comparison)",
    mac("thetaBpearson",   f4(safe_get(get_contract("e09b_contrato_comparacion_modeloA", required = FALSE), "cor_B_pearson"))),
    mac("thetaBspearman",  f4(safe_get(get_contract("e09b_contrato_comparacion_modeloA", required = FALSE), "cor_B_spearman"))),
    mac("thetaApearson",   f2(safe_get(get_contract("e09b_contrato_comparacion_modeloA", required = FALSE), "cor_A_pearson"))),

    "% --- Model performance details (07a/07b) ---",
    mac("lambdaLpmIse",  formatC(safe_get(c07a_lpm, "lambda_1se"), format = "f", digits = 6)),
    mac("lambdaGlmIse",  formatC(safe_get(c07a_glm, "lambda_1se"), format = "f", digits = 6)),
    mac("lambdaLpmMin",  formatC(safe_get(c07a_lpm, "lambda_min"), format = "f", digits = 6)),
    mac("lambdaGlmMin",  formatC(safe_get(c07a_glm, "lambda_min"), format = "f", digits = 6)),
    mac("nVarsSelMinGlm", as_char(safe_get(c07a_glm, "n_vars_sel_min"))),
    mac("fOneLPM",    f4(safe_get(c07b_lpm, "metricas_clf", "f1"))),
    mac("fOneGLM",    f4(safe_get(c07b_glm, "metricas_clf", "f1"))),
    mac("fOneSLS",    f4(safe_get(c07b_sls, "metricas_clf", "f1"))),
    mac("mccLPM",     f4(safe_get(c07b_lpm, "metricas_clf", "mcc"))),
    mac("mccGLM",     f4(safe_get(c07b_glm, "metricas_clf", "mcc"))),
    mac("mccSLS",     f4(safe_get(c07b_sls, "metricas_clf", "mcc"))),
    # Paper 21 (D-113): el texto (l. 497) da los rangos de F1 y MCC entre los tres modelos y la mayor brecha en
    # AUC-ROC y en F1, sin atarlos a un modelo, porque el modelo de los extremos cambia entre corridas.
    local({
      tres <- function(campo, sub = "metricas_clf")
        vapply(list(c07b_lpm, c07b_glm, c07b_sls), function(x) as.numeric(safe_get(x, sub, campo)), numeric(1))
      f1v <- tres("f1"); mcv <- tres("mcc")
      auv <- vapply(list(c07b_lpm, c07b_glm, c07b_sls), function(x) as.numeric(safe_get(x, "auc_roc")), numeric(1))
      c(mac("fOneMin", f4(min(f1v))), mac("fOneMax", f4(max(f1v))),
        mac("mccMin",  f4(min(mcv))), mac("mccMax",  f4(max(mcv))),
        mac("aucGapMax", f4(diff(range(auv)))), mac("fOneGapPp", f1(100 * diff(range(f1v)))))
    }),
    mac("accLPM",    f4(safe_get(c07b_lpm, "metricas_clf", "accuracy"))),
    mac("accGLM",     f4(safe_get(c07b_glm, "metricas_clf", "accuracy"))),
    mac("rsqLPM",     f4(safe_get(get_contract(paste0("e07d_contrato_interacciones_", SUF_LPM)), "ols_r2_base"))),
    mac("rsqSLS",     f4(safe_get(c07b_sls, "ols_r2"))),
    mac("hlStatGLM",  f2(safe_get(c07b_glm, "hl_stat"))),
    mac("hlPvalGLM",  f3(safe_get(c07b_glm, "hl_pval"))),  # f3 desde el 5/11/2026: 0,015 (dos decimales sugerian rechazo al 1 %)
    mac("pctFueraLpmTest", f2(safe_get(c07a_lpm, "pct_pred_fuera_01"))),
    mac("slsNtrain",    f0(safe_get(c07b_sls, "n_train"))),
    mac("slsNfinal",    f0(safe_get(c07b_sls, "n_final"))),
    mac("slsNtrimmed",  f0(safe_get(c07b_sls, "n_trimmed"))),
    mac("slsPctLoss",   f2(safe_get(c07b_sls, "pct_loss"))),
    mac("slsNiter",     as_char(safe_get(c07b_sls, "n_iteraciones"))),
    "% --- 07b LPM: BP/RESET diagnostics ---",
    mac("bpStatLPM",    f0(safe_get(c07b_lpm, "bp_stat"))),
    mac("resetStatLPM", f0(safe_get(c07b_lpm, "reset_stat"))),

    "% --- 07c: Temporal neutrality ---",
    mac("tempAucLPM", f4(safe_get(get_contract(paste0("e07c_contrato_tiempo_", SUF_LPM)), "auc_test"))),
    mac("tempAucGLM", f4(safe_get(get_contract(paste0("e07h_contrato_tiempo_", SUF_GLM)), "auc_test"))),
    mac("tempAucSLS", f4(safe_get(get_contract(paste0("e07m_contrato_tiempo_", SUF_SLS)), "auc_test"))),
    mac("dltTempAucLPM", f4(safe_get(get_contract(paste0("e07c_contrato_tiempo_", SUF_LPM)), "delta_auc_vs_07b"))),
    mac("dltTempAucGLM", f4(safe_get(get_contract(paste0("e07h_contrato_tiempo_", SUF_GLM)), "delta_auc_vs_07b"))),
    mac("dltTempAucSLS", f4(safe_get(get_contract(paste0("e07m_contrato_tiempo_", SUF_SLS)), "delta_auc_vs_07b"))),
    # Ronda GT (27/11/2026): inclusión bootstrap máxima, en %, de los dos términos que agrega la prueba de neutralidad
    # temporal (año e índice de período), sobre las tres familias. NA si alguna familia no trae boot_temporal.
    mac("tempBootSelMax", f1(local({
      v <- lapply(c(paste0("e07c_contrato_tiempo_", SUF_LPM), paste0("e07h_contrato_tiempo_", SUF_GLM),
                    paste0("e07m_contrato_tiempo_", SUF_SLS)),
                  function(n) get_contract(n)$boot_temporal$seleccion_pct)
      if (any(lengths(v) == 0) || anyNA(unlist(v))) NA_real_ else max(unlist(v))
    }))),
    # Ronda GT (1/12/2026, decisión n.º 4): la misma prueba en la ventana de robustez (cinco trimestres). Tasa de
    # inclusión bootstrap del índice de período en la selección gaussiana, que comparten el LPM y el SLS (NA si los
    # dos contratos no dan el mismo valor), y en la binomial del GLM; y la mayor tasa del indicador de año.
    mac("tempBootSelIdxLinFive", f1(local({
      a <- temp_sel(bt_rob_lpm, "^periodo_num$"); b <- temp_sel(bt_rob_sls, "^periodo_num$")
      if (is.na(a) || is.na(b) || !isTRUE(all.equal(a, b))) NA_real_ else a
    }))),
    mac("tempBootSelIdxLogFive", f1(temp_sel(bt_rob_glm, "^periodo_num$"))),
    mac("tempBootSelYearFive", f1(local({
      v <- c(temp_sel(bt_rob_lpm, "^anio_"), temp_sel(bt_rob_glm, "^anio_"), temp_sel(bt_rob_sls, "^anio_"))
      if (anyNA(v)) NA_real_ else max(v)
    }))),
    "% --- 07d: Interactions ---",
    mac("dltIntRsqLPM",   f4(safe_get(get_contract(paste0("e07d_contrato_interacciones_", SUF_LPM)), "delta_r2"))),
    mac("dltIntRsqGLM",   f4(safe_get(get_contract(paste0("e07i_contrato_interacciones_", SUF_GLM)), "delta_pseudo_r2"))),
    mac("dltIntAucLPM",  f4(safe_get(get_contract(paste0("e07d_contrato_interacciones_", SUF_LPM)), "delta_auc_vs_07b"))),
    # dltIntAucGLM se define más abajo (bloque e07i, Paper 36): delta_auc_vs_07b comparaba el LASSO de e07i con el GLM de e07g

    "% --- 10e: SIPA external validation ---",
    mac("sipaCorTotalNivel",  f3(safe_get(get_contract("e09f_contrato_sipa_validation", required = FALSE), "cor_total_nivel"))),
    mac("sipaCorAsalNivel",   f3(safe_get(get_contract("e09f_contrato_sipa_validation", required = FALSE), "cor_asal_nivel"))),
    mac("sipaCorIndepNivel",  f3(safe_get(get_contract("e09f_contrato_sipa_validation", required = FALSE), "cor_indep_nivel"))),
    mac("sipaCorTotalDelta",  f3(safe_get(get_contract("e09f_contrato_sipa_validation", required = FALSE), "cor_total_delta"))),
    mac("sipaCorAsalDelta",   f3(safe_get(get_contract("e09f_contrato_sipa_validation", required = FALSE), "cor_asal_delta"))),
    mac("sipaCorIndepDelta",  f3(safe_get(get_contract("e09f_contrato_sipa_validation", required = FALSE), "cor_indep_delta"))),
    mac("sipaNtrimestres",    as_char(safe_get(get_contract("e09f_contrato_sipa_validation", required = FALSE), "n_trimestres"))),
    mac("sipaRatioTotal",     f2(safe_get(get_contract("e09f_contrato_sipa_validation", required = FALSE), "ratio_eph_sipa_total"))),
    # D-112 de la tesis (decisión n.º 28 de Germán, 3/12/2026): e09f compara SIPA con la serie híbrida publicada.
    # En los trimestres del modelo los asalariados son la medida anterior, observada, así que la prueba del modelo
    # es el segmento independiente de esos trimestres (campo por_tramo, tramo modelo). Quedan en ?? si el contrato
    # no es el de la serie híbrida, si el tramo no son los trimestres del modelo o si alguna de las dos
    # correlaciones del segmento independiente no es positiva.
    # Las dos «Cmp» son copias con freno para la oración que compara el segmento independiente con el asalariado:
    # quedan en ?? si la correlación de las diferencias deja de ser mayor que la de los asalariados, si la de los
    # asalariados deja de ser la menor de las tres o si la de niveles se aparta de la de los asalariados.
    # HC documentado: «modelo», «independientes» y «asalariados» son las etiquetas del contrato; 0,05 es la
    # tolerancia para decir «close to» entre dos correlaciones de niveles.
    local({
      c09f  <- get_contract("e09f_contrato_sipa_validation", required = FALSE)
      pt    <- c09f$por_tramo; n_mod <- length(c09c$trimestres_serie_modelo)
      ok_pt <- is.data.frame(pt) && all(c("tramo", "segmento", "cor_nivel", "cor_delta", "n_trimestres") %in% names(pt)) &&
        isTRUE(grepl("^formalidad_hibrida_", as.character(c09f$columna_clase)))
      una   <- function(sg, campo) {
        v <- if (ok_pt) pt[[campo]][pt$tramo == "modelo" & pt$segmento == sg] else NA_real_
        if (length(v) == 1) as.numeric(v) else NA_real_
      }
      ok_mod <- ok_pt && n_mod > 0 && isTRUE(una("independientes", "n_trimestres") == n_mod) &&
        isTRUE(una("independientes", "cor_delta") > 0) && isTRUE(una("independientes", "cor_nivel") > 0)
      d_i <- safe_get(c09f, "cor_indep_delta"); d_a <- safe_get(c09f, "cor_asal_delta"); d_t <- safe_get(c09f, "cor_total_delta")
      n_i <- safe_get(c09f, "cor_indep_nivel"); n_a <- safe_get(c09f, "cor_asal_nivel")
      # Paper 21 (D-113): en niveles la correlación de los independientes pasó a quedar por debajo de la de los
      # asalariados (0,774 contra 0,848) y el texto lo dice así; el freno exige ese orden en lugar de «close to».
      ok_cmp <- ok_pt && isTRUE(d_i > d_a) && isTRUE(d_a < d_t) && isTRUE(n_i < n_a)
      vm <- function(sg, campo) if (ok_mod) f3(una(sg, campo)) else na_placeholder
      c(mac("sipaCorIndepNivelModel", vm("independientes", "cor_nivel")),
        mac("sipaCorIndepDeltaModel", vm("independientes", "cor_delta")),
        mac("sipaCorAsalNivelModel",  vm("asalariados", "cor_nivel")),
        mac("sipaCorAsalDeltaModel",  vm("asalariados", "cor_delta")),
        mac("sipaCorIndepDeltaCmp",   if (ok_cmp) f3(d_i) else na_placeholder),
        mac("sipaCorIndepNivelCmp",   if (ok_cmp) f3(n_i) else na_placeholder))
    }),
    # Decisión n.º 36 (Germán, 3/12/2026, «A, informarla»): el apéndice de SIPA informa las correlaciones del
    # segmento independiente en los trimestres con el cuestionario rediseñado, donde el segmento es dato observado
    # (campo por_tramo, tramo rediseno). El texto dice que ahí la correlación de los cambios es negativa y que la
    # positiva del período completo viene de los trimestres anteriores: las tres macros quedan en ?? si la del tramo
    # deja de ser negativa, si la del tramo del modelo o la del período completo dejan de ser positivas, si el
    # modelo pesa 1 % o más en el segmento en algún trimestre del tramo o si los dos tramos no suman el período.
    # HC documentado: «rediseno», «modelo» e «independientes» son las etiquetas del contrato; 1 % es la tolerancia
    # para decir «observed» (la tesis informa unos pocos casos sin clasificación directa).
    local({
      c09f <- get_contract("e09f_contrato_sipa_validation", required = FALSE)
      pt   <- c09f$por_tramo; pm <- c09f$peso_modelo
      ok_e <- is.data.frame(pt) && all(c("tramo", "segmento", "cor_nivel", "cor_delta", "n_trimestres", "periodo_ini") %in% names(pt)) &&
        is.data.frame(pm) && all(c("periodo_id", "segmento", "pct_peso_modelo") %in% names(pm))
      una  <- function(tr, campo) {
        v <- if (ok_e) pt[[campo]][pt$tramo == tr & pt$segmento == "independientes"] else NA
        if (length(v) == 1) v else NA
      }
      n_red <- suppressWarnings(as.integer(una("rediseno", "n_trimestres")))
      n_mod <- suppressWarnings(as.integer(una("modelo", "n_trimestres")))
      peso  <- if (ok_e) pm$pct_peso_modelo[pm$segmento == "independientes" &
                                            as.character(pm$periodo_id) >= as.character(una("rediseno", "periodo_ini"))] else NA_real_
      palabras <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve")
      ok <- ok_e && isTRUE(una("rediseno", "cor_delta") < 0) && isTRUE(una("modelo", "cor_delta") > 0) &&
        isTRUE(safe_get(c09f, "cor_indep_delta") > 0) && length(peso) == n_red && all(is.finite(peso)) && all(peso < 1) &&
        isTRUE(n_red + n_mod == safe_get(c09f, "n_trimestres")) && isTRUE(n_red >= 1 && n_red <= length(palabras))
      c(mac("sipaNtrimRedesign",         if (ok) palabras[n_red] else na_placeholder),
        mac("sipaCorIndepNivelRedesign", if (ok) f3(una("rediseno", "cor_nivel")) else na_placeholder),
        mac("sipaCorIndepDeltaRedesign", if (ok) f3(una("rediseno", "cor_delta")) else na_placeholder))
    }),

    "% --- 10h: Sensitivity rules ---",
    mac("sensTasaAny",  f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "tasa_mean_any"))),
    mac("sensTasaTwo",  f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "tasa_mean_two"))),
    mac("sensTasaAll",  f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "tasa_mean_all"))),
    mac("sensGapAny",   f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "gap_mean_any"))),
    mac("sensGapTwo",   f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "gap_mean_two"))),
    mac("sensGapAll",   f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "gap_mean_all"))),
    mac("sensPctContrib", f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "pct_contributes"))),
    # Decisión n.º 35 (Germán, 3/12/2026, «A, dato EPH»): la proporción de no asalariados que declara aportar se
    # presenta como dato de la EPH y es la vara interna contra la que se leen las reglas más estrictas. Copia con
    # freno de sensPctContrib para esas oraciones: queda en ?? si la tasa de la regla de dos de tres deja de ser
    # menos de la mitad de esa proporción, si la de la regla de los tres deja de ser cero o si la regla vigente da
    # menos que la proporción que aporta.
    # HC documentado: «menos de la mitad» es el umbral para escribir «far below».
    mac("sensPctContribCmp", local({
      c02a <- get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE)
      p <- safe_get(c02a, "pct_contributes"); a <- safe_get(c02a, "tasa_indep_any")
      d <- safe_get(c02a, "tasa_indep_two");  t <- safe_get(c02a, "tasa_indep_all")
      if (isTRUE(d < p / 2) && isTRUE(t == 0) && isTRUE(a >= p)) f1(p) else na_placeholder
    })),
    # C8-01 (Paper 36, 14/12/2026, decisión de Germán «un decimal»): con un decimal, como el resto de la tabla
    # tab:sensitivity-rules y como el 37.4 con el que se comparan. La tasa any-of sale del campo sin redondear: tasa_indep_any
    # ya viene redondeada a 42.5 y f0() la llevaba a 42 (doble redondeo). sensIndepAll reemplaza el «0.0» escrito a mano.
    mac("sensIndepAny",  f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "tasa_indep_any_sin_redondear"))),
    mac("sensIndepTwo",  f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "tasa_indep_two"))),
    mac("sensIndepAll",  f1(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "tasa_indep_all"))),
    mac("sensPctNonwage", f0(safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "pct_nonwage"))),
    # Legacy-vs-restrictive-rule gaps (cross 09c legacy mean with 10h restrictive rates)
    {
      c10h <- get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE)
      # Q3 (grupo E del plan de la serie): la legacy se promedia sobre los mismos trimestres que las tasas de e02a,
      # no sobre todo el histórico. Los trimestres se leen de e02a$tasas ("2024Q4" → "2024_T4").
      st_sens <- st_puente
      q_sens <- if (is.data.frame(c10h$tasas)) sub("Q", "_T", setdiff(as.character(c10h$tasas$quarter), "Mean"), fixed = TRUE) else character(0)
      if (!is.null(c10h) && !is.null(st_sens) && length(q_sens) > 0 && all(q_sens %in% st_sens$quarter)) {
        legacy_avg <- mean(st_sens$old_measure[st_sens$quarter %in% q_sens])
        # Q3 de Bárbara: las tres brechas contra la medida anterior de los mismos trimestres, con un decimal
        c(mac("sensLegacyGapAny", f1(legacy_avg - safe_get(c10h, "tasa_mean_any"))),
          mac("sensLegacyGapTwo", f1(legacy_avg - safe_get(c10h, "tasa_mean_two"))),
          mac("sensLegacyGapAll", f1(legacy_avg - safe_get(c10h, "tasa_mean_all"))),
          mac("sensGapTwoVsLegacy", f0(legacy_avg - safe_get(c10h, "tasa_mean_two"))),
          mac("sensGapAllVsLegacy", f0(legacy_avg - safe_get(c10h, "tasa_mean_all"))))
      } else c(mac("sensLegacyGapAny", na_placeholder), mac("sensLegacyGapTwo", na_placeholder), mac("sensLegacyGapAll", na_placeholder),
               mac("sensGapTwoVsLegacy", na_placeholder), mac("sensGapAllVsLegacy", na_placeholder))
    },

    "% --- 10n: Subgroup stability ---",
    mac("subgroupEce",        f2(safe_get(get_contract("e09n_contrato_subgroup", required = FALSE), "ece_global") * 100)),  # ece in pp
    mac("subgroupFoneEmpl",   f3(safe_get(get_contract("e09n_contrato_subgroup", required = FALSE), "f1_empleados"))),
    mac("subgroupFoneIndep",  f3(safe_get(get_contract("e09n_contrato_subgroup", required = FALSE), "f1_independientes"))),
    # Chequeo general del 2/12/2026 (T4-08 y T6-08): exactitud, precisión y recall por tipo de trabajador estaban a
    # mano en el texto, con cifras de una corrida anterior. El texto dice «estimation window and 2025Q4»: quedan en
    # ?? si la validación no incluye 2025_T4 o no tiene un trimestre más que la ventana.
    # HC documentado: «2025_T4» es el trimestre posterior a la ventana que nombra la oración del manuscrito.
    local({
      c09n <- get_contract("e09n_contrato_subgroup", required = FALSE)
      cb   <- c09n$confusion_by_type; tv <- as.character(c09n$trimestres_validacion)   # safe_get() solo da escalares
      ok   <- is.data.frame(cb) && all(c("type", "accuracy", "precision", "recall") %in% names(cb)) &&
        "2025_T4" %in% tv && length(tv) == 5
      una  <- function(tipo, campo) {
        v <- if (ok) cb[[campo]][cb$type == tipo] else NA_real_
        if (length(v) == 1) v else NA_real_
      }
      c(mac("subgroupAccEmpl",   f1(100 * una("Empleado", "accuracy"))),
        mac("subgroupPrecEmpl",  f3(una("Empleado", "precision"))),
        mac("subgroupRecEmpl",   f3(una("Empleado", "recall"))),
        mac("subgroupAccIndep",  f1(100 * una("Independiente", "accuracy"))),
        mac("subgroupPrecIndep", f3(una("Independiente", "precision"))),
        mac("subgroupRecIndep",  f3(una("Independiente", "recall"))))
    }),
    # Decisión n.º 34 de Germán (3/12/2026): las métricas del bloque no asalariado se informan con el umbral del
    # bloque, que es el de la serie publicada (e13d$matriz_bloque, fila validacion / bloque), y no con el de todos
    # los ocupados (e09n). Quedan en ?? si la fila no es única, si la validación no son la ventana y 2025_T4, o si
    # el recall del bloque deja de ser menor que el de los asalariados, que es lo que dice la oración que sigue.
    # HC documentado: «validacion» y «bloque» son las etiquetas de fila del contrato; «2025_T4», el trimestre
    # posterior a la ventana que nombra la oración del manuscrito.
    local({
      c09n   <- get_contract("e09n_contrato_subgroup", required = FALSE)
      mb     <- c13d$matriz_bloque; cb <- c09n$confusion_by_type   # safe_get() solo da escalares
      tv     <- as.character(c09n$trimestres_validacion)
      campos <- c("accuracy", "precision", "recall", "f1")
      fila   <- if (is.data.frame(mb) && all(c("trimestres", "tau", campos) %in% names(mb)))
        mb[mb$trimestres == "validacion" & mb$tau == "bloque", , drop = FALSE] else NULL
      rec_empl <- if (is.data.frame(cb) && all(c("type", "recall") %in% names(cb))) cb$recall[cb$type == "Empleado"] else NA_real_
      # Paper 32 (12/12/2026, D17): sale la condición recall del bloque < recall de asalariados, que sostenía la
      # oración «The lower recall among non-wage workers reflects…», borrada por A11 (sin dato que la sostuviera).
      ok <- !is.null(fila) && nrow(fila) == 1 && "2025_T4" %in% tv && length(tv) == 5
      una <- function(campo) if (ok) fila[[campo]] else NA_real_
      c(mac("blockConfAcc",  f1(100 * una("accuracy"))),
        mac("blockConfPrec", f3(una("precision"))),
        mac("blockConfRec",  f3(una("recall"))),
        mac("blockConfFone", f3(una("f1"))))
    }),
    mac("subgroupGapRegMin",  f1(safe_get(cgp, "gap_region_min"))),
    mac("subgroupGapRegMax",  f1(safe_get(cgp, "gap_region_max"))),
    mac("nHistNonPandemic",   as_char(safe_get(cgp, "n_trim"))),

    "% --- 10o: ML benchmark ---",
    # Decisión n.º 57 (i): configuración fija del Random Forest (e09o_ml_benchmark_confusion.R l. 183, sin grilla).
    mac("rfMtry",    as_char(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "rf_config", "mtry"))),
    mac("rfMinNode", as_char(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "rf_config", "min.node.size"))),
    mac("benchAucGlm",      f3(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "auc_glm_bench"))),
    mac("benchAucRf",       f3(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "auc_rf_bench"))),
    mac("benchBrierGlm",    f3(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "brier_glm_bench"))),
    mac("benchBrierRf",     f3(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "brier_rf_bench"))),
    mac("benchEceGlm",      f1(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "ece_glm_bench") * 100)),
    mac("benchEceRf",       f1(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "ece_rf_bench") * 100)),
    mac("benchAgreement",   f0(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "agreement_pct"))),
    mac("benchCalSlopeGlm", f3(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "cal_slope_glm_bench"))),
    mac("benchCalSlopeRf",  f3(safe_get(get_contract("e09o_contrato_benchmark", required = FALSE), "cal_slope_rf_bench"))),

    "% --- Backcasting details (08 contracts) ---",
    mac("backNpanelTotal",    f0(safe_get(c08_glm, "n_panel_total"))),
    # El nombre es histórico: desde el recableado de la serie puente es el total de ocupados de la serie (e09d),
    # no la PEA. Se conserva para no tocar los pasajes de Bárbara que la citan como tamaño de la serie híbrida.
    mac("backUnivPeaGlm",    f0(n_puente["total"])),
    mac("backUnivEdadGlm",   f0(safe_get(c08_glm, "universo_edad", "n_elegible"))),
    mac("backNunionGlm",     f0(safe_get(c08_glm, "n_union"))),
    # Los pasajes y las tablas que citan estas dos macros dicen «historical occupied universe». El campo que mide eso
    # es pct_pred_fuera_01_ocup_hist (ocupados de los trimestres anteriores al rediseño, D-100, A9 de §3.13 del plan
    # de la tesis); pct_pred_fuera_01_union es sobre todas las predicciones.
    mac("backPctFueraLpm",   f1(safe_get(c08_lpm, "pct_pred_fuera_01_ocup_hist"))),
    mac("backPctFueraSls",   f1(safe_get(c08_sls, "pct_pred_fuera_01_ocup_hist"))),
    # Cantidad de trimestres históricos, los anteriores al rediseño, en que la serie usa el modelo (e08k)
    mac("nTrimSerieModelo",  local({ v <- c09c$trimestres_serie_modelo
                                     if (is.character(v) && length(v) > 0) as.character(length(v)) else na_placeholder })),
    mac("backPctFueraGlm",   f0(safe_get(c08_glm, "pct_pred_fuera_01_union"))),
    mac("backDeltaMaxGlm",   f1(safe_get(c08_glm, "delta_max_pp"))),

    "% --- Backcasting historical comparison (09b) ---",
    mac("retroCorrTotalLpm",  f4(safe_get(c09b, "corr_hist_total_lpm"))),
    mac("retroCorrTotalGlm",  f4(safe_get(c09b, "corr_hist_total_glm"))),
    mac("retroCorrTotalSls",  f4(safe_get(c09b, "corr_hist_total_sls"))),
    mac("retroCorrNopandLpm", f4(safe_get(c09b, "corr_hist_lpm"))),
    # Paso 1 (D-071): sin dígitos en los nombres (TeX no los admite: \gdef\x2019{v} define \x con parámetro
    # delimitado "2019" y nombres que solo difieren tras el dígito se pisan). Eran retroDeltaS1*, retroNtrimS2,
    # conclusionRate2019Q4, hybridRate2019 y gapAge55p; el manuscrito los renombra en el marcado.
    mac("retroDeltaSoneLpm",    f2(safe_get(c09b, "delta_s1_lpm"))),
    mac("retroDeltaSoneGlm",    f2(safe_get(c09b, "delta_s1_glm"))),
    mac("retroDeltaSoneSls",    f2(safe_get(c09b, "delta_s1_sls"))),
    mac("retroNtrimStwo",       as_char(safe_get(c09b, "n_trim_s2"))),
    mac("retroNtrimPandemia", as_char(safe_get(c09b, "n_trim_pandemia"))),

    "% --- Backcasting detail: coherencia historica (e08j), umbrales SLS (e08c), inactivos y agregacion por probabilidad (e08b) ---",
    mac("lpmCorrHistTotal",   f4(safe_get(c09b, "corr_hist_total_lpm"))),
    # Pendientes de la tesis (paso 1, D-071): serie histórica total (con pandemia) y sin pandemia, en pp.
    # e08j hoy guarda mae/rmse_hist_* en proporción redondeada a 2 decimales (0,02 = 2 pp) y no tiene los
    # totales ni el desvío máximo. Hasta que existan los campos *_pp_* estas macros salen "??".
    mac("lpmMaeHistTotal",    f2(safe_get(c09b, "mae_hist_total_pp_lpm"))),
    # Paper 21 (D-113, aviso SER-05): entre los asalariados el LPM tiene la mayor correlación con la medida
    # anterior y el SLS el menor error absoluto medio, y el texto (l. 1308) dice las dos cosas. Si cualquiera de
    # los dos órdenes deja de valer, las cuatro macros de los otros dos modelos quedan en ??.
    local({
      ch <- c(safe_get(c09b, "corr_hist_total_lpm"), safe_get(c09b, "corr_hist_total_glm"), safe_get(c09b, "corr_hist_total_sls"))
      mh <- c(safe_get(c09b, "mae_hist_total_pp_lpm"), safe_get(c09b, "mae_hist_total_pp_glm"), safe_get(c09b, "mae_hist_total_pp_sls"))
      ok <- !anyNA(c(ch, mh)) && ch[1] > max(ch[2:3]) && mh[3] < min(mh[1:2])
      c(mac("glmCorrHistTotal", if (ok) f4(ch[2]) else na_placeholder),
        mac("slsCorrHistTotal", if (ok) f4(ch[3]) else na_placeholder),
        mac("glmMaeHistTotal",  if (ok) f2(mh[2]) else na_placeholder),
        mac("slsMaeHistTotal",  if (ok) f2(mh[3]) else na_placeholder))
    }),
    mac("lpmRmseHistTotal",   f2(safe_get(c09b, "rmse_hist_total_pp_lpm"))),
    mac("lpmMaxDevTotal",     f2(safe_get(c09b, "max_dev_total_pp_lpm"))),
    mac("lpmRmseHistNopand",  f2(safe_get(c09b, "rmse_hist_pp_lpm"))),
    mac("lpmMaeHistNopand",   f2(safe_get(c09b, "mae_hist_pp_lpm"))),
    # SLS en el umbral de Youden (métricas de entrenamiento de e08c) y en el umbral calibrado
    # (e08c$metricas_calibracion); accuracy en % como la cita el texto. Verificado contra los valores
    # viejos del contrato huérfano 08b_contrato_backcasting_detail (misma definición).
    mac("slsYoudenAccuracy",  f2(100 * safe_get(c08_sls, "accuracy_train"))),
    mac("slsYoudenFone",      f4(safe_get(c08_sls, "f1_train"))),
    mac("slsYoudenMcc",       f4(safe_get(c08_sls, "mcc_train"))),
    mac("slsYoudenDeltaMax",  f2(safe_get(c08_sls, "delta_max_pp"))),
    mac("slsCalAccuracy",     f2(100 * safe_get(c08_sls, "metricas_calibracion", "accuracy"))),
    mac("slsCalFone",         f4(safe_get(c08_sls, "metricas_calibracion", "f1"))),
    mac("slsCalMcc",          f4(safe_get(c08_sls, "metricas_calibracion", "mcc"))),
    mac("slsCalDeltaMax",     f2(safe_get(c08_sls, "metricas_calibracion", "delta_max_pp"))),
    # Tanda D-078 de la tesis (e08k, donde se arma la híbrida): bloque predicho y serie híbrida completa, tasa
    # clasificada con el umbral de calibración menos tasa agregada por probabilidad GLM, en pp; la media con
    # signo, del contrato; el máximo, absoluto sobre los trimestres (derivado arriba).
    mac("glmProbAggMeanDiff", f2(safe_get(c09o, "prob_agg_mean_diff_pp"))),
    mac("glmProbAggMaxDiff",  f2(max_abs_trim(pat_k, "dif_predicho_pp"))),
    mac("glmProbAggOverlapBetter", f2(ventaja_prob_agg)),
    mac("glmNinactivos",      f0(safe_get(c08_glm, "universo_edad", "n_inactivos_pred"))),
    mac("glmPctInactivos",    f1(pct_de(safe_get(c08_glm, "universo_edad", "n_inactivos_pred"),
                                        safe_get(c08_glm, "n_panel_total")))),
    mac("glmTasaInactYouden", f1(100 * safe_get(c08_glm, "universo_edad", "tasa_formal_inactivos_youden"))),
    mac("glmTasaInactCal",    f1(100 * safe_get(c08_glm, "universo_edad", "tasa_formal_inactivos_cal"))),
    mac("glmHybridProbMaxDiff",  f2(max_abs_trim(pat_k, "dif_hibrida_pp"))),
    mac("glmHybridProbMeanDiff", f2(safe_get(c09o, "hybrid_prob_mean_diff_pp"))),
    mac("calNtrimOverlap",    as_char(n_overlap)),

    "% --- Hybrid coverage details (09c) ---",
    mac("hybridNold",         f0(safe_get(c09c, "n_comparados_glm"))),
    mac("hybridAgreeLpm",     f2(safe_get(c09c, "acuerdo_gt_lpm") * 100)),
    mac("hybridAgreeGlm",     f2(safe_get(c09c, "acuerdo_gt_glm") * 100)),
    mac("hybridAgreeSls",     f2(safe_get(c09c, "acuerdo_gt_sls") * 100)),
    mac("hybridFormalOkLpm",  f2(safe_get(c09c, "pct_formales_ok_lpm") * 100)),
    mac("hybridFormalOkGlm",  f2(safe_get(c09c, "pct_formales_ok_glm") * 100)),
    mac("hybridFormalOkSls",  f2(safe_get(c09c, "pct_formales_ok_sls") * 100)),
    mac("hybridInfoOkLpm",    f2(safe_get(c09c, "pct_informales_ok_lpm") * 100)),
    mac("hybridInfoOkGlm",    f2(safe_get(c09c, "pct_informales_ok_glm") * 100)),
    mac("hybridInfoOkSls",    f2(safe_get(c09c, "pct_informales_ok_sls") * 100)),
    mac("hybridCorrBackLpm",  f4(safe_get(c09o, "corr_hib_vs_back_lpm"))),
    mac("hybridCorrBackGlm",  f4(safe_get(c09o, "corr_hib_vs_back_glm"))),
    mac("hybridCorrBackSls",  f4(safe_get(c09o, "corr_hib_vs_back_sls"))),
    # (corrLpmGlm / corrLpmSls / corrGlmSls se definen una sola vez, más arriba)
    mac("hybridCorrHibLpmGlm", f4(safe_get(c09o, "corr_hib_lpm_glm"))),
    mac("hybridCorrHibLpmSls", f4(safe_get(c09o, "corr_hib_lpm_sls"))),
    mac("hybridCorrHibGlmSls", f4(safe_get(c09o, "corr_hib_glm_sls"))),
    # Ronda GT: extremos de las tres correlaciones entre pares, para los pasajes que dan un rango. El texto usaba dos
    # macros fijas como extremos (LPM-SLS y LPM-GLM), que con la corrida canónica ya no son el mínimo y el máximo.
    {
      hib  <- c(safe_get(c09o, "corr_hib_lpm_glm"), safe_get(c09o, "corr_hib_lpm_sls"), safe_get(c09o, "corr_hib_glm_sls"))
      back <- c(safe_get(c09o, "corr_back_lpm_glm"), safe_get(c09o, "corr_back_lpm_sls"), safe_get(c09o, "corr_back_glm_sls"))
      c(mac("hybridCorrHibMin", f4(min(hib))),  mac("hybridCorrHibMax", f4(max(hib))),
        mac("corrBackMin",      f4(min(back))), mac("corrBackMax",      f4(max(back))))
    },

    "% --- Proxies (05 contract) ---",
    mac("proxyNobs",          f0(safe_get(c05, "n_obs"))),
    mac("proxyMinSd",         f3(min(c05$estadisticas$sd, na.rm = TRUE))),
    mac("proxyMaxNaPct",      f1(max(c05$estadisticas$na_pct[c05$estadisticas$na_pct < 96], na.rm = TRUE))),
    mac("proxyMaxIntraCog",   f3(safe_get(c05, "correlaciones", "max_intra_cog"))),
    # T5-13 (decisión n.º 54): porcentaje con educación de la pareja observada, en todas las personas y en los
    # ocupados (e06b_contrato_proxies$imputation_stats, en porcentaje).
    mac("proxyPctParObs",     f1(safe_get(c05, "imputation_stats", "pct_par_observado"))),
    mac("proxyPctParObsOcc",  f1(safe_get(c05, "imputation_stats", "pct_par_observado_ocupados"))),
    # Punto 5 de pendientes_proxima_tanda.md (D-120 de la tesis): porcentaje de filas del panel, sin ponderar, que
    # tendrían intensidad de búsqueda cero si a los no desocupados se les codificara cero. La oración dice que esa
    # especificación deja casi toda la muestra en un mismo valor: queda en ?? si el porcentaje no pasa de 90.
    # HC documentado: 90 es el umbral de «almost all», la lectura que hace la oración.
    mac("proxySearchZeroPct", f1(local({
      v <- safe_get(c05, "busqueda_cero_codificada", "pct_cero_si_no_desocupados_cero")
      if (isTRUE(v > 90)) v else NA_real_
    }))),
    # Decisión n.º 47 (D-113): mayor media trimestral ponderada del rezago escolar en valor absoluto, para «stays
    # within ... of zero» (l. 2123). Queda en ?? si el campo falta.
    mac("proxySchoolMeanMax", f2(local({
      mt <- as.data.frame(c05$media_trimestral)
      if (!all(c("proxy", "media_ponderada") %in% names(mt))) return(NA_real_)
      v <- mt$media_ponderada[mt$proxy == "rezago_escolar_cohorte"]
      if (length(v) == 0) NA_real_ else max(abs(v))
    }))),
    mac("proxyMaxIntraSocio", f3(safe_get(c05, "correlaciones", "max_intra_socio"))),
    mac("proxyMaxCross",      f3(safe_get(c05, "correlaciones", "max_cross"))),
    mac("proxyRsqVivienda",  f3(safe_get(c05, "r2_vivienda"))),
    mac("proxyPctNaIncome",  f1(safe_get(c05, "imputation_stats", "pct_na_income"))),
    mac("proxyMinDonors",    as_char(safe_get(c05, "imputation_stats", "min_donors"))),
    mac("proxyMedianDonors", f0(safe_get(c05, "imputation_stats", "median_donors"))),

    "% --- Heterofactor (06 contract) ---",
    mac("heteroNscoring",     f0(safe_get(c06, "modelos", "A", "N_scoring"))),
    mac("heteroNparamsA",     as_char(safe_get(c06, "modelos", "A", "n_params"))),
    mac("heteroNparamsB",     as_char(safe_get(c06, "modelos", "B", "n_params"))),
    mac("heteroLLA",          f1(safe_get(c06, "modelos", "A", "loglik"))),
    mac("heteroLLB",          f1(safe_get(c06, "modelos", "B", "loglik"))),
    mac("heteroTimeA",        f1(safe_get(c06, "modelos", "A", "tiempo_min"))),
    mac("heteroTimeB",        f1(safe_get(c06, "modelos", "B", "tiempo_min"))),
    mac("heteroLRstat",       f2(safe_get(c06, "lr_test", "LR_statistic"))),
    mac("heteroLRdf",         as_char(safe_get(c06, "lr_test", "df"))),
    mac("heteroPctTheta",     f1(safe_get(c06, "validaciones", "pct_theta_disponible"))),
    # La cobertura la calcula 06b (fracción). Plan D-045 (regla de D-046): hasta el 24/10/2026
    # se leía de c06, donde la escribía 06d reescribiendo el contrato de 06a.
    mac("heteroPctCovPea",   f1(100 * safe_get(c06b, "pct_cobertura_pea"))),

    "% --- Agregado 5 (D-075): la elección entre los modelos A y B; espejo de cap6.* (y dos de cap9.*) de la tesis ---",
    mac("heteroNmle",           f0(safe_get(c06, "modelos", "A", "N_mle"))),
    mac("heteroCorThetaAMatch", f2(safe_get(c06, "validaciones", "cor_thetaA_emparejamiento"))),
    mac("abMaeA",               f3(safe_get(c07r, "mae_A"))),
    mac("abMaeB",               f3(safe_get(c07r, "mae_B"))),
    mac("abMaeDif",             f3(safe_get(c07r, "dif_B_menos_A"))),
    mac("abIcLo",               f3(c07r$ic95_dif[1])),
    mac("abIcHi",               f3(c07r$ic95_dif[2])),
    mac("abNboot",              f0(safe_get(c07r, "n_boot"))),
    mac("abNtest",              f0(safe_get(c07r, "n_test"))),
    mac("abNhog",               f0(safe_get(c07r, "n_hogares_test"))),
    mac("abNquarters",          as_char(nrow(c07r$por_trimestre))),
    # AUC de prueba del LASSO GLM con los factores de cada modelo: los dos de e07f (GLM4T y GLM4TB), como cap6.auc_test_a/b;
    # \aucGLM es el post-LASSO (e07g) y no entra en esa comparación (revisión de Tesis 15, 2/11)
    mac("abAucTestA",           f4(safe_get(c07a_glm, "auc_test"))),
    mac("abAucTestB",           f4(safe_get(c07a_glm_b, "auc_test"))),
    mac("abDcalGLMA",           f2(safe_get(c08_glm, "metricas_calibracion", "delta_max_pp"))),
    mac("abDcalGLMB",           f2(safe_get(c08_glm_b, "metricas_calibracion", "delta_max_pp"))),
    mac("abDifMaxCog",          f2(max(abs(c06$loadings$alpha_A_mA[c06$loadings$factor == "theta_A"] - c06$loadings$alpha_A_mB[c06$loadings$factor == "theta_A"])))),
    mac("abLoadEntropyA",       f3(ab_carga("entropia_estabilidad", "alpha_B_mA"))),
    mac("abLoadResidualA",      f3(ab_carga("residual_vivienda", "alpha_B_mA"))),
    mac("abLoadSearchA",        f3(ab_carga("busqueda_formal", "alpha_B_mA"))),
    # Cuántas veces pesa formal search respecto de cada una de las otras dos cargas de theta_B en el Modelo A; la larga
    # escribe los dos cocientes en lugar de «about four times» (decisión n.º 7 de Germán, Paper 31, 12/12/2026)
    local({
      s <- ab_carga("busqueda_formal", "alpha_B_mA")
      r <- c(ent = s / ab_carga("entropia_estabilidad", "alpha_B_mA"),
             res = s / ab_carga("residual_vivienda", "alpha_B_mA"))
      ok <- all(is.finite(r)) && all(r > 0)
      c(mac("abSearchOverEntropyA",  if (ok) f1(r[["ent"]]) else na_placeholder),
        mac("abSearchOverResidualA", if (ok) f1(r[["res"]]) else na_placeholder))
    }),
    mac("abLoadEntropyB",       f3(ab_carga("entropia_estabilidad", "alpha_B_mB"))),
    mac("abLoadResidualB",      f3(ab_carga("residual_vivienda", "alpha_B_mB"))),
    mac("abLoadSearchB",        f3(ab_carga("busqueda_formal", "alpha_B_mB"))),
    mac("abSigmaResidualA",     f2(ab_carga("residual_vivienda", "sigma_mA"))),
    mac("abSigmaResidualB",     f2(ab_carga("residual_vivienda", "sigma_mB"))),
    mac("abVarShareThetaBMax",  f1(max(ab_var_share("entropia_estabilidad"), ab_var_share("residual_vivienda")))),
    mac("abMaxDiffLoadRestr",   f3(safe_get(c10a, "max_diff_carga"))),
    mac("abCorLoadingsRef",     f2(safe_get(c10b, "cor_loadings"))),
    mac("abChecksA",            as_char(safe_get(c06e, "n_criterios_ok_A"))),
    mac("abChecksB",            as_char(safe_get(c06e, "n_criterios_ok_B"))),
    mac("abChecksTotal",        as_char(safe_get(c06e, "n_criterios_total"))),
    # Relectura de R42 contra D-113 (Paper 21, 6/12/2026): los d de Cohen del Apéndice B (l. 2223) estaban a mano.
    # Tres decimales, como la tabla; el texto dice que los cuatro son positivos: si alguno no lo es, queda en ??.
    mac("abDcohenThetaAA",      f3(local({ v <- safe_get(c06e, "d_cohen_A_mA"); if (isTRUE(v > 0)) v else NA_real_ }))),
    mac("abDcohenThetaAB",      f3(local({ v <- safe_get(c06e, "d_cohen_A_mB"); if (isTRUE(v > 0)) v else NA_real_ }))),
    mac("abDcohenThetaBA",      f3(local({ v <- safe_get(c06e, "d_cohen_B_mA"); if (isTRUE(v > 0)) v else NA_real_ }))),
    mac("abDcohenThetaBB",      f3(local({ v <- safe_get(c06e, "d_cohen_B_mB"); if (isTRUE(v > 0)) v else NA_real_ }))),
    mac("abDcohenThreshold",    f2(ab_umbral_d)),
    mac("abDeltaRsqThreshold",  f2(ab_umbral_r2)),
    mac("abCorDecilMax",        f2(ab_umbral_decil)),
    # D-090 (corrida 10): precisión de las cargas de θ_B del Modelo A (e06c$ee_cargas$A, data.frame proxy/factor/carga/ee/t),
    # LR de «sin θ_B» (e06c$lr_sin_thetaB$A) y proxy de referencia de la orientación (e06c$orientacion_thetaB$A)
    mac("abTminThetaBA",        f1(min(abs(c06$ee_cargas$A$t[c06$ee_cargas$A$factor == "theta_B"])))),
    mac("abLRsinThetaBA",       f1(safe_get(c06, "lr_sin_thetaB", "A", "estadistico"))),
    mac("abLRsinThetaBglA",     as_char(safe_get(c06, "lr_sin_thetaB", "A", "gl"))),
    mac("abRefProxyB",          ex_txt(unname(ab_proxy_en[as.character(c06$orientacion_thetaB$A$proxy_referencia)]))),

    "% --- D-090: configuración técnica del heterofactor (e06c$config, $estimador, $puntaje, $arranques; corrida 10) ---",
    # Tabla tab:heterofactor-technical-settings (depósito l. 3498–3508, escrita a mano desde el pipeline viejo: submuestra
    # de 20.000, cuadratura 9×9, GPU): sus filas pasan a macros desde e06c de la corrida congelada (paridad (d), 2/11;
    # reescritas el 5/11 por D-090: la estimación es por la verosimilitud exacta sobre base_core entero, sin cuadratura
    # ni GPU, y la configuración vieja (K_NODES, N_MAX_MLE, TOL, N_THREADS, GPU_*) ya no existe en el contrato).
    mac("heteroEstimator",      hetero_lbl(c06$estimador)),
    mac("heteroScoring",        hetero_lbl(c06$puntaje)),
    mac("heteroBaseCore",       hetero_criterio_tex(c06$config$base_core_criterio)),
    mac("heteroReltol",         ex_txt(format(safe_get(c06, "config", "RELTOL"), scientific = TRUE))),
    mac("heteroMaxit",          f0(safe_get(c06, "config", "MAXIT"))),
    mac("heteroGradObs",        ex_txt(format(safe_get(c06, "config", "GRAD_OBS"), scientific = TRUE))),
    mac("heteroRestarts",       as_char(safe_get(c06, "config", "REINICIOS"))),
    mac("heteroBlasThreads",    as_char(safe_get(c06, "config", "BLAS_HILOS"))),
    mac("heteroFiml",           ex_txt(toupper(as.character(c06$config$fiml)))),
    mac("heteroSeed",           as_char(safe_get(c06, "seed"))),
    # Arranques del Modelo A (data.frame e06c$arranques$A): cuántos y la mayor diferencia de log-verosimilitud con el mejor
    mac("heteroNstartsA",       as_char(nrow(c06$arranques$A))),
    mac("heteroStartsMaxDiffA", ex_txt(format(signif(max(abs(c06$arranques$A$dif_mejor)), 2), scientific = TRUE))),
    mac("heteroHessMaxA",       ex_txt(if (isTRUE(c06$hessiana$A$es_maximo)) "negative definite" else "not negative definite")),

    "% --- D-082: partición entrenamiento/prueba por hogar (test prerregistrado, e07s); espejo de cap7.h_* ---",
    # u2 es un data.frame de dos filas, "f" (LASSO GLM) y "g" (post-LASSO GLM): safe_get() no elige filas, se lee por fila.
    # lim_inf/lim_sup = delta ± z·EE con z = umbrales$z (1,645): dos pruebas unilaterales al 5 %, no un IC del 95 %.
    mac("hhNtrain",             f0(safe_get(c07s, "tamanos_H", "n_train"))),
    mac("hhNtest",              f0(safe_get(c07s, "tamanos_H", "n_test"))),
    mac("hhNhogTest",           f0(safe_get(c07s, "u1", "criterio_H", "n_hogares_test"))),
    mac("hhExposicion",         f1(100 * c07s$exposicion[["prueba_hogar"]])),
    mac("hhNpareada",           f0(safe_get(c07s, "pareada", "n"))),
    mac("hhNhogPareada",        f0(safe_get(c07s, "pareada", "n_hogares"))),
    mac("hhDeltaLasso",         f4(c07s$u2["f", "delta"])),
    mac("hhLimInfLasso",        f4(c07s$u2["f", "lim_inf"])),
    mac("hhLimSupLasso",        f4(c07s$u2["f", "lim_sup"])),
    mac("hhDeltaPost",          f4(c07s$u2["g", "delta"])),
    mac("hhLimInfPost",         f4(c07s$u2["g", "lim_inf"])),
    mac("hhLimSupPost",         f4(c07s$u2["g", "lim_sup"])),
    mac("hhZ",                  f3(safe_get(c07s, "umbrales", "z"))),
    mac("hhTol",                f3(safe_get(c07s, "umbrales", "delta_auc"))),
    mac("hhEstado",             ex_txt(c07s$u2_estado)),
    mac("hhNboot",              f0(safe_get(c07s, "umbrales", "n_boot"))),
    mac("hhSelH",               as_char(c07s$seleccion$n_sel_H[grepl("GLM", c07s$seleccion$familia)][1])),
    mac("hhJaccard",            f2(c07s$seleccion$jaccard_canon_H[grepl("GLM", c07s$seleccion$familia)][1])),
    mac("hhHLh",                f3(c07s$post_lasso$hl_p_H[grepl("GLM", c07s$post_lasso$familia)][1])),
    mac("hhMaeA",               f3(safe_get(c07s, "u1", "criterio_H", "mae_A"))),
    mac("hhMaeB",               f3(safe_get(c07s, "u1", "criterio_H", "mae_B"))),
    mac("hhDifBA",              f3(safe_get(c07s, "u1", "criterio_H", "dif_B_menos_A"))),
    mac("hhIcLo",               f3(c07s$u1$criterio_H$ic95_dif[1])),
    mac("hhIcHi",               f3(c07s$u1$criterio_H$ic95_dif[2])),
    mac("hhElige",              ex_txt(c07s$u1$criterio_H$modelo_elegido)),

    "% --- 10b: robustness restricted window details ---",
    mac("thetaBspearmanRestr",  f4(safe_get(get_contract("e09b_contrato_comparacion_modeloA", required = FALSE), "cor_B_spearman"))),
    mac("thetaAspearmanRestr",  f3(safe_get(get_contract("e09b_contrato_comparacion_modeloA", required = FALSE), "cor_A_spearman"))),
    mac("thetaBrmseRestr",      f3(safe_get(get_contract("e09b_contrato_comparacion_modeloA", required = FALSE), "rmse_B"))),
    mac("thetaArmseRestr",      f3(safe_get(get_contract("e09b_contrato_comparacion_modeloA", required = FALSE), "rmse_A"))),
    mac("thetaNcomparacion",    f0(safe_get(get_contract("e09b_contrato_comparacion_modeloA", required = FALSE), "N_comparacion"))),

    "% --- ICH (03b contract) ---",
    mac("ichVarExplDimOne", f1(safe_get(c03b, "var_explicada_dim1_mca"))),
    mac("ichCorIngreso",    f3(safe_get(c03b, "cor_ich_ingreso"))),
    mac("ichNpea",          f0(safe_get(c03b, "N_pea"))),
    mac("ichMean",          f1(safe_get(c03b, "ich_distribution", "mean"))),
    mac("ichMedian",        f1(safe_get(c03b, "ich_distribution", "median"))),
    mac("ichSd",            f1(safe_get(c03b, "ich_distribution", "sd"))),
    mac("ichPten",          f1(safe_get(c03b, "ich_distribution", "p10"))),
    mac("ichPtf",           f1(safe_get(c03b, "ich_distribution", "p25"))),
    mac("ichPsf",           f1(safe_get(c03b, "ich_distribution", "p75"))),
    mac("ichPninety",       f1(safe_get(c03b, "ich_distribution", "p90"))),
    # Punto 4 de pendientes_proxima_tanda.md: rango de la media trimestral del ICH («Stability over time», apéndice
    # OA). La oración dice que el rango vale para los \retroNtrimStwo trimestres del panel: si el contrato trae otra
    # cantidad de trimestres, las dos quedan en ??.
    {
      es <- as.data.frame(c03b$estabilidad)
      ok <- is.data.frame(es) && "media" %in% names(es) && isTRUE(nrow(es) == safe_get(c09b, "n_trim_s2"))
      c(mac("ichStabMeanMin", f1(if (ok) min(es$media) else NA_real_)),
        mac("ichStabMeanMax", f1(if (ok) max(es$media) else NA_real_)))
    },
    # Decisión n.º 43 (D-113): la distribución se informa sobre los registros hogar-trimestre del panel, ponderados
    # con el peso del hogar. Queda en ?? si el contrato no declara esa unidad.
    mac("ichNsample",       f0(if (identical(c03b$ich_distribution$unidad, "hogar_periodo"))   # safe_get() solo da números
                                 safe_get(c03b, "ich_distribution", "n") else NA_real_)),
    # Decisión n.º 44 (D-113): referencia 1/(K-J) del MCA y meseta de las dimensiones 3 a 10, en porcentaje.
    mac("ichRefInertia",    f1(100 / (safe_get(c03b, "K_categorias") - safe_get(c03b, "J_indicadores")))),
    {
      ev <- as.data.frame(c03b$eigenvalues)
      ok <- is.data.frame(ev) && "var_pct" %in% names(ev) && nrow(ev) >= 10
      c(mac("ichPlateauMin", f1(if (ok) min(ev$var_pct[3:10]) else NA_real_)),
        mac("ichPlateauMax", f1(if (ok) max(ev$var_pct[3:10]) else NA_real_)))
    },
    # T5-12 (decisión n.º 56): contribuciones a la dimensión 1 por indicador (diez, suman 100). El texto nombra
    # cinco indicadores, en este orden decreciente, por encima de la referencia de partes iguales 100/J, y da el
    # rango de los otros cinco: si el orden de los cinco primeros cambia, o si alguno de los otros pasa la
    # referencia, las macros de las contribuciones quedan en ??.
    # HC documentado: los nombres ind_* son los de e05e_contrato_ich$contrib_indicador; la oración los nombra en
    # palabras y ningún campo del contrato los rotula en inglés.
    {
      ci  <- as.data.frame(c03b$contrib_indicador)
      top <- c("ind_saneamiento", "ind_combustible", "ind_tipo_piso", "ind_calidad_techo", "ind_agua")
      ref <- 100 / safe_get(c03b, "J_indicadores")
      # El texto dice además que la mayor queda por debajo de un quinto: también lo exige.
      # HC documentado: 20 es «a fifth» del 100 % de la oración.
      ok  <- is.data.frame(ci) && all(c("indicador", "contrib_dim1") %in% names(ci)) && nrow(ci) == 10 &&
        isTRUE(max(ci$contrib_dim1) < 20) &&
        identical(as.character(ci$indicador[order(-ci$contrib_dim1)][1:5]), top) && isTRUE(all(ci$contrib_dim1[ci$indicador %in% top] > ref)) &&
        isTRUE(all(ci$contrib_dim1[!ci$indicador %in% top] < ref))
      cv  <- function(i) if (ok) ci$contrib_dim1[ci$indicador == i] else NA_real_
      resto <- if (ok) ci$contrib_dim1[!ci$indicador %in% top] else NA_real_
      c(mac("ichContribSanit", f1(cv("ind_saneamiento"))), mac("ichContribFuel",  f1(cv("ind_combustible"))),
        mac("ichContribFloor", f1(cv("ind_tipo_piso"))),   mac("ichContribRoof",  f1(cv("ind_calidad_techo"))),
        mac("ichContribWater", f1(cv("ind_agua"))),         mac("ichContribRef",   f0(if (ok) ref else NA_real_)),
        mac("ichContribRestMin", f1(if (ok) min(resto) else NA_real_)),
        mac("ichContribRestMax", f1(if (ok) max(resto) else NA_real_)))
    },
    # Validación externa del ICH (l. 2025): medias sobre registros de personas, sin ponderar (e05f_reporte_base.R
    # l. 191-211). El texto ordena las regiones de mayor a menor: si el orden cambia, las seis quedan en ??.
    # HC documentado: los nombres de región y «No»/«Si» de NBI son las etiquetas del contrato.
    {
      nb <- as.data.frame(c03b$nbi_stats); gr <- as.data.frame(c03b$geo_region)
      orden <- c("Patagonia", "Cuyo", "Pampeana", "GBA", "NOA", "NEA")
      okn <- is.data.frame(nb) && all(c("nbi", "media") %in% names(nb))
      okg <- is.data.frame(gr) && all(c("region", "media") %in% names(gr)) && setequal(gr$region, orden) &&
        !is.unsorted(-gr$media[match(orden, gr$region)], strictly = TRUE)
      nv <- function(k) if (okn && sum(nb$nbi == k) == 1) nb$media[nb$nbi == k] else NA_real_
      rv <- function(k) if (okg) gr$media[gr$region == k] else NA_real_
      c(mac("ichNbiNo", f1(nv("No"))), mac("ichNbiYes", f1(nv("Si"))),
        mac("ichRegPatagonia", f1(rv("Patagonia"))), mac("ichRegCuyo", f1(rv("Cuyo"))),
        mac("ichRegPampeana", f1(rv("Pampeana"))), mac("ichRegGba", f1(rv("GBA"))),
        mac("ichRegNoa", f1(rv("NOA"))), mac("ichRegNea", f1(rv("NEA"))))
    },

    "% === END DYNAMIC MACROS ===",

    "% --- Gap decomposition and conclusion values (from 09c, 10n) ---",
    # Gap decomposition: computed from series_trimestrales excluding pandemic
    {
      st_gap <- st_puente
      dsc <- c13d$descomposicion$A
      if (!is.null(st_gap) && is.data.frame(dsc) && all(c("periodo_id", "expansion_pp", "brecha_pp") %in% names(dsc))) {
        st_gap$gap <- st_gap$old_measure - st_gap$glm_hybrid
        pandemic_qs <- c("2020_T1","2020_T2","2020_T3","2020_T4","2021_T1","2021_T2")
        st_nopand <- st_gap[!st_gap$quarter %in% pandemic_qs, ]
        avg_gap <- mean(st_nopand$gap, na.rm = TRUE)
        # Grupo C del plan de la serie: la descomposición se lee de e13d$descomposicion (regla A), sobre los mismos
        # trimestres que la brecha media. En la serie canónica el bloque observado es la propia medida anterior,
        # así que la reclasificación es cero y la expansión del concepto es toda la brecha. Sale el 0,2 a mano.
        concept_pp <- mean(dsc$expansion_pp[!dsc$periodo_id %in% pandemic_qs])
        concept_pct <- 100 * concept_pp / mean(dsc$brecha_pp[!dsc$periodo_id %in% pandemic_qs])
        # Componente de reclasificación de la misma descomposición (reemplaza el «0.2» y el «1.8» a mano de la tabla)
        reclass_pp <- if ("reclasificacion_pp" %in% names(dsc)) mean(dsc$reclasificacion_pp[!dsc$periodo_id %in% pandemic_qs]) else NA_real_
        reclass_pct <- 100 * reclass_pp / mean(dsc$brecha_pp[!dsc$periodo_id %in% pandemic_qs])
        c(mac("gapConceptPct", f1(concept_pct)),
          mac("gapConceptPp",  f1(concept_pp)),
          mac("gapReclassPct", f1(reclass_pct)),
          mac("gapReclassPp",  f1(reclass_pp)),
          mac("gapTotalPp",    f1(avg_gap)))
      } else {
        c(mac("gapConceptPct", na_placeholder),
          mac("gapConceptPp",  na_placeholder),
          mac("gapReclassPct", na_placeholder),
          mac("gapReclassPp",  na_placeholder),
          mac("gapTotalPp",    na_placeholder))
      }
    },
    mac("gapRegionMin",      f0(safe_get(cgp, "gap_region_min"))),
    mac("gapRegionMax",      f0(safe_get(cgp, "gap_region_max"))),
    {
      sexo <- if (!is.null(cgp)) cgp$gap_sexo else NULL
      if (!is.null(sexo) && length(sexo) >= 2) {
        c(mac("gapMale",   f1(sexo[1])),
          mac("gapFemale", f1(sexo[2])))
      } else c(mac("gapMale", na_placeholder), mac("gapFemale", na_placeholder))
    },
    {
      edad <- if (!is.null(cgp)) cgp$tab_edad else NULL
      if (!is.null(edad) && nrow(edad) >= 5) {
        c(mac("gapAgeYoung", f0(edad$gap_pp[1])),
          mac("gapAgeOld",   f0(edad$gap_pp[5])),
          mac("gapAgeMin",   f0(min(edad$gap_pp))),
          mac("gapAgeMax",   f0(max(edad$gap_pp))))
      } else rep(mac("gapAgeYoung", na_placeholder), 4)
    },
    # Conclusion quarterly values
    {
      st <- st_puente
      if (!is.null(st)) {
        st$gap <- st$old_measure - st$glm_hybrid
        # La tasa de la pandemia es el mínimo de la serie puente dentro de los trimestres de pandemia (la misma
        # regla que cap1.tasa_pandemia de la tesis). Ya no es el mínimo de toda la serie.
        pandemic_qs <- c("2020_T1","2020_T2","2020_T3","2020_T4","2021_T1","2021_T2")
        c(mac("conclusionRateInitial",  f1(st$glm_hybrid[1])),
          mac("conclusionRatePandemia", f1(min(st$glm_hybrid[st$quarter %in% pandemic_qs]))),
          mac("conclusionRateFinal",    f1(st$glm_hybrid[nrow(st)])),
          mac("conclusionGapMin",       f2(min(st$gap))),
          mac("conclusionGapMax",       f2(max(st$gap))),
          # Ronda GT: los trimestres del mínimo y del máximo y el máximo sin pandemia estaban escritos a mano en el
          # texto («in 2016Q4», «in 2020Q2», «12.80») y con la serie puente son otros.
          mac("conclusionGapMinQuarter", fmt_qtr(st$quarter[which.min(st$gap)])),
          mac("conclusionGapMaxQuarter", fmt_qtr(st$quarter[which.max(st$gap)])),
          mac("conclusionGapNpMax",      f2(max(st$gap[!st$quarter %in% pandemic_qs]))),
          mac("conclusionRateNineteenQfour",   f1(st$glm_hybrid[st$quarter == "2019_T4"])))
      } else rep(mac("conclusionRateInitial", na_placeholder), 6)
    },
    # --- Series-level macros for intro/conclusion narrative (from 09c series_trimestrales) ---
    {
      st <- st_puente
      if (!is.null(st) && !is.na(trim_rediseno)) {
        pandemic_qs <- c("2020_T1","2020_T2","2020_T3","2020_T4","2021_T1","2021_T2")
        np <- st[!st$quarter %in% pandemic_qs, ]
        gap_np <- np$old_measure - np$glm_hybrid
        gap_all <- st$old_measure - st$glm_hybrid
        # Trimestres del cuestionario rediseñado: desde el que da el contrato de e11i (como cap1.post_min de la tesis)
        rd <- st[st$quarter >= trim_rediseno, ]
        c(mac("legacyRateInitial",  f1(st$old_measure[1])),
          mac("legacyRangeMin",     f0(min(np$old_measure))),
          mac("legacyRangeMax",     f0(max(np$old_measure))),
          mac("hybridRangeMin",     f0(min(np$glm_hybrid))),
          mac("hybridRangeMax",     f0(max(np$glm_hybrid))),
          mac("hybridRateNineteen",     f0(round(mean(st$glm_hybrid[grepl("2019", st$quarter)])))),
          mac("postRedesignMin",    f0(min(rd$glm_hybrid))),
          mac("postRedesignMax",    f0(max(rd$glm_hybrid))),
          mac("gapOverallMin",      f0(min(gap_np))),
          mac("gapOverallMax",      f0(max(gap_all))))
      } else rep(mac("legacyRateInitial", na_placeholder), 10)
    },
    # --- Employee gap and wage-worker share ---
    # Brecha entre asalariados en la serie puente: es el componente de reclasificación de e13d$descomposicion$A, cero
    # por construcción (el bloque observado es la propia medida anterior). Antes salía de e09n, que no es la serie.
    mac("gapEmployeesPp",  f1(local({
      dA <- c13d$descomposicion$A
      if (is.data.frame(dA) && all(c("periodo_id", "reclasificacion_pp", "serie_modelo") %in% names(dA)))
        mean(dA$reclasificacion_pp[dA$serie_modelo & !dA$periodo_id %in% c13d$trimestres$pandemia]) else NA_real_
    }))),
    mac("pctWageWorkers",  f0(100 - safe_get(get_contract("e02a_contrato_sensibilidad_reglas", required = FALSE), "pct_nonwage"))),

    # Model support violations (07b)
    mac("supportLPM",  f2(c07b_lpm$pct_fuera_01)),
    # Plan D-045 (respaldos): el campo del SLS es pct_fuera_01_test; hasta el 24/10/2026
    # se leía pct_fuera_01 (inexistente) con respaldo 0, así que la macro salía siempre 0.
    # Sin respaldo: si falta, queda "??" y _pre-render.R frena.
    mac("supportSLS",  f2(c07b_sls$pct_fuera_01_test %||% NA_real_)),
    # Calibration intercepts from e09e (brierSLS / bss* se definen una sola vez, más arriba)
    mac("calInterceptGLM", f3(c10d$cal_intercept_glm)),
    mac("calInterceptLPM", f3(c10d$cal_intercept_lpm)),
    mac("calInterceptSLS", f3(c10d$cal_intercept_sls)),
    # Calibration max delta (overlap validation) from 08 metricas_calibracion
    mac("calValDeltaLPM",  f2(c08_lpm$metricas_calibracion$delta_max_pp)),
    mac("calValDeltaGLM",  f2(c08_glm$metricas_calibracion$delta_max_pp)),
    mac("calValDeltaSLS",  f2(c08_sls$metricas_calibracion$delta_max_pp)),
    # Paper 22 (6/12): trimestre de esa discrepancia máxima (en valor absoluto) con el umbral de calibración, cuando
    # es el mismo en las tres familias, como \youdenBlockDeltaQuarter con Youden; si no coincide, queda en ??
    mac("calValDeltaQuarter", local({
      v <- unique(vapply(list(c08_lpm, c08_glm, c08_sls), function(cc) {
        t <- as.data.frame(cc$metricas_calibracion$comp_por_trimestre)
        if (!all(c("periodo", "delta_cal_pp") %in% names(t)) || nrow(t) == 0) return(NA_character_)
        as.character(t$periodo[which.max(abs(t$delta_cal_pp))])
      }, ""))
      if (length(v) == 1 && !is.na(v)) fmt_qtr(v) else na_placeholder })),
    # (threshGLM / threshLPM / threshSLS se definen una sola vez, más arriba)
    # Max calibration delta from e08 backcasting
    mac("calDeltaGLM",     f2(c08_glm$delta_max_pp)),
    mac("calDeltaLPM",     f2(c08_lpm$delta_max_pp)),
    mac("calDeltaSLS",     f2(c08_sls$delta_max_pp)),
    # oosQuarter / oosDelta* (10q) dadas de baja en el paso 1 (D-071): sin uso en el manuscrito; el
    # 2025_T4 se valida dentro de e08a/b/c (metricas_holdout) y de e09a / e09o.
    # Stable interactions from 07d
    # Sin respaldo 0 (plan D-045): si el contrato 07d falta, "??" y _pre-render.R frena
    mac("nInteractGLM",    f0(c07d_glm$n_interact_estable %||% NA_real_)),
    mac("nInteractLPM",    f0(c07d_lpm$n_interact_estable %||% NA_real_)),
    mac("nInteractSLS",    f0(c07d_sls$n_interact_estable %||% NA_real_)),
    # Prueba de interacciones sección × categoría ocupacional del GLM (e07i), que el apéndice informa (decisión de
    # Germán, 14/12/2026). Paper 36: se comparan los dos GLM posteriores a la selección sobre las mismas filas de prueba
    # (auc_test_post de e07i contra auc_roc de e07g), no el LASSO de e07i contra el GLM de e07g; DeLong pareado.
    # Frenos (el texto dice que el AUC sube y que la calibración mejora): el intervalo de DeLong tiene que excluir el
    # cero, la diferencia tiene que cerrar con los dos AUC y el AUC base de e07i tiene que ser el de e07g; el
    # Hosmer-Lemeshow del GLM posterior con interacciones tiene que ser menor que el de e07g. Si no, quedan en ??.
    local({
      a_int  <- c07d_glm$auc_test_post %||% NA_real_
      a_base <- safe_get(c07b_glm, "auc_roc")
      d      <- c07d_glm$delong_diff %||% NA_real_
      lo     <- c07d_glm$delong_ci_lo %||% NA_real_
      hi     <- c07d_glm$delong_ci_hi %||% NA_real_
      ok_auc <- isTRUE(lo > 0) &&
                isTRUE(abs(a_int - a_base - d) < 1e-6) &&               # HC documentado: tolerancia numérica, no umbral sustantivo
                isTRUE(abs((c07d_glm$auc_base_07b %||% NA_real_) - a_base) < 1e-9)
      hl_int <- c07d_glm$hl_stat_post %||% NA_real_
      ok_hl  <- isTRUE(hl_int < safe_get(c07b_glm, "hl_stat"))
      c(mac("nInteractCandGLM", f0(c07d_glm$n_interact_candidatas %||% NA_real_)),
        mac("aucIntGLM",        if (ok_auc) f4(a_int)  else na_placeholder),
        mac("aucIntBaseGLM",    if (ok_auc) f4(a_base) else na_placeholder),
        mac("dltIntAucGLM",     if (ok_auc) f4(d)      else na_placeholder),
        mac("dltIntAucLoGLM",   if (ok_auc) f4(lo)     else na_placeholder),
        mac("dltIntAucHiGLM",   if (ok_auc) f4(hi)     else na_placeholder),
        mac("hlStatIntGLM",     if (ok_hl)  f2(hl_int) else na_placeholder),
        mac("hlPvalIntGLM",     if (ok_hl)  f3(c07d_glm$hl_pval_post %||% NA_real_) else na_placeholder))
    }),
    # Retroproyección del GLM con las interacciones de e07i (e08b --variante interacciones, Tesis 43, 14/12/2026;
    # decisión de Germán): diferencia de la tasa ponderada de los ocupados, interacciones menos base, en pp, en los
    # trimestres retroproyectados (_retro). hib = serie puente (híbrida, la canónica); cal = clasificación de todos los
    # ocupados con el umbral calibrado. Freno: el texto dice que la serie puente se mueve menos que la clasificación de
    # todos los ocupados; si deja de ser así, o si falta algún campo, quedan en ??.
    local({
      bi    <- get_contract(paste0("e08b_contrato_interacciones_", SUF_GLM), required = FALSE)
      hmax  <- safe_get(bi, "hib_retro", "dif_max_abs_pp")
      hmed  <- safe_get(bi, "hib_retro", "dif_media_abs_pp")
      cmax  <- safe_get(bi, "cal_retro", "dif_max_abs_pp")
      cmed  <- safe_get(bi, "cal_retro", "dif_media_abs_pp")
      # El texto compara además el máximo de la serie puente con el ancho medio de sus bandas bootstrap (\ciAvgWidth, e09d,
      # misma serie híbrida canónica y mismos trimestres): tiene que ser menor.
      ciw   <- safe_get(get_contract("e09d_contrato_ci_bootstrap", required = FALSE), "avg_ci95_width_pp")
      ok    <- !anyNA(c(hmax, hmed, cmax, cmed, ciw)) && hmax < cmax && hmed < cmed && hmax < ciw
      c(mac("backIntHibMaxGLM",  if (ok) f2(hmax) else na_placeholder),
        mac("backIntHibMeanGLM", if (ok) f2(hmed) else na_placeholder),
        mac("backIntCalMaxGLM",  if (ok) f2(cmax) else na_placeholder),
        mac("backIntCalMeanGLM", if (ok) f2(cmed) else na_placeholder))
    }),
    "% === END MAIN MACROS ==="
  )

  # --- Additional appendix macros (computed separately) ---
  extra <- character(0)

  # ICH eigenvalues (D-housing)
  dim1_eig <- if (!is.null(c03b$eigenvalues) && length(c03b$eigenvalues$eigenvalue) >= 1) c03b$eigenvalues$eigenvalue[1] else NA
  dim2_var <- if (!is.null(c03b$eigenvalues) && length(c03b$eigenvalues$var_pct) >= 2) c03b$eigenvalues$var_pct[2] else NA
  pct_pea <- if (!is.null(c03b$N_pea) && !is.null(c03b$N_total)) 100 * c03b$N_pea / c03b$N_total else NA
  extra <- c(extra, mac("ichEigDimOne", f3(dim1_eig)), mac("ichVarExplDimTwo", f1(dim2_var)), mac("ichPctPea", f1(pct_pea)))

  # Proxy SDs (F-heterofactor)
  est_p <- c05$estadisticas
  extra <- c(extra,
    mac("sdEntropia",   f3(est_p$sd[est_p$proxy == "entropia_estabilidad"])),
    mac("sdResidViv",   f1(est_p$sd[est_p$proxy == "residual_vivienda"])),
    mac("sdRatioProxy", f0(round(max(est_p$sd) / min(est_p$sd)))),
    mac("naPctCalif",   f1(est_p$na_pct[est_p$proxy == "calificacion_norm"])))

  # Support violations
  sls_test_support <- c07b_sls$pct_fuera_01_test %||% NA_real_   # plan D-045: sin respaldo 0
  lpm_pea_support <- c08_lpm$universo_pea$pct_pred_fuera_01 %||% c08_lpm$pct_pred_fuera_01_union
  sls_pea_support <- c08_sls$universo_pea$pct_pred_fuera_01 %||% c08_sls$pct_pred_fuera_01_union
  # Unemployed-only support: extract from resumen_tipos
  get_unemp_support <- function(c08_obj) {
    rt <- c08_obj$universo_pea$resumen_tipos
    if (!is.null(rt) && "Potencial_desocupado" %in% rt$tipo_estimacion_pea) {
      n_desoc <- rt$n[rt$tipo_estimacion_pea == "Potencial_desocupado"]
      # Total pred fuera from nota (approximate: extract % from text)
      nota <- c08_obj$nota_desocupados
      pct <- regmatches(nota, regexpr("[0-9]+%", nota))
      if (length(pct) > 0) return(as.numeric(gsub("%", "", pct)))
    }
    return(NA)
  }
  # Ronda GT (1/12/2026): la corrida canónica agregó el campo que mide esto (universo_pea$pct_fuera_desocupados,
  # D-106 §3.13, A8). Antes el LPM se leía de un número dentro de un texto de nota y el SLS caía a la cifra de toda
  # la PEA (25), que no es la de los desocupados (39,17), aunque el texto habla de los desocupados.
  lpm_unemp_support <- safe_get(c08_lpm, "universo_pea", "pct_fuera_desocupados")
  sls_unemp_support <- safe_get(c08_sls, "universo_pea", "pct_fuera_desocupados")
  extra <- c(extra,
    mac("supportSLStest",  f2(sls_test_support)),
    mac("supportLPMpea",   f1(lpm_pea_support)),
    mac("supportSLSpea",   f1(sls_pea_support)),
    mac("supportLPMunemp", f0(lpm_unemp_support)),
    mac("supportSLSunemp", f0(sls_unemp_support)))

  # LOCO geographic
  c10j_geo <- get_contract("e09j_contrato_loco_geo", required = FALSE)
  if (!is.null(c10j_geo)) {
    extra <- c(extra,
      mac("locoCalDeltaMedian", f1(c10j_geo$cal_delta_median)),
      mac("locoCalDeltaMax",    f1(c10j_geo$cal_delta_max)),
      mac("locoAucMin",         f3(c10j_geo$auc_min)))
    # Per-agglomerate: Tucumán cal_delta
    tab_aglo <- c10j_geo$tab_aglomerado
    if (!is.null(tab_aglo)) {
      tuc <- tab_aglo[grep("Tucum", tab_aglo$aglomerado), ]
      if (nrow(tuc) > 0) extra <- c(extra, mac("locoCalDeltaTucuman", f1(tuc$cal_delta_pp[1])))
      # Ronda GT (27/11/2026): tasa de formalidad observada, en %, del aglomerado con la AUC mínima (la misma fila de
      # la que sale locoGeoMin). Reemplaza el «75%» escrito a mano en las l. 518 y 1164 del JAE.
      if (nrow(tab_aglo) > 0 && all(c("pct_formal", "auc_roc") %in% names(tab_aglo)))
        extra <- c(extra, mac("locoGeoMinFormal", f1(tab_aglo$pct_formal[which.min(tab_aglo$auc_roc)])))
    }
  }

  # Subgroup gap details
  if (!is.null(c10n)) {
    tr <- cgp$tab_region; te <- cgp$tab_edad; gc <- c10n$gap_catocup   # regiones y edades: serie puente (cgp)
    # Paper 32 (12/12/2026, C6-U11): el nombre del extremo lleva todos los grupos que empatan con él a la precisión
    # impresa (un decimal), ordenados del más extremo al menos. Con la corrida final, NOA (9,49) y NEA (9,45) dan
    # 9.5 en la tabla; nombrar solo a NOA contradecía la tabla de la misma sección.
    empatados <- function(grupos, valores, maximo = TRUE) {
      ext <- if (maximo) max(valores) else min(valores)
      sel <- which(vapply(valores, f1, character(1)) == f1(ext))
      sel <- sel[order(valores[sel], decreasing = maximo)]
      nombres <- as.character(grupos[sel])
      if (length(nombres) <= 1) nombres else paste(paste(head(nombres, -1), collapse = ", "), "and", tail(nombres, 1))
    }
    if (!is.null(tr) && nrow(tr) > 0) {
      extra <- c(extra, mac("subgroupGapRegMaxName", empatados(tr$region, tr$gap_pp, maximo = TRUE)))
      # Sustantivo que acompaña al nombre («the NOA and NEA regions» / «the Pampeana region»)
      extra <- c(extra, mac("subgroupGapRegMaxNoun", if (grepl(" and ", empatados(tr$region, tr$gap_pp, TRUE), fixed = TRUE)) "regions" else "region"),
                 mac("subgroupGapRegMinNoun", if (grepl(" and ", empatados(tr$region, tr$gap_pp, FALSE), fixed = TRUE)) "regions" else "region"))
    }
    if (!is.null(te) && nrow(te) > 0)
      extra <- c(extra, mac("gapAgeMaxPp", f1(max(te$gap_pp))),
                 mac("gapAgeMaxGroup", gsub("-", "--", empatados(te$grupo_edad, te$gap_pp, maximo = TRUE), fixed = TRUE)))
    if (!is.null(tr)) extra <- c(extra, mac("gapNOA", f1(tr$gap_pp[tr$region == "NOA"])))
    if (!is.null(te)) extra <- c(extra, mac("gapAgeYoungest", f1(te$gap_pp[1])), mac("gapAgeFiftyfivePlus", f1(te$gap_pp[5])))
    # Ronda GT (1/12/2026): la región y el grupo de edad de brecha mínima estaban escritos a mano («Pampeana»,
    # «6.5~pp at ages 35--44») y con la corrida canónica son otros. Salen del contrato.
    if (!is.null(tr) && nrow(tr) > 0 && all(c("region", "gap_pp") %in% names(tr)))
      extra <- c(extra, mac("subgroupGapRegMinName", empatados(tr$region, tr$gap_pp, maximo = FALSE)))
    if (!is.null(te) && nrow(te) > 0 && all(c("grupo_edad", "gap_pp") %in% names(te)))
      extra <- c(extra, mac("gapAgeMinPp", f1(min(te$gap_pp))),
                 mac("gapAgeMinGroup", gsub("-", "--", empatados(te$grupo_edad, te$gap_pp, maximo = FALSE), fixed = TRUE)))
    if (!is.null(gc)) extra <- c(extra, mac("gapEmpleado", f1(gc["Empleado"])))
    # Sector gaps
    ts <- c10n$tab_sector
    if (!is.null(ts)) {
      get_sector_gap <- function(pattern) {
        idx <- grep(pattern, ts$seccion, ignore.case = TRUE)
        if (length(idx) > 0) f1(ts$gap_pp[idx[1]]) else na_placeholder
      }
      extra <- c(extra,
        mac("gapConstruccion",  get_sector_gap("construc")),
        mac("gapServDomestico", get_sector_gap("dom.stic")),
        mac("gapServPersonal",  get_sector_gap("personal")))
    }
  }

  # --- Quarter-specific gap macros for conclusion narrative ---
  st_concl <- st_puente
  if (!is.null(st_concl)) {
    st_concl$gap <- st_concl$old_measure - st_concl$glm_hybrid
    q_map <- c("2017_T1" = "gapSeventeenQone",
               "2019_T3" = "gapNineteenQthree",
               "2023_T1" = "gapTwentythreeQone",
               "2024_T4" = "gapTwentyfourQfour",
               "2025_T2" = "gapTwentyfiveQtwo",
               "2025_T3" = "gapTwentyfiveQthree")
    for (q in names(q_map)) {
      val <- st_concl$gap[st_concl$quarter == q]
      if (length(val) > 0) extra <- c(extra, mac(q_map[[q]], f2(val)))
    }
  }

  # --- AME macros (computed separately to avoid scope issues in c() vector) ---
  ames_df <- c07b_glm$ames
  ga <- function(var) {
    val <- ames_df$ame[ames_df$variable == var]
    if (length(val) == 0) return(na_placeholder) else f4(val)
  }
  # Efecto marginal en puntos porcentuales, con signo y dos decimales («+2.00», «-56.73»). El patrón tiene que dar
  # exactamente una fila; un cero se escribe sin signo. Los patrones usan «.» donde el nombre lleva una letra acentuada.
  ga_pp <- function(patron) {
    val <- ames_df$ame[grepl(patron, ames_df$variable)]
    if (length(val) != 1 || is.na(val)) return(na_placeholder)
    sub("^[+-](0\\.0+)$", "\\1", formatC(100 * val, format = "f", digits = 2, flag = "+"))
  }
  ame_lines <- c(
    "% --- AME key values for body text (from 07b GLM) ---",
    mac("ameFamiliar",     ga("categoria_ocupacional_Familiar")),
    mac("ameDomestico",    ga("seccion_Servicio.Domestico")),
    mac("ameConstruccion", ga("seccion_Construccion")),
    mac("ameServPersonal", ga("seccion_Servicios.Personales.y.Comunitarios")),
    mac("ameUniComp",      ga("nivel_educ_obtenido2_Universitaria.Completa")),
    mac("ameTercComp",     ga("nivel_educ_obtenido2_Terciario.Completo")),
    mac("ameUniInc",       ga("nivel_educ_obtenido2_Universitaria.Incompleta")),
    mac("ameICH",          ga("ich_score")),
    mac("ameTenure",       ga("antiguedad")),
    # Ronda GT (27/11/2026): los doce efectos marginales del párrafo «Substantive interpretation» del JAE (l. 2380),
    # en puntos porcentuales, con signo y dos decimales, como los escribió Bárbara. Reemplazan números a mano.
    mac("amePpFamilyWorker", ga_pp("^categoria_ocupacional_Familiar$")),
    mac("amePpSelfEmployed", ga_pp("^categoria_ocupacional_Cuenta\\.Propia$")),
    mac("amePpEmployer",     ga_pp("^categoria_ocupacional_Patr.n$")),
    mac("amePpTeaching",     ga_pp("^seccion_Ense.anza$")),
    mac("amePpDomestic",     ga_pp("^seccion_Servicio\\.Domestico$")),
    mac("amePpTertiary",     ga_pp("^nivel_educ_obtenido2_Terciario\\.Completo$")),
    mac("amePpUniversity",   ga_pp("^nivel_educ_obtenido2_Universitaria\\.Completa$")),
    mac("amePpPrimaryInc",   ga_pp("^nivel_educ_obtenido2_Primaria\\.Incompleta$")),
    mac("amePpICH",          ga_pp("^ich_score$")),
    mac("amePpTenure",       ga_pp("^antiguedad$")),
    mac("amePpThetaA",       ga_pp("^theta_A_mA$")),
    mac("amePpThetaB",       ga_pp("^theta_B_mA$")),
    # Ronda GT (27/11/2026, decisión n.º 2 de los autores): tamaño de la submuestra aleatoria de la muestra de
    # entrenamiento sobre la que e07g calcula los efectos marginales con avg_slopes (párrafo y nota de la tabla).
    mac("ameNsub",           f0(safe_get(c07b_glm, "n_ame_subsample")))
  )

  # --- Paso 5 (D-071): ventana 4T vs 5T, desde e09p$metricas (familia × ventana) y e09p$divergencia ---
  vent <- function(fam, win, col) {
    m <- c09p$metricas
    v <- if (is.data.frame(m) && col %in% names(m)) m[[col]][m$familia == fam & m$ventana == win] else numeric(0)
    if (length(v) == 1 && is.numeric(v)) v else NA_real_
  }
  dv    <- c09p$divergencia
  dv_ok <- is.data.frame(dv) && all(c("correlacion", "diff_abs_media", "diff_abs_max") %in% names(dv))
  n4 <- vent("GLM", "4T", "n_train"); n5 <- vent("GLM", "5T", "n_train")
  vent_lines <- c(
    "% --- Training window 4T vs 5T (e09p) ---",
    mac("ventNtrainFour",      f0(n4)),
    mac("ventNtrainFive",      f0(n5)),
    mac("ventPctMasDatos",     f1(pct_de(n5 - n4, n4))),
    mac("ventAucGLMfour",      f3(vent("GLM", "4T", "auc_roc_07b"))),
    mac("ventAucGLMfive",      f3(vent("GLM", "5T", "auc_roc_07b"))),
    mac("ventAucLPMfour",      f3(vent("LPM", "4T", "auc_roc_07b"))),
    mac("ventAucLPMfive",      f3(vent("LPM", "5T", "auc_roc_07b"))),
    mac("ventAucSLSfour",      f3(vent("SLS", "4T", "auc_roc_07b"))),
    mac("ventAucSLSfive",      f3(vent("SLS", "5T", "auc_roc_07b"))),
    mac("ventHlPvalGLMfour",   f3(vent("GLM", "4T", "hl_pval_07b"))),
    mac("ventHlPvalGLMfive",   f3(vent("GLM", "5T", "hl_pval_07b"))),
    mac("ventDeltaMaxGLMfour", f2(vent("GLM", "4T", "delta_max_train_pp"))),
    mac("ventDeltaMaxGLMfive", f2(vent("GLM", "5T", "delta_max_train_pp"))),
    mac("ventDeltaOosGLMfour", f2(vent("GLM", "4T", "delta_2025T4_pp"))),
    mac("ventDeltaIsGLMfive",  f2(vent("GLM", "5T", "delta_2025T4_pp"))),
    mac("ventCorrMin",         f3(if (dv_ok) min(dv$correlacion) else NA_real_)),
    mac("ventDiffAbsMin",      f2(if (dv_ok) min(dv$diff_abs_media) else NA_real_)),
    mac("ventDiffAbsMax",      f2(if (dv_ok) max(dv$diff_abs_media) else NA_real_)),
    mac("ventDiffMax",         f2(if (dv_ok) max(dv$diff_abs_max) else NA_real_)),
    # D-112 de la tesis (decisión n.º 29 de Germán, 3/12/2026): la divergencia entre ventanas se mide sobre la serie
    # híbrida de ocupados en los trimestres del modelo; divergencia_bloque la repite solo en el bloque predicho.
    # Quedan en ?? si la ventana del contrato no son los trimestres del modelo o falta la tabla del bloque.
    local({
      dvb   <- c09p$divergencia_bloque; n_mod <- length(c09c$trimestres_serie_modelo)
      ok    <- dv_ok && is.data.frame(dvb) && all(c("correlacion", "diff_abs_max") %in% names(dvb)) &&
        n_mod > 0 && isTRUE(safe_get(c09p, "ventana_n") == n_mod)
      c(mac("ventCorrMinBlock", if (ok) f3(min(dvb$correlacion)) else na_placeholder),
        mac("ventDiffMaxBlock", if (ok) f2(max(dvb$diff_abs_max)) else na_placeholder))
    })
  )

  # --- Paso 5 (D-071): recorrido de selección de variables y reglas de exclusión, desde e07q ---
  rec <- c07q$recorrido
  rec_de <- function(o, col) {
    v <- if (is.data.frame(rec) && col %in% names(rec)) rec[[col]][rec$orden == o] else numeric(0)
    if (length(v) == 1) suppressWarnings(as.numeric(v)) else NA_real_
  }
  pf    <- c07q$por_familia
  pf_de <- function(k) if (!is.null(pf) && k %in% names(pf)) as.numeric(pf[[k]]) else NA_real_
  sel_lines <- c(
    "% --- Variable selection: walkthrough and exclusion rules (e07q) ---",
    mac("selNeph",            f0(rec_de(1, "variables"))),
    mac("selNambas",          f0(rec_de(2, "variables"))),
    mac("selNcarga",          f0(rec_de(4, "variables"))),
    mac("selNcargaEph",       f0(safe_get(c07q, "n_carga_eph"))),
    mac("selNcargaConstr",    f0(safe_get(c07q, "n_carga_construcciones"))),
    mac("selNmodelo",         f0(safe_get(c07q, "n_modelo"))),
    mac("selNmodeloEph",      f0(safe_get(c07q, "n_modelo_eph"))),
    mac("selNmodeloConstr",   f0(safe_get(c07q, "n_modelo_construcciones"))),
    mac("selNdummies",        f0(safe_get(c07q, "n_columnas_dummies"))),
    mac("selNquitaZv",        f0(safe_get(c07q, "n_quita_zv"))),
    mac("selNzv",             f0(rec_de(12, "columnas"))),
    mac("selNquitaCorr",      f0(safe_get(c07q, "n_quita_corr"))),
    mac("selUmbralCorr",      f2(safe_get(c07q, "umbral_corr"))),
    mac("selNcols",           f0(safe_get(c07q, "n_columnas"))),
    mac("selNnoModelo",       f0(safe_get(c07q, "n_eph_no_modelo"))),
    mac("selNposibilidad",    f0(pf_de("posibilidad"))),
    mac("selNrepresentacion", f0(pf_de("representacion"))),
    mac("selNcobertura",      f0(pf_de("cobertura"))),
    mac("selNcoherencia",     f0(pf_de("coherencia"))),
    mac("selNomisiones",      f0(safe_get(c07q, "n_omisiones")))
  )


  # --- Paso c (D-071): validación placebo por pseudo-retropredicción, desde e12a, e12b y e12c ---
  # Espejo uno a uno de las variables cap9.pl_* de la tesis (tesis/generar_variables.R): mismo campo del mismo
  # contrato, misma selección (variante con θ, agregación por umbral calibrado, trimestres históricos sin
  # pandemia) y mismo redondeo; así la paridad tesis–paper (paso d) se compara por tabla. CAPA §4 septies.
  # Un valor que redondea a cero se imprime sin signo, como en la tesis ("-0.00" es un artefacto, no un número).
  pl_sin_cero <- function(fmt) function(x) { s <- fmt(x); if (is.na(x)) s else sub("^-(0\\.0*)$", "\\1", s) }
  pl1 <- pl_sin_cero(f1); pl2 <- pl_sin_cero(f2); pl3 <- pl_sin_cero(f3)
  pl_uno <- function(v) if (length(v) == 1 && is.numeric(v) && is.finite(v)) v else NA_real_
  pl_met <- function(cc, lectura, campo = "mae_pp", agregacion = "umbral_cal", variante = "con_theta", muestra = "sin_pandemia") {
    m <- cc$metricas
    if (!is.data.frame(m) || !campo %in% names(m)) return(NA_real_)
    pl_uno(m[[campo]][m$variante == variante & m$lectura == lectura & m$agregacion == agregacion & m$muestra == muestra])
  }
  pl_skill <- function(cc, lectura, bench = "N1", campo = "skill", agregacion = "umbral_cal", variante = "con_theta") {
    k <- cc$skill
    if (!is.data.frame(k) || !campo %in% names(k)) return(NA_real_)
    pl_uno(k[[campo]][k$variante == variante & k$lectura == lectura & k$agregacion == agregacion &
                       k$muestra == "sin_pandemia" & k$benchmark == bench])
  }
  pl_prev <- function(target, campo) {
    r <- c12a$resumen
    if (!is.data.frame(r) || !campo %in% names(r)) return(NA_real_)
    pl_uno(r[[campo]][r$target == target])
  }
  pl_var <- function(cb, campo) pl_uno(as.numeric(safe_get(cb, "variantes", "con_theta", campo)))
  pl_umbral <- function(cc) pl_uno(as.numeric(safe_get(cc, "umbrales", "con_theta", "calibracion")))
  # Trimestres de pandemia: los marcados en la serie total con umbral calibrado (37 filas), como la tesis
  pl_n_pand <- local({
    se <- c12c_cob$series
    if (!is.data.frame(se) || !"pandemia" %in% names(se)) NA_real_ else
      sum(se$pandemia[se$variante == "con_theta" & se$lectura == "total" & se$agregacion == "umbral_cal"])
  })
  # Horizonte del target principal: AUC por trimestre (horizonte) y brecha de nivel (series), todos los ocupados,
  # con θ, umbral calibrado, sin pandemia, promediados por bloques de distancia a la ventana.
  # D-100 (DD-10 del plan de la regla A de la tesis): los históricos son los trimestres con serie_modelo y h conserva
  # su definición (distancia al comienzo de la ventana), así que los extremos de los cortes se leen del contrato
  # (h_min_historico, h_max_historico) y las etiquetas y el n de cada bloque salen de los datos.
  # HC documentado: los cortes internos 8/16/24 son los de la tabla de la tesis (generar_variables.R, pl_hz).
  pl_hz <- local({
    hz <- c12c_cob$horizonte; se <- c12c_cob$series
    h_min <- pl_uno(c12c_cob$h_min_historico); h_max <- pl_uno(c12c_cob$h_max_historico)
    if (!is.data.frame(hz) || !is.data.frame(se) || !"serie_modelo" %in% names(se)) return(NULL)
    if (is.na(h_min) || is.na(h_max) || h_min > 8 || h_max <= 24) return(NULL)             # → macros en ??
    hz <- hz[hz$variante == "con_theta" & hz$lectura == "total", c("periodo_id", "auc")]
    se <- se[se$variante == "con_theta" & se$lectura == "total" & se$agregacion == "umbral_cal" & !se$en_overlap & !se$adelante &
               se$serie_modelo, c("periodo_id", "h", "brecha_pp", "pandemia")]
    d <- merge(hz, se, by = "periodo_id"); d <- d[!d$pandemia, ]
    if (nrow(d) != pl_uno(c12c_cob$n_trim_historicos) - sum(se$pandemia)) return(NULL)   # → macros en ??
    if (min(d$h) < h_min || max(d$h) > h_max) return(NULL)                                  # → macros en ??
    cortes <- c(h_min - 1, 8, 16, 24, h_max)
    d$bloque <- cut(d$h, cortes, labels = paste0(head(cortes, -1) + 1, "-", cortes[-1]))
    a <- aggregate(cbind(auc, brecha_pp) ~ bloque, d, mean)
    a$n_trim <- as.vector(table(d$bloque)[as.character(a$bloque)])
    a
  })
  pl_hz_ok <- !is.null(pl_hz) && nrow(pl_hz) == 4 && all(pl_hz$brecha_pp < 0) &&
    min(abs(pl_hz$brecha_pp[3:4])) > max(abs(pl_hz$brecha_pp[1:2]))
  # El bloque se pide por su posición ("cerca": el primero; "lejos": el último), nunca por una etiqueta fija.
  hz_de <- function(extremo, col) {
    if (is.null(pl_hz)) return(NA_real_)
    niveles <- levels(pl_hz$bloque)
    clave <- if (extremo == "cerca") niveles[1] else tail(niveles, 1)
    pl_uno(pl_hz[[col]][pl_hz$bloque == clave])
  }
  # Ronda GT, decisión n.º 19: lectura del sesgo del placebo en el bloque no asalariado (grupo PLB).
  # e13d$placebo$resumen trae el sesgo del bloque del target principal con tres reglas (hib_sesgo_A: umbral calibrado
  # sobre el bloque; hib_sesgo_B: umbral calibrado sobre todos los ocupados, la robustez del desvío n.º 4 del PROTOCOLO;
  # hib_sesgo_prob: suma de probabilidades) en tres muestras (con_pandemia, sin_pandemia y ventana).
  # Freno: el texto compara cifras de e13d con cifras de e12c, así que e13d tiene que partir de las mismas
  # predicciones. Se exige el mismo target y la misma variante, y que los cuatro sesgos que los dos contratos tienen
  # en común (umbral del bloque y suma de probabilidades, con y sin pandemia) coincidan. Si no, las macros de e13d
  # quedan en ??.
  pl_e13d <- local({
    r    <- c13d$placebo$resumen
    cols <- c("muestra", "hib_sesgo_A", "hib_sesgo_B", "hib_sesgo_prob")
    una  <- function(muestra, campo) pl_uno(r[[campo]][r$muestra == muestra])
    ok   <- is.data.frame(r) && all(cols %in% names(r)) &&
      identical(as.character(c13d$umbrales$placebo$target), "cobertura_paga") &&
      identical(as.character(c13d$umbrales$placebo$variante), "con_theta")
    if (ok) {
      dif <- c(
        una("sin_pandemia", "hib_sesgo_A")    - pl_met(c12c_cob, "no_asal_hibrida", "sesgo_pp"),
        una("con_pandemia", "hib_sesgo_A")    - pl_met(c12c_cob, "no_asal_hibrida", "sesgo_pp", muestra = "con_pandemia"),
        una("sin_pandemia", "hib_sesgo_prob") - pl_met(c12c_cob, "no_asal_hibrida", "sesgo_pp", agregacion = "suma_prob"),
        una("con_pandemia", "hib_sesgo_prob") - pl_met(c12c_cob, "no_asal_hibrida", "sesgo_pp", agregacion = "suma_prob",
                                                       muestra = "con_pandemia"))
      # HC documentado: tolerancia numérica del freno (las macros se imprimen con dos decimales)
      ok <- !anyNA(dif) && all(abs(dif) < 1e-6)                                            # → macros en ??
    }
    function(muestra, campo) if (ok) una(muestra, campo) else NA_real_
  })
  # Sesgo del bloque no asalariado del target principal por tramo de distancia a la ventana: tasa predicha con el
  # umbral calibrado sobre el bloque menos la observada (e12c$horizonte, lectura no_asal_hibrida, con θ, trimestres
  # con serie_modelo, sin pandemia), promediada con los mismos cortes que pl_hz.
  # HC documentado: los cortes internos 8/16/24 son los de pl_hz (tabla de la tesis).
  pl_hzb <- local({
    h    <- c12c_cob$horizonte
    cols <- c("variante", "lectura", "serie_modelo", "en_overlap", "adelante", "pandemia", "h", "brecha_pp_umbral_cal")
    h_min <- pl_uno(c12c_cob$h_min_historico); h_max <- pl_uno(c12c_cob$h_max_historico)
    if (!is.data.frame(h) || !all(cols %in% names(h))) return(NULL)                         # → macros en ??
    if (is.na(h_min) || is.na(h_max) || h_min > 8 || h_max <= 24) return(NULL)             # → macros en ??
    h <- h[h$variante == "con_theta" & h$lectura == "no_asal_hibrida" & h$serie_modelo & !h$en_overlap & !h$adelante &
             !h$pandemia, ]
    if (!isTRUE(nrow(h) == pl_uno(c12c_cob$n_trim_historicos) - pl_n_pand)) return(NULL)   # → macros en ??
    if (anyNA(h$h) || min(h$h) < h_min || max(h$h) > h_max) return(NULL)                    # → macros en ??
    v <- tapply(h$brecha_pp_umbral_cal, cut(h$h, c(h_min - 1, 8, 16, 24, h_max)), mean)
    if (anyNA(v)) NULL else as.numeric(v)                                                   # un tramo vacío → ??
  })
  # Ronda GT, decisión n.º 27 (revisa la n.º 19): sesgo del bloque no asalariado del target principal en los
  # trimestres entre el rediseño y la ventana (serie_modelo, en_overlap y adelante en FALSE): fuera de muestra y con
  # el cuestionario nuevo. Media de brecha_pp de e12c$series. Queda en ?? si esos trimestres no son los que el texto
  # describe (ninguno, alguno de pandemia, o alguno tan lejos de la ventana como el histórico más cercano).
  pl_cerca <- function(agregacion) {
    s     <- c12c_cob$series
    cols  <- c("variante", "lectura", "agregacion", "serie_modelo", "en_overlap", "adelante", "pandemia", "h", "brecha_pp")
    h_min <- pl_uno(c12c_cob$h_min_historico)
    if (!is.data.frame(s) || !all(cols %in% names(s)) || is.na(h_min)) return(NA_real_)       # → macros en ??
    s <- s[s$variante == "con_theta" & s$lectura == "no_asal_hibrida" & s$agregacion == agregacion &
             !s$serie_modelo & !s$en_overlap & !s$adelante, ]
    if (nrow(s) == 0 || any(s$pandemia) || anyNA(s$h) || max(s$h) >= h_min) return(NA_real_)  # → macros en ??
    mean(s$brecha_pp)
  }
  # Mayor diferencia de MAE entre las variantes con y sin θ (todos los targets, lecturas, agregaciones y muestras)
  pl_dmae_max <- max(vapply(list(c12c_cob, c12c_sub, c12c_est), function(x) {
    m <- x$metricas
    if (!is.data.frame(m)) return(NA_real_)
    d <- merge(m[m$variante == "con_theta", ], m[m$variante == "sin_theta", ], by = c("lectura", "agregacion", "muestra"))
    max(abs(d$mae_pp.x - d$mae_pp.y))
  }, numeric(1)))
  # Chequeo general del 2/12/2026 (T1-07 y T4-16): mayor diferencia de MAE con y sin θ en empleo estatal. El texto
  # dice que los factores bajan el error de cobertura paga y de subocupación en todas las lecturas y que sin ellos
  # la habilidad de subocupación cambia de signo en alguna: si algo de eso no se cumple, la macro queda en ??.
  # Decisión n.º 58 (Paper 21, 6/12/2026): el texto dice que sacar los factores cambia el error del placebo sin signo
  # fijo y que no cambia el signo de ninguna skill de subocupación. Si las diferencias de MAE con y sin θ tienen todas
  # el mismo signo, o si alguna skill de subocupación cambia de signo, plThetaDmaeMax queda en ??.
  pl_theta_ok <- local({
    dif <- unlist(lapply(list(c12c_cob, c12c_sub, c12c_est), function(x) {
      m <- x$metricas
      if (!is.data.frame(m)) return(NA_real_)
      d <- merge(m[m$variante == "con_theta", ], m[m$variante == "sin_theta", ], by = c("lectura", "agregacion", "muestra"))
      d$mae_pp.x - d$mae_pp.y
    }))
    k <- c12c_sub$skill
    if (anyNA(dif) || !is.data.frame(k) ||
        !all(c("variante", "lectura", "agregacion", "muestra", "benchmark", "skill") %in% names(k))) return(FALSE)
    ks <- merge(k[k$variante == "con_theta", ], k[k$variante == "sin_theta", ],
                by = c("lectura", "agregacion", "muestra", "benchmark"))
    any(dif > 0) && any(dif < 0) && nrow(ks) > 0 && all(sign(ks$skill.x) == sign(ks$skill.y))
  })
  pl_bandas <- function(lectura, campo = "cobertura_ic95") {
    cb <- c12c_cob$bandas$cobertura
    if (!is.data.frame(cb) || !campo %in% names(cb)) return(NA_real_)
    pl_uno(cb[[campo]][cb$lectura == lectura & cb$agregacion == "umbral_cal" & cb$muestra == "sin_pandemia"])
  }
  pl_adel <- function(lectura, campo = "brecha_pp", agregacion = "umbral_cal") {
    ad <- c12c_cob$adelante$tabla
    if (!is.data.frame(ad) || !campo %in% names(ad)) return(NA_real_)
    pl_uno(ad[[campo]][ad$variante == "con_theta" & ad$lectura == lectura & ad$agregacion == agregacion])
  }
  pl_nfid <- function(cf) { t <- cf$fidelidad$tabla; if (is.data.frame(t)) nrow(t) else NA_real_ }
  pl_chr  <- function(v) if (is.character(v) && length(v) == 1 && nzchar(v)) v else NA_character_   # safe_get() fuerza numérico
  # Constancia del prerregistro: el commit que agregó proyecto/placebo/PROTOCOLO.md a este repositorio (hash y
  # fecha por git, como el commit de la tesis en la cabecera); el contrato trae además el commit de la copia que
  # usó la corrida (protocolo_commit). Sin git, las dos macros quedan en ??.
  pl_prereg <- tryCatch(
    trimws(system2("git", c("-C", paste0('"', PROJECT_ROOT, '"'), "log", "--diff-filter=A", "--format=%h|%as", "--",
                            "proyecto/placebo/PROTOCOLO.md"), stdout = TRUE, stderr = FALSE)),
    error = function(e) character(0), warning = function(w) character(0))
  pl_prereg <- if (length(pl_prereg) == 1 && grepl("^[0-9a-f]+\\|[0-9-]+$", pl_prereg)) strsplit(pl_prereg, "|", fixed = TRUE)[[1]] else c(NA, NA)
  pl_target_lines <- function(T, target, cb, cc) c(
    mac(paste0("pl", T, "PrevOverlap"),       pl1(pl_prev(target, "prev_overlap"))),
    mac(paste0("pl", T, "PrevHist"),          pl1(pl_prev(target, "prev_hist"))),
    # Desvío n.º 5 del PROTOCOLO (D-102): el placebo predice con el ajuste posterior a la selección, y su AUC de prueba
    # es la de ese ajuste (auc_post_test), no la del LASSO penalizado (auc_test).
    mac(paste0("pl", T, "Auc"),               pl3(pl_var(cb, "auc_post_test"))),
    mac(paste0("pl", T, "Nsel"),              f0(pl_var(cb, "n_vars_sel_1se"))),
    mac(paste0("pl", T, "Ncand"),             f0(pl_var(cb, "n_vars_candidatas"))),
    mac(paste0("pl", T, "Threshold"),         pl3(pl_umbral(cc))),
    mac(paste0("pl", T, "MaeAll"),            pl2(pl_met(cc, "total"))),
    mac(paste0("pl", T, "SkillAllConst"),     pl2(pl_skill(cc, "total", "N1"))),
    mac(paste0("pl", T, "SkillAllSeason"),    pl2(pl_skill(cc, "total", "N2"))),
    mac(paste0("pl", T, "MaeBlock"),          pl2(pl_met(cc, "no_asal_hibrida"))),
    mac(paste0("pl", T, "BiasBlock"),         pl2(pl_met(cc, "no_asal_hibrida", "sesgo_pp"))),
    mac(paste0("pl", T, "SkillBlock"),        pl2(pl_skill(cc, "no_asal_hibrida", "N1"))),
    mac(paste0("pl", T, "CorrChangesBlock"),  pl2(pl_met(cc, "no_asal_hibrida", "corr_delta"))),
    mac(paste0("pl", T, "MaePseudo"),         pl2(pl_met(cc, "pseudo_hibrida"))),
    mac(paste0("pl", T, "SkillPseudo"),       pl2(pl_skill(cc, "pseudo_hibrida", "N1"))),
    mac(paste0("pl", T, "CorrChangesPseudo"), pl2(pl_met(cc, "pseudo_hibrida", "corr_delta")))
  )
  pl_lines <- c(
    "% --- Placebo validation by pseudo-backcasting (e12a, e12b, e12c) ---",
    mac("plNtrimHist",       f0(safe_get(c12c_cob, "n_trim_historicos"))),
    mac("plNtrimPandemic",   f0(pl_n_pand)),
    mac("plNobsHist",        f0(safe_get(c12c_cob, "n_historicos"))),
    mac("plNobsOverlap",     f0(safe_get(c12c_cob, "n_overlap"))),
    mac("plNboot",           f0(safe_get(c12c_cob, "bandas", "n_draws"))),
    mac("plProtocolCommit",  as_char(pl_chr(c12c_cob$protocolo_commit))),
    mac("plPreregCommit",    as_char(pl_prereg[1])),
    mac("plPreregDate",      as_char(pl_prereg[2])),
    mac("plFidNfieldsLasso", f0(pl_nfid(c12b_fid))),
    mac("plFidNfieldsBack",  f0(pl_nfid(c12c_fid))),
    pl_target_lines("Cob", "cobertura_paga", c12b_cob, c12c_cob),
    pl_target_lines("Sub", "subocupacion",   c12b_sub, c12c_sub),
    pl_target_lines("Est", "empleo_estatal", c12b_est, c12c_est),
    mac("plSubMaeBlockProb",     pl2(pl_met(c12c_sub, "no_asal_hibrida", agregacion = "suma_prob"))),
    mac("plCobNaiveMaeBlock",    pl2(pl_skill(c12c_cob, "no_asal_hibrida", "N1", campo = "mae_naive_pp"))),
    mac("plCobAucHnear",         pl3(hz_de("cerca", "auc"))),
    mac("plCobAucHfar",          pl3(hz_de("lejos", "auc"))),
    # Decisión n.º 58 (Paper 21, 6/12/2026): el texto dice que la brecha de la lectura total es negativa en los cuatro
    # tramos y mayor en los dos más lejanos que en los dos más cercanos; si no, las dos macros quedan en ??.
    mac("plCobGapHmin",          pl2(if (!pl_hz_ok) NA_real_ else min(pl_hz$brecha_pp))),
    mac("plCobGapHmax",          pl2(if (!pl_hz_ok) NA_real_ else max(pl_hz$brecha_pp))),
    # Ronda GT, decisión n.º 19: lectura del sesgo del bloque no asalariado del target principal (grupo PLB).
    # Sesgo = tasa predicha menos observada, en puntos porcentuales, con signo (en el texto van en modo matemático).
    mac("plCobBiasBlockProb",         pl2(pl_met(c12c_cob, "no_asal_hibrida", "sesgo_pp", agregacion = "suma_prob"))),
    mac("plCobBiasBlockProbWindow",   pl2(pl_e13d("ventana", "hib_sesgo_prob"))),
    mac("plCobBiasBlockPand",         pl2(pl_met(c12c_cob, "no_asal_hibrida", "sesgo_pp", muestra = "con_pandemia"))),
    mac("plCobBiasBlockProbPand",     pl2(pl_met(c12c_cob, "no_asal_hibrida", "sesgo_pp", agregacion = "suma_prob",
                                                 muestra = "con_pandemia"))),
    mac("plCobBiasBlockAllThr",       pl2(pl_e13d("sin_pandemia", "hib_sesgo_B"))),
    mac("plCobBiasBlockAllThrPand",   pl2(pl_e13d("con_pandemia", "hib_sesgo_B"))),
    mac("plCobBiasBlockNear",         pl2(pl_cerca("umbral_cal"))),
    mac("plCobBiasBlockNearProb",     pl2(pl_cerca("suma_prob"))),
    # El texto dice «below the observed rate»: va en valor absoluto y queda en ?? si el sesgo no es negativo.
    mac("plCobShortfallAllThrWindow", pl2(local({
      v <- pl_e13d("ventana", "hib_sesgo_B")
      if (is.na(v) || v >= 0) NA_real_ else -v
    }))),
    # El texto dice «positive in the same four ranges» y «largest in the eight farthest quarters»: la primera queda
    # en ?? si algún tramo no es positivo y la segunda si el tramo más lejano no es el mayor.
    # Trimestres del bloque más cercano a la ventana, en palabras, porque la prosa los escribe así
    # ("the eight quarters closest" en la base; con D-100 son los de h_min_historico a 8).
    mac("plCobHnearQuarters",    local({
      n <- hz_de("cerca", "n_trim")
      palabras <- c("one", "two", "three", "four", "five", "six", "seven", "eight")
      if (is.na(n) || n < 1 || n > length(palabras)) na_placeholder else palabras[n]
    })),
    # Paper 32 (12/12/2026, caso D20): años entre la ventana y el trimestre más lejano del placebo (h_max_historico / 4),
    # en palabras; la prosa decía «eight years» a mano. Queda en ?? si h_max no es un múltiplo de cuatro.
    mac("plHmaxYears",           local({
      h <- pl_uno(c12c_cob$h_max_historico)
      palabras <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")
      if (is.na(h) || h %% 4 != 0 || h / 4 > length(palabras)) na_placeholder else palabras[h / 4]
    })),
    # Paper 32 (12/12/2026, caso L09): los del tramo más lejano, que la prosa escribía a mano («the eight farthest»)
    mac("plCobHfarQuarters",     local({
      n <- hz_de("lejos", "n_trim")
      palabras <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve")
      if (is.na(n) || n < 1 || n > length(palabras)) na_placeholder else palabras[n]
    })),
    # Decisión n.º 58 (Paper 21, 6/12/2026): con D-113 el sesgo del bloque no tiene patrón con el horizonte. Extremos
    # del sesgo medio por tramo (5-8, 9-16, 17-24 y 25 o más trimestres). Quedan en ?? si el sesgo es monótono en los
    # tramos, que es lo que la oración niega.
    mac("plCobBiasHorizMin",     pl2(if (is.null(pl_hzb) || all(diff(pl_hzb) > 0) || all(diff(pl_hzb) < 0)) NA_real_ else
                                       min(pl_hzb))),
    mac("plCobBiasHorizMax",     pl2(if (is.null(pl_hzb) || all(diff(pl_hzb) > 0) || all(diff(pl_hzb) < 0)) NA_real_ else
                                       max(pl_hzb))),
    mac("plThetaDmaeMax",        pl2(if (pl_theta_ok) pl_dmae_max else NA_real_)),
    mac("plCobMaeAllNoTheta",    pl2(pl_met(c12c_cob, "total", variante = "sin_theta"))),
    # Paper 32 (12/12/2026, caso D06 del diff del día): el sesgo de la lectura sobre todos los ocupados y el aporte del
    # bloque no asalariado a ese sesgo (umbral de todos los ocupados, e13d$placebo$resumen ps_sesgo_B, sin pandemia),
    # que sostienen «most of its error comes from the non-wage block». Freno, como cap9.pl_cob_sesgo_tot_bloque de la
    # tesis: el aporte tiene el signo del total y es más de la mitad; si no, las dos quedan en ??.
    local({
      tot <- pl_met(c12c_cob, "total", "sesgo_pp"); blq <- pl_e13d("sin_pandemia", "ps_sesgo_B")
      ok  <- !anyNA(c(tot, blq)) && sign(blq) == sign(tot) && abs(blq) > abs(tot) / 2 && abs(blq) < abs(tot)
      c(mac("plCobBiasAll",          pl2(if (ok) tot else NA_real_)),
        mac("plCobBiasAllFromBlock", pl2(if (ok) blq else NA_real_)))
    }),
    mac("plCobMaeBlockNoTheta",  pl2(pl_met(c12c_cob, "no_asal_hibrida", variante = "sin_theta"))),
    mac("plCobCoverageAll",      fpct(pl_bandas("total"))),
    mac("plCobCoverageBlock",    fpct(pl_bandas("no_asal_hibrida"))),
    mac("plCobWidthAll",         pl1(pl_bandas("total", "ancho_medio_ic95_pp"))),
    # Decisión n.º 33 (Germán, 3/12/2026), corregida con el contraste de la tesis: la lectura del placebo comparable
    # con las bandas de la serie híbrida es pseudo_hibrida, que deja fijo el bloque observado y predice solo el otro.
    # El texto dice que sus bandas son más angostas que las del placebo que predice a todos los ocupados y que su
    # cobertura es la del bloque: si alguna de las dos cosas deja de cumplirse, queda en ??.
    # Decisión n.º 39 (Germán, 3/12/2026, «A»): el skill de la lectura pseudo-híbrida queda como lo calcula la tesis,
    # contra un pronóstico ingenuo que conserva a los asalariados observados, y el texto lo declara. Copia con freno
    # del skill del bloque para la oración que dice que el de la pseudo-híbrida le queda cerca por construcción:
    # queda en ?? si los dos se apartan 0,1 o más o si alguno deja de ser negativo.
    # HC documentado: 0,1 es la tolerancia para escribir «close».
    mac("plCobSkillBlockCmp",    local({
      sp <- pl_skill(c12c_cob, "pseudo_hibrida", "N1"); sb <- pl_skill(c12c_cob, "no_asal_hibrida", "N1")
      # Decisión n.º 58 (Paper 21, 6/12/2026): el texto dice que el bloque le gana a la tasa constante (skill
      # positiva) y que la skill de la pseudo-híbrida queda cerca por construcción.
      if (isTRUE(abs(sp - sb) < 0.1) && isTRUE(sp > 0) && isTRUE(sb > 0)) pl2(sb) else na_placeholder
    })),
    # Skill del bloque contra el pronóstico estacional (N2); el texto dice que el bloque le gana a los dos ingenuos.
    mac("plCobSkillBlockSeason", local({
      s2 <- pl_skill(c12c_cob, "no_asal_hibrida", "N2")
      if (isTRUE(s2 > 0)) pl2(s2) else na_placeholder
    })),
    mac("plCobWidthPseudo",      local({
      a_ps <- pl_bandas("pseudo_hibrida", "ancho_medio_ic95_pp"); a_to <- pl_bandas("total", "ancho_medio_ic95_pp")
      ok   <- isTRUE(a_ps < a_to) && isTRUE(all.equal(pl_bandas("pseudo_hibrida"), pl_bandas("no_asal_hibrida")))
      if (ok) pl1(a_ps) else na_placeholder
    })),
    # Ronda GT, nota F33: brechas por grupo del bloque no asalariado (tasa predicha menos observada, trimestres
    # históricos sin pandemia, especificación con factores). Van en valor absoluto: el texto dice el sentido.
    {
      kc <- as.data.frame(c12c_cob$correlatos)
      # Decisión n.º 58 (Paper 21, 6/12/2026): el texto dice el sentido de cada brecha, así que la macro queda en ??
      # si el signo deja de ser el que la oración afirma (signo = -1 subpredice, +1 sobrepredice).
      gr <- function(variable, grupo, agregacion, signo) {
        if (!all(c("variante", "lectura", "agregacion", "muestra", "variable", "grupo", "brecha_pp") %in% names(kc))) return(NA_real_)
        v <- kc$brecha_pp[kc$variante == "con_theta" & kc$lectura == "no_asal_hibrida" & kc$muestra == "sin_pandemia" &
                            kc$agregacion == agregacion & kc$variable == variable & kc$grupo == grupo]
        if (length(v) == 1 && isTRUE(sign(v) == signo)) abs(v) else NA_real_
      }
      # Niveles educativos en los que la suma de probabilidades achica la brecha del umbral, en palabras. Quedan en ??
      # si no son más de la mitad (la oración dice que achica la mayoría) o si son todos (dice que no en todos).
      ned <- local({
        e <- kc[kc$variante == "con_theta" & kc$lectura == "no_asal_hibrida" & kc$muestra == "sin_pandemia" &
                  kc$variable == "nivel_educ_obtenido2", ]
        u <- e[e$agregacion == "umbral_cal", c("grupo", "brecha_pp")]; p <- e[e$agregacion == "suma_prob", c("grupo", "brecha_pp")]
        m <- merge(u, p, by = "grupo")
        if (nrow(m) == 0 || nrow(m) != nrow(u) || nrow(m) != nrow(p)) return(c(NA, NA))
        c(sum(abs(m$brecha_pp.y) < abs(m$brecha_pp.x)), nrow(m))
      })
      palabras_ed <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve")
      # La suma de probabilidades ensancha las brechas por sexo (el texto lo dice): si no, quedan en ??.
      sx <- kc[kc$variante == "con_theta" & kc$lectura == "no_asal_hibrida" & kc$muestra == "sin_pandemia" &
                 kc$variable == "sexo", ]
      ok_sx <- local({
        u <- sx[sx$agregacion == "umbral_cal", c("grupo", "brecha_pp")]; q <- sx[sx$agregacion == "suma_prob", c("grupo", "brecha_pp")]
        m <- merge(u, q, by = "grupo")
        nrow(m) == 2 && all(abs(m$brecha_pp.y) > abs(m$brecha_pp.x))
      })
      ok_ed <- !anyNA(ned) && ned[1] > ned[2] / 2 && ned[1] < ned[2] && ned[2] <= length(palabras_ed)
      c(mac("plCorrGapNoSchool",    pl1(gr("nivel_educ_obtenido2", "Sin instrucción", "umbral_cal", -1))),
        mac("plCorrGapPrimInc",     pl1(gr("nivel_educ_obtenido2", "Primaria Incompleta", "umbral_cal", -1))),
        mac("plCorrGapTertComp",    pl1(gr("nivel_educ_obtenido2", "Terciario Completo", "umbral_cal", 1))),
        mac("plCorrGapMenProb",     pl1(if (ok_sx) gr("sexo", "Varones", "suma_prob", 1) else NA_real_)),
        mac("plCorrGapWomenProb",   pl1(if (ok_sx) gr("sexo", "Mujeres", "suma_prob", -1) else NA_real_)),
        mac("plCorrNeducNarrow",    if (ok_ed) palabras_ed[ned[1]] else na_placeholder),
        mac("plCorrNeduc",          if (ok_ed) palabras_ed[ned[2]] else na_placeholder),
        # Decisión n.º 40 (Germán, 3/12/2026, «A, corregir el cierre»): sin umbral, lo que queda del error por grupo no
        # es solo el corrimiento de nivel del bloque. Entran, con signo, los dos extremos de las brechas por grupo de
        # edad con la suma de probabilidades. Quedan en ?? si dejan de ser el mínimo y el máximo de la variable, si
        # el mínimo deja de ser negativo o si alguno de los dos deja de superar en valor absoluto al sesgo del bloque
        # (\plCobBiasBlockProb), que es contra lo que la oración los compara.
        local({
          ed <- kc[kc$variante == "con_theta" & kc$lectura == "no_asal_hibrida" & kc$muestra == "sin_pandemia" &
                     kc$agregacion == "suma_prob" & kc$variable == "grupo_edad", ]
          sg <- function(grupo) { v <- ed$brecha_pp[ed$grupo == grupo]; if (length(v) == 1) v else NA_real_ }
          jov <- sg("18-24"); med <- sg("45-54")
          blo <- pl_met(c12c_cob, "no_asal_hibrida", "sesgo_pp", agregacion = "suma_prob")
          # Contraste de la tesis (Tesis 28, 3/12/2026): las brechas por grupo son acumuladas (cociente de sumas sobre
          # todos los trimestres) y sesgo_pp es el promedio simple de las brechas trimestrales. El texto lo declara
          # («mean quarterly gap») y este freno exige que la brecha acumulada del bloque, que se arma con e12c$series
          # (brecha_pp ponderada por peso), quede a menos de 0,1 pp del promedio trimestral.
          # HC documentado: 0,1 pp es la tolerancia para poner las dos agregaciones lado a lado.
          acu <- local({
            s <- c12c_cob$series
            cols <- c("variante", "lectura", "agregacion", "serie_modelo", "en_overlap", "adelante", "pandemia", "brecha_pp", "peso")
            if (!is.data.frame(s) || !all(cols %in% names(s))) return(NA_real_)
            s <- s[s$variante == "con_theta" & s$lectura == "no_asal_hibrida" & s$agregacion == "suma_prob" &
                     s$serie_modelo & !s$en_overlap & !s$adelante & !s$pandemia, ]
            if (nrow(s) == 0 || anyNA(s$peso) || anyNA(s$brecha_pp)) NA_real_ else sum(s$peso * s$brecha_pp) / sum(s$peso)
          })
          ok  <- nrow(ed) >= 2 && isTRUE(jov == min(ed$brecha_pp)) && isTRUE(med == max(ed$brecha_pp)) &&
            isTRUE(jov < 0) && isTRUE(blo > 0) && isTRUE(abs(jov) > blo) && isTRUE(med > blo) &&
            isTRUE(abs(acu - blo) < 0.1)
          c(mac("plCorrGapYoungProb",  if (ok) pl1(jov) else na_placeholder),
            mac("plCorrGapMidAgeProb", if (ok) pl1(med) else na_placeholder))
        }))
    },
    # Ítems 102 y 40 de la revisión v4 (14/12/2026): extremos de las brechas por grupo de la Figura F.1 (bloque no
    # asalariado, especificación con factores, trimestres históricos sin pandemia). El texto dice que Patagonia es la
    # mayor brecha con la suma de probabilidades y 18-24 la menor con el umbral: si dejan de serlo, quedan en ??.
    local({
      kc <- as.data.frame(c12c_cob$correlatos)
      # La Figura F.1 excluye los grupos con n menor que e12d$n_min_grupo_fig (registros persona-trimestre sin ponderar;
      # el campo existe desde el 14/12/2026, Tesis 43). C8l-03 (Paper 38, 18/12): antes el 100 estaba escrito a mano aquí
      # y en el texto; ahora sale del contrato y el texto usa \plCorrNmin
      NMIN <- c12d$n_min_grupo_fig
      if (!(length(NMIN) == 1L && is.numeric(NMIN) && is.finite(NMIN)) ||
          !all(c("variante", "lectura", "agregacion", "muestra", "variable", "grupo", "n", "brecha_pp") %in% names(kc)))
        return(c(mac("plCorrNmin", na_placeholder), mac("plCorrGapPatagProb", na_placeholder),
                 mac("plCorrGapYoungCal", na_placeholder)))
      k <- kc[kc$variante == "con_theta" & kc$lectura == "no_asal_hibrida" & kc$muestra == "sin_pandemia" & kc$n >= NMIN, ]
      ext <- function(agr, variable, grupo, fun) {
        x <- k[k$agregacion == agr, ]
        v <- x$brecha_pp[x$variable == variable & x$grupo == grupo]
        if (length(v) == 1L && isTRUE(v == fun(x$brecha_pp))) v else NA_real_
      }
      c(mac("plCorrNmin",         f0(NMIN)),
        mac("plCorrGapPatagProb", pl1(ext("suma_prob", "region", "Patagonia", max))),
        mac("plCorrGapYoungCal",  pl1(ext("umbral_cal", "grupo_edad", "18-24", min))))
    }),
    mac("plCobAheadAll",         pl2(pl_adel("total"))),
    mac("plCobAheadConst",       pl2(pl_adel("total", "brecha_pp_N1"))),
    mac("plCobAheadSeason",      pl2(pl_adel("total", "brecha_pp_N2"))),
    # Placebo inverso (D-111 de la tesis, congelado el 10/12/2026; análisis posterior registrado el 2/12/2026 en
    # proyecto/placebo/PROTOCOLO.md, cuyo punto (5) exige informar todos los resultados, también el no concluyente).
    # Decisión de Germán del 10/12/2026 («Sí, informarlo»). Salen de e13n$escalares. El texto dice que P1 no es
    # concluyente con valores puntuales en la dirección del cuestionario, que el panel rotante no muestra quiebre y que
    # los descriptivos no muestran salto: si algo de eso deja de cumplirse, o el umbral deja de ser el de la aclaración
    # del 9/12, todas quedan en ??.
    local({
      nombres <- c("plInvBiasAhead", "plInvBiasBack", "plInvDiff", "plInvDiffLo", "plInvDiffHi", "plInvDiffProb",
                   "plInvDiffProbLo", "plInvDiffProbHi", "plInvDraws", "plInvThreshold", "plInvBiasAheadNoTheta",
                   "plInvDiffNoTheta", "plInvLinkRate", "plInvPanelBoundary", "plInvPanelMaxOther",
                   "plInvStepObs", "plInvStepPred", "plInvStepBlock")
      e <- get_contract("e13n_contrato_placebo_inverso", required = FALSE)
      es <- if (is.null(e)) NULL else e$escalares
      num <- function(k) { v <- es[[k]]; if (length(v) == 1 && is.numeric(v) && is.finite(v)) v else NA_real_ }
      txt <- function(k) { v <- es[[k]]; if (length(v) == 1 && is.character(v)) v else NA_character_ }
      campos <- c("p1_B_adel_pp", "p1_B_atr_pp", "p1_C_pp", "p1_C_ic95_inf_pp", "p1_C_ic95_sup_pp", "p1_C_prob_pp",
                  "p1_C_prob_ic95_inf_pp", "p1_C_prob_ic95_sup_pp", "p1_n_draws", "p1_umbral_pp", "p1_B_adel_sin_theta_pp",
                  "p1_C_sin_theta_pp", "p2_enlace_frontera", "p2_N_frontera_pp", "p2_max_abs_N_otros_pp",
                  "p3a_d_obs_frontera_pp", "p3a_d_pred_frontera_pp", "p3a_d_bloque_frontera_pp")
      v <- if (is.null(es)) setNames(rep(NA_real_, length(campos)), campos) else vapply(campos, num, numeric(1))
      # HC documentado: 0,30 pp es el umbral de la aclaración del 9/12/2026 en PROTOCOLO.md (salto en valor absoluto, D-113)
      ok <- !anyNA(v) && isTRUE(txt("p1_clasificacion") == "no_concluyente") && isTRUE(txt("p2_veredicto") == "sin_quiebre") &&
        isFALSE(es$p3a_salto_obs) && isFALSE(es$p3a_salto_pred) && abs(v[["p1_umbral_pp"]] - 0.30) < 1e-9 &&
        v[["p1_B_adel_pp"]] < 0 && v[["p1_C_pp"]] >= v[["p1_umbral_pp"]] && v[["p1_C_prob_pp"]] >= v[["p1_umbral_pp"]] &&
        v[["p1_C_ic95_inf_pp"]] < 0 && v[["p1_C_ic95_sup_pp"]] > 0
      if (!ok) return(vapply(nombres, mac, character(1), value = na_placeholder, USE.NAMES = FALSE))
      c(mac("plInvBiasAhead",        pl2(v[["p1_B_adel_pp"]])),          mac("plInvBiasBack",    pl2(v[["p1_B_atr_pp"]])),
        mac("plInvDiff",             pl2(v[["p1_C_pp"]])),
        mac("plInvDiffLo",           pl2(v[["p1_C_ic95_inf_pp"]])),      mac("plInvDiffHi",      pl2(v[["p1_C_ic95_sup_pp"]])),
        mac("plInvDiffProb",         pl2(v[["p1_C_prob_pp"]])),
        mac("plInvDiffProbLo",       pl2(v[["p1_C_prob_ic95_inf_pp"]])), mac("plInvDiffProbHi",  pl2(v[["p1_C_prob_ic95_sup_pp"]])),
        mac("plInvDraws",            f0(v[["p1_n_draws"]])),              mac("plInvThreshold",   pl2(v[["p1_umbral_pp"]])),
        mac("plInvBiasAheadNoTheta", pl2(v[["p1_B_adel_sin_theta_pp"]])), mac("plInvDiffNoTheta", pl2(v[["p1_C_sin_theta_pp"]])),
        mac("plInvLinkRate",         f2(v[["p2_enlace_frontera"]])),
        mac("plInvPanelBoundary",    pl2(v[["p2_N_frontera_pp"]])),      mac("plInvPanelMaxOther", pl2(v[["p2_max_abs_N_otros_pp"]])),
        mac("plInvStepObs",          pl2(v[["p3a_d_obs_frontera_pp"]])), mac("plInvStepPred",    pl2(v[["p3a_d_pred_frontera_pp"]])),
        mac("plInvStepBlock",        pl2(v[["p3a_d_bloque_frontera_pp"]])))
    })
  )

  paste(c(lines, extra, ame_lines, vent_lines, sel_lines, pl_lines), collapse = "\n")
}

# ── 8. STARTUP MESSAGE ──────────────────────────────────────────────────────
message("_common.R loaded | Project root: ", PROJECT_ROOT)
message("  Contracts dir: ", DIR_CONTRATOS,
        " (", length(list.files(DIR_CONTRATOS, pattern = "\\.rds$")), " files)")
message("  Figures dir:   ", DIR_FIGURAS,
        " (", length(list.files(DIR_FIGURAS, pattern = "\\.pdf$", recursive = TRUE)), " PDFs)")
