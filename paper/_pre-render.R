# 🌟 _pre-render.R — genera dynamic-macros.tex desde los contratos del pipeline único (D-071)
# OBJETIVO: (1) escribir paper/dynamic-macros.tex con cabecera de procedencia; (2) exigir cero "??";
#           (3) verificar que toda macro que usa el manuscrito esté definida: la versión larga, la corta y los
#           apéndices de la corta de la copia de trabajo de la ronda (ronda_gt.json: principal, corta y
#           apendices_corta) o, si no existe, el último depósito de Overleaf (paper/overleaf/<fecha>/RESTATSubmission.tex).
# INPUTS:   _common.R (resuelve DIR_CONTRATOS), los contratos D-022, ronda_gt.json y la copia de trabajo o el
#           depósito más reciente
# OUTPUTS:  paper/dynamic-macros.tex; termina con error si hay "??", macros duplicadas o macros
#           usadas sin definir (el archivo se escribe igual, para poder mirarlo)
# TIEMPO ESTIMADO: < 1 min
# Uso (desde paper/): Rscript _pre-render.R
# Control: _common.R escribe \textbf{??} cuando un valor no está en su contrato. Un campo faltante se
# corrige en el script de la tesis que escribe el contrato, no acá. Hasta el 24/10/2026 este script
# escribía dynamic-macros.sty, un archivo que nada usa; el LaTeX lee dynamic-macros.tex.
t_inicio <- proc.time()
source("_common.R")
macros_content <- define_paper_macros()
lineas <- strsplit(paste(macros_content, collapse = "\n"), "\n")[[1]]
lineas <- lineas[!grepl("^% === DYNAMIC MACROS", lineas)]

# ── 1. Procedencia ──────────────────────────────────────────────────────
nombres_leidos <- sort(ls(.contract_cache))
fechas <- vapply(nombres_leidos, function(n) {
  f <- get(n, envir = .contract_cache)$fecha
  if (is.null(f)) return(NA_character_)
  tryCatch(format(as.POSIXct(f), "%Y-%m-%d %H:%M:%S"), error = function(e) NA_character_)
}, character(1))
i_max <- if (all(is.na(fechas))) NA_integer_ else which.max(as.POSIXct(fechas))
commit_tesis <- NA_character_
if (!is.na(RAIZ_TESIS) && dir.exists(file.path(RAIZ_TESIS, ".git"))) {
  commit_tesis <- tryCatch(
    trimws(system2("git", c("-C", paste0('"', RAIZ_TESIS, '"'), "rev-parse", "--short", "HEAD"),
                   stdout = TRUE, stderr = FALSE)),
    error = function(e) NA_character_, warning = function(w) NA_character_)
}
# Manuscrito a verificar. Desde la ronda del 11/12/2026 (paquete de Bárbara del 10/12) son la versión larga
# (JAEsubmission.tex), la corta (JSSAMsubmission.tex) y los apéndices de la corta (JSSAM_appendices.tex), en la copia
# de trabajo que arma gt_construir.py; las cartas a JAE ya no se tocan. Las rutas salen de ronda_gt.json, la única
# definición de la ronda. Si esa copia no existe, vale el depósito más reciente de RESTATSubmission.tex, como hasta
# el 13/11. `viejas_path` son las macros con que llegó ese manuscrito: sirven para reconocer una macro que se usa y
# ya no se define.
ronda_gt <- if (file.exists("ronda_gt.json")) jsonlite::fromJSON("ronda_gt.json") else NULL
tex_jae  <- if (is.null(ronda_gt)) character(0) else file.path(ronda_gt$trabajo, c(ronda_gt$principal, ronda_gt$corta, ronda_gt$apendices_corta))
if (length(tex_jae) && all(file.exists(tex_jae))) {
  tex_path    <- tex_jae
  viejas_path <- file.path(ronda_gt$base, ronda_gt$macros)
} else {
  depositos   <- list.dirs("overleaf", recursive = FALSE, full.names = FALSE)
  depositos   <- depositos[grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", depositos)]
  tex_path    <- if (length(depositos)) file.path("overleaf", max(depositos), "RESTATSubmission.tex") else NA_character_
  viejas_path <- if (is.na(tex_path)) NA_character_ else file.path(dirname(tex_path), "dynamic-macros.tex")
}
tex_rotulo <- if (anyNA(tex_path)) "ninguno" else paste(tex_path, collapse = ", ")

cabecera <- c(
  "% === DYNAMIC MACROS -- generado por paper/_pre-render.R desde los contratos del pipeline unico (D-071) ===",
  sprintf("%% contratos: %s (origen: %s; %d leidos de %d disponibles)", DIR_CONTRATOS, ORIGEN_CONTRATOS,
          length(nombres_leidos), length(list.files(DIR_CONTRATOS, pattern = "\\.rds$"))),
  sprintf("%% fecha maxima de los contratos leidos: %s (%s)",
          if (is.na(i_max)) "no disponible" else fechas[i_max],
          if (is.na(i_max)) "" else nombres_leidos[i_max]),
  sprintf("%% commit de la tesis: %s (%s)", if (is.na(commit_tesis)) "no disponible" else commit_tesis,
          if (is.na(RAIZ_TESIS)) "sin checkout de la tesis" else RAIZ_TESIS),
  sprintf("%% ventana: %dT | generado: %s | manuscrito verificado: %s", VENTANA_T,
          format(Sys.time(), "%Y-%m-%d %H:%M:%S"), tex_rotulo)
)
writeLines(c(cabecera, lineas), file.path(PAPER_DIR, "dynamic-macros.tex"))

# ── 2. Controles: ??, duplicadas, cobertura del manuscrito ─────────────
def_lineas <- grep("^\\\\gdef\\\\", lineas, value = TRUE)
# Un nombre de macro solo admite letras: con dígitos, TeX lo lee como macro con parámetro delimitado
# (\gdef\x2019{v} define \x con el texto "2019"), y dos nombres que difieren solo tras el dígito se pisan.
mal_nombre <- def_lineas[!grepl("^\\\\gdef\\\\[A-Za-z]+\\{", def_lineas)]
def    <- sub("^\\\\gdef\\\\([A-Za-z]+)\\{.*$", "\\1", def_lineas)
con_na <- def[grepl("??", def_lineas, fixed = TRUE)]
dup    <- unique(def[duplicated(def)])
usadas <- no_def <- na_usadas <- character(0)
if (!anyNA(tex_path) && all(file.exists(tex_path))) {
  tex  <- unlist(lapply(tex_path, readLines, warn = FALSE, encoding = "UTF-8"))
  tex  <- sub("(^|[^\\\\])%.*$", "\\1", tex)
  toks <- unique(sub("^\\\\", "", unlist(regmatches(tex, gregexpr("\\\\[A-Za-z]+", tex)))))
  viejas <- if (!is.na(viejas_path) && file.exists(viejas_path)) {
    sub("^\\\\gdef\\\\([A-Za-z]+)\\{.*$", "\\1",
        grep("^\\\\gdef\\\\", readLines(viejas_path, warn = FALSE), value = TRUE))
  } else character(0)
  usadas    <- intersect(toks, union(def, viejas))
  no_def    <- setdiff(usadas, def)
  na_usadas <- intersect(usadas, con_na)
  # Usos con dígitos en el nombre (TeX los lee como macro + parámetro delimitado): informe, no freno;
  # se renombran en el .tex marcado (paso 1, D-071).
  con_digitos <- unique(unlist(regmatches(tex, gregexpr("\\\\[A-Za-z]+[0-9][A-Za-z0-9]*", tex))))
  letras      <- sub("[0-9].*$", "", sub("^\\\\", "", con_digitos))
  es_nuestra  <- vapply(letras, function(p) any(startsWith(union(def, viejas), p)), logical(1))
  con_digitos <- con_digitos[es_nuestra]            # descarta comandos de TeX como \times10
  if (length(con_digitos)) cat("Usos con dígitos en el manuscrito (a renombrar en el marcado):",
                               paste(con_digitos, collapse = " "), "\n")
}
cat(sprintf("dynamic-macros.tex: %d macros | con ??: %d | duplicadas: %d\n", length(def), length(con_na), length(dup)))
cat(sprintf("Manuscrito %s: usa %d macros | sin definir: %d | con ??: %d\n",
            tex_rotulo, length(usadas), length(no_def), length(na_usadas)))
cat("Contratos:", DIR_CONTRATOS, "| origen:", ORIGEN_CONTRATOS, "| commit tesis:", commit_tesis, "\n")
cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
problemas <- c(
  if (length(mal_nombre)) paste0("Macros con nombre inválido para TeX (", length(mal_nombre), "): ", paste(sub("\\{.*$", "", mal_nombre), collapse = ", ")),
  if (length(no_def)) paste0("Macros usadas por el manuscrito y no definidas (", length(no_def), "): ", paste(no_def, collapse = ", ")),
  if (length(dup))    paste0("Macros definidas más de una vez (", length(dup), "): ", paste(dup, collapse = ", ")),
  if (length(con_na)) paste0("Macros sin valor en los contratos (", length(con_na), "): ", paste(con_na, collapse = ", "))
)
if (length(problemas)) stop(paste(problemas, collapse = "\n"), call. = FALSE)
