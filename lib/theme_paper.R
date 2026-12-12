# ==============================================================================
# theme_paper.R
# Sistema gráfico unificado del proyecto — compatible con papers académicos
# ==============================================================================
# 📌 OBJETIVO:
#    Proveer un sistema gráfico consistente en todo el pipeline de reportes.
#    Compatible con publicación en journal académico de economía (LaTeX).
#
# 📥 REQUISITO PREVIO:
#    source("parametros.R")   — necesario para ANCHO_FIG, ALTO_FIG, DIR_FIGURAS_*
#
# 📤 EXPORTA:
#    Constantes de color:
#    · COL_GLM, COL_LPM, COL_SLS          — colores canónicos de modelos
#    · COL_OBSERVADO, COL_BANDA            — datos observados / bandas de IC
#    · PAL_DESCRIPTIVO                     — paleta para gráficos sin modelos (03c/05/06d)
#
#    Dimensiones:
#    · ANCHO_FIG, ALTO_FIG                 — tamaño estándar en pulgadas
#
#    Funciones de tema y escalas:
#    · theme_paper()                       — tema ggplot2 para papers académicos
#    · scale_color_modelos()               — color por modelo (GLM/LPM/SLS)
#    · scale_fill_modelos()                — relleno por modelo
#    · scale_linetype_modelos()            — tipo de línea por modelo
#    · scale_shape_modelos()               — marcador por modelo
#    · scale_linewidth_poblacion()         — grosor de línea por tamaño poblacional (discreta)
#
#    Función de exportación:
#    · guardar_figura()                    — ggsave → cairo_pdf, sin título
#
# 📌 CODIFICACIÓN DUAL (color + forma — robusto en B/N y para daltónicos):
#    Modelo   Color      Línea       Marcador
#    GLM      #1F4E79    solid       círculo (16)
#    LPM      #2E6F40    dashed      triángulo (17)
#    SLS      #6A3D9A    dotted      cuadrado (15)
#
# 📌 FUENTES:
#    Paleta de modelos derivada de Okabe-Ito (oscuros/desaturados):
#    robustos en impresión B/N, accesibles para daltónicos, estándar en
#    publicaciones de econometría y estadística.
#
# 📌 NOTA CAIRO:
#    guardar_figura() usa device = cairo_pdf (ggplot2 + ggsave).
#    Requiere Cairo incluido en la instalación estándar de R para Windows.
#    Si cairo_pdf no está disponible en el sistema, ggsave emitirá un error claro.
#
# 📌 COMPATIBILIDAD:
#    scale_linewidth_manual() requiere ggplot2 >= 3.4.0.
#    El proyecto especifica R >= 4.3.0 — ggplot2 >= 3.4 está garantizado.
# ==============================================================================

suppressPackageStartupMessages(library(ggplot2))

# ── 1. CONSTANTES DE COLOR ────────────────────────────────────────────────────
# PALETA ÚNICA DE LA TESIS (decisión de Germán, 2026-07-04): azules acerados +
# verdes medios, alineada con la paleta del Observatorio (formalidad_descr) SIN
# el magenta institucional UNR. Mapeo semántico completo en docs/PALETA_TESIS.md.
# B/N: las luminancias se escalonan (azul_osc ~23 < teal ~41 < verde ~45 <
# celeste ~68) y las familias de modelo llevan doble codificación linetype/shape.

# Colores canónicos de modelos
COL_GLM <- "#003F5E"   # azul acerado oscuro — GLM = serie titular (mismo color en toda la tesis)
COL_LPM <- "#3A7D5C"   # verde medio         — LPM (el acento verde de la paleta)
COL_SLS <- "#37707E"   # azul petróleo       — SLS

# Datos observados
COL_OBSERVADO <- "#4D4D4D"   # gris oscuro — series EPH observadas / referencia legada
COL_BANDA     <- "#BDBDBD"   # gris claro  — intervalos de confianza / bandas de error

# Colores "claro" para series Informal (canon formal/informal, D67)
# Regla: Formal → color canónico del modelo | Informal → versión más clara del mismo hue
# Distinguibles en B/N gracias al linetype: solid = Formal, dashed = Informal
COL_LPM_CLARO       <- "#9BC4AF"   # verde salvia claro — Informal LPM
COL_GLM_CLARO       <- "#8AB3C9"   # celeste acerado    — Informal GLM
COL_SLS_CLARO       <- "#8FB4BD"   # petróleo claro     — Informal SLS
COL_OBSERVADO_CLARO <- "#9E9E9E"   # gris medio         — Informal metodología anterior

# Paleta descriptiva — scripts sin modelos (03c, 05, 06d)
# Mismos tonos de la paleta única, ordenados por contraste secuencial
PAL_DESCRIPTIVO <- c(
  "#3D6F92",   # azul medio acerado — posición 1
  "#3A7D5C",   # verde medio        — posición 2
  "#8AB3C9",   # celeste acerado    — posición 3
  "#526978",   # gris azulado       — posición 4
  "#5B6273"    # gris               — posición 5
)

# ── 2. DIMENSIONES ESTÁNDAR ───────────────────────────────────────────────────
# Equivalente a \textwidth ≈ 15 cm en LaTeX. No escalar gráficos en LaTeX.

ANCHO_FIG <- 6    # pulgadas
ALTO_FIG  <- 3.7  # pulgadas

# ── 3. TEMA BASE ──────────────────────────────────────────────────────────────

#' Tema ggplot2 para papers académicos de economía
#'
#' @param base_size  Tamaño base de tipografía (default: 10pt — ejes 10pt, leyenda 9pt)
#' @param base_family Familia tipográfica (default: "serif" — compatible con Computer Modern)
#' @return Objeto de clase `theme` para añadir a cualquier ggplot
#'
#' Características:
#'   · Fondo blanco absoluto (#FFFFFF)
#'   · Caja abierta: ejes X e Y, sin bordes superior/derecho
#'   · Solo gridlines horizontales (#E0E0E0, grosor 0.25)
#'   · Tipografía serif, tamaños consistentes con estándares de journal
#'   · Leyenda dentro del gráfico (por defecto arriba — overrideable por gráfico)
#'   · Título conservado para revisión en HTML; eliminado en PDF via guardar_figura()
# Reescrito 2026-07-04 (decisión de Germán): estética alineada con theme_obs()
# del proyecto descriptivo (formalidad_descr) — el estilo maestro de la tesis.
# Sans, grilla completa suave, leyenda abajo, sin caja de ejes. Se conservan
# title/subtitle como element_text porque los reportes HTML los usan;
# guardar_figura() los elimina del PDF (la leyenda va en el caption de Quarto).
theme_paper <- function(base_size = 11, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) %+replace%
    theme(
      # ── Tipografía (estilo obs: título de eje gris, separado de los valores) ──
      axis.title        = element_text(colour = "#5B6273", size = rel(0.9)),
      axis.title.y      = element_text(colour = "#5B6273", size = rel(0.9),
                                       margin = margin(r = 12), angle = 90),
      axis.title.x      = element_text(colour = "#5B6273", size = rel(0.9),
                                       margin = margin(t = 10)),
      axis.text         = element_text(colour = "#070707", size = rel(0.85)),
      legend.text       = element_text(size = rel(0.9), colour = "#070707"),
      legend.title      = element_blank(),
      strip.text        = element_text(face = "bold", colour = "#003F5E",
                                       size = rel(0.95)),
      # title/subtitle solo para HTML — guardar_figura() los quita del PDF
      plot.title        = element_text(size = base_size, face = "bold",
                                       colour = "#012447", hjust = 0,
                                       margin = margin(b = 4, unit = "pt")),
      plot.subtitle     = element_text(size = base_size - 1, colour = "grey40",
                                       hjust = 0,
                                       margin = margin(b = 4, unit = "pt")),

      # ── Fondo blanco, sin caja de ejes (estilo obs) ──
      plot.background   = element_rect(fill = "#FFFFFF", color = NA),
      panel.background  = element_rect(fill = "#FFFFFF", color = NA),
      axis.line         = element_blank(),
      panel.border      = element_blank(),
      axis.ticks        = element_blank(),

      # ── Grilla completa suave, sin minor ──
      panel.grid.major  = element_line(colour = "grey90", linewidth = 0.4),
      panel.grid.minor  = element_blank(),

      # ── Leyenda abajo (estilo obs) ──
      legend.position   = "bottom",
      legend.background = element_rect(fill = NA, color = NA),
      legend.key        = element_rect(fill = NA, color = NA),
      legend.key.size   = unit(12, "pt"),
      legend.margin     = margin(2, 4, 2, 4, unit = "pt"),

      # ── Facetas ──
      strip.background  = element_rect(fill = NA, color = NA),

      # ── Márgenes ──
      plot.margin       = margin(6, 10, 6, 6, unit = "pt"),

      complete = FALSE   # heredar elementos no especificados de theme_minimal
    )
}

# ── 4. MAPEOS CANÓNICOS DE MODELOS ────────────────────────────────────────────
# Internos — usados por las funciones scale_*_modelos()
# Los levels en los datos deben coincidir exactamente con estos nombres.

.COLORES_MODELOS   <- c("GLM" = COL_GLM,   "LPM" = COL_LPM,   "SLS" = COL_SLS)
.LINETYPES_MODELOS <- c("GLM" = "solid",    "LPM" = "dashed",  "SLS" = "dotted")
.SHAPES_MODELOS    <- c("GLM" = 16L,        "LPM" = 17L,       "SLS" = 15L)
# Formas: 16 = círculo relleno, 17 = triángulo, 15 = cuadrado relleno

# ── 5. ESCALAS DE MODELOS ─────────────────────────────────────────────────────

#' Escala de color para los tres modelos del proyecto
#' @param ... parámetros adicionales pasados a scale_color_manual()
scale_color_modelos <- function(...) {
  scale_color_manual(values = .COLORES_MODELOS, ...)
}

#' Escala de relleno para los tres modelos del proyecto
#' @param ... parámetros adicionales pasados a scale_fill_manual()
scale_fill_modelos <- function(...) {
  scale_fill_manual(values = .COLORES_MODELOS, ...)
}

#' Escala de tipo de línea para los tres modelos del proyecto
#' Encoding B/N: GLM=solid, LPM=dashed, SLS=dotted
#' @param ... parámetros adicionales pasados a scale_linetype_manual()
scale_linetype_modelos <- function(...) {
  scale_linetype_manual(values = .LINETYPES_MODELOS, ...)
}

#' Escala de marcadores para los tres modelos del proyecto
#' Encoding B/N: GLM=círculo, LPM=triángulo, SLS=cuadrado
#' @param ... parámetros adicionales pasados a scale_shape_manual()
scale_shape_modelos <- function(...) {
  scale_shape_manual(values = .SHAPES_MODELOS, ...)
}

# ── 6. ESCALA DE GROSOR POBLACIONAL ───────────────────────────────────────────

# Escala discreta de linewidth por tamaño de población — 3 niveles fijos.
# Uso en aes(): aes(linewidth = categoria_poblacion)
# donde categoria_poblacion ∈ {"grande", "mediano", "chico"}
#
# Referencia orientativa para series EPH Argentina:
#   "grande"  → PEA total, ocupados totales         (~10–16M personas)
#   "mediano" → subgrupos sectoriales, por región    (~2–5M personas)
#   "chico"   → desocupados, grupos minoritarios     (~0.5–2M personas)
#
# Requiere ggplot2 >= 3.4.0 (scale_linewidth_manual).

.LINEWIDTHS_POBLACION <- c("grande" = 1.2, "mediano" = 0.9, "chico" = 0.6)

#' Escala discreta de grosor de línea según tamaño poblacional
#' @param ... parámetros adicionales pasados a scale_linewidth_manual()
scale_linewidth_poblacion <- function(...) {
  scale_linewidth_manual(values = .LINEWIDTHS_POBLACION, ...)
}

# ── 7. FUNCIÓN DE EXPORTACIÓN ─────────────────────────────────────────────────

# Formatear trimestres YYYY_T# → #TYYYY en labels del eje X (estilo de la tesis, pedido de Germán
# 2026-07-04: 4T2016, nunca Q42016 ni 2016Q4). D-078: viven a nivel de archivo y no dentro de
# guardar_figura(), para que el .rds de cada figura no arrastre el marco de esa función (el gráfico
# original entero, por segunda vez).
.relabel_qtr <- function(x) {
  x <- gsub("(\\d{4})_T([1-4])", "\\2T\\1", x)   # 2016_T4 → 4T2016
  x <- gsub("(\\d{4})_Q([1-4])", "\\2T\\1", x)   # 2016_Q4 → 4T2016
  x <- gsub("(\\d{4})Q([1-4])", "\\2T\\1", x)    # 2016Q4 (dato ya formateado) → 4T2016
  x <- gsub("^T([1-4])_(\\d{4})$", "\\1T\\2", x)  # T4_2016 → 4T2016
  x
}
.componer_relabel_qtr <- function(fn, relabel = .relabel_qtr) {
  force(fn); force(relabel)
  function(x) relabel(fn(x))
}

# D-078: el objeto de una figura se guarda sin los entornos pesados que lo rodean. El runner corre cada
# script con source(local = new.env(...)) y su Rmd en otro entorno, así que un gráfico armado ahí arrastra
# entero el entorno del script (contratos y datos: unos 740 MB por figura en e08j). Cada entorno que no es
# un objeto ggproto y cuyos objetos propios pesan más de .UMBRAL_ENTORNO_RDS se guarda como una referencia,
# que leer_figura() resuelve como el entorno global; los chicos (el de pct_coma(1), el de
# .componer_relabel_qtr()) van enteros. Para dibujar el objeto en otra sesión hay que cargar antes
# config/parametros.R y lib/ de la tesis, donde viven las funciones de etiquetas.
.UMBRAL_ENTORNO_RDS <- 1e6   # HC documentado: bytes de los objetos propios de un entorno
.referencia_si_pesado <- function(e) {
  # D-081: R le pasa al refhook también los punteros externos y las referencias débiles (el .internal.selfref
  # de un data.table, en e09n y e10a), no solo entornos; esos se guardan como siempre
  if (!is.environment(e)) return(NULL)
  # Los marcos de funciones de paquetes (padre: un namespace) son maquinaria de ggplot: un ggproto clonado
  # adentro de uno (guides(size = "none") en e07e y e07j) busca a su padre ahí cuando se dibuja
  if (inherits(e, "ggproto") || isNamespace(parent.env(e))) return(NULL)
  tam <- tryCatch(sum(vapply(ls(e, all.names = TRUE),
                             function(n) as.numeric(object.size(get(n, envir = e))), numeric(1))),
                  error = function(err) 0)
  if (tam > .UMBRAL_ENTORNO_RDS) "entorno_omitido_D078" else NULL
}
guardar_rds_figura <- function(p, ruta_pdf) {
  saveRDS(p, sub("\\.pdf$", ".rds", ruta_pdf), refhook = .referencia_si_pesado)
}
leer_figura <- function(ruta) readRDS(ruta, refhook = function(x) globalenv())

#' Exportar figura a PDF vectorial para paper académico
#'
#' Comportamiento:
#'   1. Verifica que dir_destino existe (creado por parametros.R al inicio).
#'   2. Construye el nombre: <prefijo_carpeta>_<tipo>_<indice_02d>.pdf
#'      Ejemplo: DIR_FIGURAS_07E_GLM → "07e_lasso_reporte_GLM_coefplot_01.pdf"
#'   3. Elimina title y subtitle del plot (van en \caption{} de LaTeX).
#'      El plot original conserva su title para visualización en HTML.
#'   4. Exporta con cairo_pdf: vectorial, fuentes incrustadas, sin artefactos.
#'   5. Guarda el objeto impreso en un .rds con el mismo nombre, junto al PDF (D-078).
#'
#' @param p          Objeto ggplot (el title se conserva en el objeto original)
#' @param dir_destino Directorio de destino — usar variable DIR_FIGURAS_* de parametros.R
#' @param tipo       Tipo de gráfico (string sin espacios): "coefplot", "series", "roc", etc.
#' @param indice     Número de figura en el reporte (entero — se formatea como 01, 02, ...)
#' @param width      Ancho en pulgadas (default: ANCHO_FIG = 6)
#' @param height     Alto en pulgadas (default: ALTO_FIG = 3.7)
#' @return Ruta del archivo guardado (invisible)
#'
#' Tipos de gráfico estándar del proyecto:
#'   barras, hist, violin, scatter, pca,
#'   coefplot, lasso_path, roc, pr, cal,
#'   series, cobertura
guardar_figura <- function(p, dir_destino, tipo, indice,
                           width = ANCHO_FIG, height = ALTO_FIG) {

  # Verificar directorio (debe existir — creado por parametros.R)
  if (!dir.exists(dir_destino)) {
    stop(sprintf(
      paste0("guardar_figura(): directorio no encontrado:\n  %s\n",
             "  Verificar que DIR_FIGURAS_* esté definido en parametros.R",
             " y que parametros.R haya sido ejecutado."),
      dir_destino
    ))
  }

  # Construir nombre a partir del basename del directorio
  prefijo <- basename(dir_destino)
  nombre  <- sprintf("%s_%s_%02d.pdf", prefijo, tipo, as.integer(indice))
  ruta    <- file.path(dir_destino, nombre)

  # Versión para PDF: sin title ni subtitle (van en \caption{} de LaTeX)
  p_print <- p + labs(title = NULL, subtitle = NULL)

  # Trimestres del eje X en el formato de la tesis (.relabel_qtr, arriba)
  x_pos <- which(vapply(p_print$scales$scales,
                        function(s) "x" %in% s$aesthetics, logical(1)))
  if (length(x_pos) == 1 && inherits(p_print$scales$scales[[x_pos]], "ScaleDiscrete")) {
    old_fn <- p_print$scales$scales[[x_pos]]$labels
    if (is.function(old_fn)) {
      p_print$scales$scales[[x_pos]]$labels <- .componer_relabel_qtr(old_fn)
    } else {
      # NULL, waiver(), or anything else — replace with relabel function
      p_print$scales$scales[[x_pos]]$labels <- .relabel_qtr
    }
  } else if (length(x_pos) == 0) {
    # No explicit x scale — check if data implies discrete before adding
    # (avoid overriding continuous scales with scale_x_discrete)
    x_data <- tryCatch(layer_scales(p_print)$x, error = function(e) NULL)
    if (!is.null(x_data) && inherits(x_data, "ScaleDiscretePosition")) {
      p_print <- p_print + scale_x_discrete(labels = .relabel_qtr)
    }
  }

  ggsave(
    filename = ruta,
    plot     = p_print,
    device   = cairo_pdf,
    width    = width,
    height   = height,
    units    = "in"
  )
  # D-078: el objeto impreso, junto al PDF y con el mismo nombre, para que el paper lo traduzca y lo
  # vuelva a imprimir en inglés (formalidad_rev, CAPA_PRESENTACION §3.5)
  guardar_rds_figura(p_print, ruta)

  cat(sprintf("  ✔ figura exportada: %s\n", nombre))
  invisible(ruta)
}

# ── Fin ───────────────────────────────────────────────────────────────────────

cat("🎨 theme_paper.R cargado\n")
cat("   Modelos: GLM=", COL_GLM, " | LPM=", COL_LPM, " | SLS=", COL_SLS, "\n", sep = "")
