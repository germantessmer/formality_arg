# ==============================================================================
# formato_es.R — helpers del estándar canónico de figuras (formality_doc)
# ==============================================================================
# Origen: encabezado de pipeline/10_redibujar_figuras_v.R del proyecto original.
# En el repro la estética canónica vive DENTRO de los scripts de etapa (D-019);
# estos helpers centralizan el formato en español y las constantes del estándar
# (docs/CONVENCIONES_GRAFICAS.md del proyecto original):
#   - lienzo 6,6 in de ancho + theme_paper(13)
#   - decimal con coma, miles con punto
#   - etiquetas discretas de trimestre en vertical
#   - bandas gris/celeste (nunca naranja), gradiente de la paleta única
# Se carga vía funciones_comunes.R, después de theme_paper.R.
# ==============================================================================

# ── Constantes del estándar canónico ─────────────────────────────────────────
ANCHO_CANON     <- 6.6   # ancho de lienzo canónico (in) — figs. de la tesis
BASE_SIZE_CANON <- 13    # base_size canónico (equivalente theme_obs 13, Fig. 1.1)
ANCHO_CANON_MEDIO     <- 6.0  # lienzo canónico a media página
BASE_SIZE_CANON_MEDIO <- 11   # base_size a media página
ANIOS_BREAKS <- 2017:2025     # breaks estándar de ejes temporales en años

# bandas estándar: gris = pandemia, celeste = ventana de entrenamiento
COL_BANDA_GRIS    <- "#5B6273"
COL_BANDA_CELESTE <- "#8AB3C9"

# gradiente continuo de la paleta (celeste → azul oscuro) para escalas de valor
PAL_GRAD <- c("#C9D9E3", "#8AB3C9", "#3D6F92", "#003F5E")

# divergente de la paleta: verde (negativo) → casi blanco → azul (positivo)
PAL_COR <- c("#2C5F46", "#3A7D5C", "#F4F6F5", "#3D6F92", "#003F5E")

# ── Formato numérico en español ──────────────────────────────────────────────
pct_coma <- function(dec = 1) function(x)
  paste0(formatC(100 * x, format = "f", digits = dec, decimal.mark = ","), "%")

pct_coma_abs <- function(dec = 0) function(x)          # para valores ya en %
  paste0(formatC(x, format = "f", digits = dec, decimal.mark = ","), "%")

miles <- function(x) formatC(x, format = "d", big.mark = ".", decimal.mark = ",")

num_coma <- function(x, dec = 1) formatC(x, format = "f", digits = dec, decimal.mark = ",")

# variante curried para labels de escalas: scale_y_continuous(labels = lbl_coma(2))
lbl_coma <- function(dec = 1) function(x) num_coma(x, dec)

# ── Ejes ─────────────────────────────────────────────────────────────────────
# trimestre "2016_T4" → posición decimal en años continuos (ejes temporales largos)
periodo_a_fecha <- function(p)
  as.numeric(substr(p, 1, 4)) + (as.numeric(substr(p, 7, 7)) - 1) / 4

# trimestre "2016_T4" → notación de la tesis "4T2016" (D-012)
per_corto <- function(p) sub("(\\d{4})_T([1-4])", "\\2T\\1", p)

# etiquetas verticales para ejes discretos de trimestre
eje_x_vertical <- function(size = 8)
  ggplot2::theme(axis.text.x = ggplot2::element_text(
    angle = 90, vjust = 0.5, hjust = 1, size = size))

# ── Bandas estándar (lenguaje visual de la tesis) ────────────────────────────
# banda celeste = tramo con formalidad oficial observada (cuestionario rediseñado).
# D-098 (fase 1): arranca en PRIMER_TRIMESTRE_REDISENO (config/parametros.R; 4T2023 con el vintage
# D-098, 4T2024 con el D-087). El argumento por defecto es perezoso: se evalúa al llamar, con
# parametros.R ya cargado.
banda_observada <- function(desde = periodo_a_fecha(PRIMER_TRIMESTRE_REDISENO), hasta = Inf)
  ggplot2::annotate("rect", xmin = desde, xmax = hasta, ymin = -Inf, ymax = Inf,
                    fill = COL_BANDA_CELESTE, alpha = 0.12)
# banda gris = pandemia
banda_pandemia <- function()
  ggplot2::annotate("rect", xmin = periodo_a_fecha("2020_T1"),
                    xmax = periodo_a_fecha("2021_T2") + 0.25,
                    ymin = -Inf, ymax = Inf,
                    fill = COL_BANDA_GRIS, alpha = 0.10)
