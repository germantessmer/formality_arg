# ==============================================================================
# estilo_informe.R — lib/ de formality_doc
# Identidad visual del descriptivo del cap. 11 (etapa e11_argentina) — PALETA
# OFICIAL del Observatorio Económico Social (template institucional del OES).
# Origen: _estilo_informe.R del proyecto descriptivo de la tesis.
#
# Es el estilo MAESTRO theme_obs del cap. 11: las figuras de e11i ya son las
# canónicas de la tesis y NO se re-estilizan. Lo cargan SOLO los scripts de la
# etapa e11; el resto del repro usa lib/theme_paper.R + lib/formato_es.R.
# COLISIÓN CONTROLADA: periodo_a_fecha también existe en lib/formato_es.R con
# la MISMA fórmula (intercambiables); acá se conserva la del descriptivo.
#
# Regla "ObsGraf" (feedback del usuario): los gráficos van PELADOS — sin título,
# sin subtítulo, sin fuente y sin notas dentro de la imagen. El título, la fuente
# y las notas se escriben como texto del Word/Quarto. Acá solo se define la
# estética de la parte gráfica (ejes, leyenda, colores).
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

# ── Paleta institucional oficial ──────────────────────────────────────────────
OBS <- list(
  negro     = "#070707",
  azul_osc  = "#003F5E",  # banda header / serie principal
  azul      = "#3D6F92",  # azul medio identitario del Observatorio
  celeste   = "#8AB3C9",
  # Acento de la TESIS: verde medio (decisión de Germán 2026-07-04). El slot
  # conserva el nombre "magenta" para no tocar todos los usos aguas abajo, pero
  # el magenta institucional UNR (#A82582) NO se usa en este documento.
  magenta   = "#3A7D5C",  # verde medio acerado — acento (ex magenta UNR)
  # secundaria (contraste)
  azul_osc2 = "#193644",
  azul2     = "#526978",
  celeste2  = "#9BADB7",
  magenta2  = "#2C5F46",  # verde oscuro — variante del acento (ex magenta2)
  # tipográficos del modelo
  titulo    = "#012447",
  destacado = "#2D4C5E",
  caption   = "#5B6273",
  gris      = "#5B6273",
  tinta     = "#070707"
)

# Color por SERIE (estimada_hibrida = principal). Escalonado de luminancia
# para impresión B/N: azul_osc (~23) < verde (~45) < celeste (~68).
COLOR_SERIE <- c(
  estimada_hibrida = OBS$azul_osc,
  estimada_pura    = OBS$azul,
  oficial_condform = OBS$magenta,   # verde acento: la medida vieja que crea la brecha
  oficial_empleo   = OBS$celeste
)

# Etiqueta legible de cada serie
ETQ_SERIE <- c(
  estimada_hibrida = "Serie estimada híbrida (puenteada)",
  estimada_pura    = "Serie estimada pura",
  oficial_condform = "Medición por aportes (asalariados)",
  oficial_empleo   = "Medición oficial nueva"
)

# Formal / Informal
COLOR_FI <- c(Formal = OBS$azul_osc, Informal = OBS$magenta)

# Categoría ocupacional (cuentapropista = magenta, se resalta como más informal)
COLOR_CATOCUP <- c("Empleado" = OBS$azul, "Cuenta Propia" = OBS$magenta,
                   "Patrón" = OBS$celeste, "Familiar" = OBS$azul2)

# Trabajador × sector (zona gris discordante = magenta resaltado)
COLOR_FITZONA <- c(
  "Concordante formal"        = OBS$azul_osc,
  "Concordante informal"      = OBS$azul,
  "Zona gris (discordante)"   = OBS$magenta,
  "Hogares (serv. doméstico)" = OBS$celeste,
  "Sector no determinado"     = OBS$celeste2
)

# ── Theme base para gráficos PELADOS ──────────────────────────────────────────
theme_obs <- function(base_size = 13, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      plot.title    = element_blank(),   # título va como texto Word
      plot.subtitle = element_blank(),
      plot.caption  = element_blank(),   # fuente/notas van como texto Word
      # "EjeY"/"EjeX" (feedback Germán 2026-07-02): el título del eje no debe quedar
      # pegado a los valores; se separa con margen explícito.
      axis.title    = element_text(colour = OBS$gris, size = rel(0.9)),
      axis.title.y  = element_text(colour = OBS$gris, size = rel(0.9),
                                   margin = margin(r = 12)),
      axis.title.x  = element_text(colour = OBS$gris, size = rel(0.9),
                                   margin = margin(t = 10)),
      axis.text     = element_text(colour = OBS$tinta),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.4),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      legend.text      = element_text(size = rel(0.9), colour = OBS$tinta),
      strip.text       = element_text(face = "bold", colour = OBS$azul_osc, size = rel(0.95)),
      plot.margin      = margin(6, 10, 6, 6)
    )
}

# ── Formato de % en español (coma decimal). 0 se interpreta como entero. ───────
# Sobre formatC (no scales::label_percent): scales redondea "al par" y en valores
# exactos .x5 contradice a fmt_pct (58,85 -> gráfico 58,8 vs texto 58,9).
pct_es <- function(accuracy = 0.1) {
  if (is.numeric(accuracy) && length(accuracy) == 1 && accuracy <= 0) accuracy <- 1
  dec <- if (accuracy >= 1) 0 else max(0, ceiling(-log10(accuracy)))
  function(x) {
    out <- paste0(formatC(100 * x, format = "f", digits = dec, decimal.mark = ","), "%")
    out[is.na(x)] <- NA_character_
    out
  }
}
fmt_pct <- function(x, dec = 1) formatC(100 * x, format = "f", digits = dec, decimal.mark = ",")
fmt_pp  <- function(x, dec = 1) sprintf("%s%s", ifelse(x >= 0, "+", "−"),
                                        formatC(abs(100 * x), format = "f", digits = dec, decimal.mark = ","))
fmt_n   <- function(x) formatC(x, format = "d", big.mark = ".", decimal.mark = ",")

# ── Trimestres en español: "2025_T3" -> "3T2025"; rango -> "4T2016 a 3T2025" ──
per_es    <- function(p) paste0(substr(p, 7, 7), "T", substr(p, 1, 4))
per_rango <- function(a, b) paste0(per_es(a), " a ", per_es(b))
# periodo_id a fecha decimal (para eje temporal continuo)
periodo_a_fecha <- function(p) as.numeric(substr(p, 1, 4)) + (as.numeric(substr(p, 7, 7)) - 1) / 4

# ── Texto de fuente estándar (se escribe como texto Word, NO dentro del gráfico)
FUENTE_OBS <- "Fuente: Observatorio Económico Social | UNR, en base a INDEC-EPH (serie estimada, modelo GLM4T)."

# ── Banda de pandemia (se dibuja en el área del gráfico; la aclaración va como nota Word)
PANDEMIA <- list(ini = periodo_a_fecha("2020_T1"), fin = periodo_a_fecha("2020_T4"))
annot_pandemia <- function() {
  annotate("rect", xmin = PANDEMIA$ini, xmax = PANDEMIA$fin,
           ymin = -Inf, ymax = Inf, fill = OBS$gris, alpha = 0.10)
}

# ── Aglomerados → región EPH (para el panel; capa3 no trae region) ────────────
REGION_AGLO <- c(
  "Ciudad de BsAs" = "GBA", "Partidos del GBA" = "GBA",
  "Gran La Plata" = "Pampeana", "Bahía Blanca - Cerri" = "Pampeana",
  "Gran Rosario" = "Pampeana", "Gran Santa Fe" = "Pampeana", "Gran Santa Fé" = "Pampeana",
  "Gran Paraná" = "Pampeana", "Mar del Plata - Batán" = "Pampeana",
  "Gran Córdoba" = "Pampeana", "Río Cuarto" = "Pampeana",
  "Concordia" = "Pampeana", "San Nicolás - Villa Constitución" = "Pampeana",
  "Santa Rosa" = "Pampeana",
  "Gran Tucumán - T. Viejo" = "NOA", "Gran Catamarca" = "NOA",
  "Salta" = "NOA", "La Rioja" = "NOA", "Jujuy - Palpalá" = "NOA",
  "S.del Estero - La Banda" = "NOA",
  "Gran Resistencia" = "NEA", "Corrientes" = "NEA",
  "Posadas" = "NEA", "Formosa" = "NEA",
  "Gran Mendoza" = "Cuyo", "Gran San Juan" = "Cuyo",
  "San Luis - El Chorrillo" = "Cuyo",
  "Neuquén - Plottier" = "Patagonia", "Cdro. Rivadavia - R.Tilly" = "Patagonia",
  "Rawson - Trelew" = "Patagonia", "Río Gallegos" = "Patagonia",
  "Ushuaia - Río Grande" = "Patagonia", "Viedma - Carmen de Patagones" = "Patagonia"
)
ORDEN_REGION <- c("GBA", "Pampeana", "NOA", "NEA", "Cuyo", "Patagonia")
region_de <- function(aglo) unname(REGION_AGLO[aglo])
