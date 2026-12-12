# 🌟 e13m_figura_proxy_maurizio.R 🌟 ####
# D-121 (diseño aprobado por Germán el 9/12/2026, D-119: «El gráfico está ok»): figura del cap. 11 con la serie
# estimada de los independientes, la misma población clasificada con el criterio productivo de Maurizio y Monsalvo
# (2021) y la formalidad observada desde el rediseño, en tres paneles (independientes, patrones, cuentapropistas).
# El rótulo es «Criterio productivo», como el productive criterion del paper (JAEsubmission l. 573): la leyenda no
# lleva nombre propio; la cita va en el texto.
#
# Etapa aparte y no dentro de e13l, como e13g respecto de e13d: e13l carga los paneles de e08b y e05c y deja sus
# filas de control; la figura solo necesita el contrato. Lee solo PATH_E13L_CONTRATO.
#
# OBJETIVO: dibujar la figura y dejar en su contrato los datos dibujados.
# INPUTS:   PATH_E13L_CONTRATO (e13l$serie, e13l$trimestres)
# OUTPUTS:  DIR_FIGURAS_E13M/e13m_figura_proxy_maurizio_series_01.{pdf,rds}
#           PATH_E13M_CONTRATO
# TIEMPO ESTIMADO: segundos.

t_inicio <- proc.time()
suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

dir.create(DIR_FIGURAS_E13M, showWarnings = FALSE, recursive = TRUE)
cat("e13m: figura de la serie contra el criterio productivo (D-121)\n")

# ── 1. Datos ─────────────────────────────────────────────────────────────────────────────────────────────
hard_stop(file.exists(PATH_E13L_CONTRATO), paste("e13m: falta el contrato de e13l:", PATH_E13L_CONTRATO))
c13l <- readRDS(PATH_E13L_CONTRATO)
d <- campo_contrato(c13l, "serie", "e13l")
hard_stop(is.data.frame(d) && all(c("grupo", "periodo_id", "serie", "proxy", "observada") %in% names(d)),
          "e13m: e13l$serie no trae grupo, periodo_id, serie, proxy y observada")
hard_stop(all(E13M_GRUPOS %in% d$grupo), "e13m: e13l$serie no trae todos los grupos de E13M_GRUPOS")
d <- d[d$grupo %in% E13M_GRUPOS, ]
for (g in E13M_GRUPOS) {
  dg <- d[d$grupo == g, ]
  hard_stop(identical(sort(dg$periodo_id), sort(TRIMESTRES_PANEL)) && !anyNA(dg$serie) && !anyNA(dg$proxy),
            paste("e13m: la serie o el criterio de", g, "no cubre TRIMESTRES_PANEL o tiene faltantes"))
}
d <- d[order(match(d$grupo, E13M_GRUPOS), d$periodo_id), ]
d$fecha <- periodo_a_fecha(d$periodo_id)
d$panel <- factor(d$grupo, levels = E13M_GRUPOS,
                  labels = c("(a) Independientes", "(b) Patrones", "(c) Cuentapropistas"))   # HC documentado: rótulos de panel de la figura

# ── 2. Figura (maqueta aprobada; estilo de e13d_regla_umbral_series_01: canon D-019, docs/PALETA_TESIS.md) ──
# Serie titular azul oscuro; criterio alternativo gris azulado en raya (como la regla de todos los ocupados de e13d);
# observada celeste con línea y puntos (como la medición oficial nueva de las figs. 1.1 y de e13d).
e13m_etq <- c(serie = "Serie estimada (híbrida)", proxy = "Criterio productivo",
              observada = "Observada (EPH rediseñada)")   # HC documentado: rótulos de leyenda (D-119, D-121)
e13m_col <- c(serie = COL_GLM, proxy = PAL_DESCRIPTIVO[4], observada = COL_GLM_CLARO)
e13m_lty <- c(serie = "solid", proxy = "dashed", observada = "solid")
obs <- d[!is.na(d$observada), ]
fig_df <- rbind(data.frame(panel = d$panel,   fecha = d$fecha,   medida = "serie",     valor = d$serie),
                data.frame(panel = d$panel,   fecha = d$fecha,   medida = "proxy",     valor = d$proxy),
                data.frame(panel = obs$panel, fecha = obs$fecha, medida = "observada", valor = obs$observada))
fig_df$medida <- factor(fig_df$medida, levels = names(e13m_etq))   # orden de dibujo: la observada encima, como en e13d
p <- ggplot(fig_df, aes(x = fecha, y = valor, colour = medida, linetype = medida, group = medida)) +
  banda_pandemia() +
  banda_observada() +
  geom_line(linewidth = 0.9) +
  geom_point(data = fig_df[fig_df$medida == "observada", ], size = 1.2, show.legend = FALSE) +
  facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = e13m_col, labels = e13m_etq, breaks = names(e13m_etq)) +
  scale_linetype_manual(values = e13m_lty, labels = e13m_etq, breaks = names(e13m_etq)) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  labs(x = NULL, y = "Tasa de formalidad", colour = NULL, linetype = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom", strip.text = element_text(hjust = 0, face = "plain")) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
e13m_ruta <- guardar_figura(p, DIR_FIGURAS_E13M, "series", 1L, width = ANCHO_CANON, height = 8.6)   # HC documentado: alto de tres paneles apilados

# ── 3. Contrato ──────────────────────────────────────────────────────────────────────────────────────────
contrato_e13m <- list(
  script    = "e13m_figura_proxy_maurizio.R",
  fecha     = Sys.time(),
  decision  = "D-121 (diseño: D-119)",
  fuente    = "e13l$serie (serie publicada, criterio productivo y observada por categoría)",
  grupos    = E13M_GRUPOS,
  rotulos   = e13m_etq,
  n_trimestres = length(TRIMESTRES_PANEL),
  figura    = basename(e13m_ruta),
  datos     = d[, c("grupo", "periodo_id", "serie", "proxy", "observada")]
)
saveRDS(contrato_e13m, PATH_E13M_CONTRATO)

# ── Checklist ────────────────────────────────────────────────────────────────────────────────────────────
for (f in c(e13m_ruta, sub("\\.pdf$", ".rds", e13m_ruta), PATH_E13M_CONTRATO))
  cat(sprintf("   [%s] %s\n", if (file.exists(f)) "✅" else "❌", basename(f)))
rm(fig_df, obs, d, c13l); invisible(gc())
cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
