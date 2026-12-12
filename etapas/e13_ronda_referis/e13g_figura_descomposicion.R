# 🌟 e13g_figura_descomposicion.R 🌟 ####
# D-109 (Germán, 1/12/2026, en la sesión de Paper 16: «A: dibujar la serie»): la descomposición de la brecha entre
# la medida vieja y la serie publicada (regla del bloque, e13d$descomposicion$A), con el dibujo de
# e09i_descomposicion_gap_area_01 (área por trimestre, mismos colores y rótulos de componente). e09i descompone otra
# cosa, la «segunda vía» del cap. 8 (legado contra la retroprediccion pura con el τ de todos los ocupados); esta es
# la de la serie que se publica, donde la reclasificación es cero por construcción en el histórico y la serie es lo
# observado desde el rediseño. Se dibujan solo los componentes que no son nulos en ningún trimestre (lo decide el
# dato, no un supuesto), y el contrato deja los promedios que cita el texto.
#
# Etapa aparte y no dentro de e13d para no repetir las 25 filas de control de e13d al correrla sobre la salida de V9
# (D-084: etiquetas selladas, sin intentos superados). Lee solo el contrato de e13d.
#
# INPUTS:  DIR_CONTRATOS/e13d_contrato_regla_umbral.rds
# OUTPUTS: DIR_FIGURAS/e13g_figura_descomposicion/e13g_figura_descomposicion_area_01.{pdf,rds}
#          DIR_CONTRATOS/e13g_contrato_figura_descomposicion.rds
# TIEMPO ESTIMADO: segundos.

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

e13g_in  <- file.path(DIR_CONTRATOS, "e13d_contrato_regla_umbral.rds")
e13g_out <- file.path(DIR_CONTRATOS, "e13g_contrato_figura_descomposicion.rds")
e13g_dir <- file.path(DIR_FIGURAS, "e13g_figura_descomposicion")
dir.create(e13g_dir, showWarnings = FALSE, recursive = TRUE)
cat("e13g: figura de la descomposición de la brecha de la serie publicada (D-109)\n")

# ── 1. Datos ─────────────────────────────────────────────────────────────────────────────────────────────
hard_stop(file.exists(e13g_in), paste("e13g: falta el contrato de e13d:", e13g_in))
c13d <- readRDS(e13g_in)
d <- campo_contrato(c13d, "descomposicion", "e13d")$A
hard_stop(is.data.frame(d) && all(c("periodo_id", "brecha_pp", "reclasificacion_pp", "expansion_pp", "residuo_pp") %in% names(d)),
          "e13g: e13d$descomposicion$A no trae las columnas de la descomposición")
hard_stop(identical(sort(d$periodo_id), sort(TRIMESTRES_PANEL)) && !anyNA(d[, c("brecha_pp", "reclasificacion_pp", "expansion_pp", "residuo_pp")]),
          "e13g: la descomposición de e13d no cubre TRIMESTRES_PANEL o tiene faltantes")
d <- d[order(d$periodo_id), ]
# Identidad de la descomposición (la escribe e13d: residuo = brecha − reclasificación − expansión)
hard_stop(isTRUE(all.equal(d$brecha_pp, d$reclasificacion_pp + d$expansion_pp + d$residuo_pp)),
          "e13g: los componentes de e13d no suman la brecha")

# ── 2. Figura (el dibujo de e09i area_01: geom_area apilada, alpha 0,8, colores de e09i) ─────────────────
e13g_cmp <- c(expansion_pp       = "Expansión conceptual (bloque no asalariado)",
              reclasificacion_pp = "Reclasificación (asalariados)",
              residuo_pp         = "Residual")
e13g_col <- setNames(c(PAL_DESCRIPTIVO[1], PAL_DESCRIPTIVO[4], PAL_DESCRIPTIVO[5]), e13g_cmp)
# Un componente se dibuja si en algún trimestre se aparta de cero más que el error de redondeo de la suma
e13g_tol <- sqrt(.Machine$double.eps) * max(1, max(abs(d$brecha_pp)))
e13g_vis <- names(e13g_cmp)[vapply(names(e13g_cmp), function(k) max(abs(d[[k]])) > e13g_tol, logical(1))]
hard_stop(length(e13g_vis) >= 1, "e13g: ningún componente de la descomposición es distinto de cero")
fig_df <- do.call(rbind, lapply(e13g_vis, function(k)
  data.frame(periodo_id = d$periodo_id, componente = e13g_cmp[[k]], pp = d[[k]], stringsAsFactors = FALSE)))
fig_df$componente <- factor(fig_df$componente, levels = unname(e13g_cmp[e13g_vis]))
fig_df$fecha <- periodo_a_fecha(fig_df$periodo_id)
p <- ggplot(fig_df, aes(x = fecha, y = pp, fill = componente)) +
  geom_area(alpha = 0.8) +
  scale_fill_manual(values = e13g_col[levels(fig_df$componente)], name = NULL) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  labs(x = NULL, y = "Brecha (pp)") +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom")
e13g_ruta <- guardar_figura(p, e13g_dir, "area", 1L, width = ANCHO_CANON, height = 3.2)

# ── 3. Contrato ──────────────────────────────────────────────────────────────────────────────────────────
sin_p <- !(d$periodo_id %in% TRIMESTRES_PANDEMIA)
contrato_e13g <- list(
  script                = "e13g_figura_descomposicion.R",
  fecha                 = Sys.time(),
  decision              = "D-109",
  fuente                = "e13d$descomposicion$A (serie publicada, regla del bloque)",
  componentes_dibujados = unname(e13g_cmp[e13g_vis]),
  brecha_media_sin_pandemia_pp    = mean(d$brecha_pp[sin_p]),
  expansion_media_sin_pandemia_pp = mean(d$expansion_pp[sin_p]),
  reclasificacion_media_sin_pandemia_pp = mean(d$reclasificacion_pp[sin_p]),
  n_trim_sin_pandemia   = sum(sin_p),
  brecha_min_pp         = min(d$brecha_pp), brecha_min_trimestre = d$periodo_id[which.min(d$brecha_pp)],
  brecha_max_pp         = max(d$brecha_pp), brecha_max_trimestre = d$periodo_id[which.max(d$brecha_pp)],
  figura                = basename(e13g_ruta),
  datos                 = d[, c("periodo_id", "brecha_pp", "reclasificacion_pp", "expansion_pp", "residuo_pp")]
)
saveRDS(contrato_e13g, e13g_out)
cat(sprintf("e13g: componentes dibujados: %s | brecha media sin pandemia %.2f pp (%d trimestres) | contrato %s\n",
            paste(contrato_e13g$componentes_dibujados, collapse = ", "), contrato_e13g$brecha_media_sin_pandemia_pp,
            contrato_e13g$n_trim_sin_pandemia, basename(e13g_out)))
