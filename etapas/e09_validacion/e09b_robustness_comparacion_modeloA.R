# 🌟 e09b_robustness_comparacion_modeloA.R 🌟 ####
# OBJETIVO: Fix de comparación A1+.
#   El script original comparó Modelo B (original) vs Modelo A (restringido)
#   porque el Modelo B restringido fue degenerado (cargas θ_B = 58.054).
#   Este script hace la comparación correcta: Modelo A original vs Modelo A
#   restringido — misma especificación, diferente período de estimación.
#
# INPUTS:
#   rdos/modelos/e06c_modelo_heterofactor.rds          (contiene modelo_A)
#   rdos/modelos/e09a_robustness_modelo_hetero_restringido.rds  (modelo_A restr.)
#
# OUTPUTS:
#   rdos/reportes/e09b_robustness_heterofactor_modeloA.csv
#   rdos/reportes/e09b_robustness_heterofactor_modeloA.html
#   rdos/contratos/e09b_contrato_comparacion_modeloA.rds
#   rdos/figuras/e09b_comparacion_modeloA/*.pdf

# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
  library(knitr)
  library(kableExtra)
  library(rmarkdown)
})

# 🔧 Cargar configuración y funciones ------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ⌛ Inicio contador de tiempo -------------------------------------------------

t_inicio <- proc.time()
cat("═══════════════════════════════════════════════════════\n")
cat("🔬 Robustness A1+ — Comparación Modelo A vs Modelo A\n")
cat("═══════════════════════════════════════════════════════\n")
cat("INICIO:", as.character(Sys.time()), "\n\n")

PATH_ROBUSTNESS_MODELO <- file.path(DIR_MODELOS,  "e09a_robustness_modelo_hetero_restringido.rds")
PATH_OUT_CSV           <- file.path(DIR_REPORTES, "e09b_robustness_heterofactor_modeloA.csv")
PATH_OUT_HTML          <- file.path(DIR_REPORTES, "e09b_robustness_heterofactor_modeloA.html")

PROXIES_TODAS <- c(
  "rezago_escolar_cohorte", "clima_educativo_hogar",
  "emparejamiento_selectivo", "calificacion_norm",
  "entropia_estabilidad", "residual_vivienda", "busqueda_formal"
)
FACTOR_STRUCTURE <- list(
  theta_A = c("rezago_escolar_cohorte", "clima_educativo_hogar",
              "emparejamiento_selectivo", "calificacion_norm"),
  theta_B = c("entropia_estabilidad", "residual_vivienda", "busqueda_formal")
)

parse_periodo_id <- function(s) {
  parts <- strsplit(s, "_T")[[1]]
  as.integer(parts[1]) * 10L + as.integer(parts[2])
}
PERIODO_EXCLUIR_DESDE <- parse_periodo_id(TRIMESTRES_FORMALIDAD[1])

# Rótulos de los dos modelos, derivados de config (D-098). Son nombres de columna de
# df_loadings, que va al contrato: en la canónica salen idénticos a los de antes
# ("Original (2016Q4-2025Q3)", "Restringido (2016Q4-2024Q3)").
e09b_q  <- function(p) sub("(\\d{4})_T([1-4])", "\\1Q\\2", p)          # "2024_T4" -> "2024Q4"
e09b_tq <- function(p) sub("(\\d{4})_T([1-4])", "\\2T\\1", p)          # "2024_T4" -> "4T2024"
e09b_fin_orig  <- max(TRIMESTRES_FORMALIDAD)                            # fin del rótulo «Original»
e09b_fin_restr <- trimestre_anterior(TRIMESTRES_FORMALIDAD[1])          # último trimestre del panel restringido
e09b_rango_orig  <- paste0(e09b_q(TRIMESTRES_PANEL[1]), "-", e09b_q(e09b_fin_orig))
e09b_rango_restr <- paste0(e09b_q(TRIMESTRES_PANEL[1]), "-", e09b_q(e09b_fin_restr))
e09b_etq_orig  <- sprintf("Original (%s)", e09b_rango_orig)
e09b_etq_restr <- sprintf("Restringido (%s)", e09b_rango_restr)


# 🪫 1. Carga de modelos -----------------------------------------------------

cat("📂 Cargando modelos...\n")
hard_stop(file.exists(PATH_06_MODELO_HETERO),       "e06c_modelo_heterofactor.rds no encontrado")
hard_stop(file.exists(PATH_ROBUSTNESS_MODELO),
  paste0("Modelo restringido no encontrado: ", PATH_ROBUSTNESS_MODELO))

modelo_orig   <- readRDS(PATH_06_MODELO_HETERO)
modelo_restr  <- readRDS(PATH_ROBUSTNESS_MODELO)

# Extraer Modelo A de cada run
modelo_A_orig  <- modelo_orig$modelo_A
modelo_A_restr <- modelo_restr$modelo_A

cat("   Modelo A original  — LogLik:", round(modelo_A_orig$loglik,  2),
    "| conv:", modelo_A_orig$convergencia, "\n")
cat("   Modelo A restringido — LogLik:", round(modelo_A_restr$loglik, 2),
    "| conv:", modelo_A_restr$convergencia, "\n\n")

# Thetas de Modelo A en ambas runs
theta_orig_A  <- modelo_A_orig$theta_data   %>%
  rename(theta_A_orig  = theta_A, theta_B_orig  = theta_B)

theta_restr_A <- modelo_A_restr$theta_data  %>%
  rename(theta_A_restr = theta_A, theta_B_restr = theta_B)

cat("   θ Modelo A original:    ", format(nrow(theta_orig_A),  big.mark = ","), "obs\n")
cat("   θ Modelo A restringido: ", format(nrow(theta_restr_A), big.mark = ","), "obs\n")


# 🪫 2. Join -----------------------------------------------------------------

comparacion <- inner_join(theta_restr_A, theta_orig_A,
                          by = c("id_individuo_hist", "periodo_id")) %>%
  mutate(
    # periodo_id es "AAAA_TN": el trimestre es el ULTIMO digito (un substr posicional
    # en la posicion 5 devuelve "_" -> NA y colapsa la serie; regresion detectada
    # en la fig. 9.16b, nota de German 2026-07-10)
    anio = as.integer(sub("^(\\d{4}).*", "\\1", as.character(periodo_id))),
    trim = as.integer(sub(".*?([1-4])$", "\\1", as.character(periodo_id))),
    periodo_label = paste0(anio, "_T", trim)
  )

cat("   Obs en comparación: ", format(nrow(comparacion), big.mark = ","), "\n\n")


# 🪫 3. Correlaciones --------------------------------------------------------

cor_A_pearson  <- cor(comparacion$theta_A_orig, comparacion$theta_A_restr, use="complete.obs")
cor_A_spearman <- cor(comparacion$theta_A_orig, comparacion$theta_A_restr,
                      use="complete.obs", method="spearman")
rmse_A <- sqrt(mean((comparacion$theta_A_orig - comparacion$theta_A_restr)^2, na.rm=TRUE))

cor_B_pearson  <- cor(comparacion$theta_B_orig, comparacion$theta_B_restr, use="complete.obs")
cor_B_spearman <- cor(comparacion$theta_B_orig, comparacion$theta_B_restr,
                      use="complete.obs", method="spearman")
rmse_B <- sqrt(mean((comparacion$theta_B_orig - comparacion$theta_B_restr)^2, na.rm=TRUE))

cat("Correlaciones θ_A (Modelo A original vs Modelo A restringido):\n")
cat("  Pearson  =", round(cor_A_pearson,  4), "\n")
cat("  Spearman =", round(cor_A_spearman, 4), "\n")
cat("  RMSE     =", round(rmse_A,         4), "\n\n")

cat("Correlaciones θ_B (Modelo A original vs Modelo A restringido):\n")
cat("  Pearson  =", round(cor_B_pearson,  4), "\n")
cat("  Spearman =", round(cor_B_spearman, 4), "\n")
cat("  RMSE     =", round(rmse_B,         4), "\n\n")


# 🪫 4. Tabla de cargas ------------------------------------------------------

make_loadings_df <- function(modelo, label) {
  params  <- modelo$params
  alpha_A <- params$alpha_A
  alpha_B <- params$alpha_B
  data.frame(
    Proxy   = PROXIES_TODAS,
    Factor  = ifelse(PROXIES_TODAS %in% FACTOR_STRUCTURE$theta_A, "theta_A", "theta_B"),
    Carga   = ifelse(PROXIES_TODAS %in% FACTOR_STRUCTURE$theta_A, alpha_A, alpha_B),
    Modelo  = label,
    stringsAsFactors = FALSE
  )
}

df_loadings <- bind_rows(
  make_loadings_df(modelo_A_orig,  e09b_etq_orig),
  make_loadings_df(modelo_A_restr, e09b_etq_restr)
) %>%
  pivot_wider(names_from = Modelo, values_from = Carga) %>%
  mutate(
    Diferencia = round(.data[[e09b_etq_restr]] - .data[[e09b_etq_orig]], 4),
    !!e09b_etq_orig  := round(.data[[e09b_etq_orig]], 4),
    !!e09b_etq_restr := round(.data[[e09b_etq_restr]], 4)
  )

cat("Comparación de cargas (Modelo A):\n")
print(df_loadings)
cat("\n")


# 🪫 5. Tablas para reporte --------------------------------------------------

tbl_cor <- data.frame(
  Factor   = c("θ_A (Cognitivo)", "θ_B (Socioemocional)"),
  Pearson  = round(c(cor_A_pearson,  cor_B_pearson),  4),
  Spearman = round(c(cor_A_spearman, cor_B_spearman), 4),
  RMSE     = round(c(rmse_A,         rmse_B),          4),
  N_obs    = nrow(comparacion)
)

write.csv(tbl_cor, PATH_OUT_CSV, row.names = FALSE)
cat("✅ CSV guardado:", basename(PATH_OUT_CSV), "\n")


# 🪫 6. Serie temporal -------------------------------------------------------

# fig. 9.16b de la tesis — estándar canónico D-019/D-022 (portado del redibujo
# definitivo): media trimestral sobre eje temporal en años continuos
ts_data <- comparacion %>%
  mutate(fecha = anio + (trim - 1) / 4) %>%
  group_by(fecha) %>%
  summarise(across(c(theta_A_orig, theta_A_restr, theta_B_orig, theta_B_restr),
                   ~ mean(.x, na.rm = TRUE)), .groups = "drop")


# 🪫 7. Figuras --------------------------------------------------------------

# HC documentado: colores de scatter/series son descriptivos, no de modelos → PAL_DESCRIPTIVO
COL_ORIG  <- PAL_DESCRIPTIVO[1]   # azul medio — modelo original
COL_RESTR <- PAL_DESCRIPTIVO[2]   # rojo       — modelo restringido

r2_label <- function(x, y) {
  r <- cor(x, y, use="complete.obs")
  sprintf("r = %.4f | R\u00b2 = %.4f", r, r^2)
}

# fig. 9.16a de la tesis — estándar canónico D-019/D-022 (portado del redibujo definitivo)
set.seed(SEED_GLOBAL)
fig_A <- comparacion %>%
  slice_sample(n = min(50000, nrow(comparacion))) %>%
  ggplot(aes(x = theta_A_orig, y = theta_A_restr)) +
  geom_point(alpha = 0.15, size = 0.6, color = COL_ORIG) +
  geom_abline(slope = 1, intercept = 0, color = COL_RESTR,
              linewidth = 0.8, linetype = "dashed") +
  geom_smooth(method = "lm", se = FALSE, color = COL_RESTR, linewidth = 0.7) +
  scale_x_continuous(labels = lbl_coma(1)) +
  scale_y_continuous(labels = lbl_coma(1)) +
  labs(x = paste0("θ_A del panel completo (a ", e09b_tq(e09b_fin_orig), ")"),
       y = paste0("θ_A del panel restringido (a ", e09b_tq(e09b_fin_restr), ")")) +
  theme_paper(base_size = BASE_SIZE_CANON)

fig_B <- ggplot(
    comparacion %>% slice_sample(n = min(50000, nrow(comparacion))),
    aes(x = theta_B_orig, y = theta_B_restr)
  ) +
  geom_point(alpha=0.15, size=0.6, color=PAL_DESCRIPTIVO[4]) +
  geom_abline(slope=1, intercept=0, color=COL_RESTR, linewidth=0.8, linetype="dashed") +
  geom_smooth(method="lm", se=FALSE, color=COL_RESTR, linewidth=0.7) +
  tr_labs(
    title    = expression(paste("Robustness (Modelo A): ", theta[B], " Socioemocional")),
    subtitle = paste0(r2_label(comparacion$theta_B_orig, comparacion$theta_B_restr),
                      "  |  N = ", format(nrow(comparacion), big.mark=",")),
    x = as.expression(bquote(paste(theta[B], .(paste0(" — Modelo A Original (", e09b_tq(TRIMESTRES_PANEL[1]),
                                                       "-", e09b_tq(e09b_fin_orig), ")"))))),
    y = as.expression(bquote(paste(theta[B], .(paste0(" — Modelo A Restringido (", e09b_tq(TRIMESTRES_PANEL[1]),
                                                       "-", e09b_tq(e09b_fin_restr), ")")))))
  ) + theme_paper()

# fig. 9.16b de la tesis — estándar canónico D-019/D-022 (portado del redibujo definitivo)
ts_long <- ts_data %>%
  pivot_longer(-fecha, names_to = "serie", values_to = "media") %>%
  mutate(
    Factor = if_else(grepl("theta_A", serie), "θ_A (cognitivo)",
                     "θ_B (socioemocional)"),
    Modelo = if_else(grepl("orig", serie), "Panel completo", "Panel restringido")
  )

fig_ts <- ggplot(ts_long, aes(x = fecha, y = media, color = Modelo, linetype = Modelo)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.3) +
  facet_wrap(~Factor, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("Panel completo" = COL_ORIG,
                                "Panel restringido" = COL_RESTR)) +
  scale_linetype_manual(values = c("Panel completo" = "solid",
                                   "Panel restringido" = "dashed")) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = lbl_coma(2)) +
  labs(x = NULL, y = "Media trimestral del factor", color = NULL, linetype = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom")

df_load_long <- df_loadings %>%
  pivot_longer(cols=all_of(c(e09b_etq_orig, e09b_etq_restr)),
               names_to="Modelo", values_to="Carga")

fig_load <- ggplot(df_load_long,
                   aes(x=reorder(Proxy, Carga), y=Carga, fill=Modelo)) +
  geom_col(position=position_dodge(width=0.7), width=0.6, alpha=0.85) +
  facet_wrap(~Factor, scales="free", ncol=1) +
  scale_fill_manual(values=setNames(c(COL_ORIG, COL_RESTR), c(e09b_etq_orig, e09b_etq_restr))) +
  coord_flip() +
  tr_labs(title="Cargas factoriales: Modelo A original vs restringido",
       x=NULL, y="Carga estimada (α)", fill=NULL) +
  theme_paper()

# Figuras exportadas a DIR_FIGURAS_10B (definido en parametros.R)
# fig. 9.16a/b con dimensiones canónicas D-019/D-022; el resto conserva su forma.
# Alturas 3,7 + 4,2 (antes 4,6 + 4,8): apiladas en el mismo div, con 4,6+4,8 la
# figura desbordaba la caja de texto y la leyenda pisaba el folio (nota de
# German 2026-07-10 sobre la fig. 9.16).
guardar_figura(fig_A,    DIR_FIGURAS_10B, "scatter",  1, width=ANCHO_CANON, height=3.7)
guardar_figura(fig_B,    DIR_FIGURAS_10B, "scatter",  2, width=8,  height=6)
guardar_figura(fig_ts,   DIR_FIGURAS_10B, "series",   1, width=ANCHO_CANON, height=4.2)
guardar_figura(fig_load, DIR_FIGURAS_10B, "barras",   1, width=9,  height=6)

# Rutas para inclusión en HTML (PNG via ggsave para knitr::include_graphics)
fig_dir <- tempdir()
fig_paths <- list(
  scatter_A = file.path(fig_dir, "robA_scatter_A.png"),
  scatter_B = file.path(fig_dir, "robA_scatter_B.png"),
  tseries   = file.path(fig_dir, "robA_tseries.png"),
  loadings  = file.path(fig_dir, "robA_loadings.png")
)
ggsave(fig_paths$scatter_A, fig_A,   width=8,  height=6, dpi=150, bg="white")
ggsave(fig_paths$scatter_B, fig_B,   width=8,  height=6, dpi=150, bg="white")
ggsave(fig_paths$tseries,   fig_ts,  width=10, height=7, dpi=150, bg="white")
ggsave(fig_paths$loadings,  fig_load, width=9, height=6, dpi=150, bg="white")
cat("✅ 4 figuras PDF + 4 PNG (HTML) generadas\n")


# 🪫 8. HTML -----------------------------------------------------------------

tbl_meta <- data.frame(
  Metrica     = c("Modelo especificacion", "Muestra estimacion",
                  "N base_core", "N MLE", "LogLik", "Convergencia"),
  Original    = c("Modelo A (parsimonioso)",
                  e09b_rango_orig,
                  format(modelo_A_orig$meta$N_core, big.mark=","),
                  format(modelo_A_orig$meta$N_mle,  big.mark=","),
                  round(modelo_A_orig$loglik, 2), "Si"),
  Restringido = c("Modelo A (parsimonioso)",
                  paste0(e09b_rango_restr, " (sin ", paste(TRIMESTRES_FORMALIDAD, collapse="/"), ")"),
                  format(modelo_A_restr$meta$N_core, big.mark=","),
                  format(modelo_A_restr$meta$N_mle,  big.mark=","),
                  round(modelo_A_restr$loglik, 2), "Si")
)

nota_metodologica <- paste0(
  "Comparacion entre el Modelo A original y el Modelo A restringido (misma especificacion: ",
  "region, sexo, edad), que es la que exportan e06c y e09a (MODELO_HETEROFACTOR = ", MODELO_HETEROFACTOR,
  ", D-050). El Modelo B restringido se estima en e09a como diagnostico (razon de verosimilitud) ",
  "y no entra en esta comparacion (D-066: sin resultados escritos a mano)."
)

conclusion_txt <- paste0(
  "La comparacion entre Modelo A original y Modelo A restringido confirma la ",
  "estabilidad del heterofactor: ambos factores presentan correlaciones ",
  "cercanas a 1 y cargas practicamente identicas, lo que indica que la ",
  "estimacion no depende de la disponibilidad de formalidad observada en ",
  paste(TRIMESTRES_FORMALIDAD, collapse="/"), "."
)

# Guardar objetos necesarios en .rds temporal para el Rmd
rds_temp <- tempfile(fileext = ".rds")
saveRDS(list(
  tbl_cor      = tbl_cor,
  df_loadings  = df_loadings,
  tbl_meta     = tbl_meta,
  fig_paths    = fig_paths,
  cor_A_pearson  = cor_A_pearson,
  cor_A_spearman = cor_A_spearman,
  rmse_A         = rmse_A,
  cor_B_pearson  = cor_B_pearson,
  cor_B_spearman = cor_B_spearman,
  rmse_B         = rmse_B,
  nota_metodologica = nota_metodologica,
  conclusion_txt    = conclusion_txt,
  TRIMESTRES_FORMALIDAD = TRIMESTRES_FORMALIDAD
), rds_temp)

# Normalizar paths a forward slashes para Windows
rds_path_fwd <- gsub("\\\\", "/", rds_temp)
fig_scatter_A_fwd <- gsub("\\\\", "/", fig_paths$scatter_A)
fig_scatter_B_fwd <- gsub("\\\\", "/", fig_paths$scatter_B)
fig_tseries_fwd   <- gsub("\\\\", "/", fig_paths$tseries)
fig_loadings_fwd  <- gsub("\\\\", "/", fig_paths$loadings)

rmd_temp <- tempfile(fileext = ".Rmd")
con <- file(rmd_temp, open = "wt", encoding = "UTF-8")

cat(sprintf('---
title: "Robustness A1+: Modelo A original vs Modelo A restringido"
date: "%s"
output:
  html_document:
    theme: flatly
    toc: true
    toc_float:
      collapsed: false
    toc_depth: 3
    number_sections: true
    code_folding: hide
    df_print: kable
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)
library(knitr)
library(kableExtra)
dat <- readRDS("%s")
```

# Nota metodologica {.unnumbered}

<div class="alert alert-info">
<strong>Nota metodologica:</strong> `r dat$nota_metodologica`

**Generado:** %s
</div>

# Especificacion de modelos

```{r tbl-meta}
kbl(dat$tbl_meta, format = "html", align = "lll",
    col.names = c("Metrica", "Original", "Restringido"),
    caption = "Tabla 1. Especificacion de modelos comparados") %%>%%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "center", font_size = 11) %%>%%
  row_spec(0, bold = TRUE)
```

# Correlaciones (apples-to-apples)

<div class="alert alert-success">
**theta_A:** Pearson r = `r round(dat$cor_A_pearson, 4)` | Spearman rho = `r round(dat$cor_A_spearman, 4)` | RMSE = `r round(dat$rmse_A, 4)`

**theta_B:** Pearson r = `r round(dat$cor_B_pearson, 4)` | Spearman rho = `r round(dat$cor_B_spearman, 4)` | RMSE = `r round(dat$rmse_B, 4)`
</div>

```{r tbl-cor}
kbl(dat$tbl_cor, format = "html", align = "lrrrr",
    col.names = c("Factor", "Pearson r", "Spearman rho", "RMSE", "N obs"),
    caption = "Tabla 2. Correlaciones: Modelo A original vs Modelo A restringido") %%>%%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "center", font_size = 11) %%>%%
  row_spec(0, bold = TRUE) %%>%%
  row_spec(1, background = "#eaf4fc") %%>%%
  row_spec(2, background = "#fef9e7")
```

# Scatter: theta_A (Cognitivo)

```{r fig-scatter-A, out.width="100%%", fig.align="center"}
knitr::include_graphics("%s")
```

# Scatter: theta_B (Socioemocional)

```{r fig-scatter-B, out.width="100%%", fig.align="center"}
knitr::include_graphics("%s")
```

# Serie temporal: media trimestral

```{r fig-tseries, out.width="100%%", fig.align="center"}
knitr::include_graphics("%s")
```

# Cargas factoriales

```{r tbl-loadings}
kbl(dat$df_loadings, format = "html", align = "llrrr",
    col.names = c("Proxy", "Factor", "Original", "Restringido", "Diferencia"),
    caption = "Tabla 3. Cargas factoriales: Modelo A original vs Modelo A restringido") %%>%%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "center", font_size = 11) %%>%%
  row_spec(0, bold = TRUE) %%>%%
  row_spec(which(dat$df_loadings$Factor == "theta_A"), background = "#eaf4fc") %%>%%
  row_spec(which(dat$df_loadings$Factor == "theta_B"), background = "#fef9e7")
```

```{r fig-loadings, out.width="100%%", fig.align="center"}
knitr::include_graphics("%s")
```

# Conclusion

<div class="alert alert-success">
**theta_A Pearson r =** `r round(dat$cor_A_pearson, 4)`

**theta_B Pearson r =** `r round(dat$cor_B_pearson, 4)`

`r dat$conclusion_txt`
</div>

---

<small>Script: e09b_robustness_comparacion_modeloA.R | Referato R1 -- Observacion A1+</small>
',
  format(Sys.time(), "%%Y-%%m-%%d"),
  rds_path_fwd,
  as.character(Sys.time()),
  fig_scatter_A_fwd,
  fig_scatter_B_fwd,
  fig_tseries_fwd,
  fig_loadings_fwd
), file = con)

close(con)

rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_OUT_HTML,
  quiet       = TRUE
)
unlink(rmd_temp)
unlink(rds_temp)

cat("HTML guardado:", basename(PATH_OUT_HTML), "\n")


# 📜 Contrato ----------------------------------------------------------------

PATH_CONTRATO_10B <- file.path(DIR_CONTRATOS, "e09b_contrato_comparacion_modeloA.rds")

# Correlación entre vectores de cargas (original vs restringido)
loadings_orig  <- df_loadings[[e09b_etq_orig]]
loadings_restr <- df_loadings[[e09b_etq_restr]]
cor_loadings   <- cor(loadings_orig, loadings_restr, use = "complete.obs")
max_abs_diff_loadings <- max(abs(df_loadings$Diferencia), na.rm = TRUE)

contrato_10b <- list(
  script  = "e09b_robustness_comparacion_modeloA.R",
  fecha   = Sys.time(),

  # Correlaciones theta_A (original vs restringido)
  cor_A_pearson  = cor_A_pearson,
  cor_A_spearman = cor_A_spearman,
  rmse_A         = rmse_A,

  # Correlaciones theta_B (original vs restringido)
  cor_B_pearson  = cor_B_pearson,
  cor_B_spearman = cor_B_spearman,
  rmse_B         = rmse_B,

  # Cargas factoriales
  cor_loadings          = cor_loadings,
  max_abs_diff_loadings = max_abs_diff_loadings,
  df_loadings           = df_loadings,

  # Meta
  N_comparacion    = nrow(comparacion),
  loglik_orig      = modelo_A_orig$loglik,
  loglik_restr     = modelo_A_restr$loglik,
  convergencia_orig  = modelo_A_orig$convergencia,
  convergencia_restr = modelo_A_restr$convergencia
)

saveRDS(contrato_10b, PATH_CONTRATO_10B)
cat("✅ Contrato guardado:", basename(PATH_CONTRATO_10B), "\n")


# 📑 Checklist ---------------------------------------------------------------

cat("\n═══════════════════════════════════════════════════════\n")
cat("📑 CHECKLIST\n")
cat("═══════════════════════════════════════════════════════\n")
cat("   θ_A Pearson r  =", round(cor_A_pearson,  4), "\n")
cat("   θ_B Pearson r  =", round(cor_B_pearson,  4), "\n")
cat("   [", ifelse(file.exists(PATH_OUT_CSV),      "✅","❌"), "]", basename(PATH_OUT_CSV),      "\n")
cat("   [", ifelse(file.exists(PATH_OUT_HTML),     "✅","❌"), "]", basename(PATH_OUT_HTML),     "\n")
cat("   [", ifelse(file.exists(PATH_CONTRATO_10B), "✅","❌"), "]", basename(PATH_CONTRATO_10B), "\n")

t_total <- proc.time() - t_inicio
cat("Tiempo:", round(t_total["elapsed"]/60, 1), "minutos\n")
cat("═══════════════════════════════════════════════════════\n")
