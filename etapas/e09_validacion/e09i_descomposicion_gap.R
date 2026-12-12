# 🌟 e09i_descomposicion_gap.R 🌟 ####

# OBJETIVO:
#   Descomponer, trimestre por trimestre, la brecha entre la tasa legada y la
#   serie híbrida GLM sobre los ocupados (D-085: hasta el 2/11 esta cabecera
#   describía otra cosa; el cálculo no cambió).
#   · Tasa legada: condicion_formalidad (descuento jubilatorio) sobre su universo
#     clasificado, que son los asalariados; es la medida vieja tal como se usaba.
#   · Serie híbrida (formal_bridged): la formalidad observada donde existe (desde
#     el rediseño, PRIMER_TRIMESTRE_REDISENO: 4T2023 con D-098) y la clase calibrada
#     del GLM donde no; antes del rediseño es la retroproyección de todos los
#     ocupados, asalariados incluidos. D-100 (DD-3, DD-9): la clase es la de la
#     columna gemela _ocup (τ calibrado sobre todos los ocupados), porque clasifica
#     a todos los ocupados; no es la serie publicada (regla del bloque, D-093), y
#     el objeto es el de hasta D-099, la «segunda vía» del capítulo 8.
#   (a) Reclasificación: share_asal × (legada − híbrida de los asalariados).
#   (b) Expansión conceptual: (1 − share_asal) × (tasa legada que la identidad
#       atribuye a los no asalariados − híbrida de los independientes); con el
#       universo legado esa tasa es la de los asalariados.
#   El residuo absorbe a los ocupados que no son asalariados ni independientes.
#   Inspirado en la sugerencia Oaxaca-Blinder del referee R3-Q6.
#
# INPUTS:
#   rdos/datos/08_panel_formalidad_{SUFIJO_MODELO_SLS}.rds   (panel consolidado)
#
# OUTPUTS:
#   rdos/reportes/e09i_descomposicion_gap.html
#   rdos/figuras/e09i_descomposicion_gap/*.pdf
#   rdos/reportes/e09i_descomposicion_gap_notas.txt
#
# TIEMPO ESTIMADO: ~2 minutos

# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(knitr)
  library(kableExtra)
  library(ggplot2)
  library(patchwork)
  library(rmarkdown)
  library(scales)
})

# 🔧 Cargar configuración y funciones ------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ⌛ Inicio contador de tiempo -------------------------------------------------

t_inicio <- proc.time()
cat("===================================================================\n")
cat("SCRIPT 10j - DESCOMPOSICIÓN DEL GAP LEGACY vs BRIDGED (R3-Q6)\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

# 🔑 1. Paths ------------------------------------------------------------------
cat("-- 1. Paths ------------------------------------------------------------\n")

PATH_HTML_OUT  <- file.path(DIR_REPORTES, "e09i_descomposicion_gap.html")
PATH_NOTAS_OUT <- file.path(DIR_REPORTES, "e09i_descomposicion_gap_notas.txt")
DIR_FIG_GAP    <- file.path(DIR_FIGURAS, "e09i_descomposicion_gap")
dir.create(DIR_FIG_GAP, showWarnings = FALSE, recursive = TRUE)

# 🪫 2. Cargar panel ------------------------------------------------------------
cat("-- 2. Cargar panel -----------------------------------------------------\n")

# Nombre dinámico de columna de clasificación calibrada GLM. D-100 (DD-9): la gemela _ocup, con el τ
# de todos los ocupados (con la regla B es idéntica a la vigente, así que el cálculo no cambia)
col_clase_cal_glm <- COL_CLASE_CAL_OCUP

panel <- readRDS(PATH_08_PANEL_CONSOLIDADO)
ocu <- panel %>%
  filter(condicion_actividad == "Ocupado") %>%
  select(id_individuo, periodo_id, periodo, pondera, categoria_ocupacional,
         formalidad_empleo, !!sym(col_clase_cal_glm))
rm(panel); gc(verbose = FALSE)

# [formality_doc] Serie legacy desde el propio panel (condicion_formalidad de
# 02_panel_con_taxonomia, misma definición que old_measure en 09c) en lugar
# del vector hardcodeado del paper (que llegaba solo a 2025_T2).
cf <- readRDS(file.path(DIR_DATOS, "02_panel_con_taxonomia.rds")) %>%
  select(id_individuo, periodo_id, condicion_formalidad) %>%
  filter(!is.na(condicion_formalidad))
ocu <- ocu %>% left_join(cf, by = c("id_individuo", "periodo_id"))
rm(cf); gc(verbose = FALSE)

cat(sprintf("   Ocupados: %s obs\n", format(nrow(ocu), big.mark = ".")))

# Clasificar por categoría
ocu <- ocu %>%
  mutate(
    anio = as.integer(sub("T[0-9]+_", "", periodo)),
    trim = as.integer(sub("T([0-9]+)_.*", "\\1", periodo)),

    es_asalariado = categoria_ocupacional == "Empleado",
    es_independiente = categoria_ocupacional %in% c("Cuenta Propia", "Patrón"),
    es_otro = !es_asalariado & !es_independiente,  # Familiar, Ns/Nr

    # La tasa legada se calcula abajo desde condicion_formalidad (asalariados
    # clasificados), en la sección 3. formalidad_empleo existe desde el rediseño
    # (PRIMER_TRIMESTRE_REDISENO: 4T2023 con D-098, 4T2024 con el vintage D-087).

    # Serie BRIDGED (híbrida GLM): observada donde existe, predicha donde no (columna _ocup, D-100)
    formal_bridged = case_when(
      formalidad_empleo == "Formal oficial" ~ 1L,
      formalidad_empleo == "Informal oficial" ~ 0L,
      .data[[col_clase_cal_glm]] == "Formal" ~ 1L,
      .data[[col_clase_cal_glm]] == "Informal" ~ 0L,
      TRUE ~ NA_integer_
    )
  )

# 🪫 3. Tasas por trimestre y categoría -----------------------------------------
cat("-- 3. Tasas por categoría ----------------------------------------------\n")

# Tasa bridged por categoría
tasas_cat <- ocu %>%
  filter(!is.na(formal_bridged)) %>%
  group_by(periodo, anio, trim) %>%
  summarise(
    n_total = n(),
    n_asal = sum(es_asalariado),
    n_indep = sum(es_independiente),
    n_otro = sum(es_otro),
    # Pesos expandidos
    w_total = sum(pondera),
    w_asal = sum(pondera[es_asalariado]),
    w_indep = sum(pondera[es_independiente]),
    w_otro = sum(pondera[es_otro]),
    # Shares poblacionales (ponderados)
    share_asal = w_asal / w_total,
    share_indep = w_indep / w_total,
    share_otro = w_otro / w_total,
    # Tasas de formalidad por categoría (bridged)
    tasa_bridged_total = weighted.mean(formal_bridged, pondera, na.rm = TRUE),
    tasa_bridged_asal = weighted.mean(formal_bridged[es_asalariado],
                                       pondera[es_asalariado], na.rm = TRUE),
    tasa_bridged_indep = weighted.mean(formal_bridged[es_independiente],
                                        pondera[es_independiente], na.rm = TRUE),
    # [formality_doc] Legacy exacta desde condicion_formalidad (universo clasificado)
    tasa_legacy_panel = weighted.mean(
      (condicion_formalidad == "Formal")[condicion_formalidad %in% c("Formal", "No formal")],
      pondera[condicion_formalidad %in% c("Formal", "No formal")], na.rm = TRUE),
    tasa_legacy_asal_panel = weighted.mean(
      (condicion_formalidad == "Formal")[es_asalariado & condicion_formalidad %in% c("Formal", "No formal")],
      pondera[es_asalariado & condicion_formalidad %in% c("Formal", "No formal")], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(anio, trim)

# D-066: la tasa legacy sale del panel (condicion_formalidad, 37 trimestres). Hasta D-066 el
# script llevaba además la serie del paper escrita a mano (36 valores) "como referencia".
tasas_cat <- tasas_cat %>%
  mutate(tasa_legacy = tasa_legacy_panel)

cat(sprintf("   Trimestres: %d\n", nrow(tasas_cat)))

# 🪫 4. Descomposición ----------------------------------------------------------
cat("-- 4. Descomposición del gap -------------------------------------------\n")

# El gap total es: tasa_legacy - tasa_bridged_total
#
# La serie legacy aplica desc_jubilatorio a TODOS → es una tasa de formalidad
# basada solo en el proxy de asalariados. Para independientes, este proxy
# es conceptualmente incorrecto (no hay retención de terceros).
#
# Descomposición:
#   tasa_legacy = Σ_c (share_c × tasa_legacy_c)
#   tasa_bridged = Σ_c (share_c × tasa_bridged_c)
#
# Pero las shares son las MISMAS (mismos individuos), solo cambia la tasa
# de formalidad por categoría. Entonces:
#
#   gap = tasa_legacy - tasa_bridged
#       = Σ_c share_c × (tasa_legacy_c - tasa_bridged_c)
#
# Para asalariados: tasa_legacy_asal ≈ tasa_bridged_asal (ambas usan
# desc_jubilatorio). Diferencia mínima (solo por imputación RF y routing).
#
# Para independientes: tasa_legacy_indep (desc_jubilatorio) vs
# tasa_bridged_indep (indicadores de unidad) → aquí está el gap.
#
# Componente (a) "reclassification effect": share_asal × (legacy_asal - bridged_asal)
# Componente (b) "concept expansion":      share_indep × (legacy_indep - bridged_indep)
#                                          + share_otro × (legacy_otro - bridged_otro)
#
# Pero no tenemos tasa_legacy por categoría directamente.
# La tasa legacy aplica desc_jubilatorio a TODOS sin distinguir.
# Necesitamos reconstruirla desde el panel.

# Reconstruir tasa legacy por categoría
# desc_jubilatorio_asalariado no está en el panel consolidado como variable
# separada. Pero podemos aproximarla: en el panel, la "condicion_formalidad"
# del legacy se basaba en desc_jubilatorio para todos.
# La forma más limpia: la tasa legacy total ya la tenemos del paper.
# La tasa legacy para ASALARIADOS es muy cercana a tasa_bridged_asal
# (ambas usan desc_jubilatorio).
#
# Aproximación robusta:
# tasa_legacy_asal ≈ tasa_bridged_asal (misma variable para asalariados)
# → componente reclassification ≈ 0
# → componente concept expansion ≈ gap total
#
# Esto es una aproximación. Para hacerlo exacto, necesitaríamos
# la variable desc_jubilatorio en el panel para independientes.
# Pero conceptualmente es correcto: el gap viene de que el proxy
# legacy clasificaba independientes usando un criterio inapropiado.

tasas_cat <- tasas_cat %>%
  mutate(
    gap_total_pp = (tasa_legacy - tasa_bridged_total) * 100,

    # Componente A: reclassification (asalariados)
    # Aprox: tasa_legacy_asal ≈ tasa_bridged_asal
    # → delta ≈ 0 para asalariados
    comp_reclass_pp = 0,  # placeholder, calculamos abajo

    # Componente B: concept expansion (independientes + otros)
    # legacy_indep = (tasa_legacy - share_asal * tasa_legacy_asal) / (1 - share_asal)
    # [formality_doc] tasa_legacy_asal ahora es exacta (condicion_formalidad):
    tasa_legacy_asal_approx = tasa_legacy_asal_panel,
    tasa_legacy_nonAsal = (tasa_legacy - share_asal * tasa_legacy_asal_approx) /
                           (1 - share_asal),

    comp_reclass_pp = share_asal * (tasa_legacy_asal_approx - tasa_bridged_asal) * 100,
    comp_concept_pp = (1 - share_asal) * (tasa_legacy_nonAsal - tasa_bridged_indep) * 100,

    # Residuo (por otros + aproximación)
    comp_residuo_pp = gap_total_pp - comp_reclass_pp - comp_concept_pp,

    # Pct de cada componente
    pct_reclass = comp_reclass_pp / gap_total_pp * 100,
    pct_concept = comp_concept_pp / gap_total_pp * 100
  )

# Excluir pandemia para estadísticas resumen
# [formality_doc] fix: periodo viene como "T1_2020" y TRIMESTRES_PANDEMIA como
# "2020_T1"; convertir antes de comparar (el filtro original no excluía nada)
tasas_no_pand <- tasas_cat %>%
  mutate(periodo_std = sub("^T([0-9])_([0-9]{4})$", "\\2_T\\1", periodo)) %>%
  filter(!periodo_std %in% TRIMESTRES_PANDEMIA)

cat(sprintf("   Gap total promedio (ex pandemia): %.2f pp\n",
            mean(tasas_no_pand$gap_total_pp)))
cat(sprintf("   Componente reclassification: %.2f pp (%.1f%%)\n",
            mean(tasas_no_pand$comp_reclass_pp),
            mean(tasas_no_pand$pct_reclass, na.rm = TRUE)))
cat(sprintf("   Componente concept expansion: %.2f pp (%.1f%%)\n",
            mean(tasas_no_pand$comp_concept_pp),
            mean(tasas_no_pand$pct_concept, na.rm = TRUE)))

# 🪫 5. Gráficos ---------------------------------------------------------------
cat("-- 5. Gráficos ---------------------------------------------------------\n")

tasas_cat <- tasas_cat %>%
  mutate(fecha_q = as.Date(paste0(anio, "-", (trim - 1) * 3 + 2, "-15")))

# D-100 (D-066): los textos de las figuras y del reporte salen de config y de los datos. La tasa legada
# es la medida vieja sobre su universo clasificado (los asalariados), no «para todos» (D-085)
e09i_redis <- per_corto(PRIMER_TRIMESTRE_REDISENO)
e09i_sub_gap <- sprintf(paste0("Brecha = tasa legada (medida vieja, asalariados clasificados) menos tasa puente\n",
                               "(observada desde %s, modelo con el umbral de todos los ocupados donde no hay observación)"),
                        e09i_redis)
e09i_sub_cat <- sprintf(paste0("Legada: medida vieja de los asalariados.\nPuente: formalidad observada desde %s ",
                               "y clase del modelo para todos los ocupados sin observación"), e09i_redis)

# Stacked bar: componentes del gap
gap_long <- tasas_cat %>%
  select(fecha_q, periodo, comp_reclass_pp, comp_concept_pp, comp_residuo_pp) %>%
  pivot_longer(-c(fecha_q, periodo), names_to = "componente", values_to = "pp") %>%
  mutate(componente = case_when(
    componente == "comp_reclass_pp" ~ tr("Reclasificación (asalariados)"),
    componente == "comp_concept_pp" ~ tr("Expansión conceptual (independientes)"),
    componente == "comp_residuo_pp" ~ tr("Residual")
  ),
  componente = factor(componente, levels = tr(c("Expansión conceptual (independientes)",
                                              "Reclasificación (asalariados)",
                                              "Residual"))))

p_stacked <- ggplot(gap_long, aes(x = fecha_q, y = pp, fill = componente)) +
  geom_area(alpha = 0.8) +
  scale_fill_manual(values = setNames(c(PAL_DESCRIPTIVO[1], PAL_DESCRIPTIVO[4], PAL_DESCRIPTIVO[5]),
                     tr(c("Expansión conceptual (independientes)", "Reclasificación (asalariados)",
                          "Residual")))) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  tr_labs(title = "Descomposicion del gap legacy vs bridged",
       subtitle = e09i_sub_gap,
       x = NULL, y = "Brecha (pp)") +
  theme_paper() +
  theme(legend.position = "bottom")

# Series por categoría
cat_long <- tasas_cat %>%
  select(fecha_q, tasa_bridged_asal, tasa_bridged_indep, tasa_legacy) %>%
  pivot_longer(-fecha_q, names_to = "serie", values_to = "tasa") %>%
  mutate(serie = case_when(
    serie == "tasa_bridged_asal" ~ tr("Puente: asalariados"),
    serie == "tasa_bridged_indep" ~ tr("Puente: independientes"),
    serie == "tasa_legacy" ~ tr("Legada (total)")
  ))

p_categorias <- ggplot(cat_long, aes(x = fecha_q, y = tasa * 100,
                                      color = serie, linetype = serie)) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = setNames(c(COL_GLM, PAL_DESCRIPTIVO[3], COL_OBSERVADO),
                     tr(c("Puente: asalariados", "Puente: independientes", "Legada (total)")))) +
  scale_linetype_manual(values = setNames(c("solid", "dashed", "dotted"),
                        tr(c("Puente: asalariados", "Puente: independientes", "Legada (total)")))) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  tr_labs(title = "Tasas de formalidad por categoria ocupacional",
       subtitle = e09i_sub_cat,
       x = NULL, y = "Tasa de formalidad (%)") +
  theme_paper() +
  theme(legend.position = "top")

# Shares
p_shares <- ggplot(tasas_cat, aes(x = fecha_q)) +
  geom_area(aes(y = share_asal, fill = tr("Asalariados")), alpha = 0.7) +
  geom_area(aes(y = share_asal + share_indep, fill = tr("Independientes")), alpha = 0.7) +
  scale_fill_manual(values = setNames(c(COL_GLM, PAL_DESCRIPTIVO[3]),
                     tr(c("Asalariados", "Independientes")))) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  scale_y_continuous(labels = percent_format()) +
  tr_labs(title = "Composicion del empleo ocupado",
       x = NULL, y = "Share (ponderado)") +
  theme_paper() +
  theme(legend.position = "top")

guardar_figura(p_stacked,    DIR_FIG_GAP, "area",    1)
guardar_figura(p_categorias, DIR_FIG_GAP, "series",  1)
guardar_figura(p_shares,     DIR_FIG_GAP, "area",    2)
cat("   [OK] 3 figuras exportadas\n")

# 🪫 6. Notas para el paper -----------------------------------------------------
cat("-- 6. Notas ------------------------------------------------------------\n")

notas_con <- file(PATH_NOTAS_OUT, open = "wt", encoding = "UTF-8")
cat(sprintf("DESCOMPOSICIÓN GAP LEGACY vs BRIDGED — %s\n",
            format(Sys.time(), "%Y-%m-%d")), file = notas_con)
cat("========================================\n\n", file = notas_con)
cat(sprintf("Gap promedio (ex pandemia): %.2f pp\n",
            mean(tasas_no_pand$gap_total_pp)), file = notas_con)
cat(sprintf("Componente concept expansion: %.2f pp (%.1f%%)\n",
            mean(tasas_no_pand$comp_concept_pp),
            mean(tasas_no_pand$pct_concept, na.rm = TRUE)), file = notas_con)
cat(sprintf("Componente reclassification: %.2f pp (%.1f%%)\n",
            mean(tasas_no_pand$comp_reclass_pp),
            mean(tasas_no_pand$pct_reclass, na.rm = TRUE)), file = notas_con)
cat(sprintf("Share asalariados promedio: %.1f%%\n",
            mean(tasas_no_pand$share_asal) * 100), file = notas_con)
cat(sprintf("Share independientes promedio: %.1f%%\n",
            mean(tasas_no_pand$share_indep) * 100), file = notas_con)
close(notas_con)
cat(sprintf("   [OK] Notas: %s\n", basename(PATH_NOTAS_OUT)))

# 🪫 7. Reporte HTML ------------------------------------------------------------
cat("-- 7. Reporte HTML ----------------------------------------------------\n")

rds_path <- gsub("\\\\", "/", tempfile(fileext = ".rds"))
save(tasas_cat, tasas_no_pand, gap_long, cat_long,
     p_stacked, p_categorias, p_shares,
     file = rds_path)

rmd_temp <- tempfile(fileext = ".Rmd")
con <- file(rmd_temp, open = "wt", encoding = "UTF-8")

cat('---
title: "Descomposicion del Gap Legacy vs Bridged"
subtitle: "Proyecto EPH Argentina -- Formalidad Laboral | Capa 7 | R3-Q6"
date: "Generado: `r format(Sys.time(), \'%d/%m/%Y %H:%M\')`"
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

', file = con)

cat(sprintf('```{r setup, include=FALSE}
knitr::opts_chunk$set(echo=FALSE, warning=FALSE, message=FALSE,
                      fig.width=11, fig.height=5.5, dpi=150)
suppressPackageStartupMessages({
  library(tidyverse); library(knitr); library(kableExtra)
  library(ggplot2); library(scales)
})
load("%s")
source(here::here("lib", "funciones_comunes.R"))
```

', rds_path), file = con)

# D-100 (D-066): los valores del texto salen de los mismos promedios sin pandemia que el contrato
e09i_txt_resumen <- sprintf(paste0(
  'El gap entre la serie legada (la medida vieja, condicion_formalidad, sobre su universo\n',
  'clasificado, que son los asalariados) y la serie puente (formalidad observada desde %s y,\n',
  'donde no la hay, la clase calibrada del GLM con el umbral de todos los ocupados) se\n',
  'descompone en dos fuentes:\n\n',
  '- **Expansion conceptual**: los independientes (cuenta propia y patrones) se miden con\n',
  '  indicadores de la unidad productiva. Aporta en promedio %s puntos porcentuales por trimestre.\n',
  '- **Reclasificacion**: dentro de los asalariados, la diferencia entre la medida vieja y la\n',
  '  serie puente. Aporta en promedio %s puntos porcentuales por trimestre.\n\n',
  'Promedios de los %d trimestres sin pandemia.\n'),
  e09i_redis, sprintf("%.2f", mean(tasas_no_pand$comp_concept_pp, na.rm = TRUE)),
  sprintf("%.2f", mean(tasas_no_pand$comp_reclass_pp, na.rm = TRUE)), nrow(tasas_no_pand))
e09i_txt_interp <- sprintf(paste0(
  'En los %d trimestres sin pandemia, la expansion conceptual explica en promedio el %s %%\n',
  'del gap de cada trimestre y la reclasificacion el %s %%. Los independientes son en promedio\n',
  'el %s %% del empleo ocupado y los asalariados el %s %%. Los independientes pasan a medirse con\n',
  'indicadores de la unidad productiva (aportes, facturacion, contabilidad) en vez del proxy\n',
  'de asalariados (descuento jubilatorio).\n'),
  nrow(tasas_no_pand), sprintf("%.1f", mean(tasas_no_pand$pct_concept, na.rm = TRUE)),
  sprintf("%.1f", mean(tasas_no_pand$pct_reclass, na.rm = TRUE)),
  sprintf("%.1f", mean(tasas_no_pand$share_indep) * 100), sprintf("%.1f", mean(tasas_no_pand$share_asal) * 100))

cat('# Resumen {.unnumbered}\n\n', e09i_txt_resumen, '\n', sep = '', file = con)

cat('```{r resumen}
resumen <- tasas_no_pand %>%
  summarise(
    gap_mean = sprintf("%.2f", mean(gap_total_pp)),
    concept_mean = sprintf("%.2f", mean(comp_concept_pp)),
    reclass_mean = sprintf("%.2f", mean(comp_reclass_pp)),
    concept_pct = sprintf("%.1f%%", mean(pct_concept, na.rm = TRUE)),
    share_asal = sprintf("%.1f%%", mean(share_asal) * 100)
  )
tibble(
  Metrica = c("Gap total promedio (pp)", "Concept expansion (pp)",
              "Reclassification (pp)", "Concept expansion (% del gap)",
              "Share asalariados"),
  Valor = c(resumen$gap_mean, resumen$concept_mean,
            resumen$reclass_mean, resumen$concept_pct, resumen$share_asal)
) %>%
  kable(align = c("l","r")) %>%
  kable_styling(bootstrap_options = c("striped","hover","condensed"),
                full_width = FALSE, position = "center", font_size = 11)
```

# Descomposicion temporal

```{r fig-stacked, fig.height=5}
p_stacked
```

# Tasas por categoria

```{r fig-cat, fig.height=5}
p_categorias
```

# Composicion del empleo

```{r fig-shares, fig.height=4}
p_shares
```

# Interpretacion

', file = con)

cat(e09i_txt_interp, '
---

<small>Script: e09i_descomposicion_gap.R | R3-Q6</small>
', sep = '', file = con)

close(con)

rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_HTML_OUT,
  quiet       = TRUE,
  envir       = new.env(parent = globalenv())
)
unlink(c(rmd_temp, rds_path))
cat(sprintf("   [OK] Reporte: %s\n", basename(PATH_HTML_OUT)))

# 📑 Checklist -----------------------------------------------------------------
cat("\n-- 8. Checklist -------------------------------------------------------\n")
for (f in c(PATH_HTML_OUT, PATH_NOTAS_OUT)) {
  cat(sprintf("   %s %s\n", ifelse(file.exists(f), "OK", "!!"), basename(f)))
}
figs <- list.files(DIR_FIG_GAP, pattern = "\\.pdf$")
cat(sprintf("   OK %d figuras PDF\n", length(figs)))

# 📑 Contrato (agregado formality_doc: números citables para la tesis) --------
cat("\n-- 9. Contrato ---------------------------------------------------------\n")

contrato_gap <- list(
  script            = "e09i_descomposicion_gap.R",
  fecha             = Sys.time(),
  # Promedios sin pandemia (criterio del script: excluye trimestres COVID)
  fuente_legacy     = "condicion_formalidad (02_panel_con_taxonomia); misma definición que old_measure de 09c",
  gap_total_pp      = round(mean(tasas_no_pand$gap_total_pp, na.rm = TRUE), 2),
  comp_concept_pp   = round(mean(tasas_no_pand$comp_concept_pp, na.rm = TRUE), 2),
  comp_reclass_pp   = round(mean(tasas_no_pand$comp_reclass_pp, na.rm = TRUE), 2),
  pct_concept       = round(mean(tasas_no_pand$pct_concept, na.rm = TRUE), 1),
  pct_reclass       = round(mean(tasas_no_pand$pct_reclass, na.rm = TRUE), 1),
  n_trim_no_pand    = nrow(tasas_no_pand),
  # Serie completa por trimestre
  por_trimestre     = tasas_cat %>%
    select(any_of(c("periodo", "gap_total_pp", "comp_reclass_pp", "comp_concept_pp",
                    "comp_residuo_pp", "pct_reclass", "pct_concept"))) %>%
    as.data.frame()
)
saveRDS(contrato_gap, file.path(DIR_CONTRATOS, "e09i_contrato_descomposicion_gap.rds"))
cat("   [OK] e09i_contrato_descomposicion_gap.rds\n")

rm(ocu, tasas_cat, tasas_no_pand); gc(verbose = FALSE)
cat(sprintf("\nTiempo: %.1f minutos\n", (proc.time() - t_inicio)["elapsed"] / 60))
