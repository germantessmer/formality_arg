# 🌟 e12d_placebo_reporte.R 🌟 ####
# OBJETIVO:
#    Reporte de la validación placebo (PROTOCOLO.md, secciones 5-7): lee los contratos
#    de e12a, e12b y e12c (NO recalcula estadísticos citables), construye las figuras una
#    sola vez (PDF con guardar_figura(), estética de la tesis; PNG para el HTML) y renderiza
#    un HTML de lectura interna. Texto y figuras en español (D-003); las etiquetas en inglés
#    de placebo_config.R quedan para la capa de presentación del paper (D-071).
#
# USO (D-071): el runner lo ejecuta con source(), sin argumentos; ~1-2 min.
#
# Desvío n.º 4 del protocolo (D-093, D-100 DD-10): los históricos son los marcados serie_modelo en
#    las series de e12c (prevalencia histórica y tabla de horizonte), los bloques de horizonte se
#    cortan en c(h_min_historico - 1, 8, 16, 24, h_max_historico) del contrato de e12c (con la regla
#    B, los de siempre), la tabla de modelos suma el τ de la lectura total y, con la regla del bloque,
#    las figuras marcan PRIMER_TRIMESTRE_REDISENO.
#
# INPUTS (solo lectura):
#    - PATH_E12B_CONTRATO(fidelidad | target) → fidelidad vs c07a, AUC test, λ, n vars, umbrales
#    - PATH_E12C_CONTRATO(fidelidad | target) → fidelidad vs 08, chequeo interno, θ, bloques,
#                                              series, métricas, skill, horizonte, correlatos, bandas
#    - PATH_PLACEBO_CONFIG                   → etiquetas, colores, lecturas, agregaciones
#
# OUTPUTS (prefijo e12d, D-022):
#    - PATH_E12D_HTML                → reporte HTML (flatly, toc)
#    - DIR_FIGURAS_12D/*.pdf|png → F1-F3 series por target, F4 skill, F5-F6 horizonte,
#                                     F7 correlatos, F8 bandas. Estética de la tesis (theme_paper.R):
#                                     PDF = un panel por archivo (ANCHO_FIG × ALTO_FIG); PNG = mosaico HTML
#    - PATH_E12D_CONTRATO            → fuentes (contrato + fecha), figuras, tablas consolidadas
#
# TIEMPO ESTIMADO: ~1-2 min | RAM: despreciable (solo contratos)

# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(knitr)
  library(kableExtra)
  library(rmarkdown)
})

# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")

# ⌛ Inicio contador de tiempo -------------------------------------------------
t_inicio <- proc.time()

# Lectura de artefactos: freno con mensaje si falta el archivo; los campos de los
# contratos se leen con campo_contrato() (lib/validaciones.R, D-066).
leer_rds <- function(path) {
  hard_stop(file.exists(path), paste0("Archivo no encontrado: ", path))
  readRDS(path)
}

cat("═══════════════════════════════════════════════════════════════════\n")
cat("  🚀 SCRIPT e12d — REPORTE PLACEBO\n")
cat("═══════════════════════════════════════════════════════════════════\n")

hard_stop(rmarkdown::pandoc_available(), "pandoc no disponible para rmarkdown::render().")

TARGETS       <- names(TARGETS_PLACEBO)
VARIANTE_REF  <- VARIANTES_PLACEBO[1]          # con θ: la de producción (decisión 2)
LECTURAS_FIG  <- c("total", "no_asal_hibrida", "pseudo_hibrida")
MUESTRA_REF   <- "sin_pandemia"
TARGET_LABEL  <- vapply(TARGETS_PLACEBO, function(s) s$label, character(1))   # español (D-003)
TARGET_ROL    <- vapply(TARGETS_PLACEBO, function(s) s$rol, character(1))
fmt_n   <- function(x) format(x, big.mark = ".", decimal.mark = ",")
lab_fac <- function(x, labels) factor(labels[x], levels = unname(labels))


# 🪫 1. Contratos fuente ---------------------------------------------------------
cat("\n── 1. Contratos ────────────────────────────────────────────────────\n")

c12b <- setNames(lapply(c(MODO_FIDELIDAD_PLACEBO, TARGETS), function(t) leer_rds(PATH_E12B_CONTRATO(t))),
                 c(MODO_FIDELIDAD_PLACEBO, TARGETS))
c12c <- setNames(lapply(c(MODO_FIDELIDAD_PLACEBO, TARGETS), function(t) leer_rds(PATH_E12C_CONTRATO(t))),
                 c(MODO_FIDELIDAD_PLACEBO, TARGETS))
fuentes <- bind_rows(
  tibble(script = "e12b", target = names(c12b), archivo = basename(vapply(names(c12b), PATH_E12B_CONTRATO, "")),
         fecha = as.POSIXct(vapply(c12b, function(c) as.numeric(c$fecha), 1))),
  tibble(script = "e12c", target = names(c12c), archivo = basename(vapply(names(c12c), PATH_E12C_CONTRATO, "")),
         fecha = as.POSIXct(vapply(c12c, function(c) as.numeric(c$fecha), 1)))
)
for (t in TARGETS) hard_stop(isTRUE(all(c12c[[t]]$chequeo_interno$ok)),
                             paste0("El contrato e12c de ", t, " no pasó el chequeo interno."))
hard_stop(isTRUE(c12c[[MODO_FIDELIDAD_PLACEBO]]$fidelidad$reproduce), "e12c fidelidad no reproduce e08b.")
hard_stop(isTRUE(c12b[[MODO_FIDELIDAD_PLACEBO]]$fidelidad$reproduce), "e12b fidelidad no reproduce c07a.")
# D-105 (DP-13): con el posterior, la compuerta de los targets exige también la fidelidad del posterior de e12b
# (F-PLACEBO-FIDELIDAD-POST). Con el penalizado no se evalúa y el script no cambia
if (AJUSTE_PROYECCION == "posterior")
  hard_stop(isTRUE(c12b[[MODO_FIDELIDAD_PLACEBO]]$fidelidad$post$reproduce),
            "e12b fidelidad: el posterior no reproduce al de e07g (fidelidad$post, D-105 DP-13).")
# D-100: la marca del rediseño y los subtítulos salen de la regla vigente; los contratos de e12c
# tienen que ser de esa misma regla
for (t in names(c12c)) hard_stop(identical(campo_contrato(c12c[[t]], "regla_nivel"), REGLA_NIVEL),
                                 paste0("El contrato e12c de ", t, " es de la regla '", c12c[[t]]$regla_nivel,
                                        "' y la regla vigente es ", REGLA_NIVEL, ". Correr de nuevo e12b y e12c."))
cat(sprintf("   %d contratos leídos | protocolo %s\n", nrow(fuentes), c12c[[TARGETS[1]]]$protocolo_commit))

# Tablas largas consolidadas (todas las variantes, lecturas, agregaciones y muestras)
apilar <- function(campo) bind_rows(lapply(TARGETS, function(t) as_tibble(c12c[[t]][[campo]]) %>% mutate(target = t, .before = 1)))
series     <- apilar("series")
metricas   <- apilar("metricas")
skill      <- apilar("skill")
horizonte  <- apilar("horizonte")
correlatos <- apilar("correlatos")
periodos   <- c12c[[TARGETS[1]]]$periodos
idx_overlap_ini <- match(min(TRIMESTRES_FORMALIDAD), periodos)
idx_pandemia    <- range(match(TRIMESTRES_PANDEMIA, periodos))

# D-100 (DD-10, desvío n.º 4): las series y el horizonte de e12c traen la marca serie_modelo; los
# históricos que cuentan son los marcados (con la regla B, todos, como hasta D-099)
for (t in TARGETS) hard_stop("serie_modelo" %in% names(c12c[[t]]$series) && "serie_modelo" %in% names(c12c[[t]]$horizonte),
                             paste0("El contrato e12c de ", t, " no trae la marca serie_modelo en series u horizonte ",
                                    "(anterior al desvío n.º 4, D-100)"))

# Horizonte histórico (D-098): cuántos trimestres hay antes de la ventana lo dice el contrato de
# e12c (32 con la ventana canónica; 28 con una ventana que empieza en 4T2023), igual en los tres targets.
e12d_n_trim_hist <- unique(vapply(TARGETS, function(t) as.numeric(campo_contrato(c12c[[t]], "n_trim_historicos")),
                                  numeric(1)))
hard_stop(length(e12d_n_trim_hist) == 1,
          paste0("n_trim_historicos de e12c distinto entre targets: ", paste(e12d_n_trim_hist, collapse = ", ")))
# D-100 (DD-10): h conserva su definición (distancia a la ventana) y los históricos marcados van de
# h_min_historico a h_max_historico (contrato de e12c). Cortes c(h_min - 1, 8, 16, 24, h_max) y
# etiquetas armadas desde los cortes: con la regla B (h de 1 a 32) son los bloques de siempre, con la
# regla del bloque el primero es "5-8". Un mismo valor en los tres targets y cortes crecientes
# (h_max_historico > 24 y h_min_historico <= 8), o no hay cuatro bloques.
e12d_h_lim <- lapply(setNames(nm = c("h_min_historico", "h_max_historico")), function(cmp)
  unique(vapply(TARGETS, function(t) as.numeric(campo_contrato(c12c[[t]], cmp)), numeric(1))))
hard_stop(all(lengths(e12d_h_lim) == 1),
          paste0("h_min_historico / h_max_historico de e12c distintos entre targets: ",
                 paste(names(e12d_h_lim), vapply(e12d_h_lim, paste, "", collapse = ", "), sep = " = ", collapse = " | ")))
e12d_cortes_h <- c(e12d_h_lim[["h_min_historico"]] - 1, 8, 16, 24, e12d_h_lim[["h_max_historico"]])
hard_stop(!is.unsorted(e12d_cortes_h, strictly = TRUE),
          paste0("h_min_historico / h_max_historico de e12c sin cuatro bloques de horizonte (cortes ",
                 paste(e12d_cortes_h, collapse = ", "), ")"))
e12d_bloques_h <- paste0(head(e12d_cortes_h, -1) + 1, "-", tail(e12d_cortes_h, -1))
# Textos del reporte que dependen de la ventana (van al Rmd por tabs, no al contrato)
e12d_textos <- list(n_hist        = e12d_n_trim_hist,
                    n_ventana     = length(TRIMESTRES_FORMALIDAD),
                    bloque_ultimo = e12d_bloques_h[4],
                    rediseno      = per_corto(PRIMER_TRIMESTRE_REDISENO),
                    bloque_primero = e12d_bloques_h[1])   # D-100: para el texto reescrito (J, pendiente)


# 🪫 2. Tablas del reporte -------------------------------------------------------
cat("\n── 2. Tablas ───────────────────────────────────────────────────────\n")

# 2a. Arnés
tab_fid_e12b <- as_tibble(c12b[[MODO_FIDELIDAD_PLACEBO]]$fidelidad$tabla)
tab_fid_e12c <- as_tibble(c12c[[MODO_FIDELIDAD_PLACEBO]]$fidelidad$tabla) %>% select(campo, arnes, produccion, ok)
tab_chequeo <- bind_rows(lapply(TARGETS, function(t) as_tibble(c12c[[t]]$chequeo_interno) %>% mutate(target = t, .before = 1)))
tab_theta   <- bind_rows(lapply(TARGETS, function(t) {
  th <- c12c[[t]]$theta_check
  tibble(target = t, n_comparados = th$n_comparados, sin_match = th$n_sin_match,
         max_diff_A = th$max_diff_A, max_diff_B = th$max_diff_B, ok = th$ok)
}))
bloques      <- c12c[[TARGETS[1]]]$bloques
tab_bloques  <- as_tibble(bloques$cruce) %>%
  select(condicion_formalidad, categoria_ocupacional, bloque_predicho, n, peso) %>%
  arrange(desc(n))

# 2b. Targets y modelos (prevalencias desde las series de e12c; modelos desde e12b)
prev <- series %>% filter(variante == VARIANTE_REF, lectura == "total", agregacion == "umbral_cal") %>%
  # Desvío n.º 4 (D-100, DD-10): los históricos son los marcados serie_modelo; los anteriores a la
  # ventana sin la marca (con la regla del bloque, los del rediseño previos a la ventana) no entran
  filter(en_overlap | adelante | serie_modelo) %>%
  # Desvío n.º 2 del protocolo: el trimestre posterior a la ventana no es histórico
  mutate(periodo = case_when(en_overlap ~ "prev_overlap", adelante ~ "prev_adelante",
                             TRUE ~ "prev_historicos")) %>%
  group_by(target, periodo) %>% summarise(prev = sum(tasa_obs * peso) / sum(peso) * 100, .groups = "drop") %>%
  pivot_wider(names_from = periodo, values_from = prev)
tab_modelos <- bind_rows(lapply(TARGETS, function(t) {
  bind_rows(lapply(VARIANTES_PLACEBO, function(v) {
    m <- c12b[[t]]$variantes[[v]]
    tibble(target = t, variante = v, lambda_1se = m$lambda_1se,
           vars_sel = sprintf("%d/%d", m$n_vars_sel_1se, m$n_vars_candidatas),
           auc_test = m$auc_test, brier_test = m$brier_test_w,
           umbral_youden = m$umbral_youden, umbral_cal = m$umbral_calibracion,
           # D-100 (DD-10, desvío n.º 4; columna nueva): el τ de la lectura total (todos los ocupados)
           umbral_cal_ocupados = campo_contrato(m, "umbral_calibracion_ocupados"))
  }))
})) %>% left_join(prev, by = "target") %>%
  mutate(rol = TARGET_ROL[target], label = TARGET_LABEL[target], .after = target)

# 2c. Métricas y skill (formato ancho para lectura)
tab_metricas <- metricas %>%
  select(target, variante, lectura, agregacion, muestra, n_trim, sesgo_pp, mae_pp, max_abs_pp, corr_niveles, corr_delta)
tab_skill <- skill %>%
  select(target, variante, lectura, agregacion, muestra, benchmark, mae_modelo_pp, mae_naive_pp, skill) %>%
  pivot_wider(names_from = benchmark, values_from = c(mae_naive_pp, skill))
tab_resumen <- tab_metricas %>%
  filter(variante == VARIANTE_REF, muestra == MUESTRA_REF, lectura %in% LECTURAS_FIG) %>%
  left_join(tab_skill %>% filter(variante == VARIANTE_REF, muestra == MUESTRA_REF) %>%
              select(target, lectura, agregacion, skill_N1, skill_N2),
            by = c("target", "lectura", "agregacion")) %>%
  select(-variante, -muestra)

# 2d. Horizonte por bloques de 8 trimestres (lectura total, con θ, sin pandemia). D-100 (DD-10): solo
#     los históricos marcados serie_modelo, con los cortes que salen del contrato de e12c
tab_horizonte <- horizonte %>%
  filter(variante == VARIANTE_REF, lectura == "total", !en_overlap, !adelante, !pandemia, serie_modelo) %>%
  mutate(bloque_h = cut(h, e12d_cortes_h, labels = e12d_bloques_h)) %>%
  group_by(target, bloque_h) %>%
  summarise(n_trim = n(), auc = mean(auc, na.rm = TRUE), brier_w = mean(brier_w),
            brecha_umbral_pp = mean(brecha_pp_umbral_cal), brecha_prob_pp = mean(brecha_pp_suma_prob),
            .groups = "drop")
hard_stop(!anyNA(tab_horizonte$bloque_h), "Trimestres históricos con h fuera de h_min_historico..h_max_historico de e12c.")

# 2e. Correlatos: mayores brechas por target (bloque no asalariado; estatal en total por degeneración)
lectura_corr <- setNames(if_else(TARGET_ROL == "piso_error", "total", "no_asal_hibrida"), TARGETS)
tab_correlatos <- bind_rows(lapply(TARGETS, function(t) {
  correlatos %>%
    filter(target == t, variante == VARIANTE_REF, muestra == MUESTRA_REF, lectura == lectura_corr[[t]]) %>%
    select(target, lectura, variable, grupo, n, tasa_obs, agregacion, brecha_pp) %>%
    pivot_wider(names_from = agregacion, values_from = brecha_pp, names_prefix = "brecha_pp_") %>%
    arrange(desc(abs(brecha_pp_umbral_cal))) %>% slice_head(n = 8)
}))

# 2f. Bandas (solo principal)
target_boot   <- TARGETS_BOOT_PLACEBO[1]
bandas        <- c12c[[target_boot]]$bandas
tab_cobertura <- as_tibble(bandas$cobertura) %>% arrange(muestra, agregacion, lectura)

# 2f'. Trimestre posterior a la ventana (desvío n.º 2 del protocolo): lectura aparte,
#      hacia adelante; no entra en ninguna tabla anterior (e12c lo deja fuera de todas)
tab_adelante <- bind_rows(lapply(TARGETS, function(t) {
  a <- c12c[[t]]$adelante
  if (is.null(a)) return(NULL)
  as_tibble(a$tabla) %>% filter(variante == VARIANTE_REF) %>% mutate(target = t, .before = 1)
}))
if (nrow(tab_adelante) > 0) {
  tab_adelante <- tab_adelante %>%
    select(target, periodo_id, lectura, agregacion, n, tasa_obs, tasa_pred, brecha_pp,
           any_of(c("brecha_pp_N1", "brecha_pp_N2", "auc", "brier_w")))
}

# 2g. Escalares para el texto (nada hardcodeado en el Rmd)
h_cob <- tab_horizonte %>% filter(target == target_boot)
claves <- list(
  target_boot        = target_boot,
  n_draws            = bandas$n_draws,
  # D-100 (DD-10): el primer bloque se busca por posición (con la regla del bloque es "5-8", no "1-8")
  auc_cob_h1         = h_cob$auc[h_cob$bloque_h == e12d_bloques_h[1]],
  auc_cob_h4         = h_cob$auc[h_cob$bloque_h == e12d_bloques_h[4]],
  brecha_cob_h1      = h_cob$brecha_umbral_pp[h_cob$bloque_h == e12d_bloques_h[1]],
  brecha_cob_h4      = h_cob$brecha_umbral_pp[h_cob$bloque_h == e12d_bloques_h[4]],
  skill_total_prob   = tab_resumen %>% filter(target == target_boot, lectura == "total", agregacion == "suma_prob") %>% pull(skill_N1),
  skill_noasal_umb   = tab_resumen %>% filter(target == target_boot, lectura == "no_asal_hibrida", agregacion == "umbral_cal") %>% pull(skill_N1),
  mae_noasal_umb     = tab_resumen %>% filter(target == target_boot, lectura == "no_asal_hibrida", agregacion == "umbral_cal") %>% pull(mae_pp),
  mae_naive_noasal   = tab_skill %>% filter(target == target_boot, variante == VARIANTE_REF, muestra == MUESTRA_REF,
                                            lectura == "no_asal_hibrida", agregacion == "umbral_cal") %>% pull(mae_naive_pp_N1),
  sesgo_sub_umb      = tab_resumen %>% filter(target == "subocupacion", lectura == "no_asal_hibrida", agregacion == "umbral_cal") %>% pull(sesgo_pp),
  sesgo_sub_prob     = tab_resumen %>% filter(target == "subocupacion", lectura == "no_asal_hibrida", agregacion == "suma_prob") %>% pull(sesgo_pp),
  umbral_sub         = tab_modelos %>% filter(target == "subocupacion", variante == VARIANTE_REF) %>% pull(umbral_cal),
  cobertura_ic95_rng = range(tab_cobertura$cobertura_ic95[tab_cobertura$muestra == MUESTRA_REF]),
  delta_theta_max_pp = max(abs(metricas %>% filter(muestra == MUESTRA_REF) %>%
                                 group_by(target, lectura, agregacion) %>%
                                 summarise(d = diff(range(mae_pp)), .groups = "drop") %>% pull(d))),
  n_discordantes     = bloques$n_discordantes,
  n_ocupados         = c12c[[TARGETS[1]]]$n_ocupados,
  n_sin_theta        = c12c[[TARGETS[1]]]$n_sin_theta,
  protocolo_commit   = c12c[[TARGETS[1]]]$protocolo_commit,
  # D-100 (DD-10, desvío n.º 4; campos nuevos, para el texto reescrito después de ver el contrato)
  bloque_h1          = e12d_bloques_h[1],
  bloque_h4          = e12d_bloques_h[4],
  n_trim_cob_h1      = h_cob$n_trim[h_cob$bloque_h == e12d_bloques_h[1]],
  h_min_historico    = e12d_h_lim[["h_min_historico"]],
  h_max_historico    = e12d_h_lim[["h_max_historico"]],
  umbral_sub_ocup    = tab_modelos %>% filter(target == "subocupacion", variante == VARIANTE_REF) %>% pull(umbral_cal_ocupados),
  regla_nivel        = REGLA_NIVEL
)
cat("   Tablas armadas | escalares para el texto:", length(claves), "\n")


# 🪫 3. Figuras (una definición por figura; PDF por panel + PNG del mosaico para el HTML) ----
cat("\n── 3. Figuras ──────────────────────────────────────────────────────\n")
# Estética de la tesis (theme_paper.R): series como e08j, bandas como e09d, barras como e09n.
# PDF: un panel por archivo de ANCHO_FIG × ALTO_FIG (la tesis y el paper arman subfiguras en LaTeX).
# HTML: mosaico facetado en PNG. Ambos salen de la misma función por figura.

unlink(list.files(DIR_FIGURAS_12D, full.names = TRUE))   # sin restos de corridas previas
figuras <- list()
exportar <- function(p, tipo, indice, width = ANCHO_FIG, height = ALTO_FIG,
                     pdf = TRUE, png = TRUE, panel = NA_character_) {
  ruta_pdf <- ruta_png <- NA_character_
  if (pdf) ruta_pdf <- guardar_figura(p, DIR_FIGURAS_12D, tipo, indice, width = width, height = height)
  if (png) {
    ruta_png <- file.path(DIR_FIGURAS_12D,
                          sprintf("%s_%s_%02d.png", basename(DIR_FIGURAS_12D), tipo, as.integer(indice)))
    ggsave(ruta_png, p, width = width, height = height, units = "in", dpi = 150, bg = "white")
  }
  figuras[[length(figuras) + 1]] <<- tibble(indice = indice, tipo = tipo, panel = panel,
                                            pdf = ruta_pdf, png = ruta_png)
  invisible(ruta_png)
}

# Zonas de e08j: pandemia (roja) y ventana observada = entrenamiento (naranja). Van ANTES de los geoms.
COL_ZONA_PANDEMIA <- "#e74c3c"   # HC documentado: color cosmético, idéntico al de e08j/e08b
COL_ZONA_OBS      <- "#f39c12"   # HC documentado: color cosmético, idéntico al de e08j/e08b
# D-100 (DD-10, desvío n.º 4): con la regla del bloque la serie es observada desde el rediseño y los
# históricos del placebo terminan antes; una línea vertical marca PRIMER_TRIMESTRE_REDISENO (línea de
# referencia del canon: COL_OBSERVADO, 0,4, discontinua). Solo con esa regla: con la regla B las figuras
# no ganan ningún elemento (DD-7).
e12d_idx_rediseno <- match(PRIMER_TRIMESTRE_REDISENO, periodos)
hard_stop(!SERIE_OBSERVADA_REDISENO || !is.na(e12d_idx_rediseno),
          paste0("PRIMER_TRIMESTRE_REDISENO (", PRIMER_TRIMESTRE_REDISENO, ") no está entre los periodos de e12c"))
e12d_nota_rediseno <- if (SERIE_OBSERVADA_REDISENO)
  paste0("Línea discontinua: inicio del rediseño (", per_corto(PRIMER_TRIMESTRE_REDISENO), ").") else NULL
e12d_marca_rediseno_periodos <- function() if (SERIE_OBSERVADA_REDISENO)
  list(geom_vline(xintercept = e12d_idx_rediseno - 0.5, colour = COL_OBSERVADO, linewidth = 0.4, linetype = "dashed"))
e12d_marca_rediseno_h <- function() if (SERIE_OBSERVADA_REDISENO)   # eje h: entre el rediseño y el primer histórico
  list(geom_vline(xintercept = e12d_h_lim[["h_min_historico"]] - 0.5, colour = COL_OBSERVADO, linewidth = 0.4,
                  linetype = "dashed"))
e12d_subtitulo_rediseno <- function(s) if (SERIE_OBSERVADA_REDISENO) paste0(s, "\n", e12d_nota_rediseno) else s
zonas_periodos <- function() c(list(
  annotate("rect", xmin = idx_pandemia[1] - 0.5, xmax = idx_pandemia[2] + 0.5,
           ymin = -Inf, ymax = Inf, fill = COL_ZONA_PANDEMIA, alpha = 0.07),
  annotate("rect", xmin = idx_overlap_ini - 0.5, xmax = length(periodos) + 0.5,
           ymin = -Inf, ymax = Inf, fill = COL_ZONA_OBS, alpha = 0.08)
), e12d_marca_rediseno_periodos())
eje_periodos <- function() list(   # eje X discreto como e08j: un break por año, 45°, 7 pt
  scale_x_discrete(breaks = periodos[seq(1, length(periodos), by = 4)], labels = per_corto),
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7), legend.position = "bottom")
)
pct     <- function(x) paste0(x, "%")
lab_agr <- function(x) unname(AGREGACIONES_LABEL[x])

# Estética por serie (indexada por etiqueta): observado = canon; agregaciones desde placebo_config
EST_SERIES <- list(
  colour   = c(Observada = COL_OBSERVADO, setNames(COLORES_AGREGACION,   lab_agr(names(COLORES_AGREGACION)))),
  linetype = c(Observada = "solid",      setNames(LINETYPES_AGREGACION, lab_agr(names(LINETYPES_AGREGACION)))),
  shape    = c(Observada = 16L,          setNames(SHAPES_AGREGACION,    lab_agr(names(SHAPES_AGREGACION))))
)
escalas_series <- function(niveles = names(EST_SERIES$colour)) list(
  scale_colour_manual(values = EST_SERIES$colour[niveles],     breaks = niveles, name = NULL),
  scale_linetype_manual(values = EST_SERIES$linetype[niveles], breaks = niveles, name = NULL),
  scale_shape_manual(values = EST_SERIES$shape[niveles],       breaks = niveles, name = NULL)
)
# Lecturas con contenido: el bloque no asalariado del target "piso de error" tiene prevalencia ≈ 0
# (lectura degenerada, misma regla que lectura_corr en 2e) y no se grafica en F4/F5.
combos_fig <- bind_rows(lapply(TARGETS, function(t)
  tibble(target = t, lectura = if (TARGET_ROL[[t]] == "piso_error") "total" else LECTURAS_FIG)))

# F1-F3: series observada vs predicha, por target (un PDF por lectura; mosaico PNG)
series_long <- series %>%
  filter(variante == VARIANTE_REF, lectura %in% LECTURAS_FIG) %>%
  transmute(target, lectura, periodo_id, serie = lab_agr(agregacion),
            tasa = tasa_pred * 100, tasa_obs = tasa_obs * 100)
series_long <- bind_rows(
  series_long %>% select(-tasa_obs),
  series_long %>% distinct(target, lectura, periodo_id, tasa_obs) %>%
    transmute(target, lectura, periodo_id, serie = "Observada", tasa = tasa_obs)
) %>%
  mutate(periodo_id = factor(periodo_id, levels = periodos),
         serie      = factor(serie, levels = names(EST_SERIES$colour)),
         lectura    = lab_fac(lectura, LECTURAS_LABEL[LECTURAS_FIG]))
# T1-13 (4/12/2026): el eje y nombra el denominador de la lectura (LECTURAS_EJE_Y, config del placebo)
plot_series <- function(df, y_lab = LECTURAS_EJE_Y[["total"]]) {
  ggplot(df, aes(x = periodo_id, y = tasa, colour = serie, linetype = serie, shape = serie, group = serie)) +
    zonas_periodos() +
    geom_line(linewidth = 0.9) + geom_point(size = 1.3) +
    escalas_series() +
    scale_y_continuous(labels = pct) +
    labs(x = NULL, y = y_lab) +
    theme_paper() + eje_periodos()
}
for (i in seq_along(TARGETS)) {
  t    <- TARGETS[i]
  df_t <- series_long %>% filter(target == t)
  p <- plot_series(df_t) + facet_wrap(~ lectura, ncol = 1, scales = "free_y") +
    labs(title = paste0(TARGET_LABEL[[t]], ": tasa observada y predicha"),
         subtitle = e12d_subtitulo_rediseno("Naranja: ventana observada (entrenamiento). Rojo: trimestres de pandemia."))
  exportar(p, paste0("series_", t), i, height = 9, pdf = FALSE)
  for (l in LECTURAS_FIG)
    exportar(plot_series(df_t %>% filter(lectura == LECTURAS_LABEL[[l]]), y_lab = LECTURAS_EJE_Y[[l]]),
             paste0("series_", t, "_", l), i, panel = l)
}

# F4: skill vs benchmarks ingenuos (color + tipo de línea = agregación; marcador = benchmark)
df_skill <- skill %>%
  filter(variante == VARIANTE_REF, muestra == MUESTRA_REF) %>%
  semi_join(combos_fig, by = c("target", "lectura")) %>%
  mutate(target     = lab_fac(target, TARGET_LABEL),
         lectura    = lab_fac(lectura, LECTURAS_LABEL[LECTURAS_FIG]),
         agregacion = lab_fac(agregacion, AGREGACIONES_LABEL),
         benchmark  = lab_fac(benchmark, BENCHMARKS_LABEL),
         recortado  = skill < -1.5,                          # HC documentado: límite visual del eje
         skill_plot = pmax(skill, -1.5))
p4 <- ggplot(df_skill, aes(x = skill_plot, y = fct_rev(lectura), colour = agregacion, shape = benchmark)) +
  geom_vline(xintercept = 0, colour = COL_OBSERVADO, linewidth = 0.4) +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  geom_text(data = df_skill %>% filter(recortado), aes(label = sprintf("%.1f", skill)),
            size = 2.3, hjust = -0.2, position = position_dodge(width = 0.5), show.legend = FALSE) +
  facet_wrap(~ target, nrow = 1, labeller = label_wrap_gen(22)) +
  scale_colour_manual(values = EST_SERIES$colour[levels(df_skill$agregacion)], name = NULL) +
  scale_shape_manual(values = setNames(c(16L, 17L), levels(df_skill$benchmark)), name = NULL) +
  scale_y_discrete(labels = function(x) str_wrap(x, 18)) +
  coord_cartesian(xlim = c(-1.5, 1)) +
  labs(title = "Skill contra los benchmarks ingenuos (trimestres históricos, sin pandemia)",
       subtitle = "Skill = 1 − MAE(modelo) / MAE(ingenuo); positivo = supera al benchmark. Por debajo de −1,5: recortado y rotulado.",
       x = "Skill", y = NULL) +
  theme_paper() + theme(legend.position = "bottom", legend.box = "vertical")
exportar(p4, "skill", 4, height = 3.6)

# F5: AUC por horizonte (color + tipo de línea = lectura; marcador hueco = trimestre de pandemia)
EST_LECTURA <- list(colour   = setNames(c(COL_GLM, COL_GLM_CLARO), LECTURAS_LABEL[c("total", "no_asal_hibrida")]),
                    linetype = setNames(c("solid", "dashed"),      LECTURAS_LABEL[c("total", "no_asal_hibrida")]))
PERIODO_LABEL <- c(`FALSE` = "Trimestre histórico", `TRUE` = "Trimestre de pandemia")
# D-106: F5, F6 y F8 no dibujan la marca serie_modelo que e12c suma a horizonte y a bandas$tabla (D-100,
# desvío n.º 4); se saca de sus datos para que la figura no cargue una columna que no usa y sus datos
# guardados queden como hasta D-099 con las dos reglas
df_h <- horizonte %>%
  filter(variante == VARIANTE_REF, !en_overlap, !adelante, lectura %in% c("total", "no_asal_hibrida")) %>%
  select(-serie_modelo) %>%
  semi_join(combos_fig, by = c("target", "lectura")) %>%
  mutate(target  = lab_fac(target, TARGET_LABEL),
         lectura = lab_fac(lectura, LECTURAS_LABEL[c("total", "no_asal_hibrida")]),
         periodo = lab_fac(as.character(pandemia), PERIODO_LABEL))
p5 <- ggplot(df_h, aes(x = h, y = auc, colour = lectura, linetype = lectura, group = lectura)) +
  e12d_marca_rediseno_h() +   # D-100: solo con la regla del bloque
  geom_line(linewidth = 0.5) + geom_point(aes(shape = periodo), size = 1.5) +
  # D-078: títulos de panel a 14 caracteres y leyendas en dos filas, para que nada se recorte al
  # ancho de la tesis (ANCHO_FIG) y la figura pueda reemplazar a la tabla de horizonte en el cap. 9
  facet_wrap(~ target, nrow = 1, scales = "free_y", labeller = label_wrap_gen(14)) +
  scale_colour_manual(values = EST_LECTURA$colour, name = NULL) +
  scale_linetype_manual(values = EST_LECTURA$linetype, name = NULL) +
  scale_shape_manual(values = setNames(c(16L, 1L), PERIODO_LABEL), name = NULL) +
  labs(title = "Discriminación por horizonte de retropredicción",
       subtitle = e12d_subtitulo_rediseno("AUC por trimestre contra el target observado; h = trimestres antes de la ventana de entrenamiento"),
       x = "Trimestres antes de la ventana de entrenamiento (h)", y = "AUC") +
  theme_paper() + theme(legend.position = "bottom", legend.box = "vertical")
exportar(p5, "horizonte_auc", 5, height = 3.4)

# F6: brecha por horizonte (color + tipo de línea = agregación; marcador hueco = pandemia)
df_h6 <- horizonte %>%
  filter(variante == VARIANTE_REF, !en_overlap, !adelante, lectura == "total") %>%
  select(-serie_modelo) %>%   # D-106, como F5
  pivot_longer(c(brecha_pp_umbral_cal, brecha_pp_suma_prob), names_to = "agregacion", values_to = "brecha_pp",
               names_prefix = "brecha_pp_") %>%
  mutate(target = lab_fac(target, TARGET_LABEL), agregacion = lab_fac(agregacion, AGREGACIONES_LABEL),
         periodo = lab_fac(as.character(pandemia), PERIODO_LABEL))
p6 <- ggplot(df_h6, aes(x = h, y = brecha_pp, colour = agregacion, linetype = agregacion, group = agregacion)) +
  geom_hline(yintercept = 0, colour = COL_OBSERVADO, linewidth = 0.4) +
  e12d_marca_rediseno_h() +   # D-100: solo con la regla del bloque
  geom_line(linewidth = 0.5) + geom_point(aes(shape = periodo), size = 1.5) +
  facet_wrap(~ target, nrow = 1, scales = "free_y", labeller = label_wrap_gen(14)) +   # D-078, como F5
  scale_colour_manual(values = EST_SERIES$colour[levels(df_h6$agregacion)], name = NULL) +
  scale_linetype_manual(values = EST_SERIES$linetype[levels(df_h6$agregacion)], name = NULL) +
  scale_shape_manual(values = setNames(c(16L, 1L), PERIODO_LABEL), name = NULL) +
  labs(title = "Brecha de nivel por horizonte (todos los ocupados)",
       subtitle = e12d_subtitulo_rediseno("Tasa predicha menos observada, puntos porcentuales"),
       x = "Trimestres antes de la ventana de entrenamiento (h)", y = "Brecha (pp)") +
  theme_paper() + theme(legend.position = "bottom", legend.box = "vertical")
exportar(p6, "horizonte_brecha", 6, height = 3.4)

# F7: correlatos del target principal en el bloque no asalariado (un PDF por variable, como e09n)
df_c <- correlatos %>%
  filter(target == target_boot, variante == VARIANTE_REF, muestra == MUESTRA_REF, lectura == "no_asal_hibrida",
         n >= PLACEBO_N_MIN_GRUPO_FIG) %>%   # excluye grupos residuales (p. ej. las filas discordantes del cruce)
  mutate(variable   = lab_fac(variable, VARS_CORRELATOS_LABEL),
         agregacion = lab_fac(agregacion, AGREGACIONES_LABEL),
         grupo      = str_trunc(as.character(grupo), 26))
plot_correlatos <- function(df) {
  ggplot(df, aes(x = brecha_pp, y = reorder(grupo, brecha_pp), fill = agregacion)) +
    geom_vline(xintercept = 0, colour = COL_OBSERVADO, linewidth = 0.4) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    scale_fill_manual(values = EST_SERIES$colour[levels(df$agregacion)], name = NULL) +
    labs(x = "Brecha (pp)", y = NULL) +
    theme_paper() + theme(legend.position = "bottom")
}
p7 <- plot_correlatos(df_c) + facet_wrap(~ variable, scales = "free_y", ncol = 2) +
  labs(title = paste0(TARGET_LABEL[[target_boot]], ": brecha por grupo, bloque no asalariado"),
       subtitle = "Tasa predicha menos observada, acumulada sobre los trimestres históricos (sin pandemia), pp")
exportar(p7, "correlatos", 7, height = 7.5, pdf = FALSE)
for (v in names(VARS_CORRELATOS_LABEL))
  exportar(plot_correlatos(df_c %>% filter(variable == VARS_CORRELATOS_LABEL[[v]])),
           paste0("correlatos_", v), 7, panel = v)

# F8: bandas bootstrap del target principal (estética de e09d; un PDF por lectura × agregación)
BANDA_LABEL <- c(`TRUE` = "Dentro de la banda del 95 %", `FALSE` = "Fuera de la banda del 95 %")
df_b <- as_tibble(bandas$tabla) %>%
  filter(lectura %in% c("total", "pseudo_hibrida")) %>%
  select(-serie_modelo) %>%   # D-106, como F5
  mutate(periodo_id = factor(periodo_id, levels = periodos),
         lectura    = lab_fac(lectura, LECTURAS_LABEL[c("total", "pseudo_hibrida")]),
         agregacion = lab_fac(agregacion, AGREGACIONES_LABEL),
         banda      = lab_fac(as.character(dentro_ic95), BANDA_LABEL),
         across(c(tasa_obs, tasa_punto, ic_025, ic_975, ic_050, ic_950), ~ . * 100))
plot_bandas <- function(df) {
  ggplot(df, aes(x = periodo_id)) +
    zonas_periodos() +
    geom_ribbon(aes(ymin = ic_025, ymax = ic_975, group = 1), fill = COL_BANDA, alpha = 0.35) +
    geom_ribbon(aes(ymin = ic_050, ymax = ic_950, group = 1), fill = COL_BANDA, alpha = 0.50) +
    geom_line(aes(y = tasa_punto, group = 1, colour = "Predicción puntual"), linewidth = 1) +
    geom_point(aes(y = tasa_punto, colour = "Predicción puntual"), size = 1.5, shape = 16) +
    geom_line(aes(y = tasa_obs, group = 1, colour = "Observada"), linewidth = 0.9) +
    geom_point(aes(y = tasa_obs, colour = "Observada", shape = banda), size = 1.5) +
    scale_colour_manual(values = c(`Predicción puntual` = COL_GLM, Observada = COL_OBSERVADO),
                        breaks = c("Predicción puntual", "Observada"), name = NULL) +
    scale_shape_manual(values = setNames(c(16L, 1L), BANDA_LABEL), name = NULL) +
    guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
    scale_y_continuous(labels = pct) +
    labs(x = NULL, y = "Tasa (% de los ocupados)") +
    theme_paper() + eje_periodos() +
    theme(legend.box = "vertical")   # D-078: leyendas en dos filas, sin recorte al ancho de la tesis
}
p8 <- plot_bandas(df_b) + facet_wrap(~ lectura + agregacion, ncol = 2, scales = "free_y") +
  labs(title = paste0(TARGET_LABEL[[target_boot]], ": bandas bootstrap (", bandas$n_draws, " réplicas)"),
       subtitle = e12d_subtitulo_rediseno("Bandas: 90 % (oscura) y 95 % (clara). Naranja: ventana observada. Rojo: trimestres de pandemia."))
exportar(p8, "bandas", 8, height = 7, pdf = FALSE)
for (l in c("total", "pseudo_hibrida")) for (a in names(AGREGACIONES_LABEL))
  exportar(plot_bandas(df_b %>% filter(lectura == LECTURAS_LABEL[[l]], agregacion == AGREGACIONES_LABEL[[a]])),
           paste0("bandas_", l, "_", a), 8, panel = paste(l, a, sep = "_"))

figuras <- bind_rows(figuras)
cat(sprintf("   %d figuras (%d PDF de panel; %d PNG: mosaicos del HTML + paneles) en %s\n",
            nrow(figuras), sum(!is.na(figuras$pdf)), sum(!is.na(figuras$png)), basename(DIR_FIGURAS_12D)))


# 🪫 4. Rmd → HTML ---------------------------------------------------------------
# PENDIENTE (D-100, PLAN_regla_A.md §3.7, fila J): la prosa del Rmd de abajo (esp. «Lectura y
# limitaciones») se reescribe después de ver el contrato nuevo, con el pase de estilo (D-076): τ por
# lectura, la frase «el total compensa porque el umbral se calibró sobre todos los ocupados» (deja de ser
# cierta para el bloque), la advertencia del placebo de D-093 desde campos del contrato y el primer bloque
# de horizonte con su n (claves$bloque_h1 y claves$n_trim_cob_h1, «1-8» fijo en el texto hasta entonces).
# Hasta esa reescritura el texto queda intacto.
cat("\n── 4. Reporte HTML ─────────────────────────────────────────────────\n")

tabs <- list(fuentes = fuentes, fid_e12b = tab_fid_e12b, fid_e12c = tab_fid_e12c, chequeo = tab_chequeo,
             theta = tab_theta, bloques = tab_bloques, modelos = tab_modelos, resumen = tab_resumen,
             metricas = tab_metricas, skill = tab_skill, horizonte = tab_horizonte,
             correlatos = tab_correlatos, cobertura = tab_cobertura, adelante = tab_adelante, claves = claves,
             textos = e12d_textos, figuras = figuras, labels = list(target = TARGET_LABEL, lectura = LECTURAS_LABEL,
                                              agregacion = AGREGACIONES_LABEL, variante = VARIANTES_LABEL))
path_tabs <- tempfile(fileext = ".rds")
saveRDS(tabs, path_tabs)

rmd_temp <- tempfile(fileext = ".Rmd")
con <- file(rmd_temp, open = "wt", encoding = "UTF-8")

writeLines('---
title: "Validación placebo por pseudo-retropredicción"
subtitle: "Etapa e12_placebo (e12a-e12d) · GLM · robustez (D-071) con el protocolo pre-registrado del paper"
date: "Generado: `r format(Sys.time(), \'%d/%m/%Y %H:%M\')`"
output:
  html_document:
    theme: flatly
    toc: true
    toc_float:
      collapsed: false
    toc_depth: 2
    number_sections: true
---', con)

writeLines(sprintf('
```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE)
suppressPackageStartupMessages({ library(tidyverse); library(knitr); library(kableExtra) })
tabs <- readRDS("%s")
K <- tabs$claves; L <- tabs$labels; TX <- tabs$textos
f1 <- function(x) formatC(x, format = "f", digits = 1, big.mark = ".", decimal.mark = ",")
f2 <- function(x) formatC(x, format = "f", digits = 2, big.mark = ".", decimal.mark = ",")
f4 <- function(x) formatC(x, format = "f", digits = 4, decimal.mark = ",")
fn <- function(x) format(x, big.mark = ".", decimal.mark = ",")
kb <- function(df, caption, digits = 2) {
  kable(df, caption = caption, digits = digits, format.args = list(big.mark = ".", decimal.mark = ",")) %%>%%
    kable_styling(bootstrap_options = c("striped", "condensed", "hover"), full_width = FALSE, font_size = 12)
}
fig <- function(i) knitr::include_graphics(tabs$figuras$png[tabs$figuras$indice == i & is.na(tabs$figuras$panel)])
ok <- function(x) ifelse(x, "✅", "❌")
```
', gsub("\\\\", "/", path_tabs)), con)

writeLines('
# Propósito y protocolo

Este reporte lee los contratos de `e12a`, `e12b` y `e12c` y no recalcula ningún estadístico. El
protocolo pre-registrado (`docs/placebo/PROTOCOLO.md`, commit `r K$protocolo_commit`) fija
targets, métricas y criterios de lectura antes de cualquier corrida.

**Qué valida:** que el procedimiento de la tesis (modelo estimado en `r TX$n_ventana` trimestres del overlap,
aplicado `r TX$n_hist` trimestres hacia atrás) recupera la historia de una variable cuya historia se
conoce; es decir, la transportabilidad temporal de P(Y|X). **Qué no valida:** P(formalidad nueva
| X) entre no asalariados antes del `r TX$rediseno`, que es inobservable por construcción.

Regla de X: X\\*(Y\\*) = X efectivo de producción − C3(Y\\*), sin ajustes por target. Tres targets con
rol pre-asignado: cobertura de salud paga (principal), subocupación horaria (caso difícil) y
empleo estatal (piso de error). Dos variantes por target: con y sin factores latentes θ (el
benchmark LASSO estándar que pidió el Referee 3). Desvío n.º 1 registrado: grilla ampliada del
umbral de calibración para targets de baja prevalencia.

Tres lecturas por target: **todos los ocupados** (test más exigente), **bloque no asalariado**
(el que la serie híbrida efectivamente predice: `condicion_formalidad` fuera de
{Formal, No formal}, regla de `e08k`) y **pseudo-híbrida** (verdad para asalariados + predicción
para el bloque). Dos agregaciones: clasificación con el umbral calibrado (como producción) y suma
de probabilidades. Todas las métricas se computan sobre los `r TX$n_hist` trimestres históricos, con y sin
pandemia. Las figuras muestran la variante con θ; la variante sin θ está en las tablas.

# Verificaciones del arnés

Ningún resultado se lee sin estas cuatro comprobaciones.

```{r fid11b}
kb(tabs$fid_e12b %>% mutate(ok = ok(ok)), "e12b: el arnés de entrenamiento reproduce el contrato de producción c07a (Y = formalidad)", digits = 6)
```

```{r fid11c}
kb(tabs$fid_e12c %>% mutate(ok = ok(ok)), "e12c: el arnés de predicción reproduce, fila por fila, la probabilidad guardada por e08b y las tasas/AUC/MAE de c08", digits = 8)
```

```{r chequeo}
kb(tabs$chequeo %>% mutate(ok = ok(ok)), "e12c reproduce el AUC test de e12b sobre las mismas claves de test (cada target, cada variante)", digits = 4)
```

```{r theta}
kb(tabs$theta %>% mutate(ok = ok(ok)), "θ del panel consolidado (08) vs theta_data del Modelo A (e07f/e12b): diferencia máxima", digits = 10)
```

Bloque no asalariado: la regla de la híbrida (`e08k`) y la categoría ocupacional coinciden salvo
en `r K$n_discordantes` de `r fn(K$n_ocupados)` ocupados. Se excluyen `r K$n_sin_theta` ocupados
sin θ, como hace producción.

```{r bloques}
kb(tabs$bloques, "Cruce condicion_formalidad × categoría ocupacional (todos los trimestres, ocupados con θ)", digits = 0)
```

# Targets y modelos (e12b)

```{r modelos}
kb(tabs$modelos %>% select(-label) %>% mutate(variante = L$variante[variante]),
   "Prevalencia ponderada (%), λ.1se, variables seleccionadas, AUC y Brier en test (20% del overlap), umbrales", digits = 4)
```

# Series observada vs. predicha (e12c)

Una figura por target, tres paneles por figura (cada panel se exporta además como PDF
aparte, con la estética de e08j). La serie gris es la observada. La zona roja son los trimestres de
pandemia y la naranja la ventana observada, que es la de entrenamiento (ahí la predicción es in-sample).

```{r f1, out.width="85%"}
fig(1)
```

```{r f2, out.width="85%"}
fig(2)
```

```{r f3, out.width="85%"}
fig(3)
```

# Métricas y skill

Skill = 1 − MAE(modelo) / MAE(ingenuo). N1 es la tasa constante igual a la media ponderada del
overlap; N2 es la tasa del mismo trimestre calendario en el overlap. Skill positivo: el método
agrega valor sobre el benchmark; skill ≤ 0: no agrega. Para el bloque no asalariado de la híbrida,
N1 y N2 se calculan sobre el universo por categoría ocupacional, que coincide con el bloque salvo
en `r K$n_discordantes` filas.

```{r f4, out.width="100%"}
fig(4)
```

```{r resumen}
kb(tabs$resumen %>% mutate(lectura = L$lectura[lectura], agregacion = L$agregacion[agregacion]),
   "Resumen con θ, sin pandemia: sesgo, MAE y máximo en pp; correlaciones de niveles y de cambios trimestrales; skill vs N1 y N2")
```

<details><summary>Tabla completa de métricas (variantes, lecturas, agregaciones, con y sin pandemia)</summary>
```{r metricas}
kb(tabs$metricas, paste0("Métricas de niveles y tendencias (", TX$n_hist, " trimestres históricos)"))
```
</details>

<details><summary>Tabla completa de skill</summary>
```{r skill}
kb(tabs$skill, "MAE del modelo, MAE de los benchmarks y skill")
```
</details>

# Horizonte

```{r f5, out.width="100%"}
fig(5)
```

```{r f6, out.width="100%"}
fig(6)
```

```{r horizonte}
kb(tabs$horizonte, "Lectura total, con θ, sin pandemia: promedios por bloque de 8 trimestres de distancia al overlap", digits = 3)
```

# Correlatos

Brecha predicho − observado por grupo, acumulada sobre los trimestres históricos sin pandemia.
La agregación por umbral exagera la brecha en grupos cuya probabilidad media está lejos del umbral;
la suma de probabilidades es la comparación justa entre grupos.

```{r f7, out.width="90%"}
fig(7)
```

```{r correlatos}
kb(tabs$correlatos %>% mutate(lectura = L$lectura[lectura]),
   "Mayores brechas (umbral) por target; bloque no asalariado, salvo empleo estatal (lectura total, el bloque está degenerado)", digits = 3)
```

# Bandas de incertidumbre (target principal)

Bandas análogas a `e09d`: `r K$n_draws` vectores de coeficientes bootstrap de e12b aplicados a cada
trimestre, clasificados con el umbral calibrado (o sumados como probabilidades). La cobertura
empírica es el porcentaje de trimestres históricos con la verdad dentro del IC95; el nominal es 95%.
Las bandas capturan solo la incertidumbre paramétrica, no la deriva del nivel ni el error muestral
de la serie observada.

```{r f8, out.width="100%"}
fig(8)
```

```{r cobertura}
kb(tabs$cobertura %>% mutate(lectura = L$lectura[lectura], agregacion = L$agregacion[agregacion]),
   "Cobertura empírica de las bandas (% de trimestres) y ancho medio del IC95 (pp)", digits = 1)
```

# Trimestres posteriores a la ventana (lectura aparte)

Con el panel P37, los trimestres observados posteriores a la ventana de entrenamiento (el 4T2025 con
la ventana canónica) quedan del lado opuesto a la retropredicción. Por el desvío n.º 2 del protocolo
(sección 10) no entran en ninguna de las métricas anteriores: se reportan aparte, con la brecha del
modelo y, como referencia, la de los benchmarks ingenuos N1 y N2 en esos mismos trimestres.

```{r adelante}
if (nrow(tabs$adelante) > 0) {
  kb(tabs$adelante %>% mutate(lectura = L$lectura[lectura], agregacion = L$agregacion[agregacion]),
     "Trimestres posteriores a la ventana: tasa observada y predicha, brecha del modelo y de N1/N2 (pp), AUC y Brier", digits = 3)
} else {
  cat("No hay trimestres observados posteriores a la ventana de entrenamiento en este panel.")
}
```

# Lectura y limitaciones

- **La discriminación se transporta; el nivel deriva.** Para `r L$target[[K$target_boot]]` el AUC
  por trimestre pasa de `r f4(K$auc_cob_h1)` (1-8 trimestres antes del overlap) a
  `r f4(K$auc_cob_h4)` (`r TX$bloque_ultimo` trimestres), pero la brecha de nivel con umbral crece de
  `r f2(K$brecha_cob_h1)` pp a `r f2(K$brecha_cob_h4)` pp. El error es de calibración temporal,
  no de ordenamiento.
- **Skill positivo en la predicción total, no en el bloque que usa la serie híbrida.** En cobertura, la
  predicción sobre todos los ocupados con suma de probabilidades tiene skill `r f2(K$skill_total_prob)`
  contra N1; en el bloque no asalariado con umbral, el MAE del modelo es `r f2(K$mae_noasal_umb)` pp
  contra `r f2(K$mae_naive_noasal)` pp de la tasa constante (skill `r f2(K$skill_noasal_umb)`).
- **La agregación por umbral es frágil con baja prevalencia.** En subocupación (umbral
  `r f4(K$umbral_sub)`) el bloque no asalariado queda con un sesgo de `r f2(K$sesgo_sub_umb)` pp
  por umbral y de `r f2(K$sesgo_sub_prob)` pp por suma de probabilidades; el total compensa porque
  el umbral se calibró sobre todos los ocupados. Producción agrega por umbral.
- **Las bandas paramétricas cubren poco:** entre `r f1(K$cobertura_ic95_rng[1])`% y
  `r f1(K$cobertura_ic95_rng[2])`% de los trimestres, contra el 95% nominal.
- **θ no cambia nada fuera de muestra:** la mayor diferencia de MAE entre las variantes con y sin θ,
  en cualquier target, lectura y agregación, es `r f2(K$delta_theta_max_pp)` pp.

Limitación de fondo: el placebo valida la transportabilidad temporal de P(Y|X) para variables
observadas; no puede validar P(formalidad nueva | X) entre no asalariados antes del rediseño.

# Fuentes

```{r fuentes}
kb(tabs$fuentes %>% mutate(fecha = format(fecha, "%Y-%m-%d %H:%M")), "Contratos leídos por este reporte")
```
', con)
close(con)

rmarkdown::render(input = rmd_temp, output_file = PATH_E12D_HTML, quiet = TRUE,
                  envir = new.env(parent = globalenv()))
unlink(c(rmd_temp, path_tabs))
cat("   HTML:", basename(PATH_E12D_HTML), "\n")


# 🪫 5. Contrato -----------------------------------------------------------------
contrato_e12d <- list(
  script           = "e12d_placebo_reporte.R",
  fecha            = Sys.time(),
  protocolo_commit = claves$protocolo_commit,
  sufijo_modelo    = SUFIJO_MODELO_GLM,
  variante_figuras = VARIANTE_REF,
  muestra_figuras  = MUESTRA_REF,
  n_min_grupo_fig  = PLACEBO_N_MIN_GRUPO_FIG,   # ronda v4 (Paper 35, 14/12/2026): la figura de correlatos excluye grupos con n menor
  html             = PATH_E12D_HTML,
  fuentes          = as.data.frame(fuentes),
  figuras          = as.data.frame(figuras),
  tablas           = list(modelos = as.data.frame(tab_modelos), resumen = as.data.frame(tab_resumen),
                          horizonte = as.data.frame(tab_horizonte), correlatos = as.data.frame(tab_correlatos),
                          cobertura = as.data.frame(tab_cobertura), adelante = as.data.frame(tab_adelante)),
  claves           = claves
)
saveRDS(contrato_e12d, PATH_E12D_CONTRATO)


# 📑 Checklist -----------------------------------------------------------------
cat("\n═══════════════════════════════════════════════════════════════════\n")
cat("  📋 RESUMEN SCRIPT e12d — REPORTE PLACEBO\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  Targets: %s | PDF de panel: %d | PNG mosaico: %d | variante en figuras: %s
",
            paste(TARGETS, collapse = ", "), sum(!is.na(figuras$pdf)), sum(!is.na(figuras$png)), VARIANTE_REF))
cat(sprintf("  AUC cobertura h%s %.4f → h%s %.4f | brecha %.2f → %.2f pp\n",
            e12d_bloques_h[1], claves$auc_cob_h1, e12d_bloques_h[4], claves$auc_cob_h4,
            claves$brecha_cob_h1, claves$brecha_cob_h4))
cat(sprintf("  Cobertura IC95: %.1f%% – %.1f%% | Δ MAE con/sin θ máx %.2f pp\n",
            claves$cobertura_ic95_rng[1], claves$cobertura_ic95_rng[2], claves$delta_theta_max_pp))
cat("\n  📑 CHECKLIST DE SALIDAS:\n")
for (pth in c(PATH_E12D_HTML, PATH_E12D_CONTRATO, na.omit(c(figuras$pdf, figuras$png)))) {
  cat(sprintf("  [%s] %s\n", if (file.exists(pth)) "✅" else "❌", basename(pth)))
}
cat("═══════════════════════════════════════════════════════════════════\n")

rm(c12b, c12c, series, metricas, skill, horizonte, correlatos, tabs, contrato_e12d)
invisible(gc(verbose = FALSE))

cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
cat("\n✅ Script e12d completado exitosamente\n")
