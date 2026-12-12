# ==============================================================================
# e09p_comp_ventanas.R — Comparativo de ventanas de entrenamiento: T4 vs T5
# ==============================================================================
# Proyecto: formality_doc (tesis)  |  Capa 6 — F5 del plan
#
# OBJETIVO: comparar, para cada familia (LPM/GLM/SLS), los modelos entrenados
# con 4 trimestres (2024_T4–2025_T3) vs 5 trimestres (+2025_T4), para decidir
# la ventana ganadora (D-005).
#
# DIMENSIONES DE COMPARACIÓN:
#   1. Desempeño del modelo (07a/07b): AUC test, AUC-PR, Hosmer-Lemeshow,
#      variables seleccionadas.
#   2. Calibración agregada por trimestre en ventana observada (08):
#      delta predicho-vs-observado. OJO asimetría: para T4, 2025_T4 es
#      out-of-sample (validación limpia); para T5 es in-sample.
#   3. Series híbridas publicadas de cada ventana, sobre los ocupados (D-112): nivel,
#      correlación y divergencia T4 vs T5 en los trimestres del modelo; antes,
#      retropredicción pura de la PEA en todos los trimestres (queda como `previo`).
#      D-100 (DD-3, DD-9): la clase es la del τ calibrado sobre todos los ocupados
#      (columna formalidad_clase_cal_ocup_<SUF>_pea), porque la serie pura clasifica a
#      todos los ocupados. Con la regla B esa columna es idéntica a la vigente y se lee
#      la vigente, así el contrato (que nombra la columna leída) sale igual que hasta D-099.
#
# INPUTS:  contratos 07a/07b/08 × {LPM,GLM,SLS} × {4T,5T} +
#          rdos/datos/08_panel_formalidad_{FAM}{SUF}.rds (6 paneles)
# OUTPUTS: rdos/reportes/e09p_comp_ventanas_metricas.csv
#          rdos/reportes/e09p_comp_ventanas_series.csv
#          rdos/reportes/e09p_comp_ventanas_resumen.txt
#          rdos/figuras/e09p_serie_T4vsT5_{FAM}.pdf
#          rdos/contratos/e09p_contrato_ventanas.rds
# ==============================================================================

suppressPackageStartupMessages({library(here); library(dplyr); library(tidyr); library(ggplot2)})
source(here::here("config", "parametros.R"))
source(here::here("lib", "theme_paper.R"))  # theme_paper() + paleta de la tesis
source(here::here("lib", "formato_es.R"))   # per_corto(), pct_coma() — estándar canónico
source(here::here("lib", "validaciones.R"))  # hard_stop(), campo_contrato() (§3.13 A14)

FAMILIAS <- c("LPM", "GLM", "SLS")
VENTANAS <- c("4T", "5T")

# Prefijos D-022 de los contratos por familia (letra del script creador)
PREF_07A <- c(LPM = "e07a", GLM = "e07f", SLS = "e07k")
PREF_07B <- c(LPM = "e07b", GLM = "e07g", SLS = "e07l")
PREF_08  <- c(LPM = "e08a", GLM = "e08b", SLS = "e08c")

`%||%` <- function(a, b) if (is.null(a)) b else a
DIR_FIG <- if (exists("DIR_FIGURAS")) DIR_FIGURAS else file.path(RUTA_OUTPUTS, "figuras")
dir.create(DIR_FIG, showWarnings = FALSE, recursive = TRUE)

leer_contrato <- function(nombre) {
  path <- file.path(DIR_CONTRATOS, nombre)
  if (!file.exists(path)) stop("Falta contrato: ", nombre)
  readRDS(path)
}

# ── 1. Tabla de métricas de modelo ───────────────────────────────────────────
cat("📊 1. Métricas de modelo (07a/07b/08)...\n")

metricas <- list()
comp_trims <- list()
# §3.13 A14 (DD-19): Hosmer-Lemeshow y n de prueba del GLM por ventana, del contrato de e07g
e09p_hl_stat_glm <- setNames(rep(NA_real_, length(VENTANAS)), VENTANAS)
e09p_n_test_glm  <- setNames(rep(NA_integer_, length(VENTANAS)), VENTANAS)
# D-100 (PLAN §3.13 B3): el H-L de las familias lineales (LPM, SLS) es de referencia, no un test
# formal; la nota sale del contrato de e07b/e07l (hl_nota) y va a una tabla nueva, al lado del p-valor
e09p_familias_hl_ref <- c("LPM", "SLS")   # modelos lineales: el H-L no aplica formalmente
e09p_hl_familia <- list()
for (fam in FAMILIAS) for (vent in VENTANAS) {
  suf <- paste0(fam, vent)
  c07a <- leer_contrato(sprintf("%s_contrato_lasso_%s.rds", PREF_07A[[fam]], suf))
  c07b <- leer_contrato(sprintf("%s_contrato_postlasso_%s.rds", PREF_07B[[fam]], suf))
  c08  <- leer_contrato(sprintf("%s_contrato_backcasting_%s.rds", PREF_08[[fam]], suf))

  if (fam == "GLM") {
    e09p_hl_stat_glm[[vent]] <- campo_contrato(c07b, "hl_stat", sprintf("e07g_%s", suf))
    e09p_n_test_glm[[vent]]  <- campo_contrato(c07b, "n_test",  sprintf("e07g_%s", suf))
  }

  e09p_hl_ref <- fam %in% e09p_familias_hl_ref
  e09p_hl_familia[[suf]] <- tibble(
    familia       = fam, ventana = vent,
    hl_pval_07b   = campo_contrato(c07b, "hl_pval", sprintf("%s_%s", PREF_07B[[fam]], suf)),
    hl_referencia = e09p_hl_ref,
    hl_nota       = if (e09p_hl_ref)
      campo_contrato(c07b, "hl_nota", sprintf("%s_%s", PREF_07B[[fam]], suf)) else NA_character_
  )

  ct <- c08$comp_por_trimestre %>% mutate(familia = fam, ventana = vent)
  comp_trims[[suf]] <- ct

  # D-046: los desvíos se miden entre la PROBABILIDAD MEDIA predicha y la tasa
  # observada (delta_pr_pp), sin umbral. Hasta D-046 se usaba la clasificación
  # con el umbral de Youden (delta_cl_pp), que con el ICH en el modelo se corrió
  # de 0,54 a 0,59 y desplazaba la tasa ~4 pp: medía el umbral, no el modelo.
  # TRIMESTRE_EXTRA_T5 (2025_T4): OOS para T4, in-sample para T5. Los nombres de
  # campo (delta_2025T4_pp, oos_2025T4) se conservan (D-098: el valor sale de config)
  delta_2025T4 <- ct$delta_pr_pp[ct$periodo == TRIMESTRE_EXTRA_T5]
  # delta máximo dentro de la ventana de ENTRENAMIENTO de cada modelo (config, D-098)
  trims_train <- if (vent == "4T") VENTANA_BASE_4T else c(VENTANA_BASE_4T, TRIMESTRE_EXTRA_T5)
  delta_max_train <- max(abs(ct$delta_pr_pp[ct$periodo %in% trims_train]))

  metricas[[suf]] <- tibble(
    familia = fam, ventana = vent,
    n_train        = c07a$n_train,
    auc_test_07a   = c07a$auc_test,
    auc_roc_07b    = c07b$auc_roc,
    auc_pr_07b     = c07b$auc_pr,
    hl_pval_07b    = c07b$hl_pval,
    n_vars_1se     = c07a$n_vars_sel_1se,
    n_vars_est_80  = c07a$n_vars_estables_80,
    mae_train_08   = c08$mae_global_train,
    delta_max_train_pp = delta_max_train,
    delta_2025T4_pp    = ifelse(length(delta_2025T4), delta_2025T4, NA_real_),
    oos_2025T4         = (vent == "4T")   # TRUE si 2025_T4 es out-of-sample
  )
}
hard_stop(!anyNA(e09p_hl_stat_glm) && !anyNA(e09p_n_test_glm),
          "e09p: falta hl_stat o n_test del GLM en alguna ventana")
tabla_metricas <- bind_rows(metricas)
e09p_hl_por_familia <- bind_rows(e09p_hl_familia)
write.csv(tabla_metricas, file.path(DIR_REPORTES, "e09p_comp_ventanas_metricas.csv"),
          row.names = FALSE)
print(as.data.frame(tabla_metricas), digits = 4)

# ── 2. Series de las dos ventanas ─────────────────────────────────────────────
# D-112: la serie de cada ventana es la híbrida publicada de esa ventana (formalidad_hibrida_<SUF>_pea, escrita
# por e08a/b/c con hibrida_regla()) sobre los ocupados, y la divergencia se mide en los trimestres del modelo
# (TRIMESTRES_SERIE_MODELO): desde el rediseño las dos ventanas son lo observado y meter esos trimestres inflaría
# la correlación. Se informa además solo el bloque predicho (divergencia_bloque). La construcción anterior
# (retropredicción pura de la PEA, desocupados incluidos, en todos los trimestres) queda como `previo`.
cat("\n📈 2. Series de las dos ventanas (esto carga 6 paneles, de a uno)...\n")
source(here::here("lib", "regla_hibrida.R"))   # bloque_predicho()
e09p_cf <- readRDS(PATH_02_PANEL_TAX)[, c("id_individuo_hist", "periodo_id", "condicion_formalidad")]
invisible(gc(verbose = FALSE))

series <- list(); series_previo <- list()
# D-100 (DD-3): con la regla A la columna _ocup (τ de todos los ocupados); con B la vigente (solo para `previo`)
e09p_patron_col <- if (REGLA_NIVEL == "A") "^formalidad_clase_cal_ocup_%s_pea$" else "^formalidad_clase_cal_%s_pea$"
for (fam in FAMILIAS) for (vent in VENTANAS) {
  suf <- paste0(fam, vent)
  path_panel <- file.path(DIR_DATOS, sprintf("08_panel_formalidad_%s.rds", suf))
  if (!file.exists(path_panel)) stop("Falta panel: ", path_panel)
  p <- readRDS(path_panel)
  # previo: la construcción anterior, sin cambios
  col_cal <- grep(sprintf(e09p_patron_col, suf), names(p), value = TRUE)[1]
  if (is.na(col_cal)) stop("No encuentro columna clase_cal_pea en ", suf,
                           " — columnas: ", paste(head(names(p), 40), collapse = ", "))
  series_previo[[suf]] <- p %>%
    filter(!is.na(.data[[col_cal]])) %>%
    group_by(periodo_id) %>%
    summarise(
      tasa = weighted.mean(.data[[col_cal]] == "Formal", pondera, na.rm = TRUE),
      n    = n(), .groups = "drop") %>%
    mutate(familia = fam, ventana = vent, columna = col_cal)
  # D-112: la híbrida publicada de la ventana, sobre los ocupados
  col_hib <- sprintf("formalidad_hibrida_%s_pea", suf)
  hard_stop(col_hib %in% names(p),
            paste0("e09p (D-112): el panel ", suf, " no trae ", col_hib, " (correr e08a/b/c con D-100)"),
            id = "F-09P-HIBRIDA", metrica = "columna híbrida en el panel (1 = sí)", valor = as.numeric(col_hib %in% names(p)), umbral = 1,
            universo = paste("panel", suf))
  # universo de la serie publicada (e11a l. 144, e09d): ocupados con alguna probabilidad estimada de su modelo
  col_pp <- sprintf("prob_formal_%s_pea", suf); col_pe <- sprintf("prob_formal_%s_edad", suf)
  hard_stop(all(c(col_pp, col_pe) %in% names(p)), paste0("e09p (D-112): el panel ", suf, " no trae ", col_pp, " y ", col_pe))
  q <- p[p$condicion_actividad %in% "Ocupado" & p[[col_hib]] %in% c("Formal", "Informal") &
           (!is.na(p[[col_pp]]) | !is.na(p[[col_pe]])),
         c("id_individuo_hist", "periodo_id", "pondera", col_hib)]
  rm(p); invisible(gc(verbose = FALSE))
  q$formal <- as.integer(q[[col_hib]] == "Formal")
  q$bloque <- bloque_predicho(dplyr::left_join(q[, c("id_individuo_hist", "periodo_id")], e09p_cf,
                                               by = c("id_individuo_hist", "periodo_id"),
                                               relationship = "many-to-one")$condicion_formalidad)
  s <- q %>%
    group_by(periodo_id) %>%
    summarise(tasa = weighted.mean(formal, pondera), tasa_bloque = weighted.mean(formal[bloque], pondera[bloque]),
              n = n(), .groups = "drop") %>%
    mutate(familia = fam, ventana = vent, columna = col_hib)
  series[[suf]] <- s
  rm(q); invisible(gc(verbose = FALSE))
  cat("   ✅", suf, "—", nrow(s), "trimestres | col:", col_hib, "\n")
}
rm(e09p_cf); invisible(gc(verbose = FALSE))
tabla_series        <- bind_rows(series) %>% arrange(familia, ventana, periodo_id)
tabla_series_previo <- bind_rows(series_previo) %>% arrange(familia, ventana, periodo_id)
write.csv(tabla_series, file.path(DIR_REPORTES, "e09p_comp_ventanas_series.csv"),
          row.names = FALSE)

# D-112 (F-09P-SERIE): la serie GLM de la ventana 4T es la titular publicada (e11i, redondeada por e11d)
e09p_sn  <- as.data.frame(campo_contrato(readRDS(PATH_CONTRATO_E11), "serie_nacional", "e11i"))
e09p_tit <- tabla_series %>% filter(familia == "GLM", ventana == "4T")
e09p_dif <- max(abs(100 * e09p_tit$tasa - 100 * e09p_sn$estimada_hibrida[match(e09p_tit$periodo_id, e09p_sn$periodo_id)]))
hard_stop(is.finite(e09p_dif) && e09p_dif <= TOL_13D_SERIE,
          sprintf("e09p (D-112): la serie GLM 4T difiere de 100 · estimada_hibrida de e11i en %.4f pp", e09p_dif),
          id = "F-09P-SERIE", valor = e09p_dif, umbral = TOL_13D_SERIE,
          metrica = "max |serie GLM 4T de e09p − 100 · estimada_hibrida de serie_nacional de e11i| (pp)",
          universo = "ocupados con clase híbrida", n = nrow(e09p_tit))
rm(e09p_sn, e09p_tit)

# ── 3. Divergencia entre ventanas ────────────────────────────────────────────
cat("\n📐 3. Divergencia T4 vs T5 por familia...\n")

e09p_divergencia <- function(tab, col, trims = NULL) {
  if (!is.null(trims)) tab <- tab %>% filter(periodo_id %in% trims)
  tab %>%
    select(periodo_id, familia, ventana, tasa = all_of(col)) %>%
    pivot_wider(names_from = ventana, values_from = tasa) %>%
    mutate(diff_pp = (`5T` - `4T`) * 100) %>%
    group_by(familia) %>%
    summarise(
      correlacion    = cor(`4T`, `5T`, use = "complete.obs"),
      diff_media_pp  = mean(diff_pp, na.rm = TRUE),
      diff_abs_media = mean(abs(diff_pp), na.rm = TRUE),
      diff_abs_max   = max(abs(diff_pp), na.rm = TRUE), .groups = "drop")
}
e09p_ventana <- sort(intersect(unique(tabla_series$periodo_id), TRIMESTRES_SERIE_MODELO))
diverg        <- e09p_divergencia(tabla_series, "tasa", e09p_ventana)
diverg_bloque <- e09p_divergencia(tabla_series, "tasa_bloque", e09p_ventana)
diverg_previo <- e09p_divergencia(tabla_series_previo, "tasa")
cat(sprintf("   Ventana de las medidas: %s a %s (%d trimestres)\n", e09p_ventana[1], e09p_ventana[length(e09p_ventana)],
            length(e09p_ventana)))
print(as.data.frame(diverg), digits = 4)
cat("   Solo el bloque predicho:\n"); print(as.data.frame(diverg_bloque), digits = 4)
cat("   Construcción anterior (previo):\n"); print(as.data.frame(diverg_previo), digits = 4)

# ── 4. Figuras ────────────────────────────────────────────────────────────────
tasa_obs_ref <- comp_trims[[paste0(FAMILIAS[1], "4T")]] %>%
  select(periodo, tasa_obs) %>% rename(periodo_id = periodo)

# figs. 9.18 a/b/c de la tesis — estándar canónico D-019/D-022 (portado del
# redibujo definitivo: 13_redibujar_figuras_audit.R §9.18, sin títulos internos,
# + 12_redibujar_fig918_ejes.R: lienzo 7x3.5 in y eje x en size 8)
for (fam in FAMILIAS) {
  d <- tabla_series %>% filter(familia == fam)
  g <- ggplot(d, aes(periodo_id, tasa, colour = ventana, group = ventana,
                     linetype = ventana)) +
    geom_line(linewidth = 0.8) +
    geom_point(data = tasa_obs_ref,
               aes(periodo_id, tasa_obs), inherit.aes = FALSE,
               colour = "black", shape = 18, size = 2.5) +
    # Paleta de la tesis: 4T (principal) azul acerado, 5T verde; linetype para B/N
    scale_colour_manual(values = c("4T" = COL_GLM, "5T" = COL_LPM)) +
    scale_linetype_manual(values = c("4T" = "solid", "5T" = "dashed")) +
    scale_x_discrete(labels = per_corto) +
    scale_y_continuous(labels = pct_coma(0)) +
    labs(x = NULL, y = "Tasa de formalidad", colour = "Ventana", linetype = "Ventana") +
    theme_paper(base_size = 10) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 8))
  ggsave(file.path(DIR_FIG, sprintf("e09p_serie_T4vsT5_%s.pdf", fam)),
         g, width = 7, height = 3.5, device = cairo_pdf)
  # D-078: el objeto impreso, junto al PDF, como hace guardar_figura() (para el paper)
  guardar_rds_figura(g, file.path(DIR_FIG, sprintf("e09p_serie_T4vsT5_%s.pdf", fam)))
}
cat("   ✅ Figuras guardadas en rdos/figuras/\n")

# ── 5. Contrato + resumen ─────────────────────────────────────────────────────
contrato_09d <- list(
  script    = "e09p_comp_ventanas.R",
  fecha     = Sys.time(),
  metricas  = tabla_metricas,
  series    = tabla_series,
  divergencia = diverg,
  # D-112: ventana de las medidas (TRIMESTRES_SERIE_MODELO), la divergencia solo en el bloque predicho y la
  # construcción anterior (retropredicción pura de la PEA en todos los trimestres)
  ventana_ini = e09p_ventana[1],
  ventana_fin = e09p_ventana[length(e09p_ventana)],
  ventana_n   = length(e09p_ventana),
  divergencia_bloque = diverg_bloque,
  previo = list(series = tabla_series_previo, divergencia = diverg_previo),
  comp_por_trimestre = bind_rows(comp_trims),
  # §3.13 A14: estadístico de Hosmer-Lemeshow y n de prueba del GLM (e07g), por ventana ("4T", "5T")
  hl_stat_glm = e09p_hl_stat_glm,
  n_test_glm  = e09p_n_test_glm,
  # D-100 (§3.13 B3): p-valor de H-L por familia y ventana con la marca de referencia
  # (hl_referencia = TRUE en LPM y SLS, modelos lineales) y la nota de e07b/e07l
  hl_por_familia = e09p_hl_por_familia,
  nota_asimetria = paste(
    "2025_T4 es out-of-sample para la ventana T4 (validación limpia) pero",
    "in-sample para T5. Una comparación simétrica exige LOCO-quarter (cf. 10f).")
)
saveRDS(contrato_09d, file.path(DIR_CONTRATOS, "e09p_contrato_ventanas.rds"))

sink(file.path(DIR_REPORTES, "e09p_comp_ventanas_resumen.txt"))
cat("COMPARATIVO DE VENTANAS T4 vs T5 —", format(Sys.time()), "\n\n")
cat("MÉTRICAS DE MODELO:\n"); print(as.data.frame(tabla_metricas), digits = 4)
cat("\nHOSMER-LEMESHOW POR FAMILIA (hl_referencia = TRUE: valor de referencia; la nota sale del contrato de e07b/e07l):\n")
print(as.data.frame(e09p_hl_por_familia %>% select(familia, ventana, hl_pval_07b, hl_referencia, hl_nota)), digits = 4)
cat("\nDIVERGENCIA DE SERIES:\n"); print(as.data.frame(diverg), digits = 4)
cat("\nDELTAS POR TRIMESTRE (ventana observada):\n")
print(as.data.frame(bind_rows(comp_trims) %>%
  select(familia, ventana, periodo, tasa_obs, tasa_pred_pr, delta_pr_pp, tasa_pred_cl, delta_cl_pp)), digits = 4)
cat("\nNOTA:", contrato_09d$nota_asimetria, "\n")
sink()

cat("\n✅ 09d completo. Contrato: e09p_contrato_ventanas.rds\n")
