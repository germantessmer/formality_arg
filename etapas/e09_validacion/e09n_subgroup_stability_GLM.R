# ==============================================================================
# 🌟 e09n_subgroup_stability_GLM.R
# ==============================================================================
# OBJETIVO: Evaluar estabilidad del bridged GLM y del gap legacy-hybrid
#           por subgrupos (región, sector, género, edad, cat. ocupacional).
#           Incluye confusion matrix disaggregada y ECE.
# D-100 (DD-9, regla del nivel de D-093): el objeto no cambia. La clase del GLM es la
#           columna _ocup (COL_CLASE_CAL_OCUP: τ calibrado sobre todos los ocupados),
#           porque las tablas clasifican a todos los ocupados; con la regla B es la misma
#           columna que la vigente. La tabla por grupos sobre la serie híbrida y la fila
#           del bloque de la matriz de confusión con el τ del bloque salen de e13d.
#           Dos defectos previos corregidos en la misma pasada (D-100): (1) la medida
#           vieja se unía por posición de fila y ahora se une por claves
#           (id_individuo_hist, periodo_id) con hard_stop; (2) la verdad faltante de los
#           independientes del overlap se completaba con la propia predicción y ahora
#           queda fuera, con su n informado en el contrato.
# INPUTS:   rdos/datos/08_panel_formalidad_{SUFIJO_MODELO_SLS}.rds (columnas GLM)
#           rdos/datos/02_panel_con_taxonomia.rds (medida vieja, unida por claves)
# OUTPUTS:  rdos/reportes/e09n_subgroup_stability_notas.txt
#           rdos/figuras/e09n_subgroup_stability/e09n_subgroup_stability_gap_region_01.pdf
#           rdos/figuras/e09n_subgroup_stability/e09n_subgroup_stability_gap_sector_02.pdf
#           rdos/figuras/e09n_subgroup_stability/e09n_subgroup_stability_gap_catocup_03.pdf
#           rdos/figuras/e09n_subgroup_stability/e09n_subgroup_stability_ece_decile_04.pdf
#           rdos/contratos/e09n_contrato_subgroup.rds
#           (gap_* = fig. 9.12 de la tesis, estándar canónico D-019/D-022)
# TIEMPO ESTIMADO: ~2 min
# ==============================================================================

t_inicio <- proc.time()

# ── 📦 Paquetes ──────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(ggplot2)
  library(knitr)
  library(kableExtra)
})

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ── 📥 Cargar datos ──────────────────────────────────────────────────────────
cat("📥 Cargando panel 08 (hybrid)...\n")
panel08 <- as.data.table(readRDS(PATH_08_PANEL_CONSOLIDADO))

cat("📥 Cargando panel 02 (legacy)...\n")
e09n_claves <- c("id_individuo_hist", "periodo_id")   # las de e08a/b/c y e09o (D-054)
panel02 <- as.data.table(readRDS(PATH_02_PANEL_TAX))[
  , c(e09n_claves, "condicion_formalidad"), with = FALSE]
hard_stop(!anyDuplicated(panel02, by = e09n_claves),
          "e09n: el panel 02 tiene claves (id_individuo_hist, periodo_id) repetidas")
hard_stop(all(e09n_claves %in% names(panel08)) && !"condicion_formalidad" %in% names(panel08),
          "e09n: el panel 08 no trae las claves de unión o ya trae condicion_formalidad")

# Merge legacy into panel08. D-100 (defecto previo): hasta D-099 se asignaba por posición de
# fila; ahora es una unión por claves que conserva el orden y el n del panel 08 (update join).
panel02[, e09n_en_02 := TRUE]
e09n_n_panel08 <- nrow(panel08)
panel08[panel02, on = e09n_claves,
        `:=`(condicion_formalidad = i.condicion_formalidad, e09n_en_02 = i.e09n_en_02)]
hard_stop(nrow(panel08) == e09n_n_panel08, "e09n: la unión por claves con el panel 02 cambió el n del panel 08")
e09n_ocup_sin_02 <- panel08[condicion_actividad == "Ocupado", sum(!e09n_en_02 %in% TRUE)]
hard_stop(e09n_ocup_sin_02 == 0L,
          sprintf("e09n: %d ocupados del panel 08 sin su fila en el panel 02 (la medida vieja quedaría NA)",
                  e09n_ocup_sin_02))
panel08[, e09n_en_02 := NULL]
rm(panel02); gc()

# ── 🔧 Filtrar ocupados ─────────────────────────────────────────────────────
cat("🔧 Filtrando ocupados...\n")
ocup <- panel08[condicion_actividad == "Ocupado"]
cat("   N ocupados:", format(nrow(ocup), big.mark = "."), "\n")

# ── 📊 Variables derivadas ───────────────────────────────────────────────────
# Hybrid GLM: Formal/Informal
# Nombre dinámico de columnas GLM. D-100 (DD-3, DD-9): la clase con el τ calibrado sobre todos
# los ocupados (columna _ocup), el universo que estas tablas clasifican; igual a la vigente con B.
col_clase_cal_glm <- COL_CLASE_CAL_OCUP
col_prob_glm      <- paste0("prob_formal_", SUFIJO_MODELO_GLM, "_pea")
hard_stop(all(c(col_clase_cal_glm, col_prob_glm) %in% names(ocup)),
          sprintf("e09n: al panel 08 le faltan %s o %s (las escribe e08b, D-100)", col_clase_cal_glm, col_prob_glm))

ocup[, hybrid_formal := fifelse(get(col_clase_cal_glm) == "Formal", 1L, 0L)]

# Legacy: condicion_formalidad == "Formal" → 1 (excluir "No corresponde")
ocup[, legacy_formal := fifelse(condicion_formalidad == "Formal", 1L,
                         fifelse(condicion_formalidad == "No formal", 0L, NA_integer_))]

# Grupo etario
ocup[, grupo_edad := fcase(
  edad < 25, "18-24",
  edad < 35, "25-34",
  edad < 45, "35-44",
  edad < 55, "45-54",
  edad >= 55, "55+"
)]

# Employee vs non-wage
ocup[, tipo_trabajador := fcase(
  categoria_ocupacional == "Empleado", "Empleado",
  categoria_ocupacional %in% c("Patrón", "Cuenta Propia"), "Independiente",
  default = "Otro"
)]

# Excluir pandemia para análisis de gap
ocup[, pandemia := periodo_id %in% TRIMESTRES_PANDEMIA]

cat("   Ocupados con hybrid válido:", format(sum(!is.na(ocup$hybrid_formal)), big.mark = "."), "\n")
cat("   Ocupados con legacy válido:", format(sum(!is.na(ocup$legacy_formal)), big.mark = "."), "\n")

# ==============================================================================
# 🌟 SECCIÓN 1: SUBGROUP STABILITY — TASAS Y GAP POR SUBGRUPO
# ==============================================================================
cat("\n═══ SECCIÓN 1: Subgroup stability ═══\n")

# Función para calcular tasas ponderadas por subgrupo
calc_tasas <- function(dt, group_var) {
  result <- dt[!is.na(hybrid_formal) & pandemia == FALSE,
    .(
      n = .N,
      tasa_hybrid  = weighted.mean(hybrid_formal, pondera, na.rm = TRUE) * 100,
      tasa_legacy  = weighted.mean(legacy_formal, pondera, na.rm = TRUE) * 100,
      n_legacy     = sum(!is.na(legacy_formal))
    ),
    by = group_var
  ]
  result[, gap_pp := tasa_legacy - tasa_hybrid]
  setorderv(result, group_var)
  result
}

# ── 1a. Por región ───────────────────────────────────────────────────────────
cat("  Region...\n")
tab_region <- calc_tasas(ocup, "region")
print(tab_region)

# ── 1b. Por sexo ─────────────────────────────────────────────────────────────
cat("\n  Sexo...\n")
tab_sexo <- calc_tasas(ocup[sexo %in% c("Varones", "Mujeres")], "sexo")
print(tab_sexo)

# ── 1c. Por grupo etario ─────────────────────────────────────────────────────
cat("\n  Grupo etario...\n")
tab_edad <- calc_tasas(ocup[!is.na(grupo_edad)], "grupo_edad")
print(tab_edad)

# ── 1d. Por sector (top 8) ───────────────────────────────────────────────────
cat("\n  Sector...\n")
tab_sector <- calc_tasas(ocup[seccion != "Ns/Nc"], "seccion")
print(tab_sector)

# ── 1e. Por categoría ocupacional ────────────────────────────────────────────
cat("\n  Categoria ocupacional...\n")
tab_catocup <- calc_tasas(ocup[categoria_ocupacional %in%
  c("Empleado", "Patrón", "Cuenta Propia")], "categoria_ocupacional")
print(tab_catocup)

# ── 1f. Por tipo trabajador (employee vs independent) ────────────────────────
cat("\n  Tipo trabajador (Employee vs Independent)...\n")
tab_tipo <- calc_tasas(ocup[tipo_trabajador %in% c("Empleado", "Independiente")], "tipo_trabajador")
print(tab_tipo)

# ==============================================================================
# 🌟 SECCIÓN 2: FIGURAS DE GAP POR SUBGRUPO
# ==============================================================================
cat("\n═══ SECCIÓN 2: Figuras ═══\n")

# theme_paper() y colores canónicos cargados via funciones_comunes.R
# fig. 9.12 de la tesis — estándar canónico D-019/D-022 (portado del redibujo
# definitivo 13_redibujar_figuras_audit.R, líneas 755-830): los tres paneles a
# ancho completo e igual lienzo, coma decimal, sin título interno.

# ── Fig 1: Gap por región (fig. 9.12a) ───────────────────────────────────────
p_region <- ggplot(tab_region, aes(x = reorder(region, -gap_pp), y = gap_pp)) +
  geom_col(fill = COL_GLM, width = 0.6) +
  geom_text(aes(label = num_coma(gap_pp, 1)), vjust = -0.3, size = 3.3) +
  scale_y_continuous(labels = lbl_coma(0), expand = expansion(mult = c(0.02, 0.16))) +
  labs(x = NULL, y = "Brecha (pp)") +
  theme_paper(base_size = BASE_SIZE_CANON)

guardar_figura(p_region, DIR_FIGURAS_10N, "gap_region", 1, width = ANCHO_CANON, height = 2.3)

# ── Fig 2: Gap por sector (fig. 9.12b) ───────────────────────────────────────
# feedback de Germán (2026-07-08, 2.ª pasada de la pág. 112): etiquetas del eje x
# chicas, abreviadas y con tilde (los valores del panel vienen sin tilde)
SECC_ES <- c("Construccion" = "Construcción",
             "Servicios Personales y Comunitarios" = "Serv. personales",
             "Hoteleria y Gastronomia" = "Hotelería y gastr.",
             "Servicio Domestico" = "Serv. doméstico",
             "Agro y Mineria" = "Agro y minería",
             "Otros/Desconocido" = "Otros / descon.",
             "Admin Publica y Defensa" = "Admin. pública",
             "Informatica y Comunicaciones" = "Informática",
             "Profesionales y Administrativas" = "Prof. y admin.",
             "Financieras e Inmobiliarias" = "Financieras")
tab_sector_fig <- copy(tab_sector)
# OJO: as.character — si seccion queda factor, indexar SECC_ES usa los códigos
# enteros y las etiquetas se mezclan respecto de los valores
tab_sector_fig[, seccion := fcoalesce(unname(SECC_ES[as.character(seccion)]),
                                      as.character(seccion))]

p_sector <- ggplot(tab_sector_fig, aes(x = reorder(seccion, -gap_pp), y = gap_pp)) +
  geom_col(fill = COL_GLM, width = 0.6) +
  # etiquetas siempre FUERA de la barra (las negativas, debajo del extremo)
  geom_text(aes(label = num_coma(gap_pp, 1),
                vjust = ifelse(gap_pp >= 0, -0.3, 1.2)), size = 2.9) +
  scale_y_continuous(labels = lbl_coma(0), expand = expansion(mult = c(0.12, 0.14))) +
  labs(x = NULL, y = "Brecha (pp)") +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

guardar_figura(p_sector, DIR_FIGURAS_10N, "gap_sector", 2, width = ANCHO_CANON, height = 3.0)

# ── Fig 3: Gap por cat. ocupacional (fig. 9.12c) ─────────────────────────────
p_catocup <- ggplot(tab_catocup,
    aes(x = reorder(categoria_ocupacional, -gap_pp), y = gap_pp)) +
  geom_col(fill = COL_GLM, width = 0.5) +
  # barras grandes: etiqueta BLANCA dentro de la barra (pedido de Germán);
  # barras cortas: etiqueta gris oscura fuera (blanco sobre fondo no se vería)
  geom_text(aes(label = num_coma(gap_pp, 1),
                vjust = ifelse(abs(gap_pp) > 5,
                               ifelse(gap_pp >= 0, 1.3, -0.4),
                               ifelse(gap_pp >= 0, -0.3, 1.2)),
                colour = abs(gap_pp) > 5),
            size = 3.4, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey30")) +
  scale_y_continuous(labels = lbl_coma(0), expand = expansion(mult = c(0.10, 0.14))) +
  labs(x = NULL, y = "Brecha (pp)") +
  theme_paper(base_size = BASE_SIZE_CANON)

guardar_figura(p_catocup, DIR_FIGURAS_10N, "gap_catocup", 3, width = ANCHO_CANON, height = 2.3)

# ==============================================================================
# 🌟 SECCIÓN 3: CONFUSION MATRIX — EMPLOYEE VS NON-WAGE (OVERLAP)
# ==============================================================================
cat("\n═══ SECCIÓN 3: Confusion matrix por tipo trabajador ═══\n")

# Solo overlap: «Observado» en los trimestres de VALIDACIÓN (ventana + observados
# posteriores, D-098). Hasta D-098 todo lo «Observado» era eso mismo (filtro sin efecto
# con el vintage D-087); con D-098 lo «Observado» suma los trimestres previos a la
# ventana (4T2023..3T2024), que quedan fuera para conservar el universo de hoy.
overlap <- ocup[tipo_estimacion_pea == "Observado" &
                periodo_id %in% TRIMESTRES_VALIDACION &
                tipo_trabajador %in% c("Empleado", "Independiente")]
e09n_trimestres_validacion <- sort(unique(as.character(overlap$periodo_id)))
cat("  Trimestres del overlap (validación):", paste(e09n_trimestres_validacion, collapse = ", "), "\n")
cat("  Observados fuera del overlap (previos a la ventana), excluidos:",
    format(ocup[tipo_estimacion_pea == "Observado" & !periodo_id %in% TRIMESTRES_VALIDACION &
                tipo_trabajador %in% c("Empleado", "Independiente"), .N], big.mark = "."), "\n")

cat("  N overlap:", format(nrow(overlap), big.mark = "."), "\n")

# Ground truth: formalidad_empleo para overlap
overlap[, gt_formal := fcase(
  formalidad_empleo == "Formal oficial", 1L,
  formalidad_empleo == "Informal oficial", 0L,
  default = NA_integer_
)]

# D-100 (defecto previo): hasta D-099 la verdad faltante de los independientes se completaba
# con la propia predicción (relleno circular, aunque el comentario decía formalidad_valida). La
# verdad es solo la clasificación oficial: las filas sin ella quedan fuera de la matriz y del
# ECE, y su n por tipo de trabajador va al contrato.
e09n_n_sin_verdad <- vapply(c("Empleado", "Independiente"),
                            function(t) overlap[tipo_trabajador == t & is.na(gt_formal), .N], integer(1))
cat("  Overlap sin clasificación oficial (fuera de la matriz):",
    paste(names(e09n_n_sin_verdad), e09n_n_sin_verdad, sep = " = ", collapse = " | "), "\n")

# Predicted prob
overlap[, pred_prob := get(col_prob_glm)]

# Confusion matrix por tipo (almacenar métricas completas por tipo)
f1_por_tipo <- list()
confusion_rows <- list()
for (tipo in c("Empleado", "Independiente")) {
  sub <- overlap[tipo_trabajador == tipo & !is.na(gt_formal) & !is.na(hybrid_formal)]
  cat(sprintf("\n  --- %s (N=%s) ---\n", tipo, format(nrow(sub), big.mark = ".")))

  cm <- table(Predicted = sub$hybrid_formal, Actual = sub$gt_formal)
  if (all(c(0, 1) %in% rownames(cm)) && all(c(0, 1) %in% colnames(cm))) {
    tp <- cm["1", "1"]; tn <- cm["0", "0"]
    fp <- cm["1", "0"]; fn <- cm["0", "1"]
    acc <- (tp + tn) / sum(cm)
    prec <- tp / (tp + fp)
    rec  <- tp / (tp + fn)
    f1   <- 2 * prec * rec / (prec + rec)
    f1_por_tipo[[tipo]] <- f1
    confusion_rows[[tipo]] <- data.frame(
      type = tipo, n = nrow(sub),
      accuracy = round(acc, 3), precision = round(prec, 3),
      recall = round(rec, 3), f1 = round(f1, 3),
      stringsAsFactors = FALSE
    )
    cat(sprintf("  TP=%d  FP=%d  FN=%d  TN=%d\n", tp, fp, fn, tn))
    cat(sprintf("  Accuracy=%.3f  Precision=%.3f  Recall=%.3f  F1=%.3f\n",
                acc, prec, rec, f1))
  } else {
    cat("  Confusion matrix incompleta\n")
    print(cm)
    f1_por_tipo[[tipo]] <- NA_real_
  }
}
confusion_by_type <- do.call(rbind, confusion_rows)

# ==============================================================================
# 🌟 SECCIÓN 4: EXPECTED CALIBRATION ERROR (ECE) POR DECIL
# ==============================================================================
cat("\n═══ SECCIÓN 4: ECE por decil ═══\n")

# Solo overlap con probabilidades válidas
cal_data <- overlap[!is.na(pred_prob) & !is.na(gt_formal)]
cal_data[, decil := cut(pred_prob, breaks = quantile(pred_prob, probs = seq(0, 1, 0.1)),
                        include.lowest = TRUE, labels = paste0("D", 1:10))]

ece_tab <- cal_data[, .(
  n = .N,
  mean_pred = mean(pred_prob),
  mean_obs  = mean(gt_formal),
  abs_diff  = abs(mean(pred_prob) - mean(gt_formal))
), by = decil]

setorder(ece_tab, decil)

# ECE = weighted average of |mean_pred - mean_obs| by bin
ece_global <- weighted.mean(ece_tab$abs_diff, ece_tab$n)
cat(sprintf("  ECE global: %.4f (%.2f pp)\n", ece_global, ece_global * 100))
print(ece_tab)

# ECE by tipo_trabajador
for (tipo in c("Empleado", "Independiente")) {
  sub <- cal_data[tipo_trabajador == tipo]
  if (nrow(sub) > 100) {
    sub[, decil_t := cut(pred_prob, breaks = quantile(pred_prob, probs = seq(0, 1, 0.1)),
                         include.lowest = TRUE, labels = paste0("D", 1:10))]
    ece_sub <- sub[, .(
      n = .N,
      mean_pred = mean(pred_prob),
      mean_obs  = mean(gt_formal),
      abs_diff  = abs(mean(pred_prob) - mean(gt_formal))
    ), by = decil_t]
    ece_val <- weighted.mean(ece_sub$abs_diff, ece_sub$n)
    cat(sprintf("  ECE %s: %.4f (%.2f pp)\n", tipo, ece_val, ece_val * 100))
  }
}

# ── Fig 4: ECE reliability plot ──────────────────────────────────────────────
p_ece <- ggplot(ece_tab, aes(x = mean_pred, y = mean_obs)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = COL_BANDA) +
  geom_point(aes(size = n), color = COL_GLM) +
  geom_text(aes(label = decil), vjust = -1, size = 3) +
  scale_size_continuous(range = c(2, 8), guide = "none") +
  tr_labs(title = sprintf("GLM calibration by decile (ECE = %.3f)", ece_global),
       x = "Probabilidad predicha media", y = "Tasa de formalidad observada") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_paper()

guardar_figura(p_ece, DIR_FIGURAS_10N, "ece_decile", 4, width = 6, height = 6)

# ==============================================================================
# 🌟 SECCIÓN 5: NOTAS PARA PAPER
# ==============================================================================
cat("\n═══ SECCIÓN 5: Generando notas para paper ═══\n")

con <- file(file.path(DIR_REPORTES, "e09n_subgroup_stability_notas.txt"), "w")

cat("=== SUBGROUP STABILITY — NOTAS PARA EL PAPER ===\n", file = con)
cat(sprintf("Generado: %s\n", Sys.time()), file = con)
cat(sprintf("Clase del GLM: %s (τ calibrado sobre todos los ocupados, D-100; regla vigente %s)\n",
            col_clase_cal_glm, REGLA_NIVEL), file = con)
cat(sprintf("Overlap sin clasificación oficial, fuera de la matriz y del ECE: %s\n\n",
            paste(names(e09n_n_sin_verdad), e09n_n_sin_verdad, sep = " = ", collapse = ", ")), file = con)

cat("--- GAP LEGACY-HYBRID POR REGIÓN (pp, excl. pandemia) ---\n", file = con)
for (i in seq_len(nrow(tab_region))) {
  cat(sprintf("  %s: hybrid=%.1f%%, legacy=%.1f%%, gap=%.1f pp (N=%s)\n",
              tab_region$region[i], tab_region$tasa_hybrid[i],
              tab_region$tasa_legacy[i], tab_region$gap_pp[i],
              format(tab_region$n[i], big.mark = ".")), file = con)
}

cat("\n--- GAP POR SEXO ---\n", file = con)
for (i in seq_len(nrow(tab_sexo))) {
  cat(sprintf("  %s: hybrid=%.1f%%, legacy=%.1f%%, gap=%.1f pp\n",
              tab_sexo$sexo[i], tab_sexo$tasa_hybrid[i],
              tab_sexo$tasa_legacy[i], tab_sexo$gap_pp[i]), file = con)
}

cat("\n--- GAP POR GRUPO ETARIO ---\n", file = con)
for (i in seq_len(nrow(tab_edad))) {
  cat(sprintf("  %s: hybrid=%.1f%%, legacy=%.1f%%, gap=%.1f pp\n",
              tab_edad$grupo_edad[i], tab_edad$tasa_hybrid[i],
              tab_edad$tasa_legacy[i], tab_edad$gap_pp[i]), file = con)
}

cat("\n--- GAP POR CATEGORÍA OCUPACIONAL ---\n", file = con)
for (i in seq_len(nrow(tab_catocup))) {
  cat(sprintf("  %s: hybrid=%.1f%%, legacy=%.1f%%, gap=%.1f pp\n",
              tab_catocup$categoria_ocupacional[i], tab_catocup$tasa_hybrid[i],
              tab_catocup$tasa_legacy[i], tab_catocup$gap_pp[i]), file = con)
}

cat(sprintf("\n--- ECE GLOBAL: %.4f (%.2f pp) ---\n", ece_global, ece_global * 100), file = con)

close(con)
cat("  ✓ e09n_subgroup_stability_notas.txt\n")

# ==============================================================================
# 🏁 Checklist de outputs
# ==============================================================================
cat("\n═══ CHECKLIST DE OUTPUTS ═══\n")
outputs <- c(
  file.path(DIR_FIGURAS_10N, "e09n_subgroup_stability_gap_region_01.pdf"),
  file.path(DIR_FIGURAS_10N, "e09n_subgroup_stability_gap_sector_02.pdf"),
  file.path(DIR_FIGURAS_10N, "e09n_subgroup_stability_gap_catocup_03.pdf"),
  file.path(DIR_FIGURAS_10N, "e09n_subgroup_stability_ece_decile_04.pdf"),
  file.path(DIR_REPORTES, "e09n_subgroup_stability_notas.txt"),
  file.path(DIR_CONTRATOS, "e09n_contrato_subgroup.rds")
)
for (f in outputs) {
  cat(sprintf("  %s: %s\n", basename(f), ifelse(file.exists(f), "✓", "✗")))
}

# ==============================================================================
# 📦 CONTRATO: Escalares clave para trazabilidad
# ==============================================================================
cat("\n═══ Generando contrato 10n ═══\n")

contrato_10n <- list(
  script  = "e09n_subgroup_stability_GLM.R",
  fecha   = Sys.time(),
  # ECE global
  ece_global = ece_global,
  # F1 por tipo de trabajador
  f1_empleados       = f1_por_tipo[["Empleado"]],
  f1_independientes  = f1_por_tipo[["Independiente"]],
  # Gap summary: rango y mediana del gap legacy-hybrid por región
  gap_region_median  = median(tab_region$gap_pp),
  gap_region_min     = min(tab_region$gap_pp),
  gap_region_max     = max(tab_region$gap_pp),
  # Gap por categoría ocupacional
  gap_catocup        = setNames(tab_catocup$gap_pp, tab_catocup$categoria_ocupacional),
  # Gap por sexo
  gap_sexo           = setNames(tab_sexo$gap_pp, tab_sexo$sexo),
  # Subgroup tables for appendix
  tab_region         = as.data.frame(tab_region),
  tab_sexo           = as.data.frame(tab_sexo),
  tab_edad           = as.data.frame(tab_edad),
  # Confusion matrix by worker type
  confusion_by_type  = confusion_by_type,
  # Gap por sector de actividad
  tab_sector         = as.data.frame(tab_sector),
  # (D-098, campo nuevo) trimestres del overlap de la sección 3 (= TRIMESTRES_VALIDACION presentes).
  # No se llama trimestres_overlap: e09o ya usa ese nombre para la ventana (TRIMESTRES_FORMALIDAD).
  trimestres_validacion = e09n_trimestres_validacion,
  # (D-100, campos nuevos) columna de clase que leen las tablas (la _ocup, DD-9) y n del overlap
  # sin clasificación oficial por tipo de trabajador, que desde D-100 quedan fuera de la matriz
  columna_clase           = col_clase_cal_glm,
  n_overlap_sin_verdad    = e09n_n_sin_verdad
)

path_contrato_10n <- file.path(DIR_CONTRATOS, "e09n_contrato_subgroup.rds")
saveRDS(contrato_10n, path_contrato_10n)
cat("  ✓", basename(path_contrato_10n), "\n")

rm(panel08, ocup, overlap, cal_data); gc()
cat("\nTiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
