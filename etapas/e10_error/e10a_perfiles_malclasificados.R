# ==============================================================================
# 🌟 e10a_perfiles_malclasificados.R
# ==============================================================================
# OBJETIVO: Anatomía de los casos mal clasificados por el GLM (capítulo D-015).
#           Universo: ventana + observados posteriores (TRIMESTRES_VALIDACION; en la
#           canónica, 4T2024–3T2025 + 4T2025 fuera de muestra), clase predicha con
#           umbral de calibración (D-005/D-007).
#           Mal clasificado = clase predicha ≠ observada. Se separan:
#             · FP (falso formal): predicho Formal, observado Informal
#             · FN (falso informal): predicho Informal, observado Formal
#           Secciones: tasas de error (global/trimestre/tipo de trabajador),
#           distancia al umbral (hipótesis de zona gris), perfiles medios
#           FP/FN vs bien clasificados, geografía del error (aglomerados),
#           árbol de decisión corto (reglas narrables del "por qué").
# D-100 (DD-9, regla del nivel de D-093): dos umbrales. La anatomía clasifica a todos
#           los ocupados, así que usa la columna _ocup (COL_CLASE_CAL_OCUP) y el τ
#           calibrado sobre todos los ocupados (umbral_calibracion_regla_B de e08b): es
#           el objeto de hasta D-099 y el campo umbral_calibracion de este contrato
#           conserva ese sentido. El bloque no asalariado (condicion_formalidad del
#           panel 02 fuera de NIVELES_CF_OBSERVADA, bloque_predicho()) suma tablas propias
#           con la columna vigente y el τ vigente (umbral_calibracion de e08b; con la
#           regla A, el del bloque), en los campos *_bloque. F-CONCORD controla la
#           columna vigente en el bloque y F-CONCORD-B la columna _ocup en todo el universo. Con la regla B los dos τ y
#           las dos columnas coinciden.
# VÍA LIVIANA (D-009): consume outputs 08 vigentes; NO re-estima nada;
#           no toca ningún contrato existente.
# INPUTS:   rdos/datos/08_panel_formalidad_{SUFIJO_MODELO_GLM}.rds
#           rdos/contratos/e08b_contrato_backcasting_{SUFIJO_MODELO_GLM}.rds
#           rdos/datos/02_panel_con_taxonomia.rds (PATH_02_PANEL_TAX: condicion_formalidad,
#             unida por id_individuo_hist y periodo_id para marcar el bloque, D-100)
# OUTPUTS:  rdos/contratos/e10a_contrato_perfiles_error.rds
#           rdos/reportes/e10a_perfiles_error_aglomerado.csv
#           rdos/reportes/e10a_perfiles_error_notas.txt
#           rdos/figuras/e10a_perfiles_error_*.pdf (6 figuras, en español)
# TIEMPO ESTIMADO: ~3 min
# ==============================================================================

t_inicio <- proc.time()

# ── 📦 Paquetes ──────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(ggplot2)
  library(rpart)
})

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "regla_hibrida.R"))   # D-100: bloque_predicho()

# Colores semánticos del capítulo (docs/PALETA_TESIS.md):
# azul = lo formal (FP predice Formal de más) · verde = lo informal (FN predice
# Informal de más) · gris = los bien clasificados (referencia)
COL_FP   <- "#3D6F92"   # azul medio acerado — falso formal
COL_FN   <- "#3A7D5C"   # verde medio        — falso informal
COL_BIEN <- "#4D4D4D"   # gris oscuro        — bien clasificado

# ── 📥 Cargar datos ──────────────────────────────────────────────────────────
cat("📥 Cargando panel 08 (", SUFIJO_MODELO_GLM, ")...\n", sep = "")
panel <- as.data.table(readRDS(PATH_08_PANEL_GLM))

c08 <- readRDS(PATH_08_CONTRATO_GLM)
# D-100 (DD-9): τ de la anatomía (todos los ocupados, la regla B) y τ del bloque (el vigente)
e10a_umbral_anatomia <- c08$umbral_calibracion_regla_B
e10a_umbral_bloque   <- c08$umbral_calibracion
hard_stop(!is.null(e10a_umbral_anatomia) && e10a_umbral_anatomia > 0 && e10a_umbral_anatomia < 1,
          "Umbral de calibración de todos los ocupados (umbral_calibracion_regla_B) inválido o ausente en contrato 08")
hard_stop(!is.null(e10a_umbral_bloque) && e10a_umbral_bloque > 0 && e10a_umbral_bloque < 1,
          "Umbral de calibración inválido en contrato 08")
cat("  Umbral de calibración (c08), todos los ocupados:", round(e10a_umbral_anatomia, 4),
    "| vigente (regla ", REGLA_NIVEL, "):", round(e10a_umbral_bloque, 4), "\n")

col_clase_cal      <- COL_CLASE_CAL_OCUP   # anatomía: τ de todos los ocupados (D-100, DD-3)
e10a_col_clase_vig <- COL_CLASE_CAL        # bloque: τ vigente
col_prob           <- paste0("prob_formal_", SUFIJO_MODELO_GLM, "_pea")
hard_stop(all(c(col_clase_cal, e10a_col_clase_vig, col_prob) %in% names(panel)),
          sprintf("e10a: al panel 08 le faltan %s, %s o %s (D-100)", col_clase_cal, e10a_col_clase_vig, col_prob))

# ── 🔧 Universo: verdad observada + predicción calibrada ─────────────────────
# Ventana de entrenamiento (TRIMESTRES_FORMALIDAD) + observados posteriores fuera de
# muestra (TRIMESTRES_POSTERIORES, D-098: en la canónica, 2025_T4; la medición oficial
# nueva continúa y esos trimestres no participaron del training). Los observados previos
# a la ventana (con D-098, 4T2023..3T2024) no entran: el universo es el de VALIDACIÓN.
TRIM_OOS      <- TRIMESTRES_POSTERIORES
trims_todos   <- c(TRIMESTRES_FORMALIDAD, TRIM_OOS)                     # = TRIMESTRES_VALIDACION

base <- panel[
  condicion_actividad == "Ocupado" &
  tipo_estimacion_pea == "Observado" &
  periodo_id %in% trims_todos &
  formalidad_empleo %in% c("Formal oficial", "Informal oficial") &
  !is.na(get(col_clase_cal))
]
rm(panel); gc(verbose = FALSE)

# D-100 (DD-9): el bloque no asalariado se marca con condicion_formalidad del panel 02 (el panel
# 08 no la trae, y con la regla A todo este universo tiene origen observado_dual, así que ni el
# panel ni el origen de la híbrida lo identifican). Unión por claves que conserva orden y n.
e10a_claves <- c("id_individuo_hist", "periodo_id")
hard_stop(all(e10a_claves %in% names(base)) && !"condicion_formalidad" %in% names(base),
          "e10a: el panel 08 no trae las claves de unión o ya trae condicion_formalidad")
e10a_cf <- as.data.table(readRDS(PATH_02_PANEL_TAX))[, c(e10a_claves, "condicion_formalidad"), with = FALSE]
hard_stop(!anyDuplicated(e10a_cf, by = e10a_claves),
          "e10a: el panel 02 tiene claves (id_individuo_hist, periodo_id) repetidas")
e10a_cf[, e10a_en_02 := TRUE]
e10a_n_base <- nrow(base)
base[e10a_cf, on = e10a_claves,
     `:=`(condicion_formalidad = i.condicion_formalidad, e10a_en_02 = i.e10a_en_02)]
rm(e10a_cf); gc(verbose = FALSE)
e10a_sin_02 <- base[, sum(!e10a_en_02 %in% TRUE)]
hard_stop(nrow(base) == e10a_n_base && e10a_sin_02 == 0L,
          sprintf("e10a: la unión con el panel 02 cambió el n o dejó %d filas del universo sin pareja", e10a_sin_02))
base[, e10a_en_02 := NULL]
base[, bloque := bloque_predicho(condicion_formalidad)]

base[, obs_formal  := as.integer(formalidad_empleo == "Formal oficial")]
base[, prob        := get(col_prob)]
base[, pred_formal := as.integer(get(col_clase_cal) == "Formal")]
base[, muestra     := fifelse(periodo_id %in% TRIM_OOS, "Fuera de muestra", "Ventana")]

# Consistencia interna: la clase calibrada debe reproducirse con el umbral del contrato.
# D-100 (DD-12, §3.5): F-CONCORD sobre la columna vigente con el τ vigente, en el bloque no
# asalariado (la población sobre la que se calibró ese τ con la regla A); F-CONCORD-B sobre la
# columna _ocup con el τ de todos los ocupados, en todo el universo.
e10a_n_bloque_concord <- base[bloque == TRUE, .N]
hard_stop(e10a_n_bloque_concord > 0, "e10a: el universo no tiene ocupados del bloque no asalariado")
concordancia_umbral <- base[bloque == TRUE, mean(as.integer(get(e10a_col_clase_vig) == "Formal") ==
                                                   as.integer(prob >= e10a_umbral_bloque))]
hard_stop(concordancia_umbral > DIAG_CONCORDANCIA_MIN,
          sprintf("Clase calibrada no reproduce el umbral del contrato (%.4f)", concordancia_umbral),
          id = "F-CONCORD", valor = concordancia_umbral, umbral = DIAG_CONCORDANCIA_MIN,
          metrica = "concordancia de la clase calibrada con el umbral del contrato",
          universo = "ocupados del bloque no asalariado con formalidad observada de TRIMESTRES_VALIDACION, columna vigente",
          n = e10a_n_bloque_concord)
e10a_concordancia_B <- base[, mean(pred_formal == as.integer(prob >= e10a_umbral_anatomia))]
hard_stop(e10a_concordancia_B > DIAG_CONCORDANCIA_MIN,
          sprintf("La columna _ocup no reproduce el τ de todos los ocupados del contrato (%.4f)", e10a_concordancia_B),
          id = "F-CONCORD-B", valor = e10a_concordancia_B, umbral = DIAG_CONCORDANCIA_MIN,
          metrica = "concordancia de la columna _ocup con umbral_calibracion_regla_B",
          universo = "ocupados con formalidad observada de TRIMESTRES_VALIDACION, columna _ocup",
          n = nrow(base))

# Resultado de clasificación
base[, resultado := fcase(
  pred_formal == obs_formal,           "Bien clasificado",
  pred_formal == 1L & obs_formal == 0L, "Falso formal",
  pred_formal == 0L & obs_formal == 1L, "Falso informal"
)]
base[, resultado := factor(resultado,
  levels = c("Bien clasificado", "Falso formal", "Falso informal"))]
base[, error := as.integer(resultado != "Bien clasificado")]

# Distancia (con signo y absoluta) al umbral de calibración (el de la anatomía, D-100)
base[, dist_umbral     := prob - e10a_umbral_anatomia]
base[, dist_umbral_abs := abs(dist_umbral)]

# ── 📊 Variables de perfil derivadas ─────────────────────────────────────────
base[, tipo_trabajador := fcase(
  categoria_ocupacional == "Empleado", "Asalariado",
  categoria_ocupacional %in% c("Patrón", "Cuenta Propia"), "Independiente",
  default = "Otro"
)]

base[, grupo_edad := fcase(
  edad < 25, "18-24",
  edad < 35, "25-34",
  edad < 45, "35-44",
  edad < 55, "45-54",
  edad >= 55, "55+"
)]

base[, educ_grupo := fcase(
  nivel_educ_obtenido2 %in% c("Sin instrucción", "Primaria Incompleta",
                              "Primaria Completa"),              "Hasta primaria",
  nivel_educ_obtenido2 == "Secundaria Incompleta",               "Secundaria incompleta",
  nivel_educ_obtenido2 == "Secundaria Completa",                 "Secundaria completa",
  nivel_educ_obtenido2 %in% c("Terciario Incompleto",
                              "Universitaria Incompleta"),       "Superior incompleta",
  nivel_educ_obtenido2 %in% c("Terciario Completo",
                              "Universitaria Completa"),         "Superior completa",
  default = NA_character_
)]

base[, mujer          := as.integer(sexo == "Mujeres")]
base[, sup_completa   := as.integer(educ_grupo == "Superior completa")]
base[, cuenta_propia  := as.integer(categoria_ocupacional == "Cuenta Propia")]
base[, nbi_flag       := as.integer(nbi == "Si")]  # niveles del panel: Si/No
hard_stop("Si" %in% levels(base$nbi), "Nivel 'Si' ausente en el factor nbi")

cat("  Universo:", format(nrow(base), big.mark = "."), "ocupados con verdad observada\n")
cat("    Ventana:        ", format(base[muestra == "Ventana", .N], big.mark = "."), "\n")
cat("    Fuera de muestra:", format(base[muestra == "Fuera de muestra", .N], big.mark = "."), "\n")

# Helpers de agregación ponderada
wmean <- function(x, w) weighted.mean(x, w, na.rm = TRUE)
wmedian <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  x <- x[ok]; w <- w[ok]
  if (!length(x)) return(NA_real_)
  o <- order(x)
  x <- x[o]; w <- w[o]
  x[which(cumsum(w) >= sum(w) / 2)[1]]
}

# ==============================================================================
# 🌟 SECCIÓN 1: TASAS DE ERROR — GLOBAL, POR TRIMESTRE, POR MUESTRA
# ==============================================================================
cat("\n═══ SECCIÓN 1: Tasas de error ═══\n")

# Convención de tasas:
#   tasa_error = mal clasificados / universo (ponderado)
#   tasa_fp    = falsos formales / informales observados  (1 - especificidad)
#   tasa_fn    = falsos informales / formales observados  (1 - sensibilidad)
calc_error <- function(dt, by_vars = NULL) {
  res <- dt[, .(
    n          = .N,
    n_error    = sum(error),
    tasa_error = wmean(error, pondera) * 100,
    tasa_fp    = wmean(pred_formal[obs_formal == 0L], pondera[obs_formal == 0L]) * 100,
    tasa_fn    = wmean(1 - pred_formal[obs_formal == 1L], pondera[obs_formal == 1L]) * 100,
    # composición del error por dirección (share de los errores ponderados)
    pct_error_fp = sum(pondera[resultado == "Falso formal"]) /
                   max(sum(pondera[error == 1L]), 1e-9) * 100
  ), by = by_vars]
  if (!is.null(by_vars)) setorderv(res, by_vars)
  res
}

tab_global    <- calc_error(base)
tab_muestra   <- calc_error(base, "muestra")
tab_trimestre <- calc_error(base, "periodo_id")

cat("\n  Global (ventana + fuera de muestra):\n")
print(tab_global)
cat("\n  Por muestra:\n")
print(tab_muestra)
cat("\n  Por trimestre:\n")
print(tab_trimestre)

# ── Tablas del bloque no asalariado (D-100, DD-9: campos *_bloque) ───────────
# El único lugar donde la clase del modelo entra en la serie: los ocupados del bloque con la
# columna vigente y el τ vigente (con la regla A, el calibrado sobre el bloque).
e10a_base_bloque <- base[bloque == TRUE,
                         .(periodo_id, muestra, categoria_ocupacional, pondera, obs_formal, prob,
                           pred_formal = as.integer(get(e10a_col_clase_vig) == "Formal"))]
e10a_base_bloque[, resultado := factor(fcase(
  pred_formal == obs_formal,           "Bien clasificado",
  pred_formal == 1L & obs_formal == 0L, "Falso formal",
  pred_formal == 0L & obs_formal == 1L, "Falso informal"),
  levels = c("Bien clasificado", "Falso formal", "Falso informal"))]
e10a_base_bloque[, error := as.integer(resultado != "Bien clasificado")]
e10a_tab_global_bloque    <- calc_error(e10a_base_bloque)
e10a_tab_muestra_bloque   <- calc_error(e10a_base_bloque, "muestra")
e10a_tab_trimestre_bloque <- calc_error(e10a_base_bloque, "periodo_id")
e10a_tab_catocup_bloque   <- calc_error(e10a_base_bloque, "categoria_ocupacional")
cat(sprintf("\n  Bloque no asalariado (columna vigente, τ = %.4f; n = %s):\n",
            e10a_umbral_bloque, format(nrow(e10a_base_bloque), big.mark = ".")))
print(e10a_tab_global_bloque)
print(e10a_tab_muestra_bloque)

# ── Fig 1: tasas FP/FN por trimestre (apiladas) ──────────────────────────────
# fig. 10.1 de la tesis — estándar canónico D-019/D-022 (portado del redibujo
# definitivo 13_redibujar_figuras_audit.R): coma decimal en las etiquetas y el
# eje y, lienzo 6,6 in + theme_paper(13), leyenda abajo. El título/subtítulo
# quedan solo para el HTML (guardar_figura los remueve del PDF).
fig1_dat <- melt(
  tab_trimestre[, .(periodo_id,
                    `Falso formal`   = tasa_error * pct_error_fp / 100,
                    `Falso informal` = tasa_error * (1 - pct_error_fp / 100))],
  id.vars = "periodo_id", variable.name = "tipo", value.name = "pp"
)
# La etiqueta «fuera de muestra» se ubica sobre la barra del último trimestre fuera de muestra
if (length(TRIM_OOS))
  hard_stop(max(TRIM_OOS) %in% tab_trimestre$periodo_id,
            "e10a: el último trimestre fuera de muestra no tiene filas en el universo")
p1 <- ggplot(fig1_dat, aes(x = periodo_id, y = pp, fill = tipo)) +
  geom_col(width = 0.6) +
  geom_text(data = tab_trimestre,
            aes(x = periodo_id, y = tasa_error, label = num_coma(tasa_error, 1)),
            inherit.aes = FALSE, vjust = -0.4, size = 3.4) +
  scale_fill_manual(values = c(`Falso formal` = COL_FP, `Falso informal` = COL_FN)) +
  scale_y_continuous(labels = lbl_coma(0), expand = expansion(mult = c(0, 0.1))) +
  # D-100: la etiqueta va en la mitad de la barra del último trimestre fuera de muestra (antes,
  # a una altura fija escrita a mano que no seguía a la barra)
  { if (length(TRIM_OOS))
      annotate("text", x = match(max(TRIM_OOS), tab_trimestre$periodo_id),
               y = tab_trimestre[periodo_id == max(TRIM_OOS), tasa_error] / 2, label = "fuera de\nmuestra",
               colour = "white", size = 3.0, lineheight = 0.9) } +
  labs(title = "Tasa de error de clasificación por trimestre",
       subtitle = sprintf("Umbral calibrado sobre todos los ocupados = %.3f; ponderado", e10a_umbral_anatomia),
       x = NULL, y = "Mal clasificados (% del universo)", fill = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom")

guardar_figura(p1, DIR_FIGURAS_10P, "tasas_trimestre", 1,
               width = ANCHO_CANON, height = 3.5)

# ==============================================================================
# 🌟 SECCIÓN 2: ERROR POR TIPO DE TRABAJADOR (empalme con 10n)
# ==============================================================================
cat("\n═══ SECCIÓN 2: Error por tipo de trabajador ═══\n")

tab_tipo    <- calc_error(base[tipo_trabajador %in% c("Asalariado", "Independiente")],
                          "tipo_trabajador")
tab_catocup <- calc_error(base[categoria_ocupacional %in%
                               c("Empleado", "Patrón", "Cuenta Propia")],
                          "categoria_ocupacional")

cat("\n  Por tipo de trabajador:\n")
print(tab_tipo)
cat("\n  Por categoría ocupacional:\n")
print(tab_catocup)

# ==============================================================================
# 🌟 SECCIÓN 3: DISTANCIA AL UMBRAL — HIPÓTESIS DE ZONA GRIS
# ==============================================================================
cat("\n═══ SECCIÓN 3: Distancia al umbral ═══\n")

# Hipótesis: el error se concentra en la zona gris de p̂ cercana al umbral,
# no en el interior de las clases.
bandas <- ARBOL_ERROR_BANDAS
zona_gris <- rbindlist(lapply(bandas, function(b) {
  data.table(
    banda            = sprintf("±%.2f", b),
    pct_errores      = base[error == 1L, wmean(dist_umbral_abs <= b, pondera)] * 100,
    pct_bien         = base[error == 0L, wmean(dist_umbral_abs <= b, pondera)] * 100,
    pct_universo     = base[, wmean(dist_umbral_abs <= b, pondera)] * 100
  )
}))
cat("\n  Concentración en la zona gris (|p̂ − umbral| ≤ banda):\n")
print(zona_gris)

mediana_dist <- base[, .(mediana_dist_abs = wmedian(dist_umbral_abs, pondera)), by = resultado]
cat("\n  Mediana de |p̂ − umbral| por resultado:\n")
print(mediana_dist)

# ── Fig 2: distribución de p̂ por resultado ───────────────────────────────────
p2 <- ggplot(base, aes(x = prob, colour = resultado, linetype = resultado)) +
  geom_density(linewidth = 0.8, adjust = 1.2) +
  geom_vline(xintercept = e10a_umbral_anatomia, linetype = "dashed",
             colour = COL_BANDA, linewidth = 0.5) +
  annotate("text", x = e10a_umbral_anatomia, y = Inf, label = "umbral",
           vjust = 1.5, hjust = -0.15, size = 3, colour = "#5B6273") +
  scale_colour_manual(values = c(`Bien clasificado` = COL_BIEN,
                                 `Falso formal`     = COL_FP,
                                 `Falso informal`   = COL_FN)) +
  scale_linetype_manual(values = c(`Bien clasificado` = "solid",
                                   `Falso formal`     = "dashed",
                                   `Falso informal`   = "dotted")) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(title = "Probabilidad predicha según resultado de la clasificación",
       x = "Probabilidad predicha de formalidad", y = "Densidad") +
  theme_paper()

guardar_figura(p2, DIR_FIGURAS_10P, "dist_umbral", 2, width = 6, height = 3.9)

# ==============================================================================
# 🌟 SECCIÓN 4: PERFILES MEDIOS — FP Y FN VS BIEN CLASIFICADOS
# ==============================================================================
cat("\n═══ SECCIÓN 4: Perfiles medios ═══\n")

perfil_por_grupo <- base[, .(
  n                    = .N,
  edad_media           = wmean(edad, pondera),
  pct_mujer            = wmean(mujer, pondera) * 100,
  pct_sup_completa     = wmean(sup_completa, pondera) * 100,
  pct_cuenta_propia    = wmean(cuenta_propia, pondera) * 100,
  pct_nbi              = wmean(nbi_flag, pondera) * 100,
  ich_medio            = wmean(ich_score, pondera),
  theta_A_medio        = wmean(theta_A, pondera),
  theta_B_medio        = wmean(theta_B, pondera),
  clima_educ_medio     = wmean(clima_educativo_hogar, pondera),
  antiguedad_media     = wmean(antiguedad, pondera),
  miembros_hogar_media = wmean(miembros_hogar, pondera),
  ingreso_real_mediano = wmedian(ingreso_real_total_individual[ingreso_real_total_individual > 0],
                                 pondera[ingreso_real_total_individual > 0]),
  pct_construccion     = wmean(seccion == "Construccion", pondera) * 100,
  pct_comercio         = wmean(seccion == "Comercio", pondera) * 100,
  pct_serv_domestico   = wmean(seccion == "Servicio Domestico", pondera) * 100,
  pct_admin_publica    = wmean(seccion == "Admin Publica y Defensa", pondera) * 100,
  dist_umbral_abs_med  = wmedian(dist_umbral_abs, pondera)
), by = resultado]
setorder(perfil_por_grupo, resultado)

cat("\n  Perfil medio por resultado:\n")
print(perfil_por_grupo)

# ── Diferencias estandarizadas (SMD) FP y FN vs bien clasificados ────────────
smd_num <- function(x, w, g, grupo, ref = "Bien clasificado") {
  ok <- !is.na(x)
  x <- x[ok]; w <- w[ok]; g <- g[ok]
  m1 <- wmean(x[g == grupo], w[g == grupo])
  m0 <- wmean(x[g == ref],   w[g == ref])
  v1 <- wmean((x[g == grupo] - m1)^2, w[g == grupo])
  v0 <- wmean((x[g == ref]   - m0)^2, w[g == ref])
  (m1 - m0) / sqrt((v1 + v0) / 2)
}

VARS_SMD <- c(
  edad                  = "Edad",
  mujer                 = "Mujer",
  sup_completa          = "Educación superior completa",
  cuenta_propia         = "Cuenta propia",
  nbi_flag              = "Hogar con NBI",
  ich_score             = "Índice de capital humano (ICH)",
  theta_A               = "Factor cognitivo",
  theta_B               = "Factor socioemocional",
  clima_educativo_hogar = "Clima educativo del hogar",
  antiguedad            = "Antigüedad laboral",
  miembros_hogar        = "Miembros del hogar"
)

tab_smd <- rbindlist(lapply(names(VARS_SMD), function(v) {
  data.table(
    variable = VARS_SMD[[v]],
    grupo    = c("Falso formal", "Falso informal"),
    smd      = c(smd_num(base[[v]], base$pondera, base$resultado, "Falso formal"),
                 smd_num(base[[v]], base$pondera, base$resultado, "Falso informal"))
  )
}))
tab_smd[, variable := factor(variable, levels = rev(VARS_SMD))]

cat("\n  Diferencias estandarizadas vs bien clasificados:\n")
print(dcast(tab_smd, variable ~ grupo, value.var = "smd"))

# ── Fig 3: dot plot de diferencias estandarizadas ────────────────────────────
p3 <- ggplot(tab_smd, aes(x = smd, y = variable, colour = grupo, shape = grupo)) +
  geom_vline(xintercept = 0, colour = COL_BANDA, linewidth = 0.5) +
  geom_point(size = 2.6) +
  scale_colour_manual(values = c(`Falso formal` = COL_FP, `Falso informal` = COL_FN)) +
  scale_shape_manual(values = c(`Falso formal` = 16, `Falso informal` = 17)) +
  labs(title = "Perfil de los mal clasificados respecto de los bien clasificados",
       subtitle = "Diferencias estandarizadas (ponderadas)",
       x = "Diferencia estandarizada", y = NULL) +
  theme_paper()

guardar_figura(p3, DIR_FIGURAS_10P, "perfil_smd", 3, width = 6, height = 4.6)

# ==============================================================================
# 🌟 SECCIÓN 5: GEOGRAFÍA DEL ERROR — AGLOMERADOS
# ==============================================================================
cat("\n═══ SECCIÓN 5: Error por aglomerado ═══\n")

tab_aglo <- calc_error(base, "aglomerado")
tab_aglo[, sesgo_fp_fn := tasa_error * (2 * pct_error_fp / 100 - 1)]  # pp: (FP − FN) sobre universo
setorder(tab_aglo, -tasa_error)

cat("\n  Ranking por tasa de error (top 10):\n")
print(head(tab_aglo, 10))

# ── Fig 4: tasa de error por aglomerado (descompuesta FP/FN) ─────────────────
fig4_dat <- melt(
  tab_aglo[, .(aglomerado,
               tasa_error,
               `Falso formal`   = tasa_error * pct_error_fp / 100,
               `Falso informal` = tasa_error * (1 - pct_error_fp / 100))],
  id.vars = c("aglomerado", "tasa_error"), variable.name = "tipo", value.name = "pp"
)
fig4_dat[, aglomerado := factor(aglomerado, levels = rev(tab_aglo$aglomerado))]

p4 <- ggplot(fig4_dat, aes(x = pp, y = aglomerado, fill = tipo)) +
  geom_col(width = 0.65) +
  scale_fill_manual(values = c(`Falso formal` = COL_FP, `Falso informal` = COL_FN)) +
  labs(title = "Tasa de error de clasificación por aglomerado",
       subtitle = "Descompuesta por dirección del error; ponderada",
       x = "Mal clasificados (% del universo del aglomerado)", y = NULL) +
  theme_paper()

guardar_figura(p4, DIR_FIGURAS_10P, "error_aglomerado", 4, width = 6.5, height = 7.5)

# ── Fig 5: sesgo neto (FP − FN) por aglomerado ───────────────────────────────
fig5_dat <- copy(tab_aglo)
fig5_dat[, aglomerado := factor(aglomerado,
                                levels = fig5_dat[order(sesgo_fp_fn), aglomerado])]
p5 <- ggplot(fig5_dat, aes(x = sesgo_fp_fn, y = aglomerado,
                           fill = sesgo_fp_fn > 0)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_vline(xintercept = 0, colour = "#070707", linewidth = 0.3) +
  scale_fill_manual(values = c(`TRUE` = COL_FP, `FALSE` = COL_FN)) +
  labs(title = "Sesgo neto del error por aglomerado",
       subtitle = "Positivo (azul): predomina el falso formal; negativo (verde): el falso informal",
       x = "Falsos formales − falsos informales (pp del universo)", y = NULL) +
  theme_paper()

guardar_figura(p5, DIR_FIGURAS_10P, "sesgo_aglomerado", 5, width = 6.5, height = 7.5)

# ── Perfil promedio del mal clasificado por aglomerado ───────────────────────
perfil_aglo <- base[error == 1L, .(
  n_error          = .N,
  edad_media       = wmean(edad, pondera),
  pct_sup_completa = wmean(sup_completa, pondera) * 100,
  pct_cuenta_propia = wmean(cuenta_propia, pondera) * 100,
  ich_medio        = wmean(ich_score, pondera),
  theta_A_medio    = wmean(theta_A, pondera),
  ingreso_real_mediano = wmedian(ingreso_real_total_individual[ingreso_real_total_individual > 0],
                                 pondera[ingreso_real_total_individual > 0])
), by = aglomerado]

# z-scores entre aglomerados para el heatmap (color = separador visual, exento)
vars_heat <- c("edad_media", "pct_sup_completa", "pct_cuenta_propia",
               "ich_medio", "theta_A_medio", "ingreso_real_mediano")
etiq_heat <- c(edad_media = "Edad media", pct_sup_completa = "% superior completa",
               pct_cuenta_propia = "% cuenta propia", ich_medio = "ICH medio",
               theta_A_medio = "Factor cognitivo medio",
               ingreso_real_mediano = "Ingreso real mediano")
heat <- copy(perfil_aglo)
for (v in vars_heat) heat[, (v) := (get(v) - mean(get(v))) / sd(get(v))]
heat_l <- melt(heat[, c("aglomerado", vars_heat), with = FALSE],
               id.vars = "aglomerado", variable.name = "var", value.name = "z")
heat_l[, var := factor(etiq_heat[as.character(var)], levels = etiq_heat)]
heat_l[, aglomerado := factor(aglomerado, levels = rev(tab_aglo$aglomerado))]

p6 <- ggplot(heat_l, aes(x = var, y = aglomerado, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = COL_FN, mid = "#FFFFFF", high = COL_FP,
                       midpoint = 0, name = "Desvío (z)") +
  labs(title = "Perfil promedio del mal clasificado por aglomerado",
       subtitle = "Desvíos estandarizados entre aglomerados; orden por tasa de error",
       x = NULL, y = NULL) +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.title = element_text(size = 9))

guardar_figura(p6, DIR_FIGURAS_10P, "perfil_aglo_heat", 6, width = 6.5, height = 8)

# ==============================================================================
# 🌟 SECCIÓN 6: ÁRBOL DE DECISIÓN CORTO — REGLAS NARRABLES DEL ERROR
# ==============================================================================
cat("\n═══ SECCIÓN 6: Árbol de decisión sobre el error ═══\n")

# Árbol de regresión (anova sobre error 0/1): las hojas particionan el universo
# en segmentos con tasa de error contrastante. Profundidad corta = narrable.
arbol_dat <- base[, .(
  error, pondera,
  edad, sexo, educ_grupo, categoria_ocupacional, seccion, calificacion,
  antiguedad, ich_score, theta_A, theta_B, clima_educativo_hogar,
  miembros_hogar, region
)]
arbol_dat[, educ_grupo := factor(educ_grupo)]
arbol_dat[, region := factor(region)]

set.seed(SEED_GLOBAL)
arbol <- rpart(
  error ~ . - pondera,
  data    = arbol_dat,
  weights = pondera / mean(pondera),
  method  = "anova",
  control = rpart.control(maxdepth = ARBOL_ERROR_MAXDEPTH, cp = ARBOL_ERROR_CP, minbucket = ARBOL_ERROR_MINBUCKET)
)

cat("\n  Estructura del árbol:\n")
print(arbol)

# Reglas por hoja: condición, tamaño, tasa de error, share del error total
frame     <- arbol$frame
hojas     <- as.integer(rownames(frame)[frame$var == "<leaf>"])
donde     <- as.integer(rownames(frame))[arbol$where]
w_total_e <- base[error == 1L, sum(pondera)]

reglas <- rbindlist(lapply(hojas, function(h) {
  ruta <- path.rpart(arbol, nodes = h, print.it = FALSE)[[1]]
  idx  <- donde == h
  data.table(
    nodo         = h,
    regla        = paste(ruta[-1], collapse = " & "),
    n            = sum(idx),
    pct_universo = sum(base$pondera[idx]) / sum(base$pondera) * 100,
    tasa_error   = wmean(base$error[idx], base$pondera[idx]) * 100,
    pct_error_total = sum(base$pondera[idx & base$error == 1L]) / w_total_e * 100,
    pct_error_fp = sum(base$pondera[idx & base$resultado == "Falso formal"]) /
                   max(sum(base$pondera[idx & base$error == 1L]), 1e-9) * 100
  )
}))
setorder(reglas, -tasa_error)

cat("\n  Reglas por hoja (ordenadas por tasa de error):\n")
print(reglas)

# ==============================================================================
# 🌟 SECCIÓN 7: NOTAS, CSV Y CONTRATO
# ==============================================================================
cat("\n═══ SECCIÓN 7: Outputs ═══\n")

# ── CSV por aglomerado ────────────────────────────────────────────────────────
path_csv <- file.path(DIR_REPORTES, "e10a_perfiles_error_aglomerado.csv")
fwrite(merge(tab_aglo, perfil_aglo, by = "aglomerado")[order(-tasa_error)], path_csv)
cat("  ✓", basename(path_csv), "\n")

# ── Notas ─────────────────────────────────────────────────────────────────────
path_notas <- file.path(DIR_REPORTES, "e10a_perfiles_error_notas.txt")
con <- file(path_notas, open = "wt", encoding = "UTF-8")
writeLines(c(
  "=== ANATOMÍA DE LOS CASOS MAL CLASIFICADOS — NOTAS (D-015 / F20a) ===",
  sprintf("Generado: %s | Modelo: %s | Umbral de calibración (todos los ocupados): %.4f",
          format(Sys.time(), "%Y-%m-%d %H:%M"), SUFIJO_MODELO_GLM, e10a_umbral_anatomia),
  sprintf("Regla vigente %s | umbral vigente (tablas del bloque no asalariado): %.4f",
          REGLA_NIVEL, e10a_umbral_bloque),
  "",
  sprintf("Universo: %s ocupados con formalidad observada (%s en ventana, %s fuera de muestra %s)",
          format(nrow(base), big.mark = "."),
          format(base[muestra == "Ventana", .N], big.mark = "."),
          format(base[muestra == "Fuera de muestra", .N], big.mark = "."), paste(TRIM_OOS, collapse = ", ")),
  "",
  sprintf("Tasa de error global (ponderada): %.2f%% — FP %.2f%% de los informales; FN %.2f%% de los formales",
          tab_global$tasa_error, tab_global$tasa_fp, tab_global$tasa_fn),
  sprintf("Composición del error: %.1f%% falso formal / %.1f%% falso informal",
          tab_global$pct_error_fp, 100 - tab_global$pct_error_fp),
  sprintf("Ventana %.2f%% vs fuera de muestra %.2f%%",
          tab_muestra[muestra == "Ventana", tasa_error],
          tab_muestra[muestra == "Fuera de muestra", tasa_error]),
  "",
  sprintf("--- Bloque no asalariado (columna vigente, umbral %.4f; %s ocupados) ---",
          e10a_umbral_bloque, format(nrow(e10a_base_bloque), big.mark = ".")),
  sprintf("  Tasa de error (ponderada): %.2f%% — FP %.2f%% de los informales; FN %.2f%% de los formales",
          e10a_tab_global_bloque$tasa_error, e10a_tab_global_bloque$tasa_fp, e10a_tab_global_bloque$tasa_fn),
  sprintf("  Ventana %.2f%% vs fuera de muestra %.2f%%",
          e10a_tab_muestra_bloque[muestra == "Ventana", tasa_error],
          e10a_tab_muestra_bloque[muestra == "Fuera de muestra", tasa_error]),
  "",
  "--- Zona gris (|p̂ − umbral| ≤ banda) ---",
  sprintf("  ±0.10: %.1f%% de los errores vs %.1f%% de los bien clasificados",
          zona_gris[banda == "±0.10", pct_errores], zona_gris[banda == "±0.10", pct_bien]),
  sprintf("  Mediana |p̂ − umbral|: bien %.3f | falso formal %.3f | falso informal %.3f",
          mediana_dist[resultado == "Bien clasificado", mediana_dist_abs],
          mediana_dist[resultado == "Falso formal", mediana_dist_abs],
          mediana_dist[resultado == "Falso informal", mediana_dist_abs]),
  "",
  "--- Aglomerados ---",
  sprintf("  Tasa de error: min %.1f%% (%s) — max %.1f%% (%s)",
          min(tab_aglo$tasa_error), tab_aglo[which.min(tasa_error), aglomerado],
          max(tab_aglo$tasa_error), tab_aglo[which.max(tasa_error), aglomerado]),
  sprintf("  Sesgo neto FP−FN: min %.1f pp (%s) — max %.1f pp (%s)",
          min(tab_aglo$sesgo_fp_fn), tab_aglo[which.min(sesgo_fp_fn), aglomerado],
          max(tab_aglo$sesgo_fp_fn), tab_aglo[which.max(sesgo_fp_fn), aglomerado]),
  "",
  "--- Árbol (hoja con mayor tasa de error) ---",
  sprintf("  %s", reglas$regla[1]),
  sprintf("  tasa de error %.1f%% | %.1f%% del universo | %.1f%% del error total",
          reglas$tasa_error[1], reglas$pct_universo[1], reglas$pct_error_total[1])
), con)
close(con)
cat("  ✓", basename(path_notas), "\n")

# ── Contrato ──────────────────────────────────────────────────────────────────
contrato_10p <- list(
  script             = "e10a_perfiles_malclasificados.R",
  fecha              = format(Sys.time(), "%Y-%m-%d %H:%M"),
  sufijo_modelo      = SUFIJO_MODELO_GLM,
  umbral_calibracion = e10a_umbral_anatomia,   # τ de todos los ocupados (sentido de hasta D-099, D-100)
  trimestre_oos      = TRIM_OOS,
  # Universo
  n_universo         = nrow(base),
  n_ventana          = base[muestra == "Ventana", .N],
  n_oos              = base[muestra == "Fuera de muestra", .N],
  n_errores          = base[error == 1L, .N],
  # Tasas globales (ponderadas, %)
  tasa_error_global  = tab_global$tasa_error,
  tasa_fp_global     = tab_global$tasa_fp,
  tasa_fn_global     = tab_global$tasa_fn,
  pct_error_fp       = tab_global$pct_error_fp,
  tasa_error_ventana = tab_muestra[muestra == "Ventana", tasa_error],
  tasa_error_oos     = tab_muestra[muestra == "Fuera de muestra", tasa_error],
  # Zona gris
  zona_gris          = as.data.frame(zona_gris),
  mediana_dist       = as.data.frame(mediana_dist),
  # Tablas citables
  tab_trimestre      = as.data.frame(tab_trimestre),
  tab_tipo_trabajador = as.data.frame(tab_tipo),
  tab_catocup        = as.data.frame(tab_catocup),
  tab_perfiles       = as.data.frame(perfil_por_grupo),
  tab_smd            = as.data.frame(dcast(tab_smd, variable ~ grupo, value.var = "smd")),
  tab_aglomerado     = as.data.frame(merge(tab_aglo, perfil_aglo, by = "aglomerado")[order(-tasa_error)]),
  tab_arbol          = as.data.frame(reglas),
  # Complejidad del árbol (para reportar la especificación)
  arbol_spec         = list(metodo = "anova", maxdepth = ARBOL_ERROR_MAXDEPTH, cp = ARBOL_ERROR_CP,
                            minbucket = ARBOL_ERROR_MINBUCKET, n_hojas = nrow(reglas)),
  # (D-100, campos nuevos, DD-9) regla vigente, columnas leídas y tablas del bloque no asalariado
  # (condicion_formalidad del panel 02 fuera de NIVELES_CF_OBSERVADA) con la columna vigente y el τ vigente
  regla_nivel             = REGLA_NIVEL,
  columna_anatomia        = col_clase_cal,
  columna_bloque          = e10a_col_clase_vig,
  umbral_bloque           = e10a_umbral_bloque,
  concordancia_bloque     = concordancia_umbral,
  concordancia_anatomia   = e10a_concordancia_B,
  n_bloque                = nrow(e10a_base_bloque),
  n_bloque_ventana        = e10a_base_bloque[muestra == "Ventana", .N],
  n_bloque_oos            = e10a_base_bloque[muestra == "Fuera de muestra", .N],
  tab_global_bloque       = as.data.frame(e10a_tab_global_bloque),
  tab_muestra_bloque      = as.data.frame(e10a_tab_muestra_bloque),
  tab_trimestre_bloque    = as.data.frame(e10a_tab_trimestre_bloque),
  tab_catocup_bloque      = as.data.frame(e10a_tab_catocup_bloque)
)

path_contrato <- file.path(DIR_CONTRATOS, "e10a_contrato_perfiles_error.rds")
saveRDS(contrato_10p, path_contrato)
cat("  ✓", basename(path_contrato), "\n")

# ── Checklist ─────────────────────────────────────────────────────────────────
cat("\n═══ CHECKLIST DE OUTPUTS ═══\n")
outputs <- c(
  file.path(DIR_FIGURAS_10P, "e10a_perfiles_error_tasas_trimestre_01.pdf"),
  file.path(DIR_FIGURAS_10P, "e10a_perfiles_error_dist_umbral_02.pdf"),
  file.path(DIR_FIGURAS_10P, "e10a_perfiles_error_perfil_smd_03.pdf"),
  file.path(DIR_FIGURAS_10P, "e10a_perfiles_error_error_aglomerado_04.pdf"),
  file.path(DIR_FIGURAS_10P, "e10a_perfiles_error_sesgo_aglomerado_05.pdf"),
  file.path(DIR_FIGURAS_10P, "e10a_perfiles_error_perfil_aglo_heat_06.pdf"),
  path_csv, path_notas, path_contrato
)
for (f in outputs) {
  cat(sprintf("  %s: %s\n", basename(f), ifelse(file.exists(f), "✓", "✗")))
}

rm(base, arbol_dat, e10a_base_bloque); gc(verbose = FALSE)
cat("\nTiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
