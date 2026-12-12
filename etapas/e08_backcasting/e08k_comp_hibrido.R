# 🌟 e08k_comp_hibrido.R 🌟 ####
# Reporte comparativo variable hibrida -- LPM vs GLM vs SLS (sufijo dinámico)
# Proyecto: formalidad_back  |  Capa 6 -- Reportes Comparativos
#
# Variable hibrida: combina ground truth (condicion_formalidad EPH, medida vieja)
# con predicciones calibradas de cada modelo para ocupados sin cobertura de la vieja medida.
# D-100 (DD-7): la hibrida y su origen ya no se rearman aca. Las escriben e08a/b/c en el panel
# (formalidad_hibrida_<SUF>_pea y origen_hibrida_<SUF>_pea, para todas las filas, con
# hibrida_regla() de lib/regla_hibrida.R) y este script las lee de cada familia. Con la regla A
# (REGLA_NIVEL, config §2) desde PRIMER_TRIMESTRE_REDISENO la serie es lo observado con la regla
# dual (origen "observado_dual", fuente «Observado dual»); con la regla B la fuente tiene los dos
# niveles de siempre. Las medidas que describen al modelo dentro de la serie (expansion, tasa del
# bloque predicho, diferencias y correlaciones entre hibridas, agregacion D-078) se calculan sobre
# TRIMESTRES_SERIE_MODELO (DD-8). La concordancia con la medida vieja y la retroprediccion pura
# clasifican a todos los ocupados y usan la columna _ocup (tau de todos los ocupados, DD-3).
#
# INPUT PRINCIPAL:
#   rdos/datos/08_panel_formalidad_{SLS_SUFIJO}.rds  (panel canonico: LPM+GLM+SLS integrados)
# INPUT AUXILIAR:
#   rdos/datos/02_panel_con_taxonomia.rds  (condicion_formalidad: medida vieja para n_obs_cf,
#   la concordancia S1, el denominador de la expansion y serie_old; no para la hibrida)
# INPUTS ESCALARES:
#   rdos/contratos/e08{a,b,c}_contrato_backcasting_{SUFIJO}.rds  x3
#
# ESTÉTICA:
#   theme_paper() + scale_color_modelos() + scale_fill_modelos() + guardar_figura()
#   coherente con 07e_/08b_/08c_/09a_/09b_
#   TRIM_OBS / TRIM_PANDEMIA desde parametros.R
#
# OUTPUT:
#   rdos/reportes/e08k_comp_hibrido.html
#   rdos/reportes/e08k_comp_hibrido_notas.txt
#   rdos/figuras/e08k_comp_hibrido/*.pdf (via guardar_figura)
#
# ESTRATEGIA:
#   - Panel leido UNA SOLA VEZ; gc() agresivo tras cada calculo [LN14]
#   - Hibrida y origen leidos del panel (D-100, DD-7); la fuente se etiqueta desde el origen
#   - Join condicion_formalidad: id_individuo + periodo_id [LN13]
#   - Objetos pasados al Rmd via save()/load() [L56]
#   - Secciones:
#       S0  Cobertura hibrida (Observado / Predicho, global y por trimestre)
#       S1  Consistencia GT vs prediccion (acuerdo vieja medida vs nueva)
#       S2  Series hibridas temporales (35 trims x 3 modelos)
#       S3  Expansion de cobertura (ganancia relativa a medida vieja)
#       S4  Correlacion: series hibridas entre modelos y vs backcasting puro
#       S5  Recomendacion para el paper

# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(knitr)
  library(kableExtra)
  library(ggplot2)
  library(patchwork)
  library(rmarkdown)
  library(scales)
  library(tictoc)
})

# 🔧 Cargar configuración y funciones ------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "regla_hibrida.R"))   # D-100: HIBRIDA_ORIGENES y HIBRIDA_TIPO_DESOCUP

# ── Nombres dinámicos de columnas por modelo ────────────────────────────────
# D-100 (DD-3): la concordancia con la medida vieja (S1) y la retroprediccion pura (S4) clasifican
# a todos los ocupados, así que leen la columna gemela _ocup (τ de todos los ocupados). Con la regla
# B es idéntica a la vigente (formalidad_clase_cal_<SUF>_pea), que este script ya no necesita.
e08k_col_cal_ocup_lpm <- paste0("formalidad_clase_cal_ocup_", SUFIJO_MODELO_LPM, "_pea")
e08k_col_cal_ocup_glm <- paste0("formalidad_clase_cal_ocup_", SUFIJO_MODELO_GLM, "_pea")
e08k_col_cal_ocup_sls <- paste0("formalidad_clase_cal_ocup_", SUFIJO_MODELO_SLS, "_pea")
COL_PROB_GLM       <- paste0("prob_formal_", SUFIJO_MODELO_GLM, "_pea")   # D-078: agregación por probabilidad
# D-109: probabilidades de la PEA del LPM y del SLS (las del LPM y el SLS recortadas a [0, 1] por e08a y e08c)
# para la agregación D-078 de la S5, la misma columna de la que sale la clase del bloque Predicho. La del GLM
# de la edad solo define, con la de la PEA, el universo de e09d.
e08k_col_prob_edad_glm <- paste0("prob_formal_", SUFIJO_MODELO_GLM, "_edad")
e08k_col_prob_pea_lpm  <- paste0("prob_formal_", SUFIJO_MODELO_LPM, "_pea")
e08k_col_prob_pea_sls  <- paste0("prob_formal_", SUFIJO_MODELO_SLS, "_pea")

# Híbrida y su origen de cada familia, escritas por e08a/b/c en el panel (D-100, DD-7; el patrón de
# nombre es el de COL_HIBRIDA y COL_ORIGEN_HIBRIDA de config, que nombran las del GLM)
COL_HIBRIDA_LPM <- paste0("formalidad_hibrida_", SUFIJO_MODELO_LPM, "_pea")
COL_HIBRIDA_GLM <- paste0("formalidad_hibrida_", SUFIJO_MODELO_GLM, "_pea")
COL_HIBRIDA_SLS <- paste0("formalidad_hibrida_", SUFIJO_MODELO_SLS, "_pea")
e08k_col_origen_lpm <- paste0("origen_hibrida_", SUFIJO_MODELO_LPM, "_pea")
e08k_col_origen_glm <- paste0("origen_hibrida_", SUFIJO_MODELO_GLM, "_pea")
e08k_col_origen_sls <- paste0("origen_hibrida_", SUFIJO_MODELO_SLS, "_pea")
hard_stop(identical(COL_HIBRIDA_GLM, COL_HIBRIDA) && identical(e08k_col_origen_glm, COL_ORIGEN_HIBRIDA),
          "e08k: los nombres de la híbrida GLM no coinciden con COL_HIBRIDA / COL_ORIGEN_HIBRIDA de config")
# D-109: el universo de la S5 es el de e09d, que lo arma con COL_PROB y COL_PROB_EDAD de config
hard_stop(identical(COL_PROB_GLM, COL_PROB) && identical(e08k_col_prob_edad_glm, COL_PROB_EDAD),
          "e08k: las probabilidades del GLM de la S5 no son COL_PROB / COL_PROB_EDAD de config (universo de e09d)")
# Fuente de la híbrida (etiquetas de este reporte) desde el origen. «Observado dual» existe solo con
# la regla A: con B ningún factor ni figura gana esa categoría (D-100, DD-7)
COL_FUENTE_LPM  <- paste0("fuente_", SUFIJO_MODELO_LPM)
COL_FUENTE_GLM  <- paste0("fuente_", SUFIJO_MODELO_GLM)
COL_FUENTE_SLS  <- paste0("fuente_", SUFIJO_MODELO_SLS)
e08k_niveles_fuente <- if (REGLA_NIVEL == "A") c("Observado", "Observado dual", "Predicho") else c("Observado", "Predicho")
e08k_fuente_de_origen <- function(origen) case_when(
  origen == "medida_vieja"   ~ "Observado",
  origen == "observado_dual" ~ "Observado dual",
  origen == "modelo"         ~ "Predicho",
  TRUE ~ NA_character_
)

# ⌛ Inicio contador de tiempo -------------------------------------------------

tic("09c - Comparativo Hibrido")
cat("===================================================================\n")
cat("SCRIPT 09c - COMPARATIVO VARIABLE HIBRIDA LPM / GLM / SLS\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

# 🪫 1. CARGA ----------------------------------------------------------------
cat("-- 1. Carga -----------------------------------------------------------\n")

PATH_PANEL   <- PATH_08_PANEL_CONSOLIDADO   # panel SLS ~110 cols (LPM+GLM+SLS integrados)
PATH_02_TAX  <- PATH_02_PANEL_TAX
PATH_C08_LPM <- PATH_08_CONTRATO_LPM
PATH_C08_GLM <- PATH_08_CONTRATO_GLM
PATH_C08_SLS <- PATH_08_CONTRATO_SLS

hard_stop(file.exists(PATH_PANEL),   paste0("No existe 08_panel_formalidad_", SUFIJO_MODELO_SLS, ".rds"))
hard_stop(file.exists(PATH_C08_LPM), paste0("No existe e08a_contrato_backcasting_", SUFIJO_MODELO_LPM, ".rds"))
hard_stop(file.exists(PATH_C08_GLM), paste0("No existe e08b_contrato_backcasting_", SUFIJO_MODELO_GLM, ".rds"))
hard_stop(file.exists(PATH_C08_SLS), paste0("No existe e08c_contrato_backcasting_", SUFIJO_MODELO_SLS, ".rds"))
dir.create(DIR_REPORTES, showWarnings = FALSE, recursive = TRUE)

c08_lpm <- readRDS(PATH_C08_LPM)
c08_glm <- readRDS(PATH_C08_GLM)
c08_sls <- readRDS(PATH_C08_SLS)
cat("   [OK] Contratos 08: LPM (", length(names(c08_lpm)),
    ") | GLM (", length(names(c08_glm)),
    ") | SLS (", length(names(c08_sls)), ") campos\n")
# D-100 (DD-4): τ de la regla vigente (el de la clase del bloque en la híbrida) y τ de todos los
# ocupados (el de la columna _ocup); los dos tienen que venir en los tres contratos
e08k_campos_tau <- c("umbral_calibracion", "umbral_calibracion_regla_B", "regla_nivel")
e08k_faltan_tau <- c(setdiff(e08k_campos_tau, names(c08_lpm)), setdiff(e08k_campos_tau, names(c08_glm)),
                     setdiff(e08k_campos_tau, names(c08_sls)))
hard_stop(length(e08k_faltan_tau) == 0,
          paste0("e08k: faltan campos de τ de D-100 en los contratos de e08a/b/c: ",
                 paste(unique(e08k_faltan_tau), collapse = ", ")))
# Frenos de D-100: los de presencia de campos y columnas van sin id (como los file.exists() de
# arriba); los invariantes llevan id y dejan su fila en controles.csv (D-068)
e08k_regla_contratos <- vapply(list(c08_lpm, c08_glm, c08_sls),
                               function(c08) identical(c08$regla_nivel, REGLA_NIVEL), logical(1))
hard_stop(all(e08k_regla_contratos),
          paste0("e08k: los contratos de e08a/b/c se escribieron con otra regla que la vigente (", REGLA_NIVEL, ")"),
          id = NULL, valor = sum(!e08k_regla_contratos), umbral = 0,
          metrica = "contratos de e08a/b/c escritos con otra regla que REGLA_NIVEL",
          universo = "contratos de e08a/b/c", n = length(e08k_regla_contratos))

# Columnas necesarias del panel [LN14: solo las imprescindibles]
cols_09c <- c(
  "id_individuo", "periodo_id", "pondera",
  "tipo_estimacion_pea",
  e08k_col_cal_ocup_lpm, e08k_col_cal_ocup_glm, e08k_col_cal_ocup_sls,
  COL_HIBRIDA_LPM,       COL_HIBRIDA_GLM,       COL_HIBRIDA_SLS,
  e08k_col_origen_lpm,   e08k_col_origen_glm,   e08k_col_origen_sls,
  COL_PROB_GLM,
  # D-109: universo de la serie publicada (el de e09d) y probabilidades de las tres familias para S5
  "condicion_actividad", e08k_col_prob_edad_glm, e08k_col_prob_pea_lpm, e08k_col_prob_pea_sls
)

cat("   Cargando panel SLS...\n")
panel_full <- readRDS(PATH_PANEL)
e08k_faltan_cols <- setdiff(cols_09c, names(panel_full))
hard_stop(length(e08k_faltan_cols) == 0,
          paste0("e08k: el panel consolidado no trae las columnas de D-100 (o alguna de hoy): ",
                 paste(e08k_faltan_cols, collapse = ", ")))
panel      <- panel_full[, cols_09c]
rm(panel_full); gc()
cat(sprintf("   [OK] Panel: %s obs x %d cols retenidas\n",
            format(nrow(panel), big.mark = ","), ncol(panel)))

n_panel_total <- nrow(panel)

# condicion_formalidad [LN13: join por id_individuo + periodo_id]
cat("   Cargando condicion_formalidad...\n")
panel_tax <- readRDS(PATH_02_TAX) %>%
  select(id_individuo, periodo_id, condicion_formalidad) %>%
  filter(!is.na(condicion_formalidad))
panel <- panel %>% left_join(panel_tax, by = c("id_individuo", "periodo_id"), relationship = "many-to-one")
rm(panel_tax); gc()
# D-109: el universo de la S5 tiene que ser fila por fila el del panel 08 (el de e09d, que no hace este join)
hard_stop(nrow(panel) == n_panel_total, "e08k: el join de condicion_formalidad cambió el número de filas del panel")
n_con_cf <- sum(!is.na(panel$condicion_formalidad))
cat(sprintf("   [OK] condicion_formalidad: %s obs con valor\n",
            format(n_con_cf, big.mark = ",")))

# 🪫 2. CONSTANTES Y HELPERS -------------------------------------------------
cat("\n-- 2. Constantes y helpers -------------------------------------------\n")

TRIM_OBS      <- TRIMESTRES_FORMALIDAD
TRIM_PANDEMIA <- TRIMESTRES_PANDEMIA
MODELOS       <- c("LPM","GLM","SLS")
# Rango del panel en los textos del reporte (D-098): derivado de config, sin literales
e08k_per         <- function(p) sub("(\\d{4})_T([1-4])", "\\1T\\2", p)                # "2016_T4" -> "2016T4"
e08k_rango_panel <- paste0(e08k_per(TRIMESTRES_PANEL[1]), "-", e08k_per(max(TRIMESTRES_PANEL)))

fmt_n   <- function(x) format(as.integer(x), big.mark = ",")
fmt_num <- function(x, d = 4) {
  if (is.null(x) || length(x) == 0 || is.na(x)) return("N/D")
  formatC(as.numeric(x), digits = d, format = "f")
}
fmt_pct <- function(x, d = 2) {
  if (is.null(x) || length(x) == 0 || is.na(x)) return("N/D")
  sprintf(paste0("%.", d, "f%%"), as.numeric(x))
}
safe_s <- function(fn, fb = NA_real_) {
  v <- tryCatch(fn(), error = function(e) fb)
  if (is.null(v) || length(v) == 0) return(fb)
  suppressWarnings(as.numeric(v[[1]]))
}

cat("   [OK] Helpers definidos\n")

# 🪫 3. VARIABLE HIBRIDA: LECTURA DEL PANEL (D-100, DD-7) ---------------------
#
# Regla (lib/regla_hibrida.R, la aplican e08a/b/c): con la regla A, en TRIMESTRES_OBSERVADOS y
# para tipo_estimacion_pea "Observado", la clasificación observada con la regla dual; si no, la
# medida vieja (condicion_formalidad en NIVELES_CF_OBSERVADA); si no, la clase calibrada del
# modelo. Con la regla B la primera rama no existe y la híbrida es la de hasta D-099.
cat("\n-- 3. Variable hibrida (leida del panel) -----------------------------\n")

panel <- panel %>%
  mutate(
    !!COL_FUENTE_LPM := e08k_fuente_de_origen(.data[[e08k_col_origen_lpm]]),
    !!COL_FUENTE_GLM := e08k_fuente_de_origen(.data[[e08k_col_origen_glm]]),
    !!COL_FUENTE_SLS := e08k_fuente_de_origen(.data[[e08k_col_origen_sls]])
  )

# Coherencia de la híbrida leída del panel (D-100). Por familia: el origen está en
# HIBRIDA_ORIGENES o es NA, la clase es NA si y solo si el origen es NA, y con la regla B no hay
# filas "observado_dual". Entre familias: lo observado (medida vieja y regla dual) no depende del
# modelo, así que el origen es el mismo en las tres y la clase de esas filas también. Contra la
# medida vieja que este script une del panel 02 (por id_individuo, la del productor es por
# id_individuo_hist): toda fila "medida_vieja" tiene condicion_formalidad en NIVELES_CF_OBSERVADA,
# y toda fila con condicion_formalidad en esos niveles es "medida_vieja" u "observado_dual".
e08k_discord_fam <- function(col_hib, col_orig) {
  o <- panel[[col_orig]]; h <- panel[[col_hib]]
  sum(!(is.na(o) | o %in% HIBRIDA_ORIGENES)) + sum(is.na(h) != is.na(o)) +
    sum(!(h[!is.na(h)] %in% c("Formal", "Informal"))) +
    if (REGLA_NIVEL == "A") 0L else sum(o %in% "observado_dual")
}
e08k_obs_lpm <- panel[[e08k_col_origen_lpm]] %in% c("medida_vieja", "observado_dual")
e08k_n_discord <- c(
  familias      = e08k_discord_fam(COL_HIBRIDA_LPM, e08k_col_origen_lpm) +
                  e08k_discord_fam(COL_HIBRIDA_GLM, e08k_col_origen_glm) +
                  e08k_discord_fam(COL_HIBRIDA_SLS, e08k_col_origen_sls),
  entre_modelos = sum(!(e08k_obs_lpm == (panel[[e08k_col_origen_glm]] %in% c("medida_vieja", "observado_dual")))) +
                  sum(!(e08k_obs_lpm == (panel[[e08k_col_origen_sls]] %in% c("medida_vieja", "observado_dual")))) +
                  sum(!((panel[[e08k_col_origen_lpm]][e08k_obs_lpm] == panel[[e08k_col_origen_glm]][e08k_obs_lpm] &
                         panel[[e08k_col_origen_lpm]][e08k_obs_lpm] == panel[[e08k_col_origen_sls]][e08k_obs_lpm] &
                         panel[[COL_HIBRIDA_LPM]][e08k_obs_lpm] == panel[[COL_HIBRIDA_GLM]][e08k_obs_lpm] &
                         panel[[COL_HIBRIDA_LPM]][e08k_obs_lpm] == panel[[COL_HIBRIDA_SLS]][e08k_obs_lpm]) %in% TRUE)),
  medida_vieja  = sum(panel[[e08k_col_origen_lpm]] %in% "medida_vieja" &
                        !(panel$condicion_formalidad %in% NIVELES_CF_OBSERVADA)) +
                  sum(panel$condicion_formalidad %in% NIVELES_CF_OBSERVADA & !e08k_obs_lpm)
)
hard_stop(sum(e08k_n_discord) == 0,
          paste0("e08k: la híbrida del panel no es coherente (", paste(names(e08k_n_discord), e08k_n_discord,
                 sep = " = ", collapse = " | "), ")"),
          id = NULL, valor = sum(e08k_n_discord), umbral = 0,
          metrica = "filas discordantes de la híbrida del panel (por familia, entre familias y contra la medida vieja)",
          universo = "panel consolidado de e08c", n = nrow(panel))
rm(e08k_obs_lpm)

cat(sprintf("   [OK] Hibrida leida del panel: LPM=%s | GLM=%s | SLS=%s obs con valor\n",
            fmt_n(sum(!is.na(panel[[COL_HIBRIDA_LPM]]))),
            fmt_n(sum(!is.na(panel[[COL_HIBRIDA_GLM]]))),
            fmt_n(sum(!is.na(panel[[COL_HIBRIDA_SLS]])))))

# 🪫 4. S0 -- COBERTURA HIBRIDA ----------------------------------------------
cat("\n-- 4. S0 Cobertura hibrida -------------------------------------------\n")

n_obs_cf <- sum(panel$condicion_formalidad %in% c("Formal","No formal"), na.rm=TRUE)

# D-100: N_Observado es la medida vieja (fuente «Observado») y N_Obs_dual la regla dual del rediseño
# (fuente «Observado dual», solo con la regla A: con B es cero). Pct_Obs suma las dos (lo observado
# de la híbrida), así con B es el de hasta D-099.
tab_s0_cob <- tibble(
  Modelo      = MODELOS,
  N_Observado = c(
    sum(panel[[COL_FUENTE_LPM]] == "Observado", na.rm=TRUE),
    sum(panel[[COL_FUENTE_GLM]] == "Observado", na.rm=TRUE),
    sum(panel[[COL_FUENTE_SLS]] == "Observado", na.rm=TRUE)
  ),
  N_Obs_dual  = c(
    sum(panel[[COL_FUENTE_LPM]] == "Observado dual", na.rm=TRUE),
    sum(panel[[COL_FUENTE_GLM]] == "Observado dual", na.rm=TRUE),
    sum(panel[[COL_FUENTE_SLS]] == "Observado dual", na.rm=TRUE)
  ),
  N_Predicho  = c(
    sum(panel[[COL_FUENTE_LPM]] == "Predicho", na.rm=TRUE),
    sum(panel[[COL_FUENTE_GLM]] == "Predicho", na.rm=TRUE),
    sum(panel[[COL_FUENTE_SLS]] == "Predicho", na.rm=TRUE)
  )
) %>%
  mutate(
    N_Total       = N_Observado + N_Obs_dual + N_Predicho,
    Pct_Obs       = round((N_Observado + N_Obs_dual) / N_Total * 100, 1),
    Pct_Obs_vieja = round(N_Observado / N_Total * 100, 1),
    Pct_Obs_dual  = round(N_Obs_dual  / N_Total * 100, 1),
    Pct_Pred      = round(N_Predicho  / N_Total * 100, 1)
  )

# Serie de cobertura por trimestre (fuente LPM es representativa -- Observado es identico para los 3)
cob_trim <- panel %>%
  filter(!is.na(tipo_estimacion_pea)) %>%
  group_by(periodo_id) %>%
  summarise(
    n_obs_pond  = sum(pondera[.data[[COL_FUENTE_LPM]] == "Observado"], na.rm = TRUE),
    n_dual_pond = sum(pondera[.data[[COL_FUENTE_LPM]] == "Observado dual"], na.rm = TRUE),   # D-100: cero con B
    n_pred_pond = sum(pondera[.data[[COL_FUENTE_LPM]] == "Predicho"],  na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    n_total  = n_obs_pond + n_dual_pond + n_pred_pond,
    pct_obs  = round((n_obs_pond + n_dual_pond) / n_total * 100, 1)
  ) %>%
  arrange(periodo_id)

trims_todos <- sort(unique(panel$periodo_id))
# D-100 (DD-8): trimestres en que la serie usa el modelo (con A, los anteriores al rediseño; con B,
# todos). Tienen que estar todos en el panel: si falta alguno, las medidas de abajo cambiarían de
# dominio sin aviso.
hard_stop(all(TRIMESTRES_SERIE_MODELO %in% trims_todos),
          paste0("e08k: trimestres de TRIMESTRES_SERIE_MODELO que no están en el panel: ",
                 paste(setdiff(TRIMESTRES_SERIE_MODELO, trims_todos), collapse = ", ")),
          id = NULL, valor = length(setdiff(TRIMESTRES_SERIE_MODELO, trims_todos)), umbral = 0,
          metrica = "trimestres de TRIMESTRES_SERIE_MODELO ausentes del panel",
          universo = "panel consolidado de e08c", n = length(TRIMESTRES_SERIE_MODELO))
e08k_n_trims_modelo <- length(TRIMESTRES_SERIE_MODELO)

cat(sprintf("   S0: Observado=%s | Predicho LPM=%s | GLM=%s | SLS=%s\n",
            fmt_n(n_obs_cf),
            fmt_n(tab_s0_cob$N_Predicho[1]),
            fmt_n(tab_s0_cob$N_Predicho[2]),
            fmt_n(tab_s0_cob$N_Predicho[3])))
cat("   [OK] S0\n")

# 🪫 5. S1 -- CONSISTENCIA GROUND TRUTH vs PREDICCION ------------------------
#
# En obs donde condicion_formalidad es valida Y tenemos prediccion:
# cuanto acuerda la prediccion calibrada con la medida vieja de registro.
# D-100 (DD-3): la medida vieja cubre a los asalariados, así que la clase que se compara es la de
# la columna _ocup (τ de todos los ocupados); con la regla B es la misma que hasta D-099.
cat("\n-- 5. S1 Consistencia GT vs Prediccion --------------------------------\n")

calc_cons <- function(pred_col) {
  d <- panel %>%
    filter(
      condicion_formalidad %in% c("Formal","No formal"),
      !is.na(.data[[pred_col]])
    ) %>%
    mutate(
      gt  = if_else(condicion_formalidad == "Formal", "Formal", "Informal"),
      ok  = (gt == .data[[pred_col]])
    )
  list(
    n      = nrow(d),
    pct_ok = round(mean(d$ok, na.rm = TRUE) * 100, 2),
    pct_ff = round(mean(d$ok[d$gt == "Formal"],   na.rm = TRUE) * 100, 2),
    pct_ii = round(mean(d$ok[d$gt == "Informal"], na.rm = TRUE) * 100, 2)
  )
}

cons_lpm <- calc_cons(e08k_col_cal_ocup_lpm)
cons_glm <- calc_cons(e08k_col_cal_ocup_glm)
cons_sls <- calc_cons(e08k_col_cal_ocup_sls)

tab_s1_cons <- tibble(
  Modelo          = MODELOS,
  N_comparados    = c(cons_lpm$n,      cons_glm$n,      cons_sls$n),
  Pct_acuerdo     = c(cons_lpm$pct_ok, cons_glm$pct_ok, cons_sls$pct_ok),
  Pct_Formal_ok   = c(cons_lpm$pct_ff, cons_glm$pct_ff, cons_sls$pct_ff),
  Pct_Informal_ok = c(cons_lpm$pct_ii, cons_glm$pct_ii, cons_sls$pct_ii)
)

cat(sprintf("   S1: acuerdo LPM=%.2f%% | GLM=%.2f%% | SLS=%.2f%%\n",
            cons_lpm$pct_ok, cons_glm$pct_ok, cons_sls$pct_ok))
cat("   [OK] S1\n")

# 🪫 6. S2 -- SERIES HIBRIDAS TEMPORALES -------------------------------------
cat("\n-- 6. S2 Series hibridas ---------------------------------------------\n")

calc_serie_hib <- function(hib_col) {
  panel %>%
    filter(!is.na(tipo_estimacion_pea)) %>%
    group_by(periodo_id) %>%
    summarise(
      n_formal = sum(pondera[.data[[hib_col]] == "Formal"],   na.rm = TRUE),
      n_total  = sum(pondera[!is.na(.data[[hib_col]])],       na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    mutate(tasa = round(n_formal / n_total * 100, 2)) %>%
    arrange(periodo_id)
}

serie_hib_lpm <- calc_serie_hib(COL_HIBRIDA_LPM)
serie_hib_glm <- calc_serie_hib(COL_HIBRIDA_GLM)
serie_hib_sls <- calc_serie_hib(COL_HIBRIDA_SLS)

n_trims_hib <- nrow(serie_hib_lpm)

serie_hib_long <- bind_rows(
  serie_hib_lpm %>% mutate(modelo = "LPM"),
  serie_hib_glm %>% mutate(modelo = "GLM"),
  serie_hib_sls %>% mutate(modelo = "SLS")
)

cat(sprintf("   S2: %d trims | media LPM=%.2f%% | GLM=%.2f%% | SLS=%.2f%%\n",
            n_trims_hib,
            mean(serie_hib_lpm$tasa, na.rm = TRUE),
            mean(serie_hib_glm$tasa, na.rm = TRUE),
            mean(serie_hib_sls$tasa, na.rm = TRUE)))
cat("   [OK] S2\n")

# 🪫 7. S3 -- EXPANSION DE COBERTURA -----------------------------------------
cat("\n-- 7. S3 Expansion de cobertura --------------------------------------\n")

# D-100 (DD-8): sobre TRIMESTRES_SERIE_MODELO (con A, en el rediseño la serie es observada y la
# expansión colapsaría; con B son todos los trimestres, como hasta D-099)
expan_trim <- panel %>%
  filter(!is.na(tipo_estimacion_pea), periodo_id %in% TRIMESTRES_SERIE_MODELO) %>%
  group_by(periodo_id) %>%
  summarise(
    n_vieja      = sum(pondera[condicion_formalidad %in% c("Formal","No formal")], na.rm = TRUE),
    n_pred_lpm   = sum(pondera[.data[[COL_FUENTE_LPM]] == "Predicho"], na.rm = TRUE),
    n_pred_glm   = sum(pondera[.data[[COL_FUENTE_GLM]] == "Predicho"], na.rm = TRUE),
    n_pred_sls   = sum(pondera[.data[[COL_FUENTE_SLS]] == "Predicho"], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    pct_exp_lpm = round(n_pred_lpm / n_vieja * 100, 1),
    pct_exp_glm = round(n_pred_glm / n_vieja * 100, 1),
    pct_exp_sls = round(n_pred_sls / n_vieja * 100, 1)
  ) %>%
  arrange(periodo_id)

exp_lpm_med <- round(mean(expan_trim$pct_exp_lpm, na.rm = TRUE), 1)
exp_glm_med <- round(mean(expan_trim$pct_exp_glm, na.rm = TRUE), 1)
exp_sls_med <- round(mean(expan_trim$pct_exp_sls, na.rm = TRUE), 1)

# Tasa de formalidad DENTRO del bloque Predicho por modelo y trimestre.
# El % de expansion es identico para los 3 modelos (mismo n "Predicho").
# Esta serie muestra las diferencias reales: tasa formal en obs nuevos.
# D-100 (DD-7 y DD-8): sobre TRIMESTRES_SERIE_MODELO, y con la regla A solo los ocupados (el
# bloque, clasificado con el τ del bloque): los desocupados potenciales se clasifican con el τ de
# todos los ocupados y mezclarlos mezclaría dos τ. Con B cubre, como hasta D-099, toda fila PEA con
# fuente «Predicho».
e08k_universo_tasa_pred <- if (REGLA_NIVEL == "A") "ocupados del bloque predicho" else "PEA del bloque predicho"
tasa_pred_trim <- panel %>%
  filter(!is.na(tipo_estimacion_pea), periodo_id %in% TRIMESTRES_SERIE_MODELO,
         REGLA_NIVEL != "A" | !(tipo_estimacion_pea %in% HIBRIDA_TIPO_DESOCUP)) %>%
  group_by(periodo_id) %>%
  summarise(
    tasa_pred_lpm = round(
      sum(pondera[.data[[COL_FUENTE_LPM]] == "Predicho" & .data[[COL_HIBRIDA_LPM]] == "Formal"], na.rm = TRUE) /
      sum(pondera[.data[[COL_FUENTE_LPM]] == "Predicho" & !is.na(.data[[COL_HIBRIDA_LPM]])],    na.rm = TRUE) * 100, 2),
    tasa_pred_glm = round(
      sum(pondera[.data[[COL_FUENTE_GLM]] == "Predicho" & .data[[COL_HIBRIDA_GLM]] == "Formal"], na.rm = TRUE) /
      sum(pondera[.data[[COL_FUENTE_GLM]] == "Predicho" & !is.na(.data[[COL_HIBRIDA_GLM]])],    na.rm = TRUE) * 100, 2),
    tasa_pred_sls = round(
      sum(pondera[.data[[COL_FUENTE_SLS]] == "Predicho" & .data[[COL_HIBRIDA_SLS]] == "Formal"], na.rm = TRUE) /
      sum(pondera[.data[[COL_FUENTE_SLS]] == "Predicho" & !is.na(.data[[COL_HIBRIDA_SLS]])],    na.rm = TRUE) * 100, 2),
    .groups = "drop"
  ) %>%
  arrange(periodo_id)

cat(sprintf("   S3: expansion promedio LPM=%.1f%% | GLM=%.1f%% | SLS=%.1f%% sobre medida vieja\n",
            exp_lpm_med, exp_glm_med, exp_sls_med))
cat(sprintf("        tasa formal en bloque Predicho (media): LPM=%.2f%% | GLM=%.2f%% | SLS=%.2f%%\n",
            mean(tasa_pred_trim$tasa_pred_lpm, na.rm=TRUE),
            mean(tasa_pred_trim$tasa_pred_glm, na.rm=TRUE),
            mean(tasa_pred_trim$tasa_pred_sls, na.rm=TRUE)))
cat("   [OK] S3\n")

# Delta promedio absoluto entre series híbridas (para contrato → 10_paper_html.R §4.4)
# Fuente: serie_hib_* ya calculadas arriba (S2). El delta es en escala pp (0-100).
# D-100 (DD-8): sobre TRIMESTRES_SERIE_MODELO (con A, en el rediseño las tres híbridas son la misma
# serie observada). Las tres series traen los mismos trimestres en el mismo orden.
e08k_desalineadas_hib <- !c(identical(serie_hib_lpm$periodo_id, serie_hib_glm$periodo_id),
                            identical(serie_hib_lpm$periodo_id, serie_hib_sls$periodo_id))
hard_stop(!any(e08k_desalineadas_hib),
          "e08k: las series híbridas de las tres familias no traen los mismos trimestres",
          id = NULL, valor = sum(e08k_desalineadas_hib), umbral = 0,
          metrica = "series híbridas GLM y SLS con otros trimestres que la del LPM",
          universo = "series híbridas de S2", n = nrow(serie_hib_lpm))
e08k_en_modelo <- serie_hib_lpm$periodo_id %in% TRIMESTRES_SERIE_MODELO
delta_prom_glm_mpl <- round(mean(abs(serie_hib_glm$tasa[e08k_en_modelo] - serie_hib_lpm$tasa[e08k_en_modelo]), na.rm = TRUE), 1)
delta_prom_glm_sls <- round(mean(abs(serie_hib_glm$tasa[e08k_en_modelo] - serie_hib_sls$tasa[e08k_en_modelo]), na.rm = TRUE), 1)
cat(sprintf("   S3+: delta promedio GLM-LPM=%.1f pp | GLM-SLS=%.1f pp (%d trimestres en que la serie usa el modelo)\n",
            delta_prom_glm_mpl, delta_prom_glm_sls, sum(e08k_en_modelo)))
# D-100 (DD-19, lista de Paper 12 del 27/11): RMSE por pares entre las híbridas, en pp y sin
# redondear (desde n_formal / n_total de cada trimestre), sobre los mismos trimestres
e08k_tasa_sin_redondeo <- function(s) 100 * s$n_formal[e08k_en_modelo] / s$n_total[e08k_en_modelo]
e08k_rmse <- function(a, b) sqrt(mean((e08k_tasa_sin_redondeo(a) - e08k_tasa_sin_redondeo(b))^2))
e08k_rmse_hib_lpm_glm <- e08k_rmse(serie_hib_lpm, serie_hib_glm)
e08k_rmse_hib_lpm_sls <- e08k_rmse(serie_hib_lpm, serie_hib_sls)
e08k_rmse_hib_glm_sls <- e08k_rmse(serie_hib_glm, serie_hib_sls)
e08k_rmse_hib <- c(e08k_rmse_hib_lpm_glm, e08k_rmse_hib_lpm_sls, e08k_rmse_hib_glm_sls)
hard_stop(all(is.finite(e08k_rmse_hib)),
          "e08k: RMSE entre híbridas no finito (trimestre sin peso en la híbrida)",
          id = NULL, valor = sum(!is.finite(e08k_rmse_hib)), umbral = 0,
          metrica = "RMSE por pares entre las híbridas no finitos",
          universo = "series híbridas sobre TRIMESTRES_SERIE_MODELO", n = sum(e08k_en_modelo))
rm(e08k_rmse_hib)
cat(sprintf("        RMSE entre híbridas: LPM-GLM=%.4f | LPM-SLS=%.4f | GLM-SLS=%.4f pp\n",
            e08k_rmse_hib_lpm_glm, e08k_rmse_hib_lpm_sls, e08k_rmse_hib_glm_sls))

# 🪫 8. S4 -- CORRELACION: SERIES HIBRIDAS vs ENTRE SI y vs BACKCASTING PURO -
cat("\n-- 8. S4 Correlacion series ------------------------------------------\n")

# Series backcasting puro (cal, universo ocupados: Observado + Backcasting)
calc_serie_back <- function(cal_col) {
  panel %>%
    filter(tipo_estimacion_pea %in% c("Observado","Backcasting")) %>%
    group_by(periodo_id) %>%
    summarise(
      n_formal = sum(pondera[.data[[cal_col]] == "Formal"],  na.rm = TRUE),
      n_total  = sum(pondera[!is.na(.data[[cal_col]])],      na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    mutate(tasa = round(n_formal / n_total * 100, 2)) %>%
    arrange(periodo_id)
}

# D-100 (DD-3): la retroprediccion pura clasifica a todos los ocupados: columna _ocup
serie_back_lpm <- calc_serie_back(e08k_col_cal_ocup_lpm)
serie_back_glm <- calc_serie_back(e08k_col_cal_ocup_glm)
serie_back_sls <- calc_serie_back(e08k_col_cal_ocup_sls)

# Serie medida vieja (condicion_formalidad = Formal / No formal, ponderada)
serie_old <- panel %>%
  filter(condicion_formalidad %in% c("Formal", "No formal")) %>%
  group_by(periodo_id) %>%
  summarise(
    n_formal = sum(pondera[condicion_formalidad == "Formal"], na.rm = TRUE),
    n_total  = sum(pondera, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(tasa = round(n_formal / n_total * 100, 2)) %>%
  arrange(periodo_id)

cat(sprintf("   Serie medida vieja: %d trimestres\n", nrow(serie_old)))

# D-078: agregación por probabilidad frente a clasificación con umbral (GLM; para el paper,
# CAPA_PRESENTACION §6 de formalidad_rev). Por trimestre, tasa con la clase calibrada menos tasa con
# la probabilidad predicha, en pp: en el bloque Predicho de la híbrida, y en la serie híbrida completa,
# donde la parte Observada es la misma por los dos caminos. Mismo universo que calc_serie_hib().
# D-100 (DD-8): sobre TRIMESTRES_SERIE_MODELO, filtrado antes del hard_stop de abajo (con A, en el
# rediseño el bloque predicho es mínimo y la medida describe al modelo solo donde la serie lo usa)
d_agg <- panel %>%
  filter(!is.na(tipo_estimacion_pea), !is.na(.data[[COL_HIBRIDA_GLM]]),
         periodo_id %in% TRIMESTRES_SERIE_MODELO) %>%
  transmute(periodo_id, pondera,
            predicho = .data[[COL_FUENTE_GLM]] == "Predicho",
            y_clase  = as.numeric(.data[[COL_HIBRIDA_GLM]] == "Formal"),
            y_prob   = if_else(predicho, .data[[COL_PROB_GLM]], y_clase))
hard_stop(!anyNA(d_agg$y_prob), "Agregación por probabilidad: hay observaciones del bloque Predicho sin probabilidad GLM")
agg_prob_trim <- d_agg %>%
  group_by(periodo_id) %>%
  summarise(
    dif_predicho_pp = 100 * sum((pondera * (y_clase - y_prob))[predicho], na.rm = TRUE) /
      sum(pondera[predicho], na.rm = TRUE),
    dif_hibrida_pp  = 100 * sum(pondera * (y_clase - y_prob), na.rm = TRUE) / sum(pondera, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(periodo_id)
rm(d_agg)
hard_stop(all(is.finite(agg_prob_trim$dif_predicho_pp)), "Agregación por probabilidad: trimestre sin bloque Predicho")
cat(sprintf("   Agregación por probabilidad (GLM): bloque Predicho media %.2f pp (de %.2f a %.2f) | híbrida media %.2f pp (de %.2f a %.2f)\n",
            mean(agg_prob_trim$dif_predicho_pp), min(agg_prob_trim$dif_predicho_pp), max(agg_prob_trim$dif_predicho_pp),
            mean(agg_prob_trim$dif_hibrida_pp), min(agg_prob_trim$dif_hibrida_pp), max(agg_prob_trim$dif_hibrida_pp)))

# 🪫 8b. S5 -- LAS TRES HIBRIDAS SOBRE LOS OCUPADOS (D-109) ------------------
# D-109 (Germán, 1/12, en la sesión de Paper 16: «A: figura sobre ocupados» y «A: pedirlas sobre
# ocupados»): S0, S2, S4 y la agregación D-078 se repiten sobre el universo de la serie publicada,
# el de e09d (ocupados con probabilidad del GLM de la PEA o de la edad, híbrida del GLM definida y
# ponderador), con las MISMAS filas para las tres familias. Nada de lo de arriba cambia: estos
# campos van al bloque «ocupados» del contrato, con los mismos nombres que los de la PEA.
cat("\n-- 8b. S5 Hibridas sobre ocupados (D-109) ----------------------------\n")
e08k_ocu <- panel %>%
  filter(condicion_actividad == "Ocupado",
         !is.na(.data[[COL_PROB_GLM]]) | !is.na(.data[[e08k_col_prob_edad_glm]]),
         .data[[COL_HIBRIDA_GLM]] %in% c("Formal", "Informal"),
         !is.na(pondera))
# Las tres familias tienen híbrida y origen en todas esas filas, y lo observado es común (S3 lo frena
# para el panel entero; acá se repite sobre el universo, que es lo que se publica)
e08k_ocu_faltan <- c(
  lpm = sum(!(e08k_ocu[[COL_HIBRIDA_LPM]] %in% c("Formal", "Informal"))),
  sls = sum(!(e08k_ocu[[COL_HIBRIDA_SLS]] %in% c("Formal", "Informal"))),
  origen = sum(!(e08k_ocu[[e08k_col_origen_glm]] %in% HIBRIDA_ORIGENES)) +
           sum(e08k_ocu[[e08k_col_origen_lpm]] != e08k_ocu[[e08k_col_origen_glm]], na.rm = TRUE) +
           sum(e08k_ocu[[e08k_col_origen_sls]] != e08k_ocu[[e08k_col_origen_glm]], na.rm = TRUE)
)
hard_stop(sum(e08k_ocu_faltan) == 0,
          paste0("e08k (D-109): en el universo de ocupados falta la híbrida de alguna familia o el origen difiere (",
                 paste(names(e08k_ocu_faltan), e08k_ocu_faltan, sep = " = ", collapse = " | "), ")"),
          id = NULL, valor = sum(e08k_ocu_faltan), umbral = 0,
          metrica = "filas del universo de ocupados sin híbrida LPM/SLS o con otro origen que el del GLM",
          universo = "ocupados del universo de e09d", n = nrow(e08k_ocu))
hard_stop(all(TRIMESTRES_SERIE_MODELO %in% unique(e08k_ocu$periodo_id)),
          "e08k (D-109): el universo de ocupados no trae todos los TRIMESTRES_SERIE_MODELO")

# Composición: conteos por origen sin ponderar (los de e09d$n_por_origen) y por trimestre, ponderados
# (la figura cob_trim_ocup_08) y sin ponderar
e08k_ocu_n_origen <- as.data.frame(table(origen = e08k_ocu[[e08k_col_origen_glm]]), stringsAsFactors = FALSE)
cob_trim_ocup <- e08k_ocu %>%
  group_by(periodo_id) %>%
  summarise(
    n_obs_pond   = sum(pondera[.data[[COL_FUENTE_GLM]] == "Observado"]),
    n_dual_pond  = sum(pondera[.data[[COL_FUENTE_GLM]] == "Observado dual"]),
    n_pred_pond  = sum(pondera[.data[[COL_FUENTE_GLM]] == "Predicho"]),
    n_obs_n      = sum(.data[[COL_FUENTE_GLM]] == "Observado"),
    n_dual_n     = sum(.data[[COL_FUENTE_GLM]] == "Observado dual"),
    n_pred_n     = sum(.data[[COL_FUENTE_GLM]] == "Predicho"),
    .groups = "drop"
  ) %>%
  # Como en el cob_trim de la PEA, n_total es el ponderado; los conteos sin ponderar llevan sufijo _n
  mutate(n_total       = n_obs_pond + n_dual_pond + n_pred_pond,
         n_total_n     = n_obs_n + n_dual_n + n_pred_n,
         pct_pred_pond = 100 * n_pred_pond / n_total,
         pct_pred_n    = 100 * n_pred_n / n_total_n,
         serie_modelo  = periodo_id %in% TRIMESTRES_SERIE_MODELO) %>%
  arrange(periodo_id)
e08k_ocu_n_total <- nrow(e08k_ocu)
# Porcentajes sin ponderar redondeados a un decimal, como Pct_Obs / Pct_Pred de tab_s0_cob en la PEA
e08k_ocu_pct <- function(o) round(100 * sum(e08k_ocu[[e08k_col_origen_glm]] %in% o) / e08k_ocu_n_total, 1)

# Series por familia sobre el universo (híbrida y retropredicción pura con la columna _ocup, DD-3) y la
# medida vieja; mismos trimestres en el mismo orden por construcción (mismas filas)
e08k_serie_ocu <- function(col) {
  e08k_ocu %>%
    group_by(periodo_id) %>%
    summarise(n_formal = sum(pondera[.data[[col]] == "Formal"], na.rm = TRUE),
              n_total  = sum(pondera[!is.na(.data[[col]])], na.rm = TRUE),
              .groups  = "drop") %>%
    mutate(tasa = round(n_formal / n_total * 100, 2)) %>%
    arrange(periodo_id)
}
ocu_hib_lpm  <- e08k_serie_ocu(COL_HIBRIDA_LPM)
ocu_hib_glm  <- e08k_serie_ocu(COL_HIBRIDA_GLM)
ocu_hib_sls  <- e08k_serie_ocu(COL_HIBRIDA_SLS)
ocu_back_lpm <- e08k_serie_ocu(e08k_col_cal_ocup_lpm)
ocu_back_glm <- e08k_serie_ocu(e08k_col_cal_ocup_glm)
ocu_back_sls <- e08k_serie_ocu(e08k_col_cal_ocup_sls)
e08k_ocu_series <- list(ocu_hib_lpm, ocu_hib_glm, ocu_hib_sls, ocu_back_lpm, ocu_back_glm, ocu_back_sls)
hard_stop(all(vapply(e08k_ocu_series, function(s) identical(s$periodo_id, ocu_hib_glm$periodo_id), logical(1))) &&
            all(vapply(e08k_ocu_series, function(s) all(s$n_total > 0), logical(1))),
          "e08k (D-109): las series sobre ocupados no traen los mismos trimestres o hay un trimestre sin peso")
e08k_ocu_en_modelo <- ocu_hib_glm$periodo_id %in% TRIMESTRES_SERIE_MODELO

# Correlaciones (sobre las tasas redondeadas, como S4) y RMSE (sin redondear, como DD-19), en los
# trimestres en que la serie usa el modelo
e08k_ocu_mat <- data.frame(LPM_hib = ocu_hib_lpm$tasa, GLM_hib = ocu_hib_glm$tasa, SLS_hib = ocu_hib_sls$tasa,
                           LPM_back = ocu_back_lpm$tasa, GLM_back = ocu_back_glm$tasa, SLS_back = ocu_back_sls$tasa)[e08k_ocu_en_modelo, ]
cor_mat_ocup <- round(cor(e08k_ocu_mat), 4)
rownames(cor_mat_ocup) <- colnames(cor_mat_ocup) <-
  c("LPM hib.","GLM hib.","SLS hib.","LPM back.","GLM back.","SLS back.")
e08k_t <- function(s) 100 * s$n_formal[e08k_ocu_en_modelo] / s$n_total[e08k_ocu_en_modelo]
e08k_ocu_rmse <- function(a, b) sqrt(mean((e08k_t(a) - e08k_t(b))^2))
# Diferencia máxima entre las tres híbridas en un mismo trimestre (pp, sin redondear): en los trimestres en que
# la serie usa el modelo y, aparte, en todos los del panel (en el rediseño casi todo es observado)
e08k_ocu_rango <- pmax(e08k_t(ocu_hib_lpm), e08k_t(ocu_hib_glm), e08k_t(ocu_hib_sls)) -
                  pmin(e08k_t(ocu_hib_lpm), e08k_t(ocu_hib_glm), e08k_t(ocu_hib_sls))
e08k_ta <- function(s) 100 * s$n_formal / s$n_total
e08k_ocu_rango_todos <- pmax(e08k_ta(ocu_hib_lpm), e08k_ta(ocu_hib_glm), e08k_ta(ocu_hib_sls)) -
                        pmin(e08k_ta(ocu_hib_lpm), e08k_ta(ocu_hib_glm), e08k_ta(ocu_hib_sls))
hard_stop(all(is.finite(cor_mat_ocup)) && all(is.finite(e08k_ocu_rango)) && all(is.finite(e08k_ocu_rango_todos)),
          "e08k (D-109): correlaciones o diferencias entre híbridas sobre ocupados no finitas")

# Agregación por probabilidad (D-078) para las tres familias, sobre el universo y en los trimestres en
# que la serie usa el modelo: en el bloque Predicho, la probabilidad de la PEA de la familia (la columna de la
# que sale su clase calibrada), como d_agg; si falta en una fila Predicho, frena
e08k_ocu_agg <- function(col_hib, col_fuente, col_p_pea, fam) {
  d <- e08k_ocu %>%
    filter(periodo_id %in% TRIMESTRES_SERIE_MODELO) %>%
    transmute(periodo_id, pondera,
              predicho = .data[[col_fuente]] == "Predicho",
              y_clase  = as.numeric(.data[[col_hib]] == "Formal"),
              y_prob   = if_else(predicho, .data[[col_p_pea]], y_clase))
  hard_stop(!anyNA(d$y_prob), paste0("e08k (D-109): bloque Predicho sin probabilidad ", fam, " en el universo de ocupados"))
  out <- d %>%
    group_by(periodo_id) %>%
    summarise(
      dif_predicho_pp = 100 * sum((pondera * (y_clase - y_prob))[predicho]) / sum(pondera[predicho]),
      dif_hibrida_pp  = 100 * sum(pondera * (y_clase - y_prob)) / sum(pondera),
      .groups = "drop") %>%
    arrange(periodo_id) %>%
    as.data.frame()
  hard_stop(all(is.finite(out$dif_predicho_pp)), paste0("e08k (D-109): trimestre sin bloque Predicho (", fam, ")"))
  out
}
agg_ocu_lpm <- e08k_ocu_agg(COL_HIBRIDA_LPM, COL_FUENTE_LPM, e08k_col_prob_pea_lpm, "LPM")
agg_ocu_glm <- e08k_ocu_agg(COL_HIBRIDA_GLM, COL_FUENTE_GLM, COL_PROB_GLM,          "GLM")
agg_ocu_sls <- e08k_ocu_agg(COL_HIBRIDA_SLS, COL_FUENTE_SLS, e08k_col_prob_pea_sls, "SLS")

e08k_ocupados <- list(
  universo                 = "ocupados con probabilidad del GLM (PEA o edad), híbrida del GLM definida y ponderador (el de e09d); mismas filas para las tres familias",
  n_total                  = e08k_ocu_n_total,
  n_por_origen             = e08k_ocu_n_origen,             # sin ponderar, comparable con e09d$n_por_origen
  pct_gt_glm               = e08k_ocu_pct(c("medida_vieja", "observado_dual")),   # % observado, sin ponderar
  pct_pred_glm             = e08k_ocu_pct("modelo"),
  pct_gt_vieja_glm         = e08k_ocu_pct("medida_vieja"),
  pct_gt_dual_glm          = e08k_ocu_pct("observado_dual"),
  cob_trim                 = as.data.frame(cob_trim_ocup),  # por trimestre, sin ponderar y ponderado
  corr_hib_lpm_glm         = cor_mat_ocup["LPM hib.", "GLM hib."],
  corr_hib_lpm_sls         = cor_mat_ocup["LPM hib.", "SLS hib."],
  corr_hib_glm_sls         = cor_mat_ocup["GLM hib.", "SLS hib."],
  corr_hib_vs_back_lpm     = cor_mat_ocup["LPM hib.", "LPM back."],
  corr_hib_vs_back_glm     = cor_mat_ocup["GLM hib.", "GLM back."],
  corr_hib_vs_back_sls     = cor_mat_ocup["SLS hib.", "SLS back."],
  corr_back_lpm_glm        = cor_mat_ocup["LPM back.", "GLM back."],
  corr_back_lpm_sls        = cor_mat_ocup["LPM back.", "SLS back."],
  corr_back_glm_sls        = cor_mat_ocup["GLM back.", "SLS back."],
  rmse_hib_lpm_glm         = e08k_ocu_rmse(ocu_hib_lpm, ocu_hib_glm),
  rmse_hib_lpm_sls         = e08k_ocu_rmse(ocu_hib_lpm, ocu_hib_sls),
  rmse_hib_glm_sls         = e08k_ocu_rmse(ocu_hib_glm, ocu_hib_sls),
  # Diferencia entre la mayor y la menor de las tres híbridas en un mismo trimestre (pp, sin redondear)
  dif_max_hib_pp           = max(e08k_ocu_rango),
  dif_max_hib_trimestre    = ocu_hib_glm$periodo_id[e08k_ocu_en_modelo][which.max(e08k_ocu_rango)],
  dif_media_hib_pp         = mean(e08k_ocu_rango),
  dif_max_hib_pp_todos     = max(e08k_ocu_rango_todos),        # en todos los trimestres del panel
  dif_max_hib_trimestre_todos = ocu_hib_glm$periodo_id[which.max(e08k_ocu_rango_todos)],
  # D-078 para las tres familias (tasa clasificada menos tasa por probabilidad, pp)
  prob_agg_por_trimestre       = agg_ocu_glm,
  prob_agg_mean_diff_pp        = mean(agg_ocu_glm$dif_predicho_pp),
  prob_agg_max_diff_pp         = max(agg_ocu_glm$dif_predicho_pp),
  hybrid_prob_mean_diff_pp     = mean(agg_ocu_glm$dif_hibrida_pp),
  hybrid_prob_max_diff_pp      = max(agg_ocu_glm$dif_hibrida_pp),
  prob_agg_por_trimestre_lpm   = agg_ocu_lpm,
  prob_agg_mean_diff_pp_lpm    = mean(agg_ocu_lpm$dif_predicho_pp),
  prob_agg_max_diff_pp_lpm     = max(agg_ocu_lpm$dif_predicho_pp),
  hybrid_prob_mean_diff_pp_lpm = mean(agg_ocu_lpm$dif_hibrida_pp),
  hybrid_prob_max_diff_pp_lpm  = max(agg_ocu_lpm$dif_hibrida_pp),
  prob_agg_por_trimestre_sls   = agg_ocu_sls,
  prob_agg_mean_diff_pp_sls    = mean(agg_ocu_sls$dif_predicho_pp),
  prob_agg_max_diff_pp_sls     = max(agg_ocu_sls$dif_predicho_pp),
  hybrid_prob_mean_diff_pp_sls = mean(agg_ocu_sls$dif_hibrida_pp),
  hybrid_prob_max_diff_pp_sls  = max(agg_ocu_sls$dif_hibrida_pp),
  series_trimestrales      = data.frame(
    quarter      = ocu_hib_glm$periodo_id,
    # la medida vieja de siempre (serie_old de S4: ya cubre solo asalariados, que son ocupados)
    old_measure  = serie_old$tasa[match(ocu_hib_glm$periodo_id, serie_old$periodo_id)],
    lpm_hybrid   = ocu_hib_lpm$tasa, glm_hybrid = ocu_hib_glm$tasa, sls_hybrid = ocu_hib_sls$tasa,
    lpm_back     = ocu_back_lpm$tasa, glm_back = ocu_back_glm$tasa, sls_back = ocu_back_sls$tasa,
    serie_modelo = e08k_ocu_en_modelo,
    stringsAsFactors = FALSE),
  trimestres_serie_modelo  = TRIMESTRES_SERIE_MODELO
)
cat(sprintf("   S5: %s ocupados | observado %.1f%% | predicho %.1f%% | corr híbridas LPM-GLM=%.4f LPM-SLS=%.4f GLM-SLS=%.4f | dif. máx. %.2f pp (%s)\n",
            fmt_n(e08k_ocu_n_total), e08k_ocupados$pct_gt_glm, e08k_ocupados$pct_pred_glm,
            e08k_ocupados$corr_hib_lpm_glm, e08k_ocupados$corr_hib_lpm_sls, e08k_ocupados$corr_hib_glm_sls,
            e08k_ocupados$dif_max_hib_pp, e08k_ocupados$dif_max_hib_trimestre))
rm(e08k_ocu, e08k_ocu_series, e08k_ocu_mat); gc()
cat("   [OK] S5\n")

# 🪫 8c. S6 -- YOUDEN SOBRE EL BLOQUE NO ASALARIADO (D-110) -------------------
# D-110 (Germán, 1/12, en la sesión de Paper 16: «A: medir en el bloque»): la discrepancia por trimestre
# entre la tasa predicha y la observada del bloque no asalariado clasificando con el umbral de Youden, el
# gemelo de metricas_calibracion$delta_max_pp de e08a/b/c (que es la del τ del bloque). Mismo cálculo que
# e08b l. 787-805 (filas «Observado» de TRIMESTRES_VALIDACION en el bloque, tasas redondeadas a 4 decimales y
# diferencia a 2) y, aparte, la tasa agrupada de la ventana de calibración (TRIMESTRES_TAU), como
# calibracion_tau. Antes, con el τ del bloque, tiene que reproducir lo que escribieron e08a/b/c: si no, frena.
cat("\n-- 8c. S6 Youden sobre el bloque (D-110) -----------------------------\n")
# Solo con el τ del bloque (TAU_POBLACION «bloque», regla A): con la regla B metricas_calibracion es de todos
# los ocupados y el gemelo no existe; en esos ensayos el campo queda NULL
e08k_youden_blq <- NULL
if (TAU_POBLACION == "bloque") {
e08k_blq <- panel %>%
  filter(tipo_estimacion_pea == "Observado", periodo_id %in% union(TRIMESTRES_VALIDACION, TRIMESTRES_TAU),
         bloque_predicho(condicion_formalidad))
e08k_fam_letra <- c(LPM = "a", GLM = "b", SLS = "c")
e08k_youden_bloque <- function(col_hib, col_orig, col_p, c08, fam) {
  et <- paste0("e08", e08k_fam_letra[[fam]])
  mc <- campo_contrato(c08, "metricas_calibracion", et)
  ct <- campo_contrato(c08, "calibracion_tau", et)
  u_cal <- mc$umbral; u_you <- campo_contrato(c08, "umbral_youden", et)
  # y es la clasificación observada: en estas filas el origen de la híbrida tiene que ser la regla dual
  hard_stop(all(e08k_blq[[col_orig]] %in% "observado_dual"),
            paste0("e08k (D-110): filas observadas del bloque cuya híbrida no es la clasificación dual (", fam, ")"))
  d <- transmute(e08k_blq, periodo_id, pondera, y = as.integer(.data[[col_hib]] == "Formal"), p = .data[[col_p]])
  hard_stop(!anyNA(d$p) && !anyNA(d$y), paste0("e08k (D-110): bloque observado sin probabilidad o sin clase (", fam, ")"))
  por_trim <- function(u) d %>%
    filter(periodo_id %in% TRIMESTRES_VALIDACION) %>%
    group_by(periodo = periodo_id) %>%
    summarise(tasa_obs  = round(weighted.mean(y, pondera), 4),
              tasa_pred = round(weighted.mean(as.integer(p >= u), pondera), 4), .groups = "drop") %>%
    mutate(delta_pp = round((tasa_pred - tasa_obs) * 100, 2)) %>%
    arrange(periodo) %>% as.data.frame()
  agrupada <- function(u) { v <- d[d$periodo_id %in% ct$trimestres, ]
    c(tasa_obs = weighted.mean(v$y, v$pondera), tasa_pred = weighted.mean(as.integer(v$p >= u), v$pondera)) }
  t_cal <- por_trim(u_cal); g_cal <- agrupada(u_cal)
  e08k_rep <- c(delta_max  = isTRUE(all.equal(max(abs(t_cal$delta_pp)), mc$delta_max_pp)),
                por_trim   = identical(t_cal$periodo, as.character(mc$comp_por_trimestre$periodo)) &&
                             isTRUE(all.equal(t_cal$tasa_obs, mc$comp_por_trimestre$tasa_obs)) &&
                             isTRUE(all.equal(t_cal$tasa_pred, mc$comp_por_trimestre$tasa_pred_cal)),
                agrupada   = isTRUE(all.equal(unname(g_cal), c(ct$tasa_obs, ct$tasa_pred))),
                universo   = identical(mc$universo, "bloque_no_asalariado") && identical(u_cal, ct$umbral))
  hard_stop(all(e08k_rep),
            paste0("e08k (D-110): con el τ del bloque no se reproduce lo de ", et, " (",
                   paste(names(e08k_rep)[!e08k_rep], collapse = ", "), "); el cálculo de Youden no sería el gemelo"),
            id = "F-08K-YOUDEN-REP", valor = sum(!e08k_rep), umbral = 0,
            metrica = paste0("componentes de metricas_calibracion / calibracion_tau de ", et, " no reproducidos"),
            universo = "bloque no asalariado observado en TRIMESTRES_VALIDACION", n = nrow(d))
  t_you <- por_trim(u_you); g_you <- agrupada(u_you)
  list(umbral_youden = u_you, umbral_calibracion = u_cal,
       delta_max_pp_youden = max(abs(t_you$delta_pp)),
       trimestre_delta_max_youden = t_you$periodo[which.max(abs(t_you$delta_pp))],
       delta_max_pp_calibracion = max(abs(t_cal$delta_pp)),                  # = metricas_calibracion$delta_max_pp
       tasa_obs_agrupada_ventana = unname(g_you["tasa_obs"]),                # = calibracion_tau$tasa_obs
       tasa_pred_agrupada_ventana_youden = unname(g_you["tasa_pred"]),
       tasa_pred_agrupada_ventana_calibracion = unname(g_cal["tasa_pred"]),  # = calibracion_tau$tasa_pred
       trimestres_ventana = ct$trimestres,
       comp_por_trimestre_youden = t_you, comp_por_trimestre_calibracion = t_cal)
}
e08k_youden_blq <- list(
  universo = "ocupados no asalariados (bloque_predicho de condicion_formalidad) observados en TRIMESTRES_VALIDACION; agrupada en calibracion_tau$trimestres",
  trimestres_validacion = TRIMESTRES_VALIDACION,
  LPM = e08k_youden_bloque(COL_HIBRIDA_LPM, e08k_col_origen_lpm, e08k_col_prob_pea_lpm, c08_lpm, "LPM"),
  GLM = e08k_youden_bloque(COL_HIBRIDA_GLM, e08k_col_origen_glm, COL_PROB_GLM,          c08_glm, "GLM"),
  SLS = e08k_youden_bloque(COL_HIBRIDA_SLS, e08k_col_origen_sls, e08k_col_prob_pea_sls, c08_sls, "SLS"))
for (f in c("LPM", "GLM", "SLS")) with(e08k_youden_blq[[f]], cat(sprintf(
  "   %s: Youden %.4f, desvío máx. %.2f pp (%s) | calibración %.4f, %.2f pp (reproduce e08) | agrupada ventana: obs %.4f, Youden %.4f\n",
  f, umbral_youden, delta_max_pp_youden, trimestre_delta_max_youden, umbral_calibracion, delta_max_pp_calibracion,
  tasa_obs_agrupada_ventana, tasa_pred_agrupada_ventana_youden)))
rm(e08k_blq); gc()
cat("   [OK] S6\n")
} else cat("   S6 se omite: TAU_POBLACION no es «bloque» (youden_bloque = NULL)\n")

# Liberar panel ANTES del Rmd [LN14]
rm(panel); gc()
cat("   Panel liberado de memoria\n")

# Matriz de correlacion 6x6
# D-100 (DD-8): sobre TRIMESTRES_SERIE_MODELO (con A, en el rediseño las híbridas son la misma
# serie observada y las correlaciones se inflarían). Las seis series se alinean por posición:
# tienen que traer los mismos trimestres en el mismo orden.
e08k_desalineadas_back <- !c(identical(serie_back_lpm$periodo_id, serie_hib_lpm$periodo_id),
                             identical(serie_back_glm$periodo_id, serie_hib_lpm$periodo_id),
                             identical(serie_back_sls$periodo_id, serie_hib_lpm$periodo_id))
hard_stop(!any(e08k_desalineadas_back),
          "e08k: las series de retroprediccion pura no traen los mismos trimestres que las híbridas",
          id = NULL, valor = sum(e08k_desalineadas_back), umbral = 0,
          metrica = "series de retroprediccion pura con otros trimestres que la híbrida del LPM",
          universo = "series de retroprediccion pura de S4", n = nrow(serie_hib_lpm))
series_mat <- data.frame(
  LPM_hib  = serie_hib_lpm$tasa[e08k_en_modelo],
  GLM_hib  = serie_hib_glm$tasa[e08k_en_modelo],
  SLS_hib  = serie_hib_sls$tasa[e08k_en_modelo],
  LPM_back = serie_back_lpm$tasa[e08k_en_modelo],
  GLM_back = serie_back_glm$tasa[e08k_en_modelo],
  SLS_back = serie_back_sls$tasa[e08k_en_modelo]
)
cor_mat <- round(cor(series_mat, use = "complete.obs"), 4)
rownames(cor_mat) <- colnames(cor_mat) <-
  c("LPM hib.","GLM hib.","SLS hib.","LPM back.","GLM back.","SLS back.")

cat(sprintf("   S4: corr hibridas LPM-GLM=%.4f | LPM-SLS=%.4f | GLM-SLS=%.4f\n",
            cor_mat["LPM hib.","GLM hib."],
            cor_mat["LPM hib.","SLS hib."],
            cor_mat["GLM hib.","SLS hib."]))
cat(sprintf("        hib vs back: LPM=%.4f | GLM=%.4f | SLS=%.4f\n",
            cor_mat["LPM hib.","LPM back."],
            cor_mat["GLM hib.","GLM back."],
            cor_mat["SLS hib.","SLS back."]))
cat("   [OK] S4\n")

# 🪫 9. ESCALARES PARA Rmd ---------------------------------------------------
cat("\n-- 9. Escalares para Rmd -------------------------------------------\n")

n_panel_real <- c08_sls$n_panel_total   # D-066: del contrato de e08c, sin respaldo

umb_you_lpm <- fmt_num(c08_lpm$umbral_youden, 4)
umb_cal_lpm <- fmt_num(c08_lpm$umbral_calibracion, 4)
umb_you_glm <- fmt_num(c08_glm$umbral_youden, 4)
umb_cal_glm <- fmt_num(c08_glm$umbral_calibracion, 4)
umb_you_sls <- fmt_num(c08_sls$umbral_youden, 4)
umb_cal_sls <- fmt_num(c08_sls$umbral_calibracion, 4)
# D-100 (DD-3, DD-4): umb_cal_* es el τ de la regla vigente (el de la clase del bloque en la
# híbrida); el de todos los ocupados (columna _ocup: concordancia S1 y retroprediccion pura) es este
e08k_umb_ocup_lpm <- fmt_num(c08_lpm$umbral_calibracion_regla_B, 4)
e08k_umb_ocup_glm <- fmt_num(c08_glm$umbral_calibracion_regla_B, 4)
e08k_umb_ocup_sls <- fmt_num(c08_sls$umbral_calibracion_regla_B, 4)
e08k_poblacion_tau <- if (TAU_POBLACION == "bloque") "bloque no asalariado" else "todos los ocupados"
e08k_hay_dual      <- REGLA_NIVEL == "A"
e08k_per_rediseno  <- e08k_per(PRIMER_TRIMESTRE_REDISENO)
e08k_rango_modelo  <- paste0(e08k_per(min(TRIMESTRES_SERIE_MODELO)), "-", e08k_per(max(TRIMESTRES_SERIE_MODELO)))

auc_train_lpm <- safe_s(function() c08_lpm$auc_global_train)  # AUC train backcasting
auc_train_glm <- safe_s(function() c08_glm$auc_global_train)
auc_train_sls <- safe_s(function() c08_sls$auc_global_train)

cat("   [OK] Escalares listos\n")

# 🪫 10. NOTAS TXT -----------------------------------------------------------
cat("\n-- 10. Notas TXT ---------------------------------------------------\n")

notas <- c(
  "e08k_comp_hibrido -- Variable hibrida comparativo LPM / GLM / SLS",
  paste0("Generado: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  paste0("Regla del nivel: ", REGLA_NIVEL, " (τ de la híbrida calibrado sobre ", e08k_poblacion_tau,
         ": LPM=", umb_cal_lpm, " | GLM=", umb_cal_glm, " | SLS=", umb_cal_sls,
         "; τ de todos los ocupados, columna _ocup: LPM=", e08k_umb_ocup_lpm, " | GLM=", e08k_umb_ocup_glm,
         " | SLS=", e08k_umb_ocup_sls, ")"),
  paste0("Trimestres en que la serie usa el modelo: ", e08k_n_trims_modelo, " (", e08k_rango_modelo, ")"),
  "",
  "-- COBERTURA HIBRIDA S0 --",
  paste0("Observado (vieja medida, identico en 3 modelos): ",
         fmt_n(tab_s0_cob$N_Observado[1])),
  if (e08k_hay_dual) paste0("Observado dual (regla dual desde ", e08k_per_rediseno, ", identico en 3 modelos): ",
                            fmt_n(tab_s0_cob$N_Obs_dual[1])),
  paste0("Predicho LPM=", fmt_n(tab_s0_cob$N_Predicho[1]),
         " | GLM=", fmt_n(tab_s0_cob$N_Predicho[2]),
         " | SLS=", fmt_n(tab_s0_cob$N_Predicho[3])),
  paste0("Pct Predicho LPM=", tab_s0_cob$Pct_Pred[1],
         "% | GLM=", tab_s0_cob$Pct_Pred[2],
         "% | SLS=", tab_s0_cob$Pct_Pred[3], "%"),
  "",
  "-- CONSISTENCIA GT vs PREDICCION S1 --",
  paste0("Acuerdo global: LPM=", cons_lpm$pct_ok,
         "% | GLM=", cons_glm$pct_ok,
         "% | SLS=", cons_sls$pct_ok, "%"),
  paste0("Formales bien clasificados:   LPM=", cons_lpm$pct_ff,
         "% | GLM=", cons_glm$pct_ff,
         "% | SLS=", cons_sls$pct_ff, "%"),
  paste0("Informales bien clasificados: LPM=", cons_lpm$pct_ii,
         "% | GLM=", cons_glm$pct_ii,
         "% | SLS=", cons_sls$pct_ii, "%"),
  "",
  "-- EXPANSION DE COBERTURA S3 --",
  paste0("Expansion promedio respecto a medida vieja (", e08k_rango_modelo, "): ",
         "LPM=", exp_lpm_med,
         "% | GLM=", exp_glm_med,
         "% | SLS=", exp_sls_med, "%"),
  "",
  paste0("-- CORRELACION SERIES HIBRIDAS S4 (", e08k_rango_modelo, ") --"),
  paste0("Entre hibridas: LPM-GLM=", cor_mat["LPM hib.","GLM hib."],
         " | LPM-SLS=", cor_mat["LPM hib.","SLS hib."],
         " | GLM-SLS=", cor_mat["GLM hib.","SLS hib."]),
  paste0("RMSE entre hibridas (pp): LPM-GLM=", fmt_num(e08k_rmse_hib_lpm_glm, 4),
         " | LPM-SLS=", fmt_num(e08k_rmse_hib_lpm_sls, 4),
         " | GLM-SLS=", fmt_num(e08k_rmse_hib_glm_sls, 4)),
  paste0("Hib vs Back: LPM=", cor_mat["LPM hib.","LPM back."],
         " | GLM=", cor_mat["GLM hib.","GLM back."],
         " | SLS=", cor_mat["SLS hib.","SLS back."])
)

writeLines(notas, PATH_09C_NOTAS)
cat(sprintf("   [OK] Notas: %s\n", PATH_09C_NOTAS))

# 🪫 10b. CONTRATO -- escalares para 10_paper_html.R -------------------------
cat("\n-- 10b. Contrato 09c -------------------------------------------------\n")

# ── Valores para el paper HTML (evitar HC en 10_paper_html.R) ────────────────
# Cobertura híbrida GLM: proporción Observado/Predicho (tab_s0_cob, fila GLM=2)
# D-100: Pct_Obs = medida vieja + observado dual; los dos componentes van aparte (con B el dual es 0)
pct_gt_glm_paper   <- tab_s0_cob$Pct_Obs[tab_s0_cob$Modelo == "GLM"][1]
pct_pred_glm_paper <- tab_s0_cob$Pct_Pred[tab_s0_cob$Modelo == "GLM"][1]
e08k_pct_gt_vieja_glm <- tab_s0_cob$Pct_Obs_vieja[tab_s0_cob$Modelo == "GLM"][1]
e08k_pct_gt_dual_glm  <- tab_s0_cob$Pct_Obs_dual[tab_s0_cob$Modelo == "GLM"][1]

# Tasas de formalidad en trimestres clave (serie híbrida GLM, universo PEA)
# 2016T4 = primer trim del panel; pandemia = mínimo de la serie; 2025T3 = último trim
t_inicial_glm  <- serie_hib_glm$tasa[serie_hib_glm$periodo_id == min(serie_hib_glm$periodo_id)][1]
t_pandemia_glm <- min(serie_hib_glm$tasa, na.rm = TRUE)           # mínimo absoluto (pandemia ~2020T2)
t_final_glm    <- serie_hib_glm$tasa[serie_hib_glm$periodo_id == max(serie_hib_glm$periodo_id)][1]

# Período del mínimo (para identificar trimestre pandemia)
periodo_pandemia_glm <- serie_hib_glm$periodo_id[which.min(serie_hib_glm$tasa)][1]

contrato_09c <- list(
  script                  = "e08k_comp_hibrido.R",
  fecha                   = Sys.time(),
  sufijo_lpm              = SUFIJO_MODELO_LPM,
  sufijo_glm              = SUFIJO_MODELO_GLM,
  sufijo_sls              = SUFIJO_MODELO_SLS,
  # Consistencia GT vs predicción calibrada (Panel C del paper)
  acuerdo_gt_lpm          = cons_lpm$pct_ok / 100,   # escala 0-1
  acuerdo_gt_glm          = cons_glm$pct_ok / 100,
  acuerdo_gt_sls          = cons_sls$pct_ok / 100,
  # Formales / Informales bien clasificados (sensibilidad / especificidad sobre GT)
  pct_formales_ok_lpm     = cons_lpm$pct_ff / 100,
  pct_formales_ok_glm     = cons_glm$pct_ff / 100,
  pct_formales_ok_sls     = cons_sls$pct_ff / 100,
  pct_informales_ok_lpm   = cons_lpm$pct_ii / 100,
  pct_informales_ok_glm   = cons_glm$pct_ii / 100,
  pct_informales_ok_sls   = cons_sls$pct_ii / 100,
  # N observaciones comparadas (donde condicion_formalidad es válida)
  n_comparados_lpm        = cons_lpm$n,
  n_comparados_glm        = cons_glm$n,
  n_comparados_sls        = cons_sls$n,
  # Correlación entre series híbridas S4 (D-100: toda la matriz sobre trimestres_serie_modelo)
  corr_hib_lpm_glm        = cor_mat["LPM hib.", "GLM hib."],
  corr_hib_lpm_sls        = cor_mat["LPM hib.", "SLS hib."],
  corr_hib_glm_sls        = cor_mat["GLM hib.", "SLS hib."],
  # Correlación híbrida vs backcasting puro (coherencia interna)
  corr_hib_vs_back_lpm    = cor_mat["LPM hib.", "LPM back."],
  corr_hib_vs_back_glm    = cor_mat["GLM hib.", "GLM back."],
  corr_hib_vs_back_sls    = cor_mat["SLS hib.", "SLS back."],
  # Correlación entre backcasting puro inter-modelos (Tabla 14 — D60)
  # Fuente: cor_mat construida en sección 9 de este script
  corr_back_lpm_glm       = cor_mat["LPM back.", "GLM back."],
  corr_back_lpm_sls       = cor_mat["LPM back.", "SLS back."],
  corr_back_glm_sls       = cor_mat["GLM back.", "SLS back."],
  # ── Para 10_paper_html.R — narrativa del abstract ──────────────────────────
  # Cobertura variable híbrida (% observado vs % predicho sobre PEA; D-100: observado = medida
  # vieja + observado dual, con los componentes en pct_gt_vieja_glm y pct_gt_dual_glm)
  pct_gt_glm              = pct_gt_glm_paper,
  pct_pred_glm            = pct_pred_glm_paper,
  # Número de trimestres del panel completo
  n_trims_panel           = n_trims_hib,
  # Tasas de formalidad en trimestres clave (serie híbrida GLM, universo PEA)
  tasa_glm_inicial        = t_inicial_glm,        # 2016T4
  tasa_glm_pandemia       = t_pandemia_glm,        # mínimo histórico (~2020T2)
  tasa_glm_final          = t_final_glm,           # último trim (2025T3)
  periodo_pandemia_glm    = periodo_pandemia_glm,  # id del período mínimo
  # Expansión de cobertura respecto a medida vieja (S3 — idéntico en los 3 modelos)
  pct_exp_cobertura_glm   = exp_glm_med,           # % promedio de ampliación sobre trimestres_serie_modelo (= exp_lpm_med = exp_sls_med)
  # Delta promedio absoluto entre series híbridas (S3+ — para §4.4 del paper)
  delta_prom_glm_mpl      = delta_prom_glm_mpl,   # pp, promedio sobre trimestres_serie_modelo (D-100)
  delta_prom_glm_sls      = delta_prom_glm_sls,   # pp, promedio sobre trimestres_serie_modelo (D-100)
  # Series trimestrales para el appendix (paper/appendices/I-hybrid.qmd)
  series_trimestrales     = data.frame(
    quarter     = serie_hib_glm$periodo_id,
    old_measure = serie_old$tasa,
    lpm_hybrid  = serie_hib_lpm$tasa,
    glm_hybrid  = serie_hib_glm$tasa,
    sls_hybrid  = serie_hib_sls$tasa,
    serie_modelo = serie_hib_glm$periodo_id %in% TRIMESTRES_SERIE_MODELO,   # D-100 (DD-8): trimestre en que la serie usa el modelo
    stringsAsFactors = FALSE
  ),
  # D-078: agregación por probabilidad frente a clasificación con el umbral de calibración (GLM), en pp:
  # tasa clasificada menos tasa agregada por probabilidad, media y máximo por trimestre, en el bloque
  # Predicho y en la serie híbrida completa; la tabla por trimestre deja ver el signo de cada uno
  prob_agg_mean_diff_pp    = mean(agg_prob_trim$dif_predicho_pp),
  prob_agg_max_diff_pp     = max(agg_prob_trim$dif_predicho_pp),
  hybrid_prob_mean_diff_pp = mean(agg_prob_trim$dif_hibrida_pp),
  hybrid_prob_max_diff_pp  = max(agg_prob_trim$dif_hibrida_pp),
  prob_agg_por_trimestre   = as.data.frame(agg_prob_trim),
  # ── D-100 (regla del nivel, D-093): campos nuevos; los de arriba conservan nombre y sentido ──
  # Regla con que e08a/b/c escribieron la híbrida del panel y trimestres en que la serie usa el
  # modelo (expansión, diferencias, correlaciones, RMSE y agregación D-078 se calculan sobre estos)
  regla_hibrida             = REGLA_NIVEL,
  primer_trimestre_rediseno = PRIMER_TRIMESTRE_REDISENO,
  trimestres_serie_modelo   = TRIMESTRES_SERIE_MODELO,
  # τ usados: el de la clase del bloque en la híbrida (regla vigente, el umbral_calibracion de cada
  # familia) y el de la columna _ocup (todos los ocupados: concordancia S1 y retroprediccion pura)
  poblacion_umbral_hibrida  = if (TAU_POBLACION == "bloque") "bloque_no_asalariado" else "ocupados",
  umbral_hibrida_lpm        = c08_lpm$umbral_calibracion,
  umbral_hibrida_glm        = c08_glm$umbral_calibracion,
  umbral_hibrida_sls        = c08_sls$umbral_calibracion,
  umbral_ocup_lpm           = c08_lpm$umbral_calibracion_regla_B,
  umbral_ocup_glm           = c08_glm$umbral_calibracion_regla_B,
  umbral_ocup_sls           = c08_sls$umbral_calibracion_regla_B,
  # Componentes de pct_gt_glm (medida vieja y regla dual del rediseño; con la regla B el dual es 0)
  pct_gt_vieja_glm          = e08k_pct_gt_vieja_glm,
  pct_gt_dual_glm           = e08k_pct_gt_dual_glm,
  # DD-19 (lista de Paper 12 del 27/11): RMSE por pares entre las híbridas, en pp y sin redondear,
  # sobre trimestres_serie_modelo (los mismos que corr_hib_*)
  rmse_hib_lpm_glm          = e08k_rmse_hib_lpm_glm,
  rmse_hib_lpm_sls          = e08k_rmse_hib_lpm_sls,
  rmse_hib_glm_sls          = e08k_rmse_hib_glm_sls,
  # Universo de la tasa del bloque predicho (figura tasa_pred_bloque_07)
  universo_tasa_pred        = e08k_universo_tasa_pred,
  # D-109: los mismos campos sobre el universo de la serie publicada (ocupados, el de e09d), figura
  # cob_trim_ocup_08; los de arriba siguen sobre la PEA y no cambian
  ocupados                  = e08k_ocupados,
  # D-110: umbral de Youden sobre el bloque no asalariado, por familia (gemelo de metricas_calibracion)
  youden_bloque             = e08k_youden_blq
)

saveRDS(contrato_09c, PATH_09C_COMP_CONTRATO)
cat(sprintf("   [OK] Contrato: %s\n", basename(PATH_09C_COMP_CONTRATO)))

# 🪫 11. CONSTRUIR RMD [L56] -------------------------------------------------
cat("\n-- 11. Construyendo Rmd ----------------------------------------------\n")

rds_env <- tempfile(fileext = ".rds")
save(
  tab_s0_cob, cob_trim,
  tab_s1_cons,
  serie_hib_lpm, serie_hib_glm, serie_hib_sls, serie_hib_long,
  expan_trim, tasa_pred_trim, exp_lpm_med, exp_glm_med, exp_sls_med,
  cor_mat,
  serie_back_lpm, serie_back_glm, serie_back_sls,
  trims_todos, n_trims_hib,
  umb_you_lpm, umb_cal_lpm, umb_you_glm, umb_cal_glm, umb_you_sls, umb_cal_sls,
  n_panel_real, n_obs_cf,
  TRIM_OBS, TRIM_PANDEMIA, e08k_rango_panel,
  DIR_FIGURAS_09C,
  SUFIJO_MODELO_LPM, SUFIJO_MODELO_GLM, SUFIJO_MODELO_SLS,
  # D-100: regla del nivel, τ de las dos reglas, niveles de la fuente y trimestres del modelo
  REGLA_NIVEL, e08k_hay_dual, e08k_niveles_fuente, e08k_poblacion_tau, e08k_per_rediseno,
  e08k_umb_ocup_lpm, e08k_umb_ocup_glm, e08k_umb_ocup_sls,
  e08k_rango_modelo, e08k_n_trims_modelo, e08k_universo_tasa_pred,
  e08k_rmse_hib_lpm_glm, e08k_rmse_hib_lpm_sls, e08k_rmse_hib_glm_sls,
  cob_trim_ocup, e08k_ocupados,   # D-109
  file = rds_env
)

rds_path <- gsub("\\\\", "/", rds_env)
rmd_temp <- tempfile(fileext = ".Rmd")
con <- file(rmd_temp, open = "wt", encoding = "UTF-8")

# ---- YAML ----
cat('---
title: "Comparativo Variable Hibrida: ', SUFIJO_MODELO_LPM, ' vs ', SUFIJO_MODELO_GLM, ' vs ', SUFIJO_MODELO_SLS, paste0('"
subtitle: "Proyecto EPH Argentina -- Formalidad Laboral ', e08k_rango_panel, ' | Capa 6 | Variable Hibrida"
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

'), file = con)

# ---- SETUP ----
# [L56-FIX] Partido en dos cat() para evitar conflicto de % en sprintf.
# Primera: solo el load() usa sprintf para interpolar rds_path.
# Segunda: cat() plano para el resto del chunk (contiene %% / %d / %f).
cat(sprintf('```{r setup, include=FALSE}
knitr::opts_chunk$set(echo=FALSE, warning=FALSE, message=FALSE,
                      fig.width=11, fig.height=5.5, dpi=150)
suppressPackageStartupMessages({
  library(tidyverse); library(knitr); library(kableExtra)
  library(ggplot2); library(patchwork); library(scales)
})
load("%s")
', rds_path), file = con)
cat('fmt_n   <- function(x) format(as.integer(x), big.mark=",")
fmt_pct <- function(x, d=2) sprintf(paste0("%%.%df%%%%"), d, as.numeric(x))
source(here::here("lib", "funciones_comunes.R"))
# → carga theme_paper(), COL_LPM/GLM/SLS, COL_OBSERVADO, scale_*_modelos(), guardar_figura()
n_trims <- length(trims_todos)
idx_obs <- which(trims_todos %in% TRIM_OBS)
```

', file = con)

# ---- RESUMEN EJECUTIVO ----
cat('# Resumen Ejecutivo {.unnumbered}

> **Variable hibrida:** Prioriza la medida de registro (condicion_formalidad) donde esta
> disponible; completa con predicciones calibradas del modelo correspondiente en el resto.
> Resultado: mayor cobertura que la medida vieja y series mas largas que el backcasting puro.
> **Regla del nivel `r REGLA_NIVEL`:** la clase del bloque predicho usa el umbral calibrado sobre
> `r e08k_poblacion_tau`. `r if (e08k_hay_dual) paste0("Desde ", e08k_per_rediseno, " la serie es la clasificacion observada con la regla dual (fuente Observado dual); el modelo entra en ", e08k_n_trims_modelo, " trimestres (", e08k_rango_modelo, ").") else "La hibrida (medida vieja + modelo) cubre todos los trimestres del panel."`
> La hibrida y su origen los escriben e08a/b/c en el panel; este reporte los lee.

```{r resumen_ej}
kpi <- tibble(
  Indicador = c(
    "Panel total (obs)",
    "Cobertura medida vieja (Formal / No formal)",
    "Nuevos cubiertos por prediccion: LPM / GLM / SLS",
    "Expansion relativa a medida vieja: LPM / GLM / SLS",
    "Acuerdo GT vs prediccion (global): LPM / GLM / SLS",
    "Acuerdo en Formales: LPM / GLM / SLS",
    "Acuerdo en Informales: LPM / GLM / SLS",
    "Corr. series hibridas: LPM-GLM / LPM-SLS / GLM-SLS",
    "Corr. GLM_hib vs GLM_back (coherencia interna)",
    paste0("Umbral de la hibrida (", e08k_poblacion_tau, "): LPM / GLM / SLS"),
    "Umbral de la columna _ocup (todos los ocupados: S1 y backcast puro): LPM / GLM / SLS",
    "RMSE series hibridas (pp): LPM-GLM / LPM-SLS / GLM-SLS"
  ),
  Valor = c(
    fmt_n(n_panel_real),
    fmt_n(n_obs_cf),
    paste0(fmt_n(tab_s0_cob$N_Predicho[1])," / ",
           fmt_n(tab_s0_cob$N_Predicho[2])," / ",
           fmt_n(tab_s0_cob$N_Predicho[3])),
    paste0(exp_lpm_med,"% / ",exp_glm_med,"% / ",exp_sls_med,"%"),
    paste0(tab_s1_cons$Pct_acuerdo,"%", collapse=" / "),
    paste0(tab_s1_cons$Pct_Formal_ok,"%", collapse=" / "),
    paste0(tab_s1_cons$Pct_Informal_ok,"%", collapse=" / "),
    paste0(cor_mat["LPM hib.","GLM hib."]," / ",
           cor_mat["LPM hib.","SLS hib."]," / ",
           cor_mat["GLM hib.","SLS hib."]),
    as.character(cor_mat["GLM hib.","GLM back."]),
    paste0(umb_cal_lpm, " / ", umb_cal_glm, " / ", umb_cal_sls),
    paste0(e08k_umb_ocup_lpm, " / ", e08k_umb_ocup_glm, " / ", e08k_umb_ocup_sls),
    paste0(round(e08k_rmse_hib_lpm_glm, 4), " / ", round(e08k_rmse_hib_lpm_sls, 4), " / ",
           round(e08k_rmse_hib_glm_sls, 4))
  )
)
kable(kpi, format="html", align=c("l","l"),
      caption=paste0("Indicadores clave -- Variable hibrida ", SUFIJO_MODELO_LPM, " / ", SUFIJO_MODELO_GLM, " / ", SUFIJO_MODELO_SLS)) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, position="center") %>%
  row_spec(c(4,5,8), bold=TRUE, background="#d4edda") %>%
  row_spec(9, background="#e3f2fd") %>%
  column_spec(1, width="36em")
```

---

', file = con)

# ---- S0 COBERTURA ----
cat('# Cobertura de la variable hibrida {#s0}

> **Observado** = condicion_formalidad ∈ {Formal, No formal} (medida de registro EPH).
> `r if (e08k_hay_dual) paste0("**Observado dual** = desde ", e08k_per_rediseno, ", clasificacion observada con la regla dual (ocupados con formalidad observada); tiene prioridad sobre la medida vieja.") else ""`
> **Predicho** = prediccion calibrada del modelo, aplicada donde condicion_formalidad = "No corresponde" o NA
> (umbral calibrado sobre `r e08k_poblacion_tau`; desocupados potenciales con el de todos los ocupados).
> El bloque Observado es identico en los tres modelos (no depende del modelo).

## Tabla de cobertura global

```{r s0_tabla}
s0_cols <- c("Modelo", "N_Observado", if (e08k_hay_dual) "N_Obs_dual", "N_Predicho", "N_Total", "Pct_Obs", "Pct_Pred")
s0_nombres <- c("Modelo", "N Observado", if (e08k_hay_dual) "N Observado dual", "N Predicho", "N Total",
                "% Obs.", "% Pred.")
tab_s0_cob %>%
  mutate(
    N_Observado = format(N_Observado, big.mark=","),
    N_Obs_dual  = format(N_Obs_dual,  big.mark=","),
    N_Predicho  = format(N_Predicho,  big.mark=","),
    N_Total     = format(N_Total,     big.mark=","),
    Pct_Obs     = paste0(Pct_Obs,  "%"),
    Pct_Pred    = paste0(Pct_Pred, "%")
  ) %>%
  select(all_of(s0_cols)) %>%
  kbl(format="html", align=c("l", rep("r", length(s0_cols) - 1)),
      col.names=s0_nombres,
      caption="S0: Cobertura hibrida por modelo (panel completo)") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(1, bold=TRUE) %>%
  column_spec(which(s0_cols == "N_Predicho"), background="#e3f2fd") %>%
  column_spec(which(s0_cols == "Pct_Pred"), background="#e3f2fd")
```

## Evolucion de cobertura por trimestre

```{r s0_cob_trim, fig.height=4}
# fig. 8.6b de la tesis -- estandar canonico D-019/D-022 (portado del redibujo definitivo R10);
# cob_trim (Observado/Predicho ponderado por trimestre) ya existe en el reporte.
# D-100 (DD-7): la categoria «Observado dual» (regla dual del rediseño) entra solo con la regla A;
# con B los niveles son los de siempre y la figura sale igual. Color: celeste de la paleta
# descriptiva, el de la «medición oficial nueva» de docs/PALETA_TESIS.md (luminancia escalonada
# entre el gris de lo observado viejo y el verde de lo predicho)
cob_cols_fuente <- c("Observado" = "n_obs_pond", "Observado dual" = "n_dual_pond",
                     "Predicho" = "n_pred_pond")[e08k_niveles_fuente]
cob_long <- cob_trim %>%
  select(periodo_id, all_of(cob_cols_fuente)) %>%
  pivot_longer(all_of(e08k_niveles_fuente), names_to = "fuente", values_to = "n") %>%
  mutate(fuente = factor(fuente, levels = e08k_niveles_fuente),
         fecha  = periodo_a_fecha(periodo_id))
f_pand_ini <- periodo_a_fecha(TRIM_PANDEMIA[1])
p_cob_trim <- ggplot(cob_long, aes(x = fecha, y = n / 1e6, fill = fuente)) +
  geom_col(position = "stack", width = 0.22) +
  scale_fill_manual(values = c("Observado"      = COL_OBSERVADO,
                               "Observado dual" = PAL_DESCRIPTIVO[3],
                               "Predicho"       = PAL_DESCRIPTIVO[2])[e08k_niveles_fuente], name = NULL) +
  scale_y_continuous(labels = function(x) paste0(num_coma(x, 0), "M")) +
  scale_x_continuous(breaks = 2016:2025) +
  geom_vline(xintercept = f_pand_ini - 0.125, linetype = "dashed",
             color = COL_BANDA_GRIS, alpha = 0.8) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom") +
  labs(x = NULL, y = "Personas (millones)")
guardar_figura(p_cob_trim, DIR_FIGURAS_09C, "cob_trim", 1,
               width = ANCHO_CANON, height = 2.7)
p_cob_trim
```

## Evolucion de cobertura por trimestre, ocupados (D-109)

> Universo de la serie publicada (el de e09d): ocupados con probabilidad del GLM, hibrida definida y
> ponderador. `r fmt_n(e08k_ocupados$n_total)` observaciones; observado `r sprintf("%.1f", e08k_ocupados$pct_gt_glm)`%,
> predicho `r sprintf("%.1f", e08k_ocupados$pct_pred_glm)`% (sin ponderar).

```{r s0_cob_trim_ocup, fig.height=4}
# D-109: el mismo dibujo que cob_trim_01 (mismo estandar, colores y niveles), sobre los ocupados
cob_long_ocup <- cob_trim_ocup %>%
  select(periodo_id, all_of(cob_cols_fuente)) %>%
  pivot_longer(all_of(e08k_niveles_fuente), names_to = "fuente", values_to = "n") %>%
  mutate(fuente = factor(fuente, levels = e08k_niveles_fuente),
         fecha  = periodo_a_fecha(periodo_id))
p_cob_trim_ocup <- ggplot(cob_long_ocup, aes(x = fecha, y = n / 1e6, fill = fuente)) +
  geom_col(position = "stack", width = 0.22) +
  scale_fill_manual(values = c("Observado"      = COL_OBSERVADO,
                               "Observado dual" = PAL_DESCRIPTIVO[3],
                               "Predicho"       = PAL_DESCRIPTIVO[2])[e08k_niveles_fuente], name = NULL) +
  scale_y_continuous(labels = function(x) paste0(num_coma(x, 0), "M")) +
  scale_x_continuous(breaks = 2016:2025) +
  geom_vline(xintercept = f_pand_ini - 0.125, linetype = "dashed",
             color = COL_BANDA_GRIS, alpha = 0.8) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom") +
  labs(x = NULL, y = "Ocupados (millones)")
guardar_figura(p_cob_trim_ocup, DIR_FIGURAS_09C, "cob_trim_ocup", 8,
               width = ANCHO_CANON, height = 2.7)
p_cob_trim_ocup
```

<small>
Nota: la composicion por fuente es identica para los tres modelos ya que lo observado depende
exclusivamente de condicion_formalidad`r if (e08k_hay_dual) " y, desde el rediseño, de la clasificacion observada con la regla dual" else ""`.
Las diferencias entre modelos aparecen solo en la tasa de formalidad del bloque Predicho.
</small>

---

', file = con)

# ---- S1 CONSISTENCIA ----
cat('# Consistencia: medida vieja vs prediccion {#s1}

> Donde ambas fuentes existen (condicion_formalidad valida + prediccion disponible),
> **¿cuanto acuerda la prediccion calibrada con la medida de registro?**
> La clase comparada es la de todos los ocupados (umbral LPM `r e08k_umb_ocup_lpm`,
> GLM `r e08k_umb_ocup_glm`, SLS `r e08k_umb_ocup_sls`): la medida vieja cubre a los asalariados.
> Es una validacion cruzada de los modelos: alta concordancia valida la capacidad
> predictiva fuera de la ventana de entrenamiento.

```{r s1_tabla}
tab_s1_cons %>%
  mutate(
    N_comparados    = format(N_comparados, big.mark=","),
    Pct_acuerdo     = paste0(Pct_acuerdo,     "%"),
    Pct_Formal_ok   = paste0(Pct_Formal_ok,   "%"),
    Pct_Informal_ok = paste0(Pct_Informal_ok, "%")
  ) %>%
  kbl(format="html", align=c("l","r","r","r","r"),
      col.names=c("Modelo","N comparados","% Acuerdo global",
                  "% Formal-Formal","% Informal-Informal"),
      caption="S1: Consistencia prediccion calibrada vs medida de registro") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(1, bold=TRUE) %>%
  column_spec(3, background="#d4edda", bold=TRUE) %>%
  column_spec(2, background="#e3f2fd", bold=TRUE)
```

<small>
Formal-Formal = tasa de acierto sobre individuos con condicion_formalidad=="Formal".
Informal-Informal = tasa de acierto sobre condicion_formalidad=="No formal".
Las medidas son parcialmente comparables: condicion_formalidad usa registro AFIP/ANSES
(asalariados solamente); la prediccion aplica al universo PEA ampliado.
</small>

---

', file = con)

# ---- S2 SERIES HIBRIDAS ----
cat('# Series temporales hibridas {#s2}

> Series de tasa de formalidad usando la variable hibrida.
> Universo: ocupados en PEA (tipo_estimacion_pea valido).
> La tasa hibrida combina registro historico donde disponible con prediccion calibrada.
> `r if (e08k_hay_dual) paste0("Desde ", e08k_per_rediseno, " los ocupados con formalidad observada entran con la regla dual, comun a las tres series; el modelo queda solo para los desocupados potenciales y los pocos ocupados sin formalidad observada.") else ""`

## Grafico de series comparativas

```{r s2_series, fig.height=5.5}
# fig. 8.7 de la tesis (series hibridas) -- estandar canonico D-019/D-022
# (portado del redibujo definitivo R13); serie_hib_long ya existe en el reporte
serie_hib_plot <- serie_hib_long %>%
  mutate(modelo = factor(modelo, levels = c("GLM", "LPM", "SLS")),
         fecha  = periodo_a_fecha(periodo_id))
p_hib <- ggplot(serie_hib_plot, aes(x = fecha, y = tasa, color = modelo,
                                    linetype = modelo, group = modelo)) +
  banda_observada() +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.0, alpha = 0.7) +
  scale_color_modelos() +
  scale_linetype_modelos() +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  labs(x = NULL, y = "Tasa de formalidad", color = NULL, linetype = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  theme(legend.position = "bottom")
guardar_figura(p_hib, DIR_FIGURAS_09C, "series_hibridas", 2,
               width = ANCHO_CANON_MEDIO, height = 3.7)
p_hib
```

## GLM -- hibrida vs backcasting puro

```{r s2_hib_vs_back_glm, fig.height=4.5}
# fig. 8.7 de la tesis (contraste hibrida vs backcast puro, GLM) -- estandar
# canonico D-019/D-022 (portado del redibujo definitivo R13)
et_h_glm <- "GLM híbrida"; et_b_glm <- "GLM backcast puro"
comp_glm <- bind_rows(
  serie_hib_glm  %>% select(periodo_id, tasa) %>% mutate(tipo = et_h_glm),
  serie_back_glm %>% select(periodo_id, tasa) %>% mutate(tipo = et_b_glm)
) %>%
  mutate(tipo  = factor(tipo, levels = c(et_h_glm, et_b_glm)),
         fecha = periodo_a_fecha(periodo_id))
p_hib_glm <- ggplot(comp_glm, aes(x = fecha, y = tasa, color = tipo, linetype = tipo)) +
  banda_observada() +
  geom_line(linewidth = 0.8) +
  geom_point(size = 0.9, alpha = 0.7) +
  scale_color_manual(values = setNames(
    c(COL_GLM, scales::alpha(COL_GLM, 0.45)), c(et_h_glm, et_b_glm)), name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "dashed"), c(et_h_glm, et_b_glm)),
                        name = NULL) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  labs(x = NULL, y = "Tasa de formalidad", color = NULL, linetype = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  theme(legend.position = "bottom")
guardar_figura(p_hib_glm, DIR_FIGURAS_09C, "hib_vs_back_glm", 3,
               width = ANCHO_CANON_MEDIO, height = 3.7)
p_hib_glm
```

```{r s2_tabla_glm}
tbl_glm <- inner_join(
  serie_hib_glm  %>% select(periodo_id, tasa_hib  = tasa),
  serie_back_glm %>% select(periodo_id, tasa_back = tasa),
  by = "periodo_id"
) %>%
  mutate(
    delta    = round(tasa_hib - tasa_back, 2),
    delta_pp = paste0(ifelse(delta >= 0, "+", ""), delta, " pp"),
    bg       = ifelse(abs(delta) > 1, "#fff3cd", "white")
  )

tbl_glm %>%
  select(Trimestre=periodo_id,
         `Hib. (%)`=tasa_hib, `Back. (%)`=tasa_back, `Delta`=delta_pp) %>%
  kbl(format="html", align=c("l","r","r","r"),
      caption="GLM: tasa hibrida vs backcasting puro por trimestre") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(4, bold=TRUE, background=tbl_glm$bg)
```

## LPM -- hibrida vs backcasting puro

```{r s2_hib_vs_back_lpm, fig.height=4.5}
# fig. 8.7 de la tesis (contraste hibrida vs backcast puro, LPM) -- estandar
# canonico D-019/D-022 (portado del redibujo definitivo R13)
et_h_lpm <- "LPM híbrida"; et_b_lpm <- "LPM backcast puro"
comp_lpm <- bind_rows(
  serie_hib_lpm  %>% select(periodo_id, tasa) %>% mutate(tipo = et_h_lpm),
  serie_back_lpm %>% select(periodo_id, tasa) %>% mutate(tipo = et_b_lpm)
) %>%
  mutate(tipo  = factor(tipo, levels = c(et_h_lpm, et_b_lpm)),
         fecha = periodo_a_fecha(periodo_id))
p_hib_lpm <- ggplot(comp_lpm, aes(x = fecha, y = tasa, color = tipo, linetype = tipo)) +
  banda_observada() +
  geom_line(linewidth = 0.8) +
  geom_point(size = 0.9, alpha = 0.7) +
  scale_color_manual(values = setNames(
    c(COL_LPM, scales::alpha(COL_LPM, 0.45)), c(et_h_lpm, et_b_lpm)), name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "dashed"), c(et_h_lpm, et_b_lpm)),
                        name = NULL) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  labs(x = NULL, y = "Tasa de formalidad", color = NULL, linetype = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  theme(legend.position = "bottom")
guardar_figura(p_hib_lpm, DIR_FIGURAS_09C, "hib_vs_back_lpm", 4,
               width = ANCHO_CANON_MEDIO, height = 3.7)
p_hib_lpm
```

```{r s2_tabla_lpm}
inner_join(
  serie_hib_lpm  %>% select(periodo_id, tasa_hib  = tasa),
  serie_back_lpm %>% select(periodo_id, tasa_back = tasa),
  by = "periodo_id"
) %>%
  mutate(
    delta    = round(tasa_hib - tasa_back, 2),
    delta_pp = paste0(ifelse(delta >= 0, "+", ""), delta, " pp")
  ) %>%
  select(Trimestre=periodo_id,
         `Hib. (%)`=tasa_hib, `Back. (%)`=tasa_back, `Delta`=delta_pp) %>%
  kbl(format="html", align=c("l","r","r","r"),
      caption="LPM: tasa hibrida vs backcasting puro por trimestre") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(4, bold=TRUE)
```

## SLS -- hibrida vs backcasting puro

```{r s2_hib_vs_back_sls, fig.height=4.5}
# fig. 8.7 de la tesis (contraste hibrida vs backcast puro, SLS) -- estandar
# canonico D-019/D-022 (portado del redibujo definitivo R13)
et_h_sls <- "SLS híbrida"; et_b_sls <- "SLS backcast puro"
comp_sls <- bind_rows(
  serie_hib_sls  %>% select(periodo_id, tasa) %>% mutate(tipo = et_h_sls),
  serie_back_sls %>% select(periodo_id, tasa) %>% mutate(tipo = et_b_sls)
) %>%
  mutate(tipo  = factor(tipo, levels = c(et_h_sls, et_b_sls)),
         fecha = periodo_a_fecha(periodo_id))
p_hib_sls <- ggplot(comp_sls, aes(x = fecha, y = tasa, color = tipo, linetype = tipo)) +
  banda_observada() +
  geom_line(linewidth = 0.8) +
  geom_point(size = 0.9, alpha = 0.7) +
  scale_color_manual(values = setNames(
    c(COL_SLS, scales::alpha(COL_SLS, 0.45)), c(et_h_sls, et_b_sls)), name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "dashed"), c(et_h_sls, et_b_sls)),
                        name = NULL) +
  scale_x_continuous(breaks = ANIOS_BREAKS) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  labs(x = NULL, y = "Tasa de formalidad", color = NULL, linetype = NULL) +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  theme(legend.position = "bottom")
guardar_figura(p_hib_sls, DIR_FIGURAS_09C, "hib_vs_back_sls", 5,
               width = ANCHO_CANON_MEDIO, height = 3.7)
p_hib_sls
```

```{r s2_tabla_sls}
inner_join(
  serie_hib_sls  %>% select(periodo_id, tasa_hib  = tasa),
  serie_back_sls %>% select(periodo_id, tasa_back = tasa),
  by = "periodo_id"
) %>%
  mutate(
    delta    = round(tasa_hib - tasa_back, 2),
    delta_pp = paste0(ifelse(delta >= 0, "+", ""), delta, " pp")
  ) %>%
  select(Trimestre=periodo_id,
         `Hib. (%)`=tasa_hib, `Back. (%)`=tasa_back, `Delta`=delta_pp) %>%
  kbl(format="html", align=c("l","r","r","r"),
      caption="SLS: tasa hibrida vs backcasting puro por trimestre") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(4, bold=TRUE)
```

---

', file = con)

# ---- S3 EXPANSION ----
cat('# Expansion de cobertura {#s3}

> Nuevos individuos clasificados via prediccion en relacion a la medida vieja.
> Una expansion alta indica que el modelo captura un universo sustancialmente mayor
> que la medida de registro tradicional.
> Trimestres en que la serie usa el modelo: `r e08k_n_trims_modelo` (`r e08k_rango_modelo`).

## Expansion promedio por modelo

```{r s3_tabla_exp}
tibble(
  Modelo              = c("LPM","GLM","SLS"),
  Exp_promedio        = c(exp_lpm_med, exp_glm_med, exp_sls_med),
  Desc                = c(
    "Nuevo universo vs medida vieja",
    "Nuevo universo vs medida vieja",
    "Nuevo universo vs medida vieja"
  )
) %>%
  mutate(Exp_promedio = paste0(Exp_promedio, "%")) %>%
  kbl(format="html", align=c("l","r","l"),
      col.names=c("Modelo","Expansion promedio","Descripcion"),
      caption="S3: Expansion promedio de cobertura respecto a medida de registro vieja") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(2, bold=TRUE, background="#d4edda")
```

## Serie de expansion por trimestre

```{r s3_expan_trim, fig.height=4}
# fig. 8.6a de la tesis -- estandar canonico D-019/D-022 (portado del redibujo
# definitivo R10). La expansion % es IDENTICA en los 3 modelos (mismo n Predicho):
# se grafica una sola linea con nota aclaratoria.
expan_plot <- expan_trim %>% mutate(fecha = periodo_a_fecha(periodo_id))
p_expan <- ggplot(expan_plot, aes(x = fecha, y = pct_exp_lpm, group = 1)) +
  geom_line(linewidth = 0.9, color = PAL_DESCRIPTIVO[1]) +
  geom_point(size = 1.5, color = PAL_DESCRIPTIVO[1], alpha = 0.85) +
  scale_y_continuous(labels = pct_coma_abs(0),
                     limits = c(0, max(expan_plot$pct_exp_lpm, na.rm = TRUE) * 1.1)) +
  scale_x_continuous(breaks = 2016:2025) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  labs(x = NULL, y = "Expansión (%)")
guardar_figura(p_expan, DIR_FIGURAS_09C, "expan_cobertura", 6,
               width = ANCHO_CANON, height = 2.7)
p_expan
```

<small>
Los tres modelos producen exactamente la misma expansion porque el bloque "Predicho"
se define por la ausencia de condicion_formalidad valida -- no por el modelo --,
resultando en el mismo conjunto de individuos clasificados como nuevos en los tres casos.
Las diferencias entre modelos aparecen en la **tasa de formalidad** dentro de ese bloque.
</small>

## Tasa de formalidad en el bloque Predicho por modelo

> Universo: `r e08k_universo_tasa_pred`, en los `r e08k_n_trims_modelo` trimestres en que la serie usa el modelo.

```{r s3_tasa_pred, fig.height=4.5}
# fig. 8.6c de la tesis -- estandar canonico D-019/D-022 (portado del redibujo
# definitivo R10); tasa_pred_trim (tasa formal del bloque Predicho) ya existe
# en el reporte
tasa_pred_long <- tasa_pred_trim %>%
  pivot_longer(c(tasa_pred_glm, tasa_pred_lpm, tasa_pred_sls),
               names_to = "modelo", values_to = "tasa") %>%
  mutate(modelo = case_when(
    modelo == "tasa_pred_lpm" ~ "LPM",
    modelo == "tasa_pred_glm" ~ "GLM",
    modelo == "tasa_pred_sls" ~ "SLS"),
    fecha = periodo_a_fecha(periodo_id))
p_tasa_pred <- ggplot(tasa_pred_long, aes(x = fecha, y = tasa, color = modelo,
                                          linetype = modelo, shape = modelo)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.3) +
  scale_color_modelos(name = NULL) +
  scale_linetype_modelos(name = NULL) +
  scale_shape_modelos(name = NULL) +
  scale_y_continuous(labels = pct_coma_abs(0)) +
  scale_x_continuous(breaks = 2016:2025) +
  theme_paper(base_size = BASE_SIZE_CANON) +
  theme(legend.position = "bottom") +
  labs(x = NULL, y = "Tasa formal en el bloque predicho (%)")
guardar_figura(p_tasa_pred, DIR_FIGURAS_09C, "tasa_pred_bloque", 7,
               width = ANCHO_CANON, height = 2.7)
p_tasa_pred
```

```{r s3_tasa_pred_tabla}
tasa_pred_trim %>%
  mutate(across(c(tasa_pred_lpm, tasa_pred_glm, tasa_pred_sls),
                ~paste0(., "%"))) %>%
  select(Trimestre=periodo_id,
         `LPM (%)`=tasa_pred_lpm,
         `GLM (%)`=tasa_pred_glm,
         `SLS (%)`=tasa_pred_sls) %>%
  kbl(format="html", align=c("l","r","r","r"),
      caption="S3: Tasa de formalidad en bloque Predicho por modelo y trimestre") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(3, background="#e3f2fd", bold=TRUE)
```

---

', file = con)

# ---- S4 CORRELACION ----
cat('# Correlacion entre series {#s4}

> Matriz de correlacion de Pearson entre las 6 series temporales:
> las 3 series hibridas y las 3 series de backcasting puro (de 09b).
> Correlaciones altas entre hibrida y back del mismo modelo validan la coherencia interna.
> Trimestres: los `r e08k_n_trims_modelo` en que la serie usa el modelo (`r e08k_rango_modelo`).
> RMSE entre hibridas (pp): LPM-GLM `r round(e08k_rmse_hib_lpm_glm, 4)`, LPM-SLS `r round(e08k_rmse_hib_lpm_sls, 4)`,
> GLM-SLS `r round(e08k_rmse_hib_glm_sls, 4)`.

```{r s4_cor}
cor_df <- as.data.frame(cor_mat) %>%
  rownames_to_column("Serie")

cor_df %>%
  kbl(format="html", digits=4,
      caption=paste0("S4: Correlacion entre series hibridas y backcasting puro (", e08k_rango_modelo, ")")) %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=FALSE, font_size=11) %>%
  column_spec(1, bold=TRUE) %>%
  column_spec(which(colnames(cor_df) == "GLM hib."), background="#e3f2fd") %>%
  row_spec(which(cor_df$Serie == "GLM hib."), background="#e3f2fd")
```

<small>
hib. = serie hibrida (medida vieja + prediccion`r if (e08k_hay_dual) " + observado dual desde el rediseño" else ""`). back. = backcasting puro (solo prediccion calibrada, umbral de todos los ocupados).
Series hibridas sobre el universo PEA (tipo_estimacion_pea valido); backcasting puro sobre ocupados (Observado + Backcasting).
</small>

---

', file = con)

# ---- S5 RECOMENDACION ----
cat('# Recomendacion para el paper {#s5}

## Criterios de seleccion

```{r s5_ranking}
tibble(
  Criterio   = c(
    "AUC-ROC (train, ocupados)",
    "Acuerdo con medida de registro (global)",
    "Acuerdo en Formales",
    "Acuerdo en Informales",
    "Expansion de cobertura (vs vieja medida)",
    "0% predicciones fuera [0,1]",
    "Coherencia interna (corr hib vs back)",
    "Correlacion entre series hibridas (min par)"
  ),
  LPM = c(
    fmt_num(auc_train_lpm, 4),
    paste0(tab_s1_cons$Pct_acuerdo[1],    "%"),
    paste0(tab_s1_cons$Pct_Formal_ok[1],  "%"),
    paste0(tab_s1_cons$Pct_Informal_ok[1],"%"),
    paste0(exp_lpm_med, "%"),
    "No (LPM lineal)",
    as.character(cor_mat["LPM hib.","LPM back."]),
    as.character(min(cor_mat["LPM hib.", c("GLM hib.","SLS hib.")]))
  ),
  GLM = c(
    fmt_num(auc_train_glm, 4),
    paste0(tab_s1_cons$Pct_acuerdo[2],    "%"),
    paste0(tab_s1_cons$Pct_Formal_ok[2],  "%"),
    paste0(tab_s1_cons$Pct_Informal_ok[2],"%"),
    paste0(exp_glm_med, "%"),
    "Si (binomial)",
    as.character(cor_mat["GLM hib.","GLM back."]),
    as.character(min(cor_mat["GLM hib.", c("LPM hib.","SLS hib.")]))
  ),
  SLS = c(
    fmt_num(auc_train_sls, 4),
    paste0(tab_s1_cons$Pct_acuerdo[3],    "%"),
    paste0(tab_s1_cons$Pct_Formal_ok[3],  "%"),
    paste0(tab_s1_cons$Pct_Informal_ok[3],"%"),
    paste0(exp_sls_med, "%"),
    "No (SLS lineal)",
    as.character(cor_mat["SLS hib.","SLS back."]),
    as.character(min(cor_mat["SLS hib.", c("LPM hib.","GLM hib.")]))
  ),
  Ganador = c(
    "GLM",          # AUC: GLM > SLS > LPM (desde c08_*$auc_global_train)
    "GLM",          # Acuerdo global: ver valores computados en tab_s5
    "LPM",          # Formales bien clasif.: ver valores computados en tab_s5
    "SLS",          # Informales bien clasif.: ver valores computados en tab_s5
    "Indistinto",   # Expansion: identico en los 3
    "GLM",          # 0% fuera [0,1]: solo GLM garantiza por construccion binomial
    "LPM",          # Coherencia interna (hib vs back): ver cor_mat computada
    "GLM"           # Corr min par hibridas: ver cor_mat computada
  )
) %>%
  kbl(format="html", align=c("l","c","c","c","c"),
      caption="S5: Criterios de seleccion para la serie hibrida del paper") %>%
  kable_styling(bootstrap_options=c("striped","hover","condensed"),
                full_width=TRUE, font_size=11) %>%
  column_spec(3, background="#e3f2fd", bold=TRUE) %>%
  column_spec(5, bold=TRUE) %>%
  row_spec(c(1,2,6), background="#d4edda")
```

## Conclusion

**GLM es el modelo recomendado** para la serie hibrida del paper:
mayor AUC, predicciones acotadas en [0,1] por construccion binomial,
y consistencia comparable con la medida de registro historica.

La variable hibrida amplifica la cobertura de la medida vieja en
`r paste0(exp_glm_med, "%")` en promedio por trimestre (`r e08k_rango_modelo`),
incorporando al universo de analisis a trabajadores antes excluidos del
indicador de registro (cuenta propia, patron, desocupados en edad laboral).
La clase del bloque no asalariado usa el umbral calibrado sobre `r e08k_poblacion_tau`
(regla `r REGLA_NIVEL`)`r if (e08k_hay_dual) paste0("; desde ", e08k_per_rediseno, " la serie es la clasificacion observada con la regla dual") else ""`.

**Pipeline completo alcanzado.** Los tres scripts comparativos (09a, 09b, 09c)
cubren la cadena: seleccion de variables → series de backcasting → variable hibrida.
', file = con)

close(con)
cat("   [OK] Rmd escrito:", rmd_temp, "\n\n")

# 🪫 12. RENDER HTML ---------------------------------------------------------
cat("-- 12. Renderizando HTML ---------------------------------------------\n")

tic("render")
rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_09C_HTML,
  quiet       = TRUE,
  envir       = new.env()
)
toc()
unlink(rmd_temp)
unlink(rds_env)

cat(sprintf("   [OK] HTML: %s (%.1f KB)\n",
            PATH_09C_HTML, file.size(PATH_09C_HTML) / 1024))

# 📑 13. CHECKLIST -----------------------------------------------------------
cat("\n-- 13. Checklist -----------------------------------------------------\n")
cat("   HTML    :", basename(PATH_09C_HTML),
    if (file.exists(PATH_09C_HTML))           "[OK]" else "[FALTA]", "\n")
cat("   Notas   :", basename(PATH_09C_NOTAS),
    if (file.exists(PATH_09C_NOTAS))          "[OK]" else "[FALTA]", "\n")
cat("   Contrato:", basename(PATH_09C_COMP_CONTRATO),
    if (file.exists(PATH_09C_COMP_CONTRATO))  "[OK]" else "[FALTA]", "\n")

cat("\n===================================================================\n")
cat("SCRIPT 09c COMPLETADO\n")
cat("  HTML    :", basename(PATH_09C_HTML),          "\n")
cat("  TXT     :", basename(PATH_09C_NOTAS),         "\n")
cat("  Contrato:", basename(PATH_09C_COMP_CONTRATO), "\n")
cat("===================================================================\n")

toc()
