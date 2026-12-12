# 🌟 e12a_placebo_targets.R 🌟 ####
# OBJETIVO:
#    Primer paso de la validación placebo (etapa e12_placebo, D-071; protocolo
#    pre-registrado en docs/placebo/PROTOCOLO.md, copia intacta del paper).
#    Extrae de las bases EPH los tres targets observados punta a punta
#    (cobertura de salud paga, subocupación, empleo estatal), los binariza según
#    el protocolo y los deja listos para unirse al panel consolidado por clave.
#    NO modela ni mira asociación alguna con la formalidad o con X.
#
# INPUTS (solo lectura):
#    - RUTA_BASES / EPH{YYYY}_T{q}.RData  → claves + 3 variables target
#    - PATH_06_THETA                      → verificación de claves contra el panel
#    - PATH_PLACEBO_CONFIG                → especificación de targets (TARGETS_PLACEBO)
#
# OUTPUTS (prefijo e12a, D-022):
#    - PATH_E12A_TARGETS   → rdos/datos/e12a_targets_placebo.rds
#    - PATH_E12A_CONTRATO  → rdos/contratos/e12a_contrato_targets.rds
#
# DECISIONES DE DISEÑO:
#    - Los ids se construyen EXACTAMENTE como en e05b_carga_panel.R (zap_chr/zap_num);
#      no se usan los ids propios de capa2.
#    - Universo: ocupados (el mismo del entrenamiento de producción).
#    - Toda columna se lleva a character: capa2 tiene clases inconsistentes
#      entre trimestres.
#    - Una categoría no prevista en la especificación FRENA el script (detecta
#      cambios de nombre de categorías entre trimestres).
#    - Desvío n.º 4 del protocolo (D-093, D-100 DD-10): los trimestres históricos de la
#      prevalencia (prev_hist, su mínimo y su máximo) son además los de
#      TRIMESTRES_SERIE_MODELO, los mismos que usan las métricas de e12c (con la regla del
#      bloque, los anteriores al rediseño; con la regla B, todos, como hasta D-099).
#
# TIEMPO ESTIMADO: ~2 minutos

# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(haven)
  library(data.table)
})

# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")

# ⌛ Inicio contador de tiempo -------------------------------------------------
t_inicio <- proc.time()
cat("═══════════════════════════════════════════════════════════════════\n")
cat("  🚀 SCRIPT e12a — TARGETS PLACEBO\n")
cat("═══════════════════════════════════════════════════════════════════\n")

fmt_n <- function(x) format(x, big.mark = ".", decimal.mark = ",")

VARS_FUENTE <- vapply(TARGETS_PLACEBO, function(s) s$var_fuente, character(1))
COLS_Y      <- setNames(paste0(PREFIJO_Y_PLACEBO, names(TARGETS_PLACEBO)),
                        names(TARGETS_PLACEBO))
VARS_BASE   <- c("codusu", "nro_hogar", "componente", "anio", "trimestre",
                 "pondera", "condicion_actividad", "categoria_ocupacional")


# 🪫 1. Extracción desde las bases EPH ------------------------------------------
cat("\n── 1. Extracción ───────────────────────────────────────────────────\n")

archivos_all <- list.files(RUTA_BASES, pattern = "^EPH\\d{4}_T[1-4]\\.RData$",
                           full.names = TRUE)
hard_stop(length(archivos_all) > 0,
          paste0("No se encontraron archivos .RData en: ", RUTA_BASES))

df_arch <- parse_anio_trim_from_filename(archivos_all) %>%
  filter(!is.na(periodo_num), periodo_num >= PERIODO_INI, periodo_num <= PERIODO_FIN) %>%
  arrange(periodo_num)
hard_stop(nrow(df_arch) > 0, "No hay archivos EPH en el rango configurado.")

lista_trim <- lapply(seq_len(nrow(df_arch)), function(i) {
  env <- new.env()
  load(df_arch$archivo[i], envir = env)
  hard_stop(exists("datos", envir = env),
            paste0("Archivo sin objeto `datos`: ", basename(df_arch$archivo[i])))
  d <- env$datos
  names(d) <- tolower(names(d))

  faltan <- setdiff(c(VARS_BASE, VARS_FUENTE), names(d))
  hard_stop(length(faltan) == 0,
            sprintf("%s no tiene: %s", basename(df_arch$archivo[i]),
                    paste(faltan, collapse = ", ")))

  d %>%
    select(all_of(c(VARS_BASE, unname(VARS_FUENTE)))) %>%
    filter(zap_chr(condicion_actividad) == "Ocupado") %>%
    mutate(
      # Ids idénticos a e05b_carga_panel.R (sección 4)
      codusu_clean      = zap_chr(codusu),
      nro_hogar_num     = as.integer(zap_num(nro_hogar)),
      componente_num    = as.integer(zap_num(componente)),
      anio_clean        = as.integer(zap_num(anio)),
      trim_clean        = as.integer(zap_num(trimestre)),
      id_individuo_hist = paste(codusu_clean, nro_hogar_num, componente_num, sep = "_"),
      periodo_id        = paste0(anio_clean, "_T", trim_clean),
      pondera           = zap_num(pondera),
      categoria_ocupacional = zap_chr(categoria_ocupacional),
      across(all_of(unname(VARS_FUENTE)), ~ enc2utf8(zap_chr(.x)))
    ) %>%
    select(id_individuo_hist, periodo_id, pondera, categoria_ocupacional,
           all_of(unname(VARS_FUENTE)))
})

targets <- data.table::rbindlist(lista_trim, use.names = TRUE)
data.table::setDF(targets)
rm(lista_trim); gc(verbose = FALSE)

cat(sprintf("   Archivos: %d | Ocupados extraídos: %s\n",
            nrow(df_arch), fmt_n(nrow(targets))))


# 🪫 2. Verificación de claves contra el panel consolidado ----------------------
cat("\n── 2. Verificación de claves ───────────────────────────────────────\n")

n_dup <- sum(duplicated(targets[, c("id_individuo_hist", "periodo_id")]))
hard_stop(n_dup == 0,
          sprintf("Clave id_individuo_hist + periodo_id duplicada en %d filas.", n_dup))

hard_stop(file.exists(PATH_06_THETA), paste0("No existe PATH_06_THETA: ", PATH_06_THETA))
claves_panel <- readRDS(PATH_06_THETA) %>%
  filter(condicion_actividad == "Ocupado") %>%
  select(id_individuo_hist, periodo_id)

n_panel        <- nrow(claves_panel)
n_panel_sin_tg <- nrow(anti_join(claves_panel, targets,
                                 by = c("id_individuo_hist", "periodo_id")))
n_tg_sin_panel <- nrow(anti_join(targets, claves_panel,
                                 by = c("id_individuo_hist", "periodo_id")))
match_rate_pct <- (1 - n_panel_sin_tg / n_panel) * 100

cat(sprintf("   Ocupados en panel: %s | sin target: %s | targets fuera del panel: %s\n",
            fmt_n(n_panel), fmt_n(n_panel_sin_tg), fmt_n(n_tg_sin_panel)))
hard_stop(n_panel_sin_tg == 0 && n_tg_sin_panel == 0,
          "Las claves extraídas no coinciden 1 a 1 con los ocupados del panel.",
          id = "F-PLACEBO-CLAVES", valor = n_panel_sin_tg + n_tg_sin_panel, umbral = 0,
          metrica = "ocupados sin par entre las bases y el panel (suma de los dos sentidos)",
          universo = "ocupados del panel", n = n_panel)
cat("   [✅] Match 1 a 1 con los ocupados del panel (100%)\n")

rm(claves_panel); gc(verbose = FALSE)


# 🪫 3. Binarización según protocolo --------------------------------------------
cat("\n── 3. Binarización ─────────────────────────────────────────────────\n")

binarizar_target <- function(x, spec, nombre) {
  previstos     <- c(spec$niveles_1, spec$niveles_0, spec$niveles_na)
  desconocidos  <- setdiff(unique(x[!is.na(x)]), previstos)
  hard_stop(length(desconocidos) == 0,
            sprintf("Target '%s': categorías no previstas en placebo_config.R: %s",
                    nombre, paste(desconocidos, collapse = " | ")),
            id = "F-PLACEBO-NIVELES", valor = length(desconocidos), umbral = 0,
            metrica = paste0("categorías de ", nombre, " fuera de la binarización del protocolo"),
            universo = "ocupados, todos los trimestres")
  case_when(x %in% spec$niveles_1 ~ 1L,
            x %in% spec$niveles_0 ~ 0L,
            TRUE                  ~ NA_integer_)
}

for (tg in names(TARGETS_PLACEBO)) {
  spec <- TARGETS_PLACEBO[[tg]]
  targets[[COLS_Y[[tg]]]] <- binarizar_target(targets[[spec$var_fuente]], spec, tg)
}
cat(sprintf("   [✅] %d targets binarizados: %s\n",
            length(COLS_Y), paste(COLS_Y, collapse = ", ")))


# 🪫 4. Descriptivos de los targets (solo la verdad observada) -------------------
cat("\n── 4. Descriptivos ─────────────────────────────────────────────────\n")

largo <- targets %>%
  select(periodo_id, pondera, categoria_ocupacional, all_of(unname(COLS_Y))) %>%
  pivot_longer(all_of(unname(COLS_Y)), names_to = "target", values_to = "y") %>%
  mutate(target = sub(paste0("^", PREFIJO_Y_PLACEBO), "", target))

prevalencia_trimestral <- largo %>%
  group_by(target, periodo_id) %>%
  summarise(prev_pct = weighted.mean(y, pondera, na.rm = TRUE) * 100,
            pct_na_w = weighted.mean(is.na(y), pondera) * 100,
            n_valido = sum(!is.na(y)),
            .groups  = "drop") %>%
  mutate(overlap   = periodo_id %in% TRIMESTRES_FORMALIDAD,
         adelante  = es_trimestre_adelante(periodo_id),   # desvío n.º 2: fuera de lo histórico
         # desvío n.º 4 (D-100, DD-10): históricos = anteriores a la ventana Y en TRIMESTRES_SERIE_MODELO
         # (con la regla B no corta nada); los previos a la ventana del rediseño quedan fuera, como en e12c
         historico = !overlap & !adelante & periodo_id %in% TRIMESTRES_SERIE_MODELO,
         pandemia  = periodo_id %in% TRIMESTRES_PANDEMIA,
         serie_modelo = periodo_id %in% TRIMESTRES_SERIE_MODELO)   # D-100: la marca de e12c, columna nueva

cobertura_categoria <- largo %>%
  group_by(target, categoria_ocupacional) %>%
  summarise(pct_na_w = weighted.mean(is.na(y), pondera) * 100,
            n        = n(),
            .groups  = "drop")

niveles_periodo <- bind_rows(lapply(names(TARGETS_PLACEBO), function(tg) {
  v <- TARGETS_PLACEBO[[tg]]$var_fuente
  targets %>%
    mutate(nivel = if_else(is.na(.data[[v]]), "<NA>", .data[[v]])) %>%
    count(periodo_id, nivel, wt = pondera, name = "peso") %>%
    group_by(periodo_id) %>% mutate(pct = peso / sum(peso) * 100) %>% ungroup() %>%
    mutate(target = tg) %>%
    select(target, periodo_id, nivel, pct)
}))

# D-100 (DD-10): trimestres históricos de la prevalencia (los mismos para los tres targets)
e12a_trim_hist <- sort(unique(prevalencia_trimestral$periodo_id[prevalencia_trimestral$historico]))
hard_stop(length(e12a_trim_hist) > 0,
          "e12a: no queda ningún trimestre histórico (anterior a la ventana y en TRIMESTRES_SERIE_MODELO)")
cat(sprintf("   Trimestres históricos de la prevalencia: %d (%s..%s; regla %s)\n",
            length(e12a_trim_hist), min(e12a_trim_hist), max(e12a_trim_hist), REGLA_NIVEL))

resumen <- prevalencia_trimestral %>%
  group_by(target) %>%
  summarise(
    pct_na_w_max   = max(pct_na_w),
    prev_overlap   = mean(prev_pct[overlap]),
    prev_hist      = mean(prev_pct[historico]),
    prev_hist_min  = min(prev_pct[historico]),
    trim_hist_min  = periodo_id[historico][which.min(prev_pct[historico])],
    prev_hist_max  = max(prev_pct[historico]),
    trim_hist_max  = periodo_id[historico][which.max(prev_pct[historico])],
    prev_adelante  = if (any(adelante)) mean(prev_pct[adelante]) else NA_real_,
    trim_adelante  = if (any(adelante)) paste(periodo_id[adelante], collapse = ", ") else NA_character_,
    .groups = "drop"
  ) %>%
  mutate(rol = vapply(target, function(t) TARGETS_PLACEBO[[t]]$rol, character(1))) %>%
  arrange(match(target, names(TARGETS_PLACEBO)))

rm(largo); gc(verbose = FALSE)

for (i in seq_len(nrow(resumen))) {
  informe("I-PLACEBO-PREV", round(resumen$prev_overlap[i], 2),
          paste0("prevalencia ponderada de ", resumen$target[i], " en la ventana (%; rol ", resumen$rol[i], ")"),
          "ocupados de la ventana")
}


# 🪫 5. Outputs ------------------------------------------------------------------
cat("\n── 5. Guardando outputs ────────────────────────────────────────────\n")

saveRDS(targets, PATH_E12A_TARGETS)

# Versión del protocolo bajo la que se corrió (último commit que lo tocó)
protocolo_commit <- tryCatch(
  system2("git", c("log", "-n", "1", "--format=%h", "--", shQuote(PATH_PLACEBO_PROTOCOLO)),
          stdout = TRUE, stderr = FALSE)[1],
  error = function(e) NA_character_
)

contrato_e12a <- list(
  script            = "e12a_placebo_targets.R",
  fecha             = Sys.time(),
  protocolo_commit  = protocolo_commit,
  n_archivos        = nrow(df_arch),
  periodo_ini       = min(df_arch$periodo_num),
  periodo_fin       = max(df_arch$periodo_num),
  n_obs             = nrow(targets),
  n_obs_panel       = n_panel,
  match_rate_pct    = match_rate_pct,
  claves_unicas     = n_dup == 0,
  targets           = names(TARGETS_PLACEBO),
  cols_y            = COLS_Y,
  spec              = TARGETS_PLACEBO,
  resumen           = as.data.frame(resumen),
  raw_data          = list(
    prevalencia_trimestral = as.data.frame(prevalencia_trimestral),
    cobertura_categoria    = as.data.frame(cobertura_categoria),
    niveles_periodo        = as.data.frame(niveles_periodo)
  ),
  # D-100 (DD-10, desvío n.º 4; campos nuevos): universo histórico de prev_hist, prev_hist_min y prev_hist_max
  regla_nivel          = REGLA_NIVEL,
  n_trim_historicos    = length(e12a_trim_hist),
  trimestres_historicos = e12a_trim_hist
)
saveRDS(contrato_e12a, PATH_E12A_CONTRATO)


# 📑 Checklist -----------------------------------------------------------------
cat("\n═══════════════════════════════════════════════════════════════════\n")
cat("  📋 RESUMEN SCRIPT e12a — TARGETS PLACEBO\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat(sprintf("  Protocolo (commit):  %s\n", protocolo_commit))
cat(sprintf("  Trimestres:          %d (%d → %d)\n",
            nrow(df_arch), min(df_arch$periodo_num), max(df_arch$periodo_num)))
cat(sprintf("  Ocupados:            %s | match con panel: %.2f%%\n",
            fmt_n(nrow(targets)), match_rate_pct))
cat("\n  Prevalencia ponderada (% de ocupados con y = 1):\n")
for (i in seq_len(nrow(resumen))) {
  r <- resumen[i, ]
  cat(sprintf("  · %-15s [%s]\n", r$target, r$rol))
  cat(sprintf("      NA máx: %.2f%% | overlap: %.1f%% | histórico: %.1f%% (mín %.1f%% en %s, máx %.1f%% en %s)\n",
              r$pct_na_w_max, r$prev_overlap, r$prev_hist,
              r$prev_hist_min, r$trim_hist_min, r$prev_hist_max, r$trim_hist_max))
}
cat("\n  📑 CHECKLIST DE SALIDAS:\n")
cat(sprintf("  [%s] Targets:  %s\n",
            if (file.exists(PATH_E12A_TARGETS)) "✅" else "❌", basename(PATH_E12A_TARGETS)))
cat(sprintf("  [%s] Contrato: %s\n",
            if (file.exists(PATH_E12A_CONTRATO)) "✅" else "❌", basename(PATH_E12A_CONTRATO)))
cat("═══════════════════════════════════════════════════════════════════\n")

rm(targets, prevalencia_trimestral, cobertura_categoria, niveles_periodo, resumen)
gc(verbose = FALSE)

cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
cat("\n✅ Script e12a completado exitosamente\n")
