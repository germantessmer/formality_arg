# ==============================================================================
# e11e_genera_capa3_anatomia.R — formality_doc, etapa e11 (descriptivo cap. 11)
# "Anatomía del presente" — el empalme con las nuevas mediciones INDEC (desde el
# rediseño, PRIMER_TRIMESTRE_REDISENO: 2023 T4 con D-098, 2024 T4 con el vintage D-087;
# el período lo fija el dato, no este script).
#
# A diferencia de capa3 (e11d), que calcula TASAS de formalidad (un share formal),
# acá se calcula la COMPOSICIÓN de la (in)formalidad según las variables nuevas
# que solo existen en la rama 'new' del cuestionario INDEC:
#   - formalidad_empleo  : formalidad del TRABAJADOR (Formal/Informal oficial)
#   - sector_formalidad  : formalidad del SECTOR/establecimiento (Formal/Informal/Hogares/Ns)
#   - fit_formalidad     : cruce trabajador × sector (la "zona gris")
#   - fit_zona (derivada): colapso interpretable de fit_formalidad
#
# Distribución a nivel país ("Argentina") y por aglomerado, total y por cruces
# (categoría ocupacional, sexo, educación, edad, tipo de empleo).
#
# OUTPUT (tidy long): rdos/datos/e11e_capa3_anatomia_presente.rds
#   columnas: periodo_id, anio, trimestre, aglomerado, variable, dimension,
#             categoria, nivel, share, n_pond, n_obs
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
source(here::here("config", "parametros.R"))

stopifnot("Falta 03_capa2_estimada (correr e11c)" = file.exists(PATH_CAPA2_EST))
capa2 <- readRDS(PATH_CAPA2_EST)

# ── Derivada: fit_zona (lectura interpretable de la 'zona gris') ──────────────
# Concordante = trabajador y sector coinciden; Zona gris = discordancia
# (informal en sector formal / formal en sector informal); Hogares = servicio
# doméstico; No determinado = sector Ns/Nr.
df <- capa2 %>%
  mutate(
    fit_zona = case_when(
      fit_formalidad == "Formal en formal"       ~ "Concordante formal",
      fit_formalidad == "Informal en informal"   ~ "Concordante informal",
      fit_formalidad %in% c("Informal en formal", "Formal en informal") ~ "Zona gris (discordante)",
      fit_formalidad %in% c("Formal en hogares", "Informal en hogares") ~ "Hogares (serv. doméstico)",
      fit_formalidad %in% c("Formal en no sabe", "Informal en no sabe") ~ "Sector no determinado",
      TRUE ~ NA_character_
    )
  )

# Variables de composición a procesar
variables <- c("formalidad_empleo", "sector_formalidad", "fit_formalidad", "fit_zona")

# Dimensiones de cruce: total + las compartidas (parametros.R §14) + rama (seccion_ocupado).
# Acá interesa la categoría como tal (sin sufijos).
dims <- c(list(total = list(var = NULL, cats = NULL)), DIMENSIONES_CRUCE, dim_rama(capa2))

# ── Núcleo: composición ponderada por (periodo, aglomerado[, categoría]) ──────
agg_one <- function(d, agg_lab) {
  d %>%
    group_by(periodo_id, anio, trimestre, categoria = grupo, nivel) %>%
    summarise(n_pond = sum(w), n_obs = dplyr::n(), .groups = "drop") %>%
    group_by(periodo_id, anio, trimestre, categoria) %>%
    mutate(share = round(n_pond / sum(n_pond), 4)) %>%
    ungroup() %>%
    mutate(aglomerado = agg_lab)
}

calc_comp <- function(data, var, var_label, dim_label, cross_var, cats) {
  d <- data %>%
    transmute(periodo_id, anio, trimestre, aglomerado,
              nivel = as.character(.data[[var]]), w = pondera,
              grupo = if (is.null(cross_var)) "Total" else as.character(.data[[cross_var]])) %>%
    filter(!is.na(nivel), !is.na(w))
  if (!is.null(cross_var)) d <- d %>% filter(grupo %in% names(cats))
  if (nrow(d) == 0) return(NULL)

  pais <- agg_one(d, "Argentina")
  aglo <- d %>% group_split(aglomerado) %>%
    purrr::map_dfr(~ agg_one(.x, .x$aglomerado[1]))

  bind_rows(pais, aglo) %>%
    mutate(variable = var_label, dimension = dim_label) %>%
    select(periodo_id, anio, trimestre, aglomerado, variable, dimension,
           categoria, nivel, share, n_pond, n_obs)
}

cat("── Calculando composición (anatomía del presente, desde el rediseño: ",
    PRIMER_TRIMESTRE_REDISENO, ")...\n", sep = "")
res <- list()
for (v in variables) {
  cat("   variable:", v, "\n")
  for (dn in names(dims)) {
    dd <- dims[[dn]]
    res[[length(res) + 1]] <- calc_comp(df, v, v, dn, dd$var, dd$cats)
  }
}

anatomia <- bind_rows(res) %>%
  arrange(variable, dimension, aglomerado, anio, trimestre, categoria, nivel)

cat("── Anatomía (tidy):", format(nrow(anatomia), big.mark = ","), "filas\n")
cat("── Períodos cubiertos:",
    paste(sort(unique(anatomia$periodo_id)), collapse = ", "), "\n")

# Vista rápida: zona gris a nivel país, total
cat("\n── fit_zona — Argentina, total (composición nacional):\n")
print(anatomia %>%
        filter(variable == "fit_zona", dimension == "total", aglomerado == "Argentina") %>%
        select(periodo_id, nivel, share) %>%
        tidyr::pivot_wider(names_from = nivel, values_from = share))

# Vista: informalidad del trabajador por categoría ocupacional (último trimestre)
ult <- max(anatomia$periodo_id)
cat("\n── formalidad_empleo por categoría ocupacional — Argentina,", ult, ":\n")
print(anatomia %>%
        filter(variable == "formalidad_empleo", dimension == "categoria_ocup",
               aglomerado == "Argentina", periodo_id == ult,
               nivel == "Informal oficial") %>%
        select(categoria, share_informal = share))

saveRDS(anatomia, PATH_CAPA3_ANATOMIA)
cat("\n── Guardado:\n   →", PATH_CAPA3_ANATOMIA, "\n")
cat("[e11e] Anatomía del presente generada.\n")
