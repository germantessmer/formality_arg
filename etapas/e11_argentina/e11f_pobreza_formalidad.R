# ==============================================================================
# e11f_pobreza_formalidad.R — formality_doc, etapa e11 (descriptivo cap. 11)
# Cruce pobreza (EPH-Observatorio, capa2 congelada del repro) x formalidad híbrida.
#
# La capa 2 de eph_full trae `es_pobre_hogar` / `es_indigente_hogar` (metodología
# INDEC N°22, canastas regionales, ponderador pondih) por trimestre. Se matchea
# por id_individuo (cobertura verificada: 100%) contra la capa 2 estimada de esta
# etapa y se agrega la tasa de pobreza de los OCUPADOS según su condición de
# formalidad (híbrida), nacional, para todos los trimestres.
#
# Output: rdos/datos/e11f_pobreza_formalidad.rds
#   aglomerado | periodo_id | formalidad_hibrida | n_obs | tasa_pobreza | tasa_indigencia
#   aglomerado = "Argentina" (total) + cada aglomerado (para la Parte II AGR y el
#   futuro panel por aglomerado). formalidad_hibrida incluye "Total".
# ==============================================================================

suppressPackageStartupMessages(library(tidyverse))
source(here::here("config", "parametros.R"))

stopifnot("Falta 03_capa2_estimada (correr e11c)" = file.exists(PATH_CAPA2_EST))

capa2 <- readRDS(PATH_CAPA2_EST) |>
  filter(!is.na(formalidad_hibrida)) |>
  select(id_individuo, periodo_id, aglomerado, formalidad_hibrida)

periodos <- sort(unique(capa2$periodo_id))
cat("[e11f] periodos:", length(periodos), "|", first(periodos), "->", last(periodos), "\n")

tasas <- function(d) {
  d |> summarise(n_obs = n(),
                 tasa_pobreza    = sum(pondih * (es_pobre_hogar == "Pobre")) / sum(pondih),
                 tasa_indigencia = sum(pondih * (es_indigente_hogar == "Indigente"), na.rm = TRUE) /
                                   sum(pondih),
                 .groups = "drop")
}

agrega_periodo <- function(per) {
  f <- paste0(RUTA_BASES, sprintf("EPH%s.RData", per))
  if (!file.exists(f)) { warning("falta ", f); return(NULL) }
  env <- new.env(); load(f, envir = env)
  eph <- get("datos", envir = env) |>
    select(id_individuo, es_pobre_hogar, es_indigente_hogar, pondih)
  m <- capa2 |> filter(periodo_id == per) |>
    inner_join(eph, by = "id_individuo") |>
    filter(!is.na(es_pobre_hogar), !is.na(pondih))
  # nacional + por aglomerado, por status y total
  nac <- bind_rows(
    m |> group_by(formalidad_hibrida) |> tasas(),
    m |> mutate(formalidad_hibrida = "Total") |> group_by(formalidad_hibrida) |> tasas()
  ) |> mutate(aglomerado = "Argentina", .before = 1)
  agl <- bind_rows(
    m |> group_by(aglomerado, formalidad_hibrida) |> tasas(),
    m |> mutate(formalidad_hibrida = "Total") |> group_by(aglomerado, formalidad_hibrida) |> tasas()
  )
  bind_rows(nac, agl) |> mutate(periodo_id = per, .after = 1)
}

res <- map(periodos, agrega_periodo) |> list_rbind()
stopifnot(length(unique(res$periodo_id)) == length(periodos))
saveRDS(res, PATH_POBREZA_FORM)
cat("[e11f] escrito:", PATH_POBREZA_FORM, "-", nrow(res), "filas\n")
print(res |> filter(periodo_id == last(periodos),
                    aglomerado %in% c("Argentina", "Gran Rosario")), n = 8)
