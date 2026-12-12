# ==============================================================================
# e11h_analisis_aglomerados.R — Insumo para D-006: qué aglomerados profundizar
# ==============================================================================
# Sobre la capa3 estimada (serie GLM4T de la tesis), calcula por aglomerado:
#   - peso (empleo ponderado y muestra promedio por trimestre)
#   - nivel de formalidad (promedio 2025, serie híbrida, total ocupados)
#   - evolución (Δ pp entre promedio 2017 y promedio 2025)
#   - brecha proxy histórica: oficial_condform (asalariados) − estimada_hibrida
#     (promedio de todo el período; es la brecha central del paper/tesis)
# OUTPUT: rdos/reportes/e11h_analisis_aglomerados.csv + tabla en consola
# ==============================================================================

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(here)})
source(here::here("config", "parametros.R"))

stopifnot("Falta e11d_capa3 (correr e11d)" = file.exists(PATH_CAPA3_EST))

capa3 <- readRDS(PATH_CAPA3_EST) %>%
  filter(dimension == "total", aglomerado != "Argentina")

tot <- capa3 %>% filter(serie == "estimada_hibrida")

peso <- tot %>%
  group_by(aglomerado) %>%
  summarise(empleo_pond_prom = mean(n_pond, na.rm = TRUE),
            n_obs_prom       = mean(n_obs, na.rm = TRUE), .groups = "drop")

nivel_2025 <- tot %>% filter(anio == 2025) %>%
  group_by(aglomerado) %>%
  summarise(tasa_2025 = mean(tasa_formalidad, na.rm = TRUE), .groups = "drop")

nivel_2017 <- tot %>% filter(anio == 2017) %>%
  group_by(aglomerado) %>%
  summarise(tasa_2017 = mean(tasa_formalidad, na.rm = TRUE), .groups = "drop")

brecha <- capa3 %>%
  filter(serie %in% c("estimada_hibrida", "oficial_condform")) %>%
  group_by(aglomerado, periodo_id, serie) %>%
  summarise(tasa = mean(tasa_formalidad, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = serie, values_from = tasa) %>%
  mutate(brecha_pp = (oficial_condform - estimada_hibrida) * 100) %>%
  group_by(aglomerado) %>%
  summarise(brecha_media_pp = mean(brecha_pp, na.rm = TRUE), .groups = "drop")

tabla <- peso %>%
  left_join(nivel_2025, by = "aglomerado") %>%
  left_join(nivel_2017, by = "aglomerado") %>%
  left_join(brecha,     by = "aglomerado") %>%
  mutate(delta_2017_2025_pp = (tasa_2025 - tasa_2017) * 100,
         rank_peso = rank(-empleo_pond_prom)) %>%
  arrange(rank_peso)

write.csv(tabla, PATH_ANALISIS_AGLOS, row.names = FALSE)

cat("\n== TOP 8 POR PESO (empleo ponderado promedio) ==\n")
print(as.data.frame(head(tabla, 8)), digits = 3)
cat("\n== EXTREMOS DE FORMALIDAD 2025 ==\n")
cat("-- 3 más formales:\n")
print(as.data.frame(tabla %>% arrange(desc(tasa_2025)) %>% head(3) %>%
  select(aglomerado, tasa_2025, empleo_pond_prom, n_obs_prom)), digits = 3)
cat("-- 3 menos formales:\n")
print(as.data.frame(tabla %>% arrange(tasa_2025) %>% head(3) %>%
  select(aglomerado, tasa_2025, empleo_pond_prom, n_obs_prom)), digits = 3)
cat("\n== EXTREMOS DE BRECHA PROXY (condform - hibrida) ==\n")
cat("-- 3 mayores:\n")
print(as.data.frame(tabla %>% arrange(desc(brecha_media_pp)) %>% head(3) %>%
  select(aglomerado, brecha_media_pp, tasa_2025, n_obs_prom)), digits = 3)
cat("-- 3 menores:\n")
print(as.data.frame(tabla %>% arrange(brecha_media_pp) %>% head(3) %>%
  select(aglomerado, brecha_media_pp, tasa_2025, n_obs_prom)), digits = 3)
cat("\n== MAYORES CAMBIOS 2017→2025 ==\n")
print(as.data.frame(tabla %>% arrange(desc(abs(delta_2017_2025_pp))) %>% head(4) %>%
  select(aglomerado, delta_2017_2025_pp, tasa_2017, tasa_2025, n_obs_prom)), digits = 3)
cat("\n[e11h] OK →", PATH_ANALISIS_AGLOS, "\n")
