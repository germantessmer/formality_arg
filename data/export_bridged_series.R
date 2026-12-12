# =============================================================================
# [EN] export_bridged_series.R -- Export the quarterly bridged (hybrid) formality series to CSV
# INPUTS:  contracts e11i_contrato_capitulo_argentina.rds and e09d_contrato_ci_bootstrap.rds
#          (folder in FORMALITY_CONTRATOS; default rdos/contratos, where the pipeline writes them)
# OUTPUTS: data/bridged_series_quarterly.csv
# =============================================================================
# OBJECTIVE:
#   Writes the pre-aggregated bridged series the paper reports: the share of formal
#   workers among the employed, by quarter, 2016Q4-2025Q4, with its 95% bootstrap
#   band and the official (pre-redesign) measure. It only reshapes two contracts;
#   it computes nothing new.
# ESTIMATED TIME: seconds
# =============================================================================

t_inicio <- proc.time()

dir_contratos <- Sys.getenv("FORMALITY_CONTRATOS", here::here("rdos", "contratos"))
leer <- function(nombre) {
  p <- file.path(dir_contratos, paste0(nombre, ".rds"))
  if (!file.exists(p)) stop("Missing contract: ", p, call. = FALSE)
  readRDS(p)
}

c11i <- leer("e11i_contrato_capitulo_argentina")
c09d <- leer("e09d_contrato_ci_bootstrap")

sn <- c11i$serie_nacional
bd <- c09d$serie
stopifnot(is.data.frame(sn), all(c("periodo_id", "estimada_hibrida", "oficial_condform") %in% names(sn)),
          is.data.frame(bd), all(c("periodo_id", "tasa_punto", "ic_025", "ic_975") %in% names(bd)))

m <- merge(sn, bd, by = "periodo_id", all = FALSE)
stopifnot(nrow(m) == nrow(sn), nrow(m) == nrow(bd))
# The band's point estimate is the same series (e09d recomputes it): they must agree.
stopifnot(max(abs(100 * m$estimada_hibrida - m$tasa_punto)) < 1e-6)

m <- m[order(m$periodo_id), ]
out <- data.frame(
  quarter              = sub("_T", "Q", m$periodo_id),
  bridged_formal_rate  = round(100 * m$estimada_hibrida, 2),
  ci95_lower           = round(m$ic_025, 2),
  ci95_upper           = round(m$ic_975, 2),
  official_measure     = round(100 * m$oficial_condform, 2),
  redesigned_questionnaire = m$periodo_id >= c11i$primer_trimestre_rediseno,
  stringsAsFactors = FALSE
)

dir.create(here::here("data"), showWarnings = FALSE)
ruta <- here::here("data", "bridged_series_quarterly.csv")
write.csv(out, ruta, row.names = FALSE)

cat("Quarters:", nrow(out), "(", out$quarter[1], "to", out$quarter[nrow(out)], ")\n")
cat("Output exists:", file.exists(ruta), "\n")
cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
