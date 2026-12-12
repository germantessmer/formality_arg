# 🌟 e06f_reporte_heterofactor.R 🌟 ####
# CAPA 3 — CIERRE: Reporte intermedio del sistema heterofactor
#
# OBJETIVO: Documentar la estimación de los Modelos A y B y los 4 tests de
#   robustez aplicados a ambos (e06e). Genera reporte HTML + TXT de notas.
#
# D-054 (24/10/2026): es un REPORTE y no escribe contratos. Hasta esa fecha
#   reescribía el contrato de e06c (cargas, "external_checks" con los valores
#   del Modelo B copiados del A y signos forzados, cobertura de la PEA); cada
#   dato se lee ahora de la etapa que lo calcula (cargas: e06c; Δ R² y
#   chequeos de A y B: e06e; cobertura: e06d). Todo número del reporte sale de
#   un contrato o del panel. D-052: el modelo de θ lo elige e07r por
#   retropredicción; la razón de verosimilitud de e06c es un diagnóstico.
#
# D-090 (4/11/2026): e06c estima por la verosimilitud exacta sobre base_core entero
#   (sin submuestra, cuadratura, C++ ni PyTorch). El reporte describe ese estimador y
#   lee del contrato su configuración, los arranques de BFGS y la identificación de θ_B
#   (errores estándar de las cargas, LR sin θ_B, caso Heywood, orientación, otros modos).
#
# INPUTS:
#   PATH_06_THETA          → rdos/datos/06_theta_predichos.rds
#   PATH_06_MODELO_HETERO  → rdos/modelos/e06c_modelo_heterofactor.rds
#   PATH_CONTRATO_06       → rdos/contratos/e06c_contrato_heterofactor.rds
#   PATH_CONTRATO_06B      → rdos/contratos/e06d_contrato_diagnostico_theta.rds
#   PATH_CONTRATO_06C      → rdos/contratos/e06e_contrato_comparativo.rds
#   PATH_CONTRATO_05       → rdos/contratos/e06b_contrato_proxies.rds (tests de Kotlarski)
#
# OUTPUTS:
#   rdos/reportes/e06f_reporte_heterofactor.html
#   rdos/reportes/e06f_notas_paper.txt
#
# TIEMPO ESTIMADO: ~3 min


# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(rmarkdown)
  library(knitr)
  library(kableExtra)
  library(ggplot2)
  library(patchwork)
  library(tictoc)
})


# 🔧 Cargar configuración y funciones ------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# PATH_HTML_06D y PATH_TXT_06D vienen de parametros.R — no redefinir aquí

dir.create(DIR_REPORTES, showWarnings = FALSE, recursive = TRUE)

# ⌛ Inicio contador de tiempo -------------------------------------------------

tic("e06f [Reporte Heterofactor]")
start_time <- Sys.time()

cat("═══════════════════════════════════════════════════════════════════\n")
cat("  📊 SCRIPT 06d — REPORTE HETEROFACTOR (Cierre Capa 3)\n")
cat("  Documenta: estimación A/B, 4 tests de robustez, decisión final\n")
cat(sprintf("  Inicio: %s\n", format(start_time, "%Y-%m-%d %H:%M:%S")))
cat("═══════════════════════════════════════════════════════════════════\n\n")


# 🪫 1. Carga y validación de inputs ------------------------------------------

cat("── 1. Carga y validación de inputs ────────────────────────────────\n\n")

inputs_check <- list(
  list(PATH_06_THETA,          "06_theta_predichos.rds"),
  list(PATH_06_MODELO_HETERO,  "e06c_modelo_heterofactor.rds"),
  list(PATH_CONTRATO_06,       "e06c_contrato_heterofactor.rds"),
  list(PATH_CONTRATO_06B,      "e06d_contrato_diagnostico_theta.rds"),
  list(PATH_CONTRATO_06C,      "e06e_contrato_comparativo.rds"),
  list(PATH_CONTRATO_05,       "e06b_contrato_proxies.rds")
)
for (inp in inputs_check) {
  hard_stop(file.exists(inp[[1]]),
            paste0("No existe ", inp[[2]], ". Ejecutar pipeline primero.\n",
                   "   Ruta: ", inp[[1]]))
}

cat("📂 Cargando panel con theta (modelo_final)...\n")
panel_theta <- readRDS(PATH_06_THETA)
cat(sprintf("   ✅ %s obs × %s vars\n",
            format(nrow(panel_theta), big.mark = ","), ncol(panel_theta)))

cat("📂 Cargando modelo heterofactor unificado...\n")
modelo_hetero <- readRDS(PATH_06_MODELO_HETERO)
cat("   ✅ Cargado\n")

cat("📂 Cargando contratos 06, 06b, 06c...\n")
contrato_06  <- readRDS(PATH_CONTRATO_06)
contrato_06b <- readRDS(PATH_CONTRATO_06B)
contrato_06c <- readRDS(PATH_CONTRATO_06C)
contrato_05  <- readRDS(PATH_CONTRATO_05)
cat("   ✅ Cuatro contratos cargados\n\n")


# 🪫 2. Extracción de θ del Modelo A (mismo join que 06c) ----------------------

cat("── 2. Extracción y join de θ del Modelo A ─────────────────────────\n\n")

theta_data_mA <- modelo_hetero$modelo_A$theta_data
scores_mA     <- theta_data_mA %>%
  select(id_individuo_hist, periodo_id,
         theta_A_mA = theta_A,
         theta_B_mA = theta_B)

panel_full <- panel_theta %>%
  left_join(scores_mA, by = c("id_individuo_hist", "periodo_id"),
            relationship = "one-to-one")

n_con_mA     <- sum(!is.na(panel_full$theta_A_mA))
pct_mA       <- n_con_mA / nrow(panel_full) * 100
n_pea_con_mA <- sum(!is.na(panel_full$theta_A_mA) & panel_full$pea_flag,
                    na.rm = TRUE)
n_pea_total  <- sum(panel_full$pea_flag, na.rm = TRUE)

cat(sprintf("   ✅ Panel completo: %s obs\n",
            format(nrow(panel_full), big.mark = ",")))
cat(sprintf("   θ_mA disponible:  %s obs (%.1f%% total | %.1f%% PEA)\n\n",
            format(n_con_mA, big.mark = ","), pct_mA,
            100 * n_pea_con_mA / n_pea_total))

# Sample para gráficos — requiere ambos modelos disponibles
set.seed(SEED_GLOBAL)
panel_sample <- panel_full %>%
  filter(!is.na(theta_A), !is.na(theta_B),
         !is.na(theta_A_mA), !is.na(theta_B_mA)) %>%
  slice_sample(n = min(50000L, n_con_mA))

cat(sprintf("   ✅ Sample para gráficos: %s obs\n\n",
            format(nrow(panel_sample), big.mark = ",")))


# 🪫 3. Construcción de tablas -------------------------------------------------

cat("── 3. Construyendo tablas ──────────────────────────────────────────\n\n")

PROXIES_COG   <- contrato_06$factor_structure$theta_A
PROXIES_SOCIO <- contrato_06$factor_structure$theta_B
PROXIES_TODAS <- contrato_06$proxies

# ── 3a. Sistema de proxies (descriptivo) ─────────────────────────────────────
proxies_df <- tibble(
  proxy    = PROXIES_TODAS,
  factor   = c(rep("θ_A (cognitivo)",       length(PROXIES_COG)),
               rep("θ_B (socioemocional)",  length(PROXIES_SOCIO))),
  fuente   = c("Stock educativo", "Contexto familiar",
               "Mercado matrimonial (asortatividad)", "Outcome ocupacional (CNO)",
               "Trayectoria laboral (entropía Shannon)",
               "Preferencia temporal (inversión vivienda)",
               "Agencia/Grit (búsqueda activa)"),
  teoría   = c(rep("Habilidad cognitiva latente → θ_A", length(PROXIES_COG)),
               rep("Habilidad socioemocional latente → θ_B", length(PROXIES_SOCIO))),
  # D-054: del panel (antes, siete porcentajes escritos a mano)
  na_diseno = sprintf("%.1f%%", vapply(PROXIES_TODAS, function(p) 100 * mean(is.na(panel_theta[[p]])),
                                       numeric(1)))
)

# ── 3b. Cargas factoriales A vs B ─────────────────────────────────────────────
pA <- modelo_hetero$modelo_A$params
pB <- modelo_hetero$modelo_B$params

cargas_df <- tibble(
  proxy      = PROXIES_TODAS,
  factor     = c(rep("θ_A", length(PROXIES_COG)),
                 rep("θ_B", length(PROXIES_SOCIO))),
  alpha_A_mA = round(pA$alpha_A,   3),
  alpha_B_mA = round(pA$alpha_B,   3),
  sigma_mA   = round(pA$sigma_eps, 3),
  alpha_A_mB = round(pB$alpha_A,   3),
  alpha_B_mB = round(pB$alpha_B,   3),
  sigma_mB   = round(pB$sigma_eps, 3)
)

# ── 3c. Comparación de modelos ───────────────────────────────────────────────
# D-090: e06c estima por la verosimilitud exacta sobre base_core entero (sin submuestra
# ni cuadratura) y deja en el contrato su configuración, los arranques de BFGS y la
# identificación de θ_B. Cada campo se lee con campo_contrato(), que frena si falta:
# un sprintf() o un format() con NULL devuelve character(0) y la línea desaparecería
# del reporte sin aviso.
hard_stop(identical(campo_contrato(contrato_06, "estimador", "e06c"), "exacta"),
          "e06f: el contrato de e06c no es de la verosimilitud exacta (D-090): este reporte describe ese estimador")
cfg_06 <- campo_contrato(contrato_06, "config", "e06c")
cfg    <- function(campo) campo_contrato(cfg_06, campo, "e06c (config)")
mod_06 <- function(m, campo) campo_contrato(campo_contrato(contrato_06$modelos, m, "e06c (modelos)"),
                                            campo, paste0("e06c (modelos$", m, ")"))
arr_06 <- function(m) campo_contrato(campo_contrato(contrato_06, "arranques", "e06c"), m, "e06c (arranques)")
fmt_arranques <- function(m) {
  a <- arr_06(m)
  sprintf("%d (reinicios del elegido: %d)", nrow(a), a$reinicios[which.max(a$loglik)])
}
fmt_grad <- function(m) format(mod_06(m, "grad_obs"), digits = 3, scientific = TRUE)

modelos_df <- tibble(
  Métrica       = c("Parámetros libres", "Log-verosimilitud",
                    "Convergencia",
                    paste0("Máx |∇| / N (umbral ", format(cfg("GRAD_OBS"), scientific = TRUE), ")"),
                    "Arranques de BFGS", "Tiempo estimación (min)"),
  `Modelo A`    = c(
    format(mod_06("A", "n_params"), big.mark = ","),
    format(round(mod_06("A", "loglik"), 1), big.mark = ","),
    if (mod_06("A", "convergencia") == 0) "✅ Sí" else "❌ No",
    fmt_grad("A"),
    fmt_arranques("A"),
    as.character(round(mod_06("A", "tiempo_min"), 1))
  ),
  `Modelo B`    = c(
    format(mod_06("B", "n_params"), big.mark = ","),
    format(round(mod_06("B", "loglik"), 1), big.mark = ","),
    if (mod_06("B", "convergencia") == 0) "✅ Sí" else "❌ No",
    fmt_grad("B"),
    fmt_arranques("B"),
    as.character(round(mod_06("B", "tiempo_min"), 1))
  )
)

# ── 3c-bis. Identificación de θ_B (D-090) ────────────────────────────────────
# Errores estándar de las cargas, LR «sin θ_B» (sus cargas en cero, el resto en su
# óptimo), caso Heywood, orientación del signo de θ_B y otros modos de la verosimilitud.
ident_06 <- function(m) {
  ee  <- campo_contrato(campo_contrato(contrato_06, "ee_cargas", "e06c"), m, "e06c (ee_cargas)")
  lrb <- campo_contrato(campo_contrato(contrato_06, "lr_sin_thetaB", "e06c"), m, "e06c (lr_sin_thetaB)")
  ori <- campo_contrato(campo_contrato(contrato_06, "orientacion_thetaB", "e06c"), m, "e06c (orientacion_thetaB)")
  otr <- campo_contrato(contrato_06, "otros_modos", "e06c")[[m]]   # data.frame, vacío si no hay otros modos
  hard_stop(is.data.frame(otr), paste0("e06f: falta otros_modos$", m, " en el contrato de e06c"))
  tB  <- ee$t[ee$factor == "theta_B"]
  c(
    sprintf("%s (%d gl; p %s)", format(round(campo_contrato(lrb, "estadistico", "e06c (lr_sin_thetaB)"), 1), big.mark = ","),
            as.integer(campo_contrato(lrb, "gl", "e06c (lr_sin_thetaB)")), fmt_lrp(campo_contrato(lrb, "p_valor", "e06c (lr_sin_thetaB)"))),
    paste(sprintf("%.1f", tB), collapse = " / "),
    sprintf("%.3f (%s)", min(ee$sigma), ee$proxy[which.min(ee$sigma)]),
    if (isTRUE(campo_contrato(ori, "invertido", "e06c (orientacion_thetaB)"))) "sí" else "no",
    if (nrow(otr)) paste(sprintf("%s (%+.2f)", otr$arranque, otr$dif_ll), collapse = "; ") else "ninguno"
  )
}
fmt_lrp <- function(p) if (p < 2.2e-16) "< 2,2e-16" else sprintf("%.3g", p)
ident_df <- tibble(
  Métrica    = c("LR sin θ_B (2·Δ logLik)",
                 paste0("t de las cargas de θ_B (", paste(PROXIES_SOCIO, collapse = " / "), ")"),
                 paste0("Mín σ_ε (Heywood si < ", format(cfg("SIGMA_HEYWOOD")), ")"),
                 paste0("θ_B invertido para que la carga de ", cfg("ORIENTACION_PROXY_B"), " sea ≥ 0"),
                 paste0("Otros modos (más de ", format(cfg("DIF_MODO")), " de logLik por debajo)")),
  `Modelo A` = ident_06("A"),
  `Modelo B` = ident_06("B")
)

# ── 3c-ter. Configuración de la estimación (notas técnicas) ──────────────────
fmt_signos <- function(s) paste(vapply(s, function(v) paste(ifelse(v > 0, "+", "−"), collapse = ""), ""), collapse = ", ")
config_df <- tibble(
  Parámetro = c("Estimador", "Puntaje", "Muestra MLE (Modelo A)", "RELTOL", "MAXIT", "GRAD_OBS", "REINICIOS",
                "DIF_MODO", "Arranques del A (CARGA_DOM / CARGA_RESTO; signos)", "ORIENTACION_PROXY_B",
                "SIGMA_HEYWOOD", "BLAS_HILOS", "FIML", "base_core", "SEED"),
  Valor = c(
    "verosimilitud exacta en forma cerrada (D-090)",
    campo_contrato(contrato_06, "puntaje", "e06c"),
    paste0(format(mod_06("A", "N_mle"), big.mark = ","), " (base_core entero, sin submuestra)"),
    format(cfg("RELTOL"), scientific = TRUE),
    format(cfg("MAXIT"), big.mark = ","),
    format(cfg("GRAD_OBS"), scientific = TRUE),
    as.character(cfg("REINICIOS")),
    format(cfg("DIF_MODO")),
    sprintf("%s / %s; %s", format(cfg("CARGA_DOM")), format(cfg("CARGA_RESTO")), fmt_signos(cfg("SIGNOS"))),
    cfg("ORIENTACION_PROXY_B"),
    format(cfg("SIGMA_HEYWOOD")),
    as.character(cfg("BLAS_HILOS")),
    as.character(cfg("fiml")),
    cfg("base_core_criterio"),
    as.character(campo_contrato(contrato_06, "seed", "e06c"))
  )
)

# ── 3d. Tabla de tests de robustez (11 indicadores) ──────────────────────────
# Leer valores desde contratos — NUNCA recalcular
c6b <- contrato_06b
c6c <- contrato_06c

ok_A <- function(v) if (!is.na(v) && v > 0) "✅" else "❌"
ok_d <- function(v) if (!is.na(v) && v > 0 && abs(v) >= DIAG_D_COHEN[["min"]]) "✅" else "❌"
ok_c <- function(v) if (!is.na(v) && v > 0 && v < DIAG_COR_DECIL_MAX) "✅" else
                    if (!is.na(v) && abs(v) < DIAG_COR_DECIL_MAX) "⚠️" else "❌"

tests_df <- tibble(
  Dimensión   = c(
    "T1. Formalidad (d Cohen)",
    "T1. Formalidad (d Cohen)",
    "T2. LPM coeficiente",
    "T2. LPM coeficiente",
    "T2. LPM delta R²",
    "T3. Ingreso (Cor decil)",
    "T3. Ingreso (Cor decil)",
    "T4. Observables",
    "T4. Observables",
    "T4. Observables",
    "T4. Observables"
  ),
  Indicador   = c(
    "d Cohen θ_A  (formal − informal)",
    "d Cohen θ_B  (formal − informal)",
    "coef(θ_A) en LPM",
    "coef(θ_B) en LPM",
    "ΔR² (formalidad ~ θ_A + θ_B)",
    "Cor(decil_ing, θ_A)",
    "Cor(decil_ing, θ_B)",
    "ICH score ~ θ_A",
    "Clima educ. hogar ~ θ_A",
    "Entropía estab. ~ θ_B",
    "Residual vivienda ~ θ_B"
  ),
  Criterio    = c(
    "> 0 y |d| ≥ 0.30",
    "> 0 y |d| ≥ 0.30",
    "positivo",
    "positivo",
    "> 0.02",
    "positivo y < 0.80",
    "< 0.80",
    "r > 0",
    "r > 0",
    "r > 0",
    "r > 0"
  ),
  `Modelo A`  = c(
    paste(sprintf("%+.3f", c6c$d_cohen_A_mA),   ok_d(c6c$d_cohen_A_mA)),
    paste(sprintf("%+.3f", c6c$d_cohen_B_mA),   ok_d(c6c$d_cohen_B_mA)),
    paste(sprintf("%+.4f", c6c$coef_tA_mA),     ok_A(c6c$coef_tA_mA)),
    paste(sprintf("%+.4f", c6c$coef_tB_mA),     ok_A(c6c$coef_tB_mA)),
    paste(sprintf("%+.4f", c6c$delta_r2_mA),    if (!is.na(c6c$delta_r2_mA) && c6c$delta_r2_mA > DIAG_DELTA_R2_MIN) "✅" else "❌"),
    paste(sprintf("%+.4f", c6c$cor_decil_tA_mA),ok_c(c6c$cor_decil_tA_mA)),
    paste(sprintf("%+.4f", c6c$cor_decil_tB_mA),ok_c(c6c$cor_decil_tB_mA)),
    paste(sprintf("%+.4f", c6c$cors_observables_mA[["ich_score"]]),
          ok_A(c6c$cors_observables_mA[["ich_score"]])),
    paste(sprintf("%+.4f", c6c$cors_observables_mA[["clima_educativo_hogar"]]),
          ok_A(c6c$cors_observables_mA[["clima_educativo_hogar"]])),
    paste(sprintf("%+.4f", c6c$cors_observables_mA[["entropia_estabilidad"]]),
          ok_A(c6c$cors_observables_mA[["entropia_estabilidad"]])),
    paste(sprintf("%+.4f", c6c$cors_observables_mA[["residual_vivienda"]]),
          ok_A(c6c$cors_observables_mA[["residual_vivienda"]]))
  ),
  `Modelo B`  = c(
    paste(sprintf("%+.3f", c6c$d_cohen_A_mB),   ok_d(c6c$d_cohen_A_mB)),
    paste(sprintf("%+.3f", c6c$d_cohen_B_mB),   ok_d(c6c$d_cohen_B_mB)),
    paste(sprintf("%+.4f", c6c$coef_tA_mB),     ok_A(c6c$coef_tA_mB)),
    paste(sprintf("%+.4f", c6c$coef_tB_mB),     ok_A(c6c$coef_tB_mB)),
    paste(sprintf("+%.4f", c6c$delta_r2_mB),    if (!is.na(c6c$delta_r2_mB) && c6c$delta_r2_mB > DIAG_DELTA_R2_MIN) "✅" else "❌"),
    paste(sprintf("%+.4f", c6c$cor_decil_tA_mB),ok_c(c6c$cor_decil_tA_mB)),
    paste(sprintf("%+.4f", c6c$cor_decil_tB_mB),ok_c(c6c$cor_decil_tB_mB)),
    paste(sprintf("%+.4f", c6c$cors_observables_mB[["ich_score"]]),
          ok_A(c6c$cors_observables_mB[["ich_score"]])),
    paste(sprintf("%+.4f", c6c$cors_observables_mB[["clima_educativo_hogar"]]),
          ok_A(c6c$cors_observables_mB[["clima_educativo_hogar"]])),
    paste(sprintf("%+.4f", c6c$cors_observables_mB[["entropia_estabilidad"]]),
          ok_A(c6c$cors_observables_mB[["entropia_estabilidad"]])),
    paste(sprintf("%+.4f", c6c$cors_observables_mB[["residual_vivienda"]]),
          ok_A(c6c$cors_observables_mB[["residual_vivienda"]]))
  )
)

# ── 3e. Tabla comparativa resumida (8 criterios del contrato_06c) ─────────────
resumen_df <- tibble(
  Métrica                   = c(
    "d Cohen θ_A (formal−informal)",
    "d Cohen θ_B (formal−informal)",
    "coef(θ_A) en LPM (signo)",
    "ΔR² (formalidad ~ θ_A + θ_B)",
    "Cor(decil_ing, θ_A)",
    "Cor(decil_ing, θ_B)",
    "ICH score ~ θ_A (signo)",
    "Clima educ. hogar ~ θ_A (signo)"
  ),
  `Modelo A`  = c(
    sprintf("%+.3f %s", c6c$d_cohen_A_mA,   ok_d(c6c$d_cohen_A_mA)),
    sprintf("%+.3f %s", c6c$d_cohen_B_mA,   ok_d(c6c$d_cohen_B_mA)),
    sprintf("%+.4f %s", c6c$coef_tA_mA,     ok_A(c6c$coef_tA_mA)),
    sprintf("%+.4f %s", c6c$delta_r2_mA,    if (!is.na(c6c$delta_r2_mA) && c6c$delta_r2_mA > DIAG_DELTA_R2_MIN) "✅" else "❌"),
    sprintf("%+.4f %s", c6c$cor_decil_tA_mA,ok_c(c6c$cor_decil_tA_mA)),
    sprintf("%+.4f %s", c6c$cor_decil_tB_mA,ok_c(c6c$cor_decil_tB_mA)),
    sprintf("%+.4f %s", c6c$cors_observables_mA[["ich_score"]],
            ok_A(c6c$cors_observables_mA[["ich_score"]])),
    sprintf("%+.4f %s", c6c$cors_observables_mA[["clima_educativo_hogar"]],
            ok_A(c6c$cors_observables_mA[["clima_educativo_hogar"]]))
  ),
  `Modelo B`  = c(
    sprintf("%+.3f %s", c6c$d_cohen_A_mB,   ok_d(c6c$d_cohen_A_mB)),
    sprintf("%+.3f %s", c6c$d_cohen_B_mB,   ok_d(c6c$d_cohen_B_mB)),
    sprintf("%+.4f %s", c6c$coef_tA_mB,     ok_A(c6c$coef_tA_mB)),
    sprintf("+%.4f %s", c6c$delta_r2_mB,    if (!is.na(c6c$delta_r2_mB) && c6c$delta_r2_mB > DIAG_DELTA_R2_MIN) "✅" else "❌"),
    sprintf("%+.4f %s", c6c$cor_decil_tA_mB,ok_c(c6c$cor_decil_tA_mB)),
    sprintf("%+.4f %s", c6c$cor_decil_tB_mB,ok_c(c6c$cor_decil_tB_mB)),
    sprintf("%+.4f %s", c6c$cors_observables_mB[["ich_score"]],
            ok_A(c6c$cors_observables_mB[["ich_score"]])),
    sprintf("%+.4f %s", c6c$cors_observables_mB[["clima_educativo_hogar"]],
            ok_A(c6c$cors_observables_mB[["clima_educativo_hogar"]]))
  )
)

# ── 3f. Deciles de ingreso para gráfico ──────────────────────────────────────
# D-054: los θ del Modelo B salen de modelo_hetero$modelo_B$theta_data. Hasta el
# 24/10/2026 se tomaban las columnas theta_A/theta_B del panel canónico, que son
# las del Modelo A, y los dos paneles de la figura (cap. 6, fig-theta-externa)
# mostraban lo mismo.
hard_stop(!is.null(modelo_hetero$modelo_B$theta_data),
          "modelo_hetero$modelo_B$theta_data es NULL: la figura de deciles necesita los θ del Modelo B")
scores_mB <- modelo_hetero$modelo_B$theta_data %>%
  select(id_individuo_hist, periodo_id, theta_A_mB = theta_A, theta_B_mB = theta_B)
dat_deciles <- panel_full %>%
  left_join(scores_mB, by = c("id_individuo_hist", "periodo_id"), relationship = "one-to-one") %>%
  filter(!is.na(ingreso_real_final), ingreso_real_final > 0,
         !is.na(theta_A_mA), !is.na(theta_B_mA),
         !is.na(theta_A_mB), !is.na(theta_B_mB)) %>%
  mutate(decil = ntile(ingreso_real_final, 10)) %>%
  group_by(decil) %>%
  summarise(
    `θ_A Modelo A` = mean(theta_A_mA),
    `θ_B Modelo A` = mean(theta_B_mA),
    `θ_A Modelo B` = mean(theta_A_mB),
    `θ_B Modelo B` = mean(theta_B_mB),
    .groups = "drop"
  )
hard_stop(!isTRUE(all.equal(dat_deciles$`θ_A Modelo A`, dat_deciles$`θ_A Modelo B`)),
          "Las medias por decil de θ_A coinciden en A y B: la figura volvería a mostrar dos veces el A")

cat("   ✅ Tablas construidas\n\n")


# 🪫 4. Gráficos ---------------------------------------------------------------

cat("── 4. Generando gráficos ───────────────────────────────────────────\n\n")

# Paletas locales — indexadas en PAL_DESCRIPTIVO (theme_paper.R)
# Sin HEX hardcodeados: si cambia PAL_DESCRIPTIVO, cambian automáticamente.
pal_factor    <- setNames(PAL_DESCRIPTIVO[1:2],
                          tr(c("θ_A (cognitivo)", "θ_B (socioemocional)")))
pal_formal    <- setNames(PAL_DESCRIPTIVO[c(4, 2)],
                          tr(c("Formal", "Informal")))
pal_modelo    <- setNames(PAL_DESCRIPTIVO[1:2],
                          tr(c("Modelo A", "Modelo B")))
pal_deciles_A <- setNames(PAL_DESCRIPTIVO[c(1, 3)],
                          tr(c("θ_A Modelo A", "θ_B Modelo A")))
pal_deciles_B <- setNames(PAL_DESCRIPTIVO[c(2, 4)],
                          tr(c("θ_A Modelo B", "θ_B Modelo B")))

# ── P1: Densidad de θ_A y θ_B (fig. 6.6a — estándar canónico D-019) ──────────
.ETQ_FACT <- c(theta_A_mA = "θ_A (cognitivo)", theta_B_mA = "θ_B (socioemocional)")
.pal_factor_canon <- setNames(PAL_DESCRIPTIVO[1:2], unname(.ETQ_FACT))

p_densidad <- panel_sample %>%
  select(theta_A_mA, theta_B_mA) %>%
  pivot_longer(everything(), names_to = "factor", values_to = "valor") %>%
  mutate(factor = .ETQ_FACT[factor]) %>%
  ggplot(aes(x = valor, fill = factor, color = factor)) +
  geom_density(alpha = 0.35, linewidth = 0.8) +
  facet_wrap(~factor, scales = "free", ncol = 2) +
  scale_fill_manual(values = .pal_factor_canon) +
  scale_color_manual(values = .pal_factor_canon) +
  scale_x_continuous(labels = lbl_coma(1)) +
  scale_y_continuous(labels = lbl_coma(1)) +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  tr_labs(
    title = "Distribución de factores latentes — Modelo A (seleccionado)",
    x = "Valor del factor", y = "Densidad"
  ) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"))

# ── P2: Scatter ortogonalidad (fig. 6.6b — estándar canónico) ────────────────
set.seed(SEED_GLOBAL)
p_scatter <- panel_sample %>%
  slice_sample(n = min(10000L, nrow(panel_sample))) %>%
  ggplot(aes(x = theta_A_mA, y = theta_B_mA)) +
  geom_point(alpha = 0.12, size = 0.6, color = COL_OBSERVADO) +
  geom_smooth(method = "lm", color = PAL_DESCRIPTIVO[2], se = TRUE, linewidth = 0.9) +
  scale_x_continuous(labels = lbl_coma(1)) +
  scale_y_continuous(labels = lbl_coma(1)) +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  tr_labs(
    title = "Ortogonalidad entre factores latentes — Modelo A",
    x = "θ_A (cognitivo)", y = "θ_B (socioemocional)"
  )

# ── P3: Boxplot por formalidad (fig. 6.7a — estándar canónico) ───────────────
pal_formal <- setNames(PAL_DESCRIPTIVO[c(4, 2)], c("Formal", "Informal"))
# D-098 (fase 1): formalidad en TRIMESTRES_VALIDACION (ventana + observados posteriores), como
# e06d y e06e; con los ajustes viejos es todo lo observado (figura igual)
p_formalidad <- panel_sample %>%
  filter(condicion_actividad == "Ocupado",
         periodo_id %in% TRIMESTRES_VALIDACION,
         formalidad_empleo %in% c("Formal oficial", "Informal oficial")) %>%
  mutate(formalidad = if_else(formalidad_empleo == "Formal oficial",
                              "Formal", "Informal")) %>%
  select(formalidad, theta_A_mA, theta_B_mA) %>%
  pivot_longer(c(theta_A_mA, theta_B_mA),
               names_to = "factor", values_to = "valor") %>%
  mutate(factor = .ETQ_FACT[factor]) %>%
  ggplot(aes(x = formalidad, y = valor, fill = formalidad)) +
  geom_boxplot(outlier.size = 0.5, outlier.alpha = 0.2, linewidth = 0.5) +
  facet_wrap(~factor, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = pal_formal) +
  scale_y_continuous(labels = lbl_coma(1)) +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  tr_labs(
    title = "Factores latentes por condición de formalidad — Modelo A",
    x = NULL, y = "Valor del factor"
  ) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"))

# ── P4: θ por decil de ingreso, Modelo A vs B (fig. 6.7b — estándar canónico:
#        facetas con strip por modelo, colores por factor, sin títulos internos) ──
.dat_deciles_canon <- dat_deciles %>%
  pivot_longer(-decil, names_to = "clave", values_to = "media") %>%
  mutate(
    modelo = if_else(grepl("Modelo A", clave),
                     "Modelo A (seleccionado)", "Modelo B (test LR)"),
    factor = if_else(grepl("θ_A", clave),
                     "θ_A (cognitivo)", "θ_B (socioemocional)")
  )

p_deciles_combinado <- ggplot(.dat_deciles_canon,
                              aes(x = decil, y = media, color = factor,
                                  linetype = modelo)) +
  geom_line(linewidth = 1.0) + geom_point(size = 2.2) +
  facet_wrap(~modelo, ncol = 1, scales = "free_y") +
  scale_x_continuous(breaks = 1:10) +
  scale_y_continuous(labels = lbl_coma(1)) +
  scale_color_manual(values = .pal_factor_canon, name = NULL) +
  scale_linetype_manual(values = c("Modelo A (seleccionado)" = "solid",
                                   "Modelo B (test LR)" = "dashed"), guide = "none") +
  tr_labs(x = "Decil de ingreso", y = "Media del factor") +
  theme_paper(base_size = BASE_SIZE_CANON_MEDIO) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"))

# ── P5: Cargas factoriales — comparativo A vs B ───────────────────────────────
cargas_long <- cargas_df %>%
  filter(factor == "θ_A") %>%
  select(proxy, alpha_A_mA, alpha_A_mB) %>%
  pivot_longer(c(alpha_A_mA, alpha_A_mB),
               names_to = "modelo", values_to = "carga") %>%
  mutate(
    modelo = case_when(                              # [L76] recode() deprecado
      modelo == "alpha_A_mA" ~ tr("Modelo A"),
      modelo == "alpha_A_mB" ~ tr("Modelo B"),
      TRUE ~ modelo
    ),
    proxy  = str_replace_all(proxy, "_", " "),
    proxy  = case_when(                              # etiquetas en español (D-003; nota 4 del PDF)
      proxy == "rezago escolar cohorte"  ~ "Rezago escolar (cohorte)",
      proxy == "clima educativo hogar"   ~ "Clima educativo del hogar",
      proxy == "emparejamiento selectivo" ~ "Emparejamiento selectivo",
      proxy == "calificacion norm"       ~ "Calificación ocupacional",
      proxy == "entropia estabilidad"    ~ "Entropía de estabilidad",
      proxy == "residual vivienda"       ~ "Residual de vivienda",
      proxy == "busqueda formal"         ~ "Búsqueda formal de empleo",
      TRUE ~ proxy
    )
  )

p_cargas <- cargas_long %>%
  ggplot(aes(x = reorder(proxy, abs(carga)), y = carga, fill = modelo)) +
  geom_col(position = "dodge", width = 0.6) +
  coord_flip() +
  scale_fill_manual(values = pal_modelo) +
  geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed") +
  theme_paper() +
  tr_labs(
    title = "Cargas factoriales sobre θ_A — Modelo A vs Modelo B",
    x = NULL, y = "Carga (alpha_A)", fill = NULL
  ) +
  theme(legend.position = "bottom")

cat("   ✅ 5 gráficos generados\n\n")

# ── Exportación a PDF (sistema gráfico unificado) ─────────────────────────────
cat("── Exportando figuras a PDF ────────────────────────────────────────\n\n")

# Dimensiones canónicas (D-019): figs. 6.6/6.7 de la tesis a media página;
# la fig. de cargas (5, solo-HTML) conserva sus dimensiones heredadas.
guardar_figura(p = p_densidad,          dir_destino = DIR_FIGURAS_06D, tipo = "hist",    indice = 1,
               width = ANCHO_CANON_MEDIO, height = 3.7)
guardar_figura(p = p_scatter,           dir_destino = DIR_FIGURAS_06D, tipo = "scatter", indice = 2,
               width = ANCHO_CANON_MEDIO, height = 3.7)
guardar_figura(p = p_formalidad,        dir_destino = DIR_FIGURAS_06D, tipo = "violin",  indice = 3,
               width = ANCHO_CANON_MEDIO, height = 3.7)
guardar_figura(p = p_deciles_combinado, dir_destino = DIR_FIGURAS_06D, tipo = "scatter", indice = 4,
               width = ANCHO_CANON_MEDIO, height = 5.6)
guardar_figura(p = p_cargas,            dir_destino = DIR_FIGURAS_06D, tipo = "barras",  indice = 5)

cat("\n")


# 🪫 5. Archivo TXT para el paper ----------------------------------------------

cat("── 5. Generando TXT para el paper ──────────────────────────────────\n\n")

# Helper para formatear filas de la tabla de cargas
fmt_carga <- function(i) {
  sprintf("  %-34s | %-5s | %+7.3f  %+7.3f  %+7.3f | %+7.3f  %+7.3f  %+7.3f",
          cargas_df$proxy[i],    cargas_df$factor[i],
          cargas_df$alpha_A_mA[i], cargas_df$alpha_B_mA[i], cargas_df$sigma_mA[i],
          cargas_df$alpha_A_mB[i], cargas_df$alpha_B_mB[i], cargas_df$sigma_mB[i])
}

# D-054: todo número del TXT sale de un contrato o del panel, y cada frase que
# depende de un número se arma con el valor. Hasta el 24/10/2026 había cifras
# escritas a mano (NA por proxy, tests de Kotlarski, LR = 66,834, coberturas,
# "[❌ INVERTIDO]") y un pasaje "recomendado para el paper" que elegía el Modelo A
# por interpretabilidad económica; con D-052 el modelo de θ lo elige e07r.
lr_06   <- campo_contrato(contrato_06, "lr_test", "e06c")
kotl    <- campo_contrato(contrato_05, "tests_kotlarski", "e06b")
mrk     <- function(ok) if (isTRUE(ok)) "✅" else "❌"
# (fmt_lrp() se define en 3c-bis: la usa también la tabla de identificación)
na_txt  <-setNames(proxies_df$na_diseno, PROXIES_TODAS)
dif_ll  <- contrato_06$modelos$B$loglik - contrato_06$modelos$A$loglik
pct_pea <- 100 * campo_contrato(contrato_06b, "pct_cobertura_pea", "e06d")

txt <- c(
"==============================================================================",
"HETEROFACTOR — NOTAS METODOLÓGICAS Y CUANTITATIVAS",
sprintf("Proyecto : Estimación de formalidad laboral EPH Argentina %sT%s-%sT%s",
        TRIM_INI, ANIO_INI, TRIM_FIN, ANIO_FIN),
sprintf("Generado : %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
sprintf("Script   : e06f_reporte_heterofactor.R"),
"==============================================================================",
"",
"------------------------------------------------------------------------------",
"1. MARCO Y ESPECIFICACIÓN",
"------------------------------------------------------------------------------",
"",
"Modelo de factores para heterogeneidad no observada (Sarzosa y Urzúa, 2016).",
"Dos factores latentes — theta_A (cognitivo) y theta_B (socioemocional) — se",
"identifican con 7 ecuaciones de medición estimadas por FIML:",
"  M_j = alpha_m_j + alpha_A_j * theta_A + alpha_B_j * theta_B",
"        + beta_m_j' * X_m + epsilon_j,    epsilon_j ~ N(0, sigma_j^2)",
"con theta_A, theta_B ~ N(0, 1) independientes. El modelo es lineal y gaussiano:",
"cada proxy carga en un solo factor y la verosimilitud integra los factores en forma",
"cerrada, un bloque normal por factor (verosimilitud exacta, D-090; hasta entonces,",
"cuadratura de Gauss-Hermite). El puntaje de theta es su media posterior exacta.",
"",
"Referencia: Sarzosa, M. y Urzúa, S. (2016). Implementing Factor Models for",
"  Unobserved Heterogeneity in Stata. The Stata Journal, 16(1), 197-228.",
"  doi:10.1177/1536867X1601600116",
"",
"------------------------------------------------------------------------------",
"2. SISTEMA DE PROXIES",
"------------------------------------------------------------------------------",
"",
"Factor cognitivo (theta_A):",
sprintf("  %-26s | NA: %6s", PROXIES_COG, na_txt[PROXIES_COG]),
"",
"Factor socioemocional (theta_B):",
sprintf("  %-26s | NA: %6s", PROXIES_SOCIO, na_txt[PROXIES_SOCIO]),
"",
"NA por diseño (el FIML usa lo observado de cada persona, sin imputar).",
"",
sprintf("Tests de identificación de Kotlarski (e06b): %d de %d pasan",
        sum(grepl("PASS", kotl$status)), nrow(kotl)),
sprintf("  %-50s [%s]  %s", kotl$test, kotl$valor, kotl$status),
"",
"------------------------------------------------------------------------------",
"3. ESTIMACIÓN — MODELOS A Y B",
"------------------------------------------------------------------------------",
"",
sprintf("Muestra MLE:      N = %s obs (base_core entero: %s; sin submuestra desde D-090)",
        format(mod_06("A", "N_mle"), big.mark = ","), cfg("base_core_criterio")),
sprintf("Muestra scoring:  N = %s obs (%.1f%% del panel)",
        format(mod_06("A", "N_scoring"), big.mark = ","),
        campo_contrato(contrato_06$validaciones, "pct_theta_disponible", "e06c")),
sprintf("Cobertura PEA:    %.1f%% (e06d)", pct_pea),
"",
sprintf("  Verosimilitud exacta | BFGS con gradiente analítico: reltol = %.0e, maxit = %s | reinicios hasta máx|∇|/N < %.0e (como mucho %d) | FIML",
        cfg("RELTOL"), format(cfg("MAXIT"), big.mark = ","), cfg("GRAD_OBS"), as.integer(cfg("REINICIOS"))),
sprintf("  Arranques del A: %s (genérico y θ_B dominado por cada proxy socioemocional) | del B: desde el A (D-060) | OpenBLAS: %d hilos",
        nrow(arr_06("A")), as.integer(cfg("BLAS_HILOS"))),
sprintf("  Máx |∇|/N en el óptimo: A %s | B %s", fmt_grad("A"), fmt_grad("B")),
"",
"                          Modelo A          Modelo B",
"  ─────────────────────────────────────────────────────────",
sprintf("  Parámetros libres:   %3d              %3d",
        contrato_06$modelos$A$n_params, contrato_06$modelos$B$n_params),
sprintf("  Log-verosimilitud:   %10.1f    %10.1f",
        contrato_06$modelos$A$loglik,   contrato_06$modelos$B$loglik),
sprintf("  Δ loglik (B − A):    %s",
        format(round(dif_ll), big.mark = ",")),
sprintf("  Convergencia:        %s              %s",
        if (contrato_06$modelos$A$convergencia == 0) "SI" else "NO",
        if (contrato_06$modelos$B$convergencia == 0) "SI" else "NO"),
"  ─────────────────────────────────────────────────────────",
sprintf("  LR = %s | gl = %d | p %s | prefiere el Modelo %s",
        format(round(lr_06$LR_statistic, 1), big.mark = ","), lr_06$df,
        fmt_lrp(lr_06$p_value), lr_06$modelo_seleccionado),
"  La razón de verosimilitud es un diagnóstico: el modelo de θ lo elige e07r",
"  por retropredicción (D-052).",
"",
"------------------------------------------------------------------------------",
"4. CARGAS FACTORIALES (alpha_A, alpha_B, sigma_eps)",
"------------------------------------------------------------------------------",
"",
"  proxy                              | factor | alpha_A(A) alpha_B(A) sigma(A) | alpha_A(B) alpha_B(B) sigma(B)",
"  ────────────────────────────────────────────────────────────────────────────────────────────────────────────"
)

for (i in seq_len(nrow(cargas_df))) txt <- c(txt, fmt_carga(i))

txt <- c(txt,
"",
"  Notas:",
"  - Modelo A: alpha_A_j = 0 para proxies de theta_B (y viceversa) → restricciones de ceros.",
sprintf("  - Modelo B: %d parámetros más que el A (controles adicionales: log ICH y aglomerado).",
        contrato_06$modelos$B$n_params - contrato_06$modelos$A$n_params),
"  - sigma_eps: error de medición idiosincrático. Cuanto menor, más señal tiene la proxy.",
"",
"  Identificación de theta_B (D-090; errores estándar de la Hessiana numérica):",
sprintf("  %-62s | %-28s | %s", ident_df$Métrica, ident_df$`Modelo A`, ident_df$`Modelo B`),
"",
"------------------------------------------------------------------------------",
"5. TESTS DE ROBUSTEZ — VALIDACIÓN ECONÓMICA (e06e: A y B con el mismo código)",
"------------------------------------------------------------------------------",
"",
sprintf("TEST 1 — d de Cohen por formalidad (ocupados con formalidad observada: A %s, B %s)",
        format(c6c$n_muestra_test1, big.mark = ","), format(c6c$n_muestra_test1_mB, big.mark = ",")),
"  d = (formal − informal) / DE combinada; positivo = dirección esperada.",
sprintf("  theta_A — Modelo A: %+.3f [%s] | Modelo B: %+.3f [%s]",
        c6c$d_cohen_A_mA, mrk(c6c$d_cohen_A_mA > 0), c6c$d_cohen_A_mB, mrk(c6c$d_cohen_A_mB > 0)),
sprintf("  theta_B — Modelo A: %+.3f [%s] | Modelo B: %+.3f [%s]",
        c6c$d_cohen_B_mA, mrk(c6c$d_cohen_B_mA > 0), c6c$d_cohen_B_mB, mrk(c6c$d_cohen_B_mB > 0)),
"",
sprintf("TEST 2 — LPM: formal ~ sexo + edad + edad^2 + región + theta (A: N = %s; B: N = %s)",
        format(c6c$n_muestra_lpm, big.mark = ","), format(c6c$n_muestra_lpm_mB, big.mark = ",")),
sprintf("  Modelo A: R2 base %.4f → %.4f (Delta R2 = %+.4f) | coef(theta_A) = %+.4f [%s]",
        c6c$r2_base_mA, c6c$r2_ab_mA, c6c$delta_r2_mA, c6c$coef_tA_mA, mrk(c6c$coef_tA_mA > 0)),
sprintf("  Modelo B: R2 base %.4f → %.4f (Delta R2 = %+.4f) | coef(theta_A) = %+.4f [%s]",
        c6c$r2_base_mB, c6c$r2_ab_mB, c6c$delta_r2_mB, c6c$coef_tA_mB, mrk(c6c$coef_tA_mB > 0)),
"",
sprintf("TEST 3 — Cor(decil de ingreso, theta), PEA con ingreso > 0 (A: N = %s; B: N = %s)",
        format(c6c$n_muestra_test3, big.mark = ","), format(c6c$n_muestra_test3_mB, big.mark = ",")),
"  Criterio theta_A: correlación positiva y menor a 0,80.",
sprintf("  Modelo A: Cor(theta_A) = %+.4f [%s] | Cor(theta_B) = %+.4f",
        c6c$cor_decil_tA_mA, mrk(c6c$cor_decil_tA_mA > 0 && c6c$cor_decil_tA_mA < DIAG_COR_DECIL_MAX), c6c$cor_decil_tB_mA),
sprintf("  Modelo B: Cor(theta_A) = %+.4f [%s] | Cor(theta_B) = %+.4f",
        c6c$cor_decil_tA_mB, mrk(isTRUE(c6c$cor_decil_tA_mB > 0 && c6c$cor_decil_tA_mB < DIAG_COR_DECIL_MAX)),
        c6c$cor_decil_tB_mB),
"",
"TEST 4 — Correlaciones de theta con variables observables (signo esperado: +)",
sprintf("  %-32s Modelo A = %+.4f [%s] | Modelo B = %+.4f [%s]",
        c("ICH score ~ theta_A:", "Clima educativo hogar ~ theta_A:",
          "Entropía estab. ~ theta_B:", "Residual vivienda ~ theta_B:"),
        unlist(c6c$cors_observables_mA[c("ich_score", "clima_educativo_hogar",
                                         "entropia_estabilidad", "residual_vivienda")]),
        vapply(unlist(c6c$cors_observables_mA[c("ich_score", "clima_educativo_hogar",
                                                "entropia_estabilidad", "residual_vivienda")]),
               function(r) mrk(r > 0), ""),
        unlist(c6c$cors_observables_mB[c("ich_score", "clima_educativo_hogar",
                                         "entropia_estabilidad", "residual_vivienda")]),
        vapply(unlist(c6c$cors_observables_mB[c("ich_score", "clima_educativo_hogar",
                                                "entropia_estabilidad", "residual_vivienda")]),
               function(r) mrk(isTRUE(r > 0)), "")),
"",
sprintf("RESUMEN: criterios satisfechos — Modelo A: %d de %d | Modelo B: %d de %d",
        c6c$n_criterios_ok_A, c6c$n_criterios_total, c6c$n_criterios_ok_B, c6c$n_criterios_total),
"",
"------------------------------------------------------------------------------",
"6. ELECCIÓN DEL MODELO DE THETA (D-052)",
"------------------------------------------------------------------------------",
"",
c6c$nota_eleccion,
sprintf("Los θ que usan las etapas siguientes son los del Modelo %s (parametros.R); e07r",
        MODELO_HETEROFACTOR),
"aplica el criterio de retropredicción y frena la corrida si elige otro modelo.",
"",
"------------------------------------------------------------------------------",
sprintf("7. ESTADÍSTICAS DESCRIPTIVAS DE LOS FACTORES (MODELO %s)", MODELO_HETEROFACTOR),
"------------------------------------------------------------------------------",
""
)

for (v in c("theta_A_mA", "theta_B_mA")) {
  x   <- panel_full[[v]]
  lbl <- if (v == "theta_A_mA") "theta_A (cognitivo)" else "theta_B (socioemocional)"
  txt <- c(txt,
    sprintf("  %s:", lbl),
    sprintf("    N disponible : %s obs  (%.1f%% del panel)",
            format(sum(!is.na(x)), big.mark = ","), mean(!is.na(x)) * 100),
    sprintf("    Media        : %+.4f", mean(x, na.rm = TRUE)),
    sprintf("    SD           :  %.4f", sd(x, na.rm = TRUE)),
    sprintf("    Mediana      : %+.4f", median(x, na.rm = TRUE)),
    sprintf("    [P10, P90]   : [%.4f, %.4f]",
            quantile(x, 0.10, na.rm = TRUE), quantile(x, 0.90, na.rm = TRUE)),
    sprintf("    [Min, Max]   : [%.4f, %.4f]",
            min(x, na.rm = TRUE), max(x, na.rm = TRUE)),
    ""
  )
}

txt <- c(txt,
  sprintf("  Cor(theta_A, theta_B) = %.4f", contrato_06$validaciones$cor_theta_AB),
  "",
  "------------------------------------------------------------------------------",
  "8. COBERTURA Y ALCANCE",
  "------------------------------------------------------------------------------",
  "",
  sprintf("  Panel total (todas las ondas):    %s obs",
          format(nrow(panel_full), big.mark = ",")),
  sprintf("  PEA:                              %s obs  (%.1f%%)",
          format(n_pea_total, big.mark = ","), 100 * n_pea_total / nrow(panel_full)),
  sprintf("  Muestra MLE (base_core entero):   %s obs",
          format(mod_06("A", "N_mle"), big.mark = ",")),
  sprintf("  Universo de scoring:              %s obs  (%.1f%% del panel)",
          format(n_con_mA, big.mark = ","), pct_mA),
  sprintf("  Con theta disponible (PEA):       %s obs  (%.1f%%)",
          format(n_pea_con_mA, big.mark = ","),
          100 * n_pea_con_mA / n_pea_total),
  "",
  "  La cobertura sobre el panel total excluye por diseño a quienes no cumplen el",
  "  criterio base_core (n_cog >= 3 y n_socio >= 2), sobre todo inactivos sin",
  "  historia laboral; la cobertura relevante para el backcasting es la de la PEA.",
  "",
  "==============================================================================",
  sprintf("Generado por: e06f_reporte_heterofactor.R | %s",
          format(Sys.time(), "%Y-%m-%d %H:%M")),
  "=============================================================================="
)

writeLines(txt, PATH_TXT_06D)
cat(sprintf("   ✅ TXT guardado: %s\n\n", PATH_TXT_06D))


# 🪫 6. Reporte HTML (rmarkdown) -----------------------------------------------

cat("── 6. Generando reporte HTML ───────────────────────────────────────\n\n")

rmd_temp <- tempfile(fileext = ".Rmd")

writeLines(c(
'---',
'title: "Reporte Heterofactor — Capa 3"',
'subtitle: "Estimación, validación y selección de modelo para corrección de selección"',
'date: "`r format(Sys.time(), \'%Y-%m-%d %H:%M\')`"',
'output:',
'  html_document:',
'    toc: true',
'    toc_float: true',
'    toc_depth: 3',
'    theme: flatly',
'    highlight: tango',
'    code_folding: hide',
'    fig_width: 10',
'    fig_height: 5',
'---',
'',
'```{r setup, include=FALSE}',
'knitr::opts_chunk$set(echo=FALSE, warning=FALSE, message=FALSE)',
'library(knitr); library(kableExtra); library(ggplot2); library(patchwork)',
'```',
'',
'---',
'',
'# 📋 Resumen ejecutivo',
'',
'```{r kpis}',
'data.frame(',
'  Indicador = c("Observaciones panel","Universo de scoring","Cobertura PEA",',
'                "Proxies","Tests Kotlarski","Modelo A — criterios",',
'                "Modelo B — criterios","Modelo seleccionado"),',
'  Valor = c(',
'    format(nrow(panel_full), big.mark=","),',
'    format(contrato_06$modelos$A$N_core, big.mark=","),',
'    sprintf("%.1f%%", 100 * n_pea_con_mA / n_pea_total),',
'    "7 (4 cognitivas + 3 socioemocionales)",',
'    sprintf("%d / %d PASS", sum(grepl("PASS", kotl$status)), nrow(kotl)),',
'    paste0(c6c$n_criterios_ok_A, " / ", c6c$n_criterios_total),',
'    paste0(c6c$n_criterios_ok_B, " / ", c6c$n_criterios_total),',
'    paste0("Modelo ", MODELO_HETEROFACTOR, " (canónico; lo valida e07r, D-052)")',
'  )',
') %>% knitr::kable(col.names=c("Indicador","Valor"), align="lr") %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover"), full_width=FALSE)',
'```',
'',
'> **Elección del modelo de θ:** `r c6c$nota_eleccion`',
'',
'---',
'',
'# 1. Sistema de medición — 7 proxies',
'',
'El modelo de factores sigue **Sarzosa y Urzúa (2016, *The Stata Journal*)**.',
'Dos factores latentes — θ_A (cognitivo) y θ_B (socioemocional) — se identifican',
'mediante 7 ecuaciones de medición estimadas por FIML.',
'El modelo es lineal y gaussiano y cada proxy carga en un solo factor: la verosimilitud',
'integra los factores en forma cerrada (verosimilitud exacta, D-090) y se maximiza sobre',
'base_core entero; el puntaje de θ es su media posterior exacta.',
'',
'$$M_j = \\alpha_{m,j} + \\alpha_{A,j}\\,\\theta_A + \\alpha_{B,j}\\,\\theta_B + \\beta_{m,j}\'\\mathbf{X}_m + \\varepsilon_j$$',
'',
'## 1.1 Proxies utilizadas',
'',
'```{r proxies_tabla}',
'proxies_df %>%',
'  rename(Proxy=proxy, Factor=factor, Fuente=fuente,',
'         `Justificación teórica`=teoría, `NA diseño`=na_diseno) %>%',
'  knitr::kable(align="lllll") %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover")) %>%',
'  kableExtra::row_spec(seq_along(PROXIES_COG), background="#eaf4fc") %>%',
'  kableExtra::row_spec(seq_along(PROXIES_SOCIO)+length(PROXIES_COG), background="#fef9e7")',
'```',
'',
'---',
'',
'# 2. Estimación — Modelo A vs Modelo B',
'',
'## 2.1 Comparación técnica',
'',
'```{r tabla_modelos}',
'modelos_df %>%',
'  knitr::kable(align="lrr") %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover"), full_width=FALSE)',
'```',
'',
'## 2.2 LR Test',
'',
'```{r lr_tabla}',
'data.frame(',
'  ` ` = c("LR Statistic","Grados de libertad","p-valor","Preferencia del LR (diagnóstico)"),',
'  Valor = c(',
'    format(round(contrato_06$lr_test$LR_statistic, 2), big.mark=","),',
'    as.character(contrato_06$lr_test$df),',
'    fmt_lrp(contrato_06$lr_test$p_value),',
'    paste0("Modelo ", contrato_06$lr_test$modelo_seleccionado)',
'  )',
') %>% knitr::kable(col.names=c("","Valor"), align="lr") %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover"), full_width=FALSE)',
'```',
'',
'> La razón de verosimilitud es un diagnóstico: el modelo de θ lo elige e07r por',
'> retropredicción (D-052).',
'',
'## 2.3 Identificación de θ_B (D-090)',
'',
'```{r ident_tabla}',
'ident_df %>%',
'  knitr::kable(align="lrr") %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover"), full_width=FALSE)',
'```',
'',
'> LR sin θ_B: las cargas de θ_B en cero y el resto de los parámetros en su óptimo. Los',
'> t de las cargas usan los errores estándar de la Hessiana numérica de la verosimilitud exacta.',
'',
'---',
'',
'# 3. Cargas factoriales',
'',
'## 3.1 Tabla de cargas (α_A, α_B, σ_ε)',
'',
'```{r cargas_tabla}',
'cargas_df %>%',
'  rename(Proxy=proxy, Factor=factor,',
'         `αA(A)`=alpha_A_mA, `αB(A)`=alpha_B_mA, `σ(A)`=sigma_mA,',
'         `αA(B)`=alpha_A_mB, `αB(B)`=alpha_B_mB, `σ(B)`=sigma_mB) %>%',
'  knitr::kable(align="llrrrrrr", digits=3) %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover")) %>%',
'  kableExtra::add_header_above(c(" "=2,"Modelo A"=3,"Modelo B"=3)) %>%',
'  kableExtra::row_spec(seq_along(PROXIES_COG), background="#eaf4fc") %>%',
'  kableExtra::row_spec(seq_along(PROXIES_SOCIO)+length(PROXIES_COG), background="#fef9e7")',
'```',
'',
'## 3.2 Visualización — Cargas sobre θ_A',
'',
'```{r cargas_grafico}',
'p_cargas',
'```',
'',
'---',
'',
'# 4. Tests de robustez — Resultados completos',
'',
'```{r tests_completos}',
'tests_df %>%',
'  knitr::kable(align="lllrr") %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover")) %>%',
'  kableExtra::pack_rows("Test 1 — Formalidad (d Cohen)", 1, 2) %>%',
'  kableExtra::pack_rows("Test 2 — LPM formalidad", 3, 5) %>%',
'  kableExtra::pack_rows("Test 3 — Gradiente de ingreso", 6, 7) %>%',
'  kableExtra::pack_rows("Test 4 — Correlación con observables externos", 8, 11)',
'```',
'',
'### Diagnóstico por modelo',
'',
'- **Modelo A — θ_A**: d de Cohen `r sprintf("%+.3f", c6c$d_cohen_A_mA)`; Cor(decil, θ_A) `r sprintf("%+.3f", c6c$cor_decil_tA_mA)`.',
'- **Modelo A — θ_B**: d de Cohen `r sprintf("%+.3f", c6c$d_cohen_B_mA)`; Cor(decil, θ_B) `r sprintf("%+.3f", c6c$cor_decil_tB_mA)`.',
'- **Modelo B — θ_A**: d de Cohen `r sprintf("%+.3f", c6c$d_cohen_A_mB)`; Cor(decil, θ_A) `r sprintf("%+.3f", c6c$cor_decil_tA_mB)`.',
'- **Modelo B — θ_B**: d de Cohen `r sprintf("%+.3f", c6c$d_cohen_B_mB)`; Cor(decil, θ_B) `r sprintf("%+.3f", c6c$cor_decil_tB_mB)`.',
'',
'---',
'',
'# 5. Criterios y elección del modelo de θ',
'',
'```{r resumen_criterios}',
'resumen_df %>%',
'  knitr::kable(align="lrr") %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover")) %>%',
'  kableExtra::column_spec(2, color=ifelse(grepl("✅", resumen_df$`Modelo A`), "darkgreen", "red")) %>%',
'  kableExtra::column_spec(3, color=ifelse(grepl("✅", resumen_df$`Modelo B`), "darkgreen", "red"))',
'```',
'',
'```{r criterios_resumen}',
'cat(sprintf("Criterios satisfechos — Modelo A: %d/%d | Modelo B: %d/%d",',
'            c6c$n_criterios_ok_A, c6c$n_criterios_total, c6c$n_criterios_ok_B, c6c$n_criterios_total))',
'```',
'',
'### Elección (D-052)',
'',
'`r c6c$nota_eleccion`',
'',
'---',
'',
'# 6. Distribuciones de factores latentes',
'',
'## 6.1 Densidad de θ_A y θ_B (Modelo A)',
'',
'```{r densidad}',
'p_densidad',
'```',
'',
'## 6.2 Ortogonalidad entre factores (Modelo A)',
'',
'```{r scatter}',
'p_scatter',
'```',
'',
'---',
'',
'# 7. Validación externa',
'',
'## 7.1 θ por condición de formalidad (Modelo A)',
'',
'```{r formalidad}',
'p_formalidad',
'```',
'',
'## 7.2 θ por decil de ingreso — Modelo A vs Modelo B',
'',
'```{r deciles, fig.height=5}',
'p_deciles_combinado',
'```',
'',
'Correlación entre el decil de ingreso y la media de θ_A: Modelo A `r sprintf("%+.3f", c6c$cor_decil_tA_mA)`, Modelo B `r sprintf("%+.3f", c6c$cor_decil_tA_mB)` (e06e).',
'',
'---',
'',
'# 8. Notas técnicas',
'',
'```{r config_tabla}',
'config_df %>%',
'  knitr::kable(col.names=c("Parámetro","Valor"), align="lr") %>%',
'  kableExtra::kable_styling(bootstrap_options=c("striped","hover"), full_width=FALSE)',
'```',
'',
'---',
'',
'# 📌 Conclusión',
'',
'**Capa 3 completada.** Criterios satisfechos: Modelo A `r c6c$n_criterios_ok_A` de `r c6c$n_criterios_total`, Modelo B `r c6c$n_criterios_ok_B` de `r c6c$n_criterios_total`.',
'Los θ que usan las etapas siguientes son los del Modelo `r MODELO_HETEROFACTOR`; e07r aplica el',
'criterio de retropredicción de D-052 y frena la corrida si elige otro modelo.',
'',
'**Siguiente paso:** `07a_lasso_LPM.R` — Selección de variables con LASSO.',
'',
'---',
'',
'*Generado por `e06f_reporte_heterofactor.R` | Proyecto EPH Formalidad*'
), rmd_temp)

rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_HTML_06D,
  quiet       = TRUE,
  envir       = environment()
)
unlink(rmd_temp)
cat(sprintf("   ✅ HTML guardado: %s\n\n", PATH_HTML_06D))


# 🪫 7. Limpieza ---------------------------------------------------------------

rm(list = c("panel_theta", "modelo_hetero", "panel_full", "panel_sample",
            "theta_data_mA", "scores_mA", "dat_deciles", "cargas_long",
            "pA", "pB", "txt", "rmd_temp"))
gc(verbose = FALSE)


# 📑 Checklist -----------------------------------------------------------------

end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "mins"))

# D-054: e06f es un reporte y no escribe contratos (antes reescribía el de e06c
# con cargas, chequeos externos y cobertura: ver el encabezado).

cat("═══════════════════════════════════════════════════════════════════\n")
cat("📑 CHECKLIST SCRIPT 06d:\n")
cat("═══════════════════════════════════════════════════════════════════\n")
cat("   [✅] Inputs cargados (panel, modelo, contratos 06/06b/06c)\n")
cat("   [✅] θ Modelo A extraído y unido al panel\n")
cat("   [✅] Tablas construidas (proxies, cargas, modelos, identificación de θ_B, tests 4D)\n")
cat("   [✅] Sin escribir contratos (D-054)\n")
cat("   [✅] 5 gráficos: densidad, scatter, formalidad, deciles, cargas\n")
cat(sprintf("   [✅] TXT notas paper: %s\n", basename(PATH_TXT_06D)))
cat(sprintf("   [✅] HTML reporte:    %s\n", basename(PATH_HTML_06D)))
cat("───────────────────────────────────────────────────────────────────\n")
cat("   🎯 CAPA 3 COMPLETADA\n")
cat("   SIGUIENTE PASO: 07a_lasso_LPM.R\n")
cat("═══════════════════════════════════════════════════════════════════\n\n")
cat(sprintf("⏱️  Tiempo total: %.1f minutos\n\n", elapsed))

toc()
