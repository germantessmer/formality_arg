# 🌟 e09a_robustness_heterofactor.R 🌟 ####
# OBJETIVO:  A1+ — Robustness check del heterofactor bifactorial.
#            Re-estima sobre el panel anterior al primer trimestre de la ventana
#            (excluye TRIMESTRES_FORMALIDAD[1] en adelante: los trimestres de
#            entrenamiento del LASSO y los posteriores; en la canónica, desde 2024Q4)
#            y compara θ_A, θ_B y cargas factoriales con el modelo original.
#            Con el vintage D-098 la formalidad observada empieza antes que la
#            ventana (PRIMER_TRIMESTRE_REDISENO): esos trimestres previos quedan en
#            el panel restringido (la exclusión sigue la ventana, ESPEC D-098 §3.3).
#
# LÓGICA:   El reviewer pregunta si el heterofactor pudo "ver" los períodos
#            de training. Mostramos que la estimación sobre el panel anterior a
#            la ventana produce factores virtualmente idénticos (cor > 0.99 esperada).
#
# INPUTS:
#   PATH_04_PANEL_PROXIES  → rdos/datos/04_panel_con_proxies.rds
#   PATH_06_THETA          → rdos/datos/06_theta_predichos.rds (original)
#   PATH_06_MODELO_HETERO  → rdos/modelos/e06c_modelo_heterofactor.rds (original)
#
# OUTPUTS:
#   rdos/modelos/e09a_robustness_modelo_hetero_restringido.rds
#   rdos/datos/e09a_robustness_theta_restringido.rds
#   rdos/reportes/e09a_robustness_heterofactor.csv
#   rdos/reportes/e09a_robustness_heterofactor.html
#   rdos/reportes/e09a_robustness_heterofactor_log.txt
#   rdos/contratos/e09a_contrato_robustness_hetero.rds
#   rdos/figuras/e09a_robustness_heterofactor/*.pdf
#
# ARQUITECTURA (D-090, 4/11/2026): la misma función de estimación que e06c, copiada
#   literal (verosimilitud exacta de lib/verosimilitud_exacta.R sobre base_core entero,
#   sin submuestra y sin cuadratura; BFGS con gradiente analítico; puntaje exacto; θ_B
#   orientado con HF_ORIENTACION_PROXY_B). Solo cambian el sufijo -RESTR de los ids de
#   los controles y el universo ("base_core restringido"). Hasta D-090: cuadratura de
#   9 nodos en C++/OpenMP sobre una submuestra de 20.000 y puntaje en PyTorch.
#
# PARÁMETROS: los de e06c (config/parametros.R §12: HF_EXACTA_*, HF_ORIENTACION_PROXY_B,
#             HF_N_MIN_CORE, DIAG_T_CARGA_B_MIN), SEED_GLOBAL para los puntos de los scatter
#
# TIEMPO ESTIMADO: a medir (D-090: dos MLE exactas sobre base_core restringido, el A con
#                  cuatro arranques)

# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(tictoc)
  library(ggplot2)
  library(patchwork)
  library(knitr)
  library(kableExtra)
  library(rmarkdown)
})


# 🔧 Cargar configuración y funciones ------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "verosimilitud_exacta.R"))

log_path <- file.path(DIR_REPORTES, "e09a_robustness_heterofactor_log.txt")
sink(log_path, split = TRUE)

# ⌛ Inicio contador de tiempo -------------------------------------------------

tic("Robustness COMPLETO")
t_inicio <- proc.time()
start_time <- Sys.time()

cat("═══════════════════════════════════════════════════════\n")
cat("🔬 e09a_robustness_heterofactor.R — Robustness A1+\n")
cat("═══════════════════════════════════════════════════════\n")
cat("🚀 INICIO:", as.character(start_time), "\n\n")

# D-074/D-090: la verosimilitud exacta hace sus sumas grandes en la BLAS (X %*% beta y el gradiente,
# crossprod sobre base_core), y el número de hilos de OpenBLAS cambia el orden de esas sumas. Lo
# fija el lanzador (o el .Renviron del proyecto) y acá se verifica, como en e06c, e06g y las subcorridas.
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)),
          "e09a: OPENBLAS_NUM_THREADS no vale BLAS_HILOS: lanzar con 00_lanzar_corrida.ps1 o desde la carpeta del proyecto (D-074)",
          id = "F-ENTORNO", valor = Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"),
          metrica = "OPENBLAS_NUM_THREADS del proceso que corre la etapa", universo = "entorno de cómputo")

# Paths de outputs propios (sin HC: construidos sobre DIR_* de parametros.R)
PATH_ROBUSTNESS_MODELO <- file.path(DIR_MODELOS,  "e09a_robustness_modelo_hetero_restringido.rds")
PATH_ROBUSTNESS_THETA  <- file.path(DIR_DATOS,    "e09a_robustness_theta_restringido.rds")
PATH_ROBUSTNESS_CSV    <- file.path(DIR_REPORTES, "e09a_robustness_heterofactor.csv")
PATH_ROBUSTNESS_HTML   <- file.path(DIR_REPORTES, "e09a_robustness_heterofactor.html")

# ── Período de exclusión (derivado de TRIMESTRES_FORMALIDAD — sin HC) ──────────
# TRIMESTRES_FORMALIDAD = c("2024_T4", "2025_T1", "2025_T2", "2025_T3")
parse_periodo_id <- function(s) {
  parts <- strsplit(s, "_T")[[1]]
  as.integer(parts[1]) * 10L + as.integer(parts[2])
}
PERIODO_EXCLUIR_DESDE <- parse_periodo_id(TRIMESTRES_FORMALIDAD[1])
# = 20244: excluye 2024Q4 en adelante (los trimestres de entrenamiento y el 2025Q4)

cat("🔧 Periodo de exclusión: periodo_id >=", PERIODO_EXCLUIR_DESDE, "\n")
cat("   Se excluyen los trimestres desde", TRIMESTRES_FORMALIDAD[1],
    "(los de entrenamiento:", paste(TRIMESTRES_FORMALIDAD, collapse = ", "), "y los posteriores)\n\n")


# (Las secciones 1 y 2, compilación del C++ y PyTorch, salieron con D-090.)

# 🪫 3. Parámetros del modelo (los de e06c) ----------------------------------

cat("─────────────────────────────────────────────────────\n")
cat("⚙️  3. Parámetros (los de e06c)\n")
cat("─────────────────────────────────────────────────────\n")

set.seed(SEED_GLOBAL)

# D-065: los metaparámetros viven en config/parametros.R (HF_*), los mismos que en e06c.
N_MIN_CORE      <- HF_N_MIN_CORE

PROXIES_TODAS <- c(
  "rezago_escolar_cohorte",
  "clima_educativo_hogar",
  "emparejamiento_selectivo",
  "calificacion_norm",
  "entropia_estabilidad",
  "residual_vivienda",
  "busqueda_formal"
)

FACTOR_STRUCTURE <- list(
  theta_A = c("rezago_escolar_cohorte", "clima_educativo_hogar",
              "emparejamiento_selectivo", "calificacion_norm"),
  theta_B = c("entropia_estabilidad", "residual_vivienda", "busqueda_formal")
)

cat("   Verosimilitud exacta sobre base_core restringido entero (D-090)\n")
cat("   BFGS: reltol =", HF_EXACTA_RELTOL, "| maxit =", HF_EXACTA_MAXIT,
    "| reinicios hasta máx|∇|/N <", HF_EXACTA_GRAD_OBS, "(como mucho", HF_EXACTA_REINICIOS, ")\n")
cat("   Arranques del A: genérico +", length(HF_EXACTA_SIGNOS_CANONICA) * length(FACTOR_STRUCTURE$theta_B),
    "con θ_B dominado (carga", HF_EXACTA_CARGA_DOM, "en una proxy,", HF_EXACTA_CARGA_RESTO, "en las otras)\n")
cat("   Orientación de θ_B: carga de", HF_ORIENTACION_PROXY_B, "≥ 0\n")


# 🪫 4. Funciones auxiliares (las de e06c) -----------------------------------

crear_dummies_geo <- function(geo_chr, geo_levels, drop_base = TRUE) {
  f <- factor(geo_chr, levels = geo_levels)
  X <- model.matrix(~ f - 1, na.action = na.pass)
  colnames(X) <- paste0("geo_", seq_len(ncol(X)))
  if (drop_base && ncol(X) >= 2) X <- X[, -1, drop = FALSE]
  X
}

# D-090: la cuadratura de Gauss-Hermite (cuadratura_gh_2d, D-053) y el puntaje por la
# grilla (puntaje_eb, D-063) salieron con la verosimilitud exacta; el puntaje es
# puntaje_exacto() de lib/verosimilitud_exacta.R, dentro de la función de la sección 7.


# 🪫 5. Carga de datos -------------------------------------------------------

cat("\n─────────────────────────────────────────────────────\n")
cat("📂 5. Carga de datos\n")
cat("─────────────────────────────────────────────────────\n")

hard_stop(file.exists(PATH_04_PANEL_PROXIES),
          paste0("04_panel_con_proxies.rds no encontrado en: ", DIR_DATOS))
hard_stop(file.exists(PATH_06_THETA),
          "06_theta_predichos.rds no encontrado. Ejecutar 06a_ primero.")
hard_stop(file.exists(PATH_06_MODELO_HETERO),
          "e06c_modelo_heterofactor.rds no encontrado. Ejecutar 06a_ primero.")

panel <- readRDS(PATH_04_PANEL_PROXIES)
cat("✅ Panel cargado:", format(nrow(panel), big.mark = ","), "obs ×",
    ncol(panel), "vars\n")

proxies_faltantes <- setdiff(PROXIES_TODAS, names(panel))
hard_stop(length(proxies_faltantes) == 0,
          paste0("Proxies faltantes: ", paste(proxies_faltantes, collapse = ", ")))
cat("✅ 7 proxies presentes\n")


# 🪫 6. Ingeniería de variables (completa sobre panel total) -----------------
# CRÍTICO: safe_scale() usa media/sd del panel COMPLETO → misma escala que 06a_

cat("\n─────────────────────────────────────────────────────\n")
cat("🔨 6. Ingeniería de variables (panel completo para escala consistente)\n")
cat("─────────────────────────────────────────────────────\n")

datos_model <- panel %>%
  mutate(
    sexo_num = case_when(
      as.character(sexo) == "Varones" ~ 0,
      as.character(sexo) == "Mujeres" ~ 1,
      TRUE ~ NA_real_
    ),
    edad_scaled    = safe_scale(as.numeric(edad)),
    edad_sq        = edad_scaled^2,
    region_chr     = as.character(region),
    aglomerado_chr = as.character(aglomerado),
    log_ich        = log(pmax(as.numeric(ich_score), 1))
  ) %>%
  mutate(across(all_of(PROXIES_TODAS), ~ safe_scale(as.numeric(.x))))

cat("✅ datos_model:", format(nrow(datos_model), big.mark = ","), "obs\n")

# ── Restricción del período ────────────────────────────────────────────────────
# D-055 (24/10/2026): la comparación es numérica. Hasta esa fecha se comparaba el
# texto "AAAA_TN" con el entero 20244; con la configuración regional de esta
# máquina "2024_T4" < 20244 da TRUE, así que la re-estimación "restringida"
# incluía el 2024_T4 (un trimestre de entrenamiento) y excluía el 2025_T4, al revés
# de lo que decía el log, y el resultado dependía de la máquina (D-049).
hard_stop(all(grepl("^[0-9]{4}_T[1-4]$", datos_model$periodo_id)),
          "e09a: periodo_id con formato distinto de AAAA_TN")
periodo_num_id <- function(p) as.integer(substr(p, 1, 4)) * 10L + as.integer(substr(p, 7, 7))
datos_restringido <- datos_model %>%
  filter(periodo_num_id(periodo_id) < PERIODO_EXCLUIR_DESDE)
hard_stop(!any(datos_restringido$periodo_id %in% TRIMESTRES_FORMALIDAD),
          "e09a: el panel restringido incluye trimestres con formalidad observada")

# Períodos para etiquetas y textos, tomados de los datos (formato 2016Q4)
per_q <- function(p) sub("^([0-9]{4})_T([1-4])$", "\\1Q\\2", p)
rango_txt <- function(p) { r <- range(periodo_num_id(unique(p)))
  paste0(r[1] %/% 10L, "Q", r[1] %% 10L, "-", r[2] %/% 10L, "Q", r[2] %% 10L) }
PER_ORIG_TXT  <- rango_txt(datos_model$periodo_id)
PER_RESTR_TXT <- rango_txt(datos_restringido$periodo_id)
PERIODOS_EXCLUIDOS <- sort(setdiff(unique(datos_model$periodo_id), unique(datos_restringido$periodo_id)))
PER_EXCL_TXT  <- paste(per_q(PERIODOS_EXCLUIDOS), collapse = "/")

n_full  <- nrow(datos_model)
n_restr <- nrow(datos_restringido)
cat("   Panel completo:    ", format(n_full,  big.mark = ","), "obs\n")
cat("   Panel restringido: ", format(n_restr, big.mark = ","), "obs (", PER_RESTR_TXT,
    "; excluye", PER_EXCL_TXT, ")\n")
cat("   Obs excluidas:     ", format(n_full - n_restr, big.mark = ","), "\n\n")

rm(panel); gc()


# 🪫 7. Función de estimación (copia literal de e06c) ------------------------
# Copia literal de la función de e06c (D-090): el mismo estimador en las dos ventanas.
# No se edita acá: se cambia en e06c y se vuelve a copiar entera (un ensayo compara
# las dos copias carácter por carácter). Lo que distingue a e09a va en los argumentos
# sufijo_control = "-RESTR" y universo_core = "base_core restringido" de las llamadas.

cat("─────────────────────────────────────────────────────\n")
cat("⚙️  7. Definiendo estimar_heterofactor_bifactor()\n")
cat("─────────────────────────────────────────────────────\n")

estimar_heterofactor_bifactor <- function(datos,
                                          proxies,
                                          factor_structure,
                                          covars,
                                          geo_var,
                                          modelo_nombre  = "Modelo",
                                          inicio         = NULL,          # D-060: modelo anidado de arranque
                                          sufijo_control = "",            # e09a: "-RESTR" en los avisos e informes
                                          universo_core  = "base_core") { # e09a: "base_core restringido"
  # D-090: e09a copia esta función literal (la misma regla en las dos ventanas); solo cambian los dos
  # últimos argumentos, que distinguen sus filas en la tabla de controles.

  cat("\n────────────────────────────────────────────────────────\n")
  cat("🔧 ESTIMANDO:", modelo_nombre, "\n")
  cat("────────────────────────────────────────────────────────\n")
  mod_letra  <- sub("^Modelo ([AB]).*$", "\\1", modelo_nombre)
  universo_m <- paste0("Modelo ", mod_letra, ", ", universo_core)

  # ── 7.1 base_core: filtro por cobertura mínima por factor ──────────────────
  # Criterio: ≥3 de 4 cognitivas observadas Y ≥2 de 3 socioemocionales observadas.
  # Garantiza identificación por factor sin exigir complete.cases en 7 proxies
  # (lo que daría ~3% del panel). NAs remanentes → FIML en la verosimilitud.

  n_cog   <- rowSums(!is.na(datos[, factor_structure$theta_A]))
  n_socio <- rowSums(!is.na(datos[, factor_structure$theta_B]))

  base_core <- datos %>%
    mutate(.n_cog = n_cog, .n_socio = n_socio) %>%
    filter(
      !is.na(sexo_num),
      !is.na(edad_scaled),
      !is.na(!!sym(geo_var)),
      !!sym(geo_var) != "",
      .n_cog   >= HF_N_MIN_COG,     # ≥3 de 4 cognitivas observadas (D-068: config/parametros.R)
      .n_socio >= HF_N_MIN_SOCIO    # ≥2 de 3 socioemocionales observadas
    ) %>%
    select(-.n_cog, -.n_socio)

  if ("log_ich" %in% covars) {
    base_core <- base_core %>% filter(!is.na(log_ich))
  }
  if ("aglomerado_chr" %in% covars) {
    base_core <- base_core %>% filter(!is.na(aglomerado_chr), aglomerado_chr != "")
  }

  cat("   base_core:", format(nrow(base_core), big.mark = ","), "obs\n")
  cat("   (filtro: n_cog≥3 AND n_socio≥2)\n")

  # NAs remanentes en base_core (por proxy — informativo)
  for (p in proxies) {
    pna <- round(100 * mean(is.na(base_core[[p]])), 1)
    if (pna > 0) cat(sprintf("   NA en base_core — %-28s: %s%% (FIML)\n", p, pna))
  }

  hard_stop(nrow(base_core) >= N_MIN_CORE,
            paste0("base_core muy chica (N=", nrow(base_core), " < ", N_MIN_CORE, ")"))

  # ── 7.2 Sin submuestra (D-090) ─────────────────────────────────────────────
  # La MLE usa base_core entero, la misma muestra que el puntaje. Hasta D-090 se
  # estimaba sobre una submuestra estratificada de HF_N_MAX_MLE = 20.000.

  # ── 7.3 Matrices de diseño ─────────────────────────────────────────────────

  geo_levels <- sort(unique(base_core[[geo_var]]))
  hard_stop(length(geo_levels) >= 2,
            paste0(geo_var, " insuficiente (levels < 2)"),
            id = "F-GEO", valor = length(geo_levels), umbral = 2L, metrica = "niveles geográficos", universo = universo_core)

  # D-090 (Germán, 4/11: «no tiene sentido incorporar Región y Aglomerado en el mismo modelo»): con
  # aglomerado entre las covariables, las dummies de región salen. Cada aglomerado está en una sola
  # región, así que las de aglomerado ya generan las de región; con las dos, X era colineal (β sin
  # identificar en 5 direcciones por proxy, la Hessiana del B singular y 35 parámetros de más en los
  # gl del LR A/B). covs: las covariables de un modelo (por defecto, las de este; el arranque D-060
  # arma con ellas la X del modelo anidado).
  armar_X <- function(df, geo_lvls, covs = covars) {
    X_list <- list(df %>% select(sexo_num, edad_scaled, edad_sq))
    if (!"aglomerado_chr" %in% covs)
      X_list <- c(X_list, list(as.data.frame(crear_dummies_geo(df[[geo_var]], geo_lvls, drop_base = TRUE))))
    if ("log_ich" %in% covs)
      X_list <- c(X_list, list(df %>% select(log_ich)))
    if ("aglomerado_chr" %in% covs) {
      aglo_lvls <- sort(unique(base_core$aglomerado_chr))
      X_aglo    <- crear_dummies_geo(df$aglomerado_chr, aglo_lvls, drop_base = TRUE)
      colnames(X_aglo) <- paste0("aglo_", seq_len(ncol(X_aglo)))
      X_list <- c(X_list, list(as.data.frame(X_aglo)))
    }
    as.matrix(bind_cols(X_list))
  }

  X <- armar_X(base_core, geo_levels)
  M <- as.matrix(base_core[, proxies])  # NAs preservados → FIML en la verosimilitud

  N   <- nrow(X)
  n_M <- ncol(M)
  n_X <- ncol(X)

  cat("   Dimensiones: N =", format(N, big.mark = ","),
      "| n_M =", n_M, "| n_X =", n_X, "\n")

  # ── 7.4 La verosimilitud exacta ────────────────────────────────────────────
  # El modelo es factorial lineal-gaussiano: las proxies observadas de una persona son
  # normales con covarianza ΛΛ' + Σ y la integral sobre θ tiene forma cerrada, separada en
  # un bloque por factor (lib/verosimilitud_exacta.R). FIML: las proxies NA no entran.

  carga_en_A <- proxies %in% factor_structure$theta_A
  carga_en_B <- proxies %in% factor_structure$theta_B
  hard_stop(all(xor(carga_en_A, carga_en_B)),
            paste0(modelo_nombre, ": cada proxy tiene que cargar en un solo factor; si no, la verosimilitud exacta no se separa en bloques"))
  n_A   <- sum(carga_en_A)
  n_B   <- sum(carga_en_B)
  pos_B <- pos_cargas_B(n_M, carga_en_A, carga_en_B)   # cargas libres de θ_B en el vector de parámetros

  obj <- objetivo_exacto(X, M, carga_en_A, carga_en_B)
  ajustar <- function(p) ajustar_exacta(p, obj, N, HF_EXACTA_RELTOL, HF_EXACTA_MAXIT,
                                        HF_EXACTA_GRAD_OBS, HF_EXACTA_REINICIOS)

  # ── 7.5 Arranques ──────────────────────────────────────────────────────────

  # El genérico (hasta D-090, el único)
  start_alpha_m <- colMeans(M, na.rm = TRUE)

  beta_m_ols <- tryCatch({
    B <- matrix(0, nrow = n_X, ncol = n_M)
    for (j in seq_len(n_M)) {
      fit   <- lm(M[, j] ~ X - 1, na.action = na.omit)
      coefs <- coef(fit)
      coefs[is.na(coefs)]      <- 0
      coefs[abs(coefs) > HF_COEF_MAX_INICIAL]   <- 0
      B[seq_along(coefs), j]   <- coefs
    }
    B
  }, error = function(e) matrix(0, nrow = n_X, ncol = n_M))

  sigma_eps_start <- pmax(apply(M, 2, sd, na.rm = TRUE), HF_SIGMA_PISO)
  par_start <- c(
    start_alpha_m,
    rep(HF_CARGA_INICIAL, n_A),
    rep(HF_CARGA_INICIAL, n_B),
    as.numeric(beta_m_ols),
    log(sigma_eps_start)
  )
  par_start[!is.finite(par_start)] <- 0

  fits <- list()
  minutos <- numeric(0)
  correr_arranque <- function(nombre, p) {
    t0 <- Sys.time()
    f  <- ajustar(p)
    mi <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("   %-48s logLik %.4f | conv %d | máx|∇|/N %.2e | reinicios %d | %d/%d eval. | %.1f min | cargas θ_B %s\n",
                nombre, f$ll, f$convergence, f$grad_obs, f$reinicios, f$counts[[1]], f$counts[[2]], mi,
                paste(sprintf("%.3f", f$par[pos_B]), collapse = " ")))
    fits[[nombre]]    <<- f
    minutos[[nombre]] <<- mi
    invisible(f)
  }

  if (is.null(inicio)) {
    # Modelo A: el genérico y, desde su solución, uno con θ_B dominado por cada proxy
    # socioemocional (D-090). El bloque de θ_B está apenas identificado (busqueda_formal
    # solo se observa en los desocupados) y en la submuestra tenía un modo por proxy; los
    # parámetros de θ_A no cambian entre estos arranques (los bloques no comparten
    # parámetros). Se queda el de mayor logLik y se informan los otros modos.
    cat("   BFGS (verosimilitud exacta, gradiente analítico) desde", 1 + length(HF_EXACTA_SIGNOS_CANONICA) * n_B, "arranques:\n")
    correr_arranque("genérico", par_start)
    base_dom <- fits[["genérico"]]$par
    for (s in HF_EXACTA_SIGNOS_CANONICA) for (d in seq_len(n_B)) {
      p <- base_dom
      a <- HF_EXACTA_CARGA_RESTO * s; a[d] <- HF_EXACTA_CARGA_DOM * s[d]
      p[pos_B] <- a
      correr_arranque(sprintf("θ_B dominado por %s, signos %s", proxies[carga_en_B][d],
                              paste(ifelse(s > 0, "+", "−"), collapse = "")), p)
    }
  } else {
    # D-060 (2026-10-26): un modelo que anida a otro (el B al A: las mismas proxies y la
    # misma estructura, y covariables que generan las del A) arranca de la solución del
    # anidado. Desde ahí BFGS solo mejora, así que sobre la misma muestra el B no puede
    # terminar con menos verosimilitud que el A (LR ≥ 0). Desde valores genéricos quedaba en
    # un óptimo local degenerado: en la corrida 1 del 25/10, carga 25,8 en residual_vivienda
    # y LR −11.188.
    # D-090: el B ya no lleva las dummies de región (las generan las de aglomerado), así que
    # la solución del A no se copia coeficiente por coeficiente: las medias de las proxies del
    # A (α + X_A β, en base_core) se escriben en las covariables del B por MCO sobre [1, X].
    # Como las columnas del A están en el espacio de las del B, el ajuste es exacto (residuo
    # cero salvo redondeo) y las medias de arranque son las del A; F-ARRANQUE-B lo verifica
    # en la verosimilitud. Cargas y σ, los del A.
    hard_stop(identical(inicio$meta$proxies, proxies) &&
                identical(inicio$meta$factor_structure, factor_structure),
              paste0(modelo_nombre, ": el modelo de arranque (", inicio$nombre,
                     ") no tiene las mismas proxies y estructura (D-060)"))
    X_ini <- armar_X(base_core, inicio$meta$geo_levels, inicio$covariables)
    hard_stop(identical(colnames(X_ini), rownames(inicio$params$beta_m)),
              paste0(modelo_nombre, ": la X rearmada de ", inicio$nombre, " no tiene sus covariables (D-060)"))
    mhat_ini <- matrix(inicio$params$alpha_m, N, n_M, byrow = TRUE) + X_ini %*% inicio$params$beta_m
    qr_ini   <- qr(cbind(1, X))
    hard_stop(qr_ini$rank == n_X + 1L,
              paste0(modelo_nombre, ": [1, X] no tiene rango completo (", qr_ini$rank, " de ", n_X + 1L,
                     "): hay covariables colineales"))
    coef_ini <- qr.coef(qr_ini, mhat_ini)
    rm(X_ini, mhat_ini, qr_ini)
    par_start <- c(coef_ini[1, ],
                   inicio$params$alpha_A[carga_en_A],
                   inicio$params$alpha_B[carga_en_B],
                   as.numeric(coef_ini[-1, , drop = FALSE]),
                   log(inicio$params$sigma_eps))
    rm(coef_ini)
    ll_ini <- -obj$fn(par_start)
    cat(sprintf("   Arranque desde %s (D-060): logLik inicial %.2f | logLik de %s %.2f\n",
                inicio$nombre, ll_ini, inicio$nombre, inicio$loglik))
    hard_stop(abs(ll_ini - inicio$loglik) < HF_TOL_LL,
              paste0(modelo_nombre, ": la verosimilitud inicial no coincide con la de ",
                     inicio$nombre, ": no se estiman sobre la misma muestra y el LR ",
                     "no es anidado (D-046, D-060)"),
              id = "F-ARRANQUE-B", valor = abs(ll_ini - inicio$loglik), umbral = HF_TOL_LL,
              metrica = "|ll inicial del B - ll del A|", universo = universo_core)
    cat("   BFGS (verosimilitud exacta, gradiente analítico):\n")
    correr_arranque(paste0("anidado desde ", sub("^(Modelo [AB]).*$", "\\1", inicio$nombre), " (D-060)"), par_start)
  }

  # ── 7.6 El óptimo elegido y los otros modos ───────────────────────────────

  ll_f    <- vapply(fits, function(f) f$ll, numeric(1))
  i_mejor <- which.max(ll_f)
  mejor   <- fits[[i_mejor]]
  conv_ok <- vapply(fits, function(f) f$convergence == 0 && f$grad_obs <= HF_EXACTA_GRAD_OBS, logical(1))
  # Otros modos: arranques que convergieron (código 0 y gradiente chico) a un óptimo con más de
  # HF_EXACTA_DIF_MODO de logLik por debajo del elegido. Los que quedan más cerca son el mismo.
  es_otro_modo <- conv_ok & (mejor$ll - ll_f) > HF_EXACTA_DIF_MODO
  otros_modos  <- data.frame(arranque = names(fits)[es_otro_modo], dif_ll = unname(ll_f[es_otro_modo] - mejor$ll),
                             stringsAsFactors = FALSE)
  # Sin los minutos: el contrato no lleva duraciones (van a meta$tiempo_min del modelo y a la consola)
  tabla_arranques <- data.frame(
    arranque     = names(fits),
    loglik       = unname(ll_f),
    dif_mejor    = unname(ll_f - mejor$ll),
    convergencia = vapply(fits, function(f) as.integer(f$convergence), integer(1)),
    grad_obs     = vapply(fits, function(f) f$grad_obs, numeric(1)),
    reinicios    = vapply(fits, function(f) as.integer(f$reinicios), integer(1)),
    n_fn         = vapply(fits, function(f) as.numeric(f$counts[[1]]), numeric(1)),
    n_gr         = vapply(fits, function(f) as.numeric(f$counts[[2]]), numeric(1)),
    stringsAsFactors = FALSE, row.names = NULL)
  cat("   Elegido:", names(fits)[i_mejor], "| otros modos (más de", HF_EXACTA_DIF_MODO, "de logLik por debajo):",
      if (nrow(otros_modos)) paste(sprintf("%s (%+.2f)", otros_modos$arranque, otros_modos$dif_ll), collapse = "; ") else "ninguno", "\n")

  control(paste0("A-CONV-", mod_letra, sufijo_control), mejor$convergence, 0, "==",
          "código de convergencia de BFGS en el óptimo elegido", universo_core, n = N)
  control(paste0("A-GRAD-", mod_letra, sufijo_control), mejor$grad_obs, HF_EXACTA_GRAD_OBS, "<=",
          "máx |gradiente| / N de la verosimilitud exacta en el óptimo elegido", universo_core, n = N)

  # ── 7.7 Orientación de θ_B (D-090) ────────────────────────────────────────
  # El signo de cada bloque no está identificado: invertir las cargas de un factor y el
  # factor deja la verosimilitud igual. θ_B se normaliza con la carga de
  # HF_ORIENTACION_PROXY_B ≥ 0 (en el panel completo es la mayor de las tres): si sale
  # negativa se invierten las cargas de θ_B, y con ellas θ_B. La regla es de
  # lib/verosimilitud_exacta.R (orientar_thetaB), la misma en e09a.
  ori <- orientar_thetaB(mejor$par, X, M, carga_en_A, carga_en_B, proxies, HF_ORIENTACION_PROXY_B)
  hard_stop(ori$dif_ll < HF_TOL_LL,
            paste0(modelo_nombre, ": invertir el bloque de θ_B cambia la verosimilitud: la orientación no es una normalización"),
            id = "F-ORIENTACION-B", valor = ori$dif_ll, umbral = HF_TOL_LL,
            metrica = "|logLik con las cargas de θ_B invertidas − logLik|", universo = universo_m, n = N)
  cat(sprintf("   Orientación de θ_B: carga de %s %s%s\n", HF_ORIENTACION_PROXY_B,
              sprintf("%.3f", ori$par[pos_B][proxies[carga_en_B] == HF_ORIENTACION_PROXY_B]),
              if (ori$invertido) " (se invirtió el bloque)" else ""))
  par_hat <- ori$par
  res <- mejor
  res$par <- par_hat   # el óptimo orientado (misma verosimilitud)

  # ── 7.8 Parsear parámetros estimados ──────────────────────────────────────

  idx <- 1
  alpha_m_hat      <- par_hat[idx:(idx + n_M - 1)]; idx <- idx + n_M
  alpha_A_free_hat <- par_hat[idx:(idx + n_A - 1)]; idx <- idx + n_A
  alpha_B_free_hat <- par_hat[idx:(idx + n_B - 1)]; idx <- idx + n_B
  beta_m_vec_hat   <- par_hat[idx:(idx + n_X * n_M - 1)]; idx <- idx + n_X * n_M
  beta_m_hat       <- matrix(beta_m_vec_hat, nrow = n_X, ncol = n_M)
  rownames(beta_m_hat) <- colnames(X)   # D-060: el arranque de un modelo que lo anida los busca por nombre
  sigma_eps_hat    <- exp(par_hat[idx:(idx + n_M - 1)])

  alpha_A_hat <- numeric(n_M); alpha_A_hat[carga_en_A] <- alpha_A_free_hat
  alpha_B_hat <- numeric(n_M); alpha_B_hat[carga_en_B] <- alpha_B_free_hat

  cat("   LogLik:", sprintf("%.4f", mejor$ll), "\n")
  cat("   Cargas θ_A:", paste(round(alpha_A_free_hat, 3), collapse = ", "), "\n")
  cat("   Cargas θ_B:", paste(round(alpha_B_free_hat, 3), collapse = ", "), "\n")
  cat("   sigma_eps: ", paste(round(sigma_eps_hat, 3),    collapse = ", "), "\n")

  # ── 7.9 Identificación (D-090): errores estándar, LR sin θ_B y caso Heywood ─
  # Errores estándar de la inversa de la Hessiana numérica del gradiente analítico (como
  # e06g en D-083). LR sin θ_B: las tres cargas de θ_B en cero y el resto en su óptimo
  # (forma cerrada: con las cargas en cero cada proxy de θ_B es una regresión normal).
  t_ee0 <- Sys.time()
  ee <- ee_exacta(par_hat, obj, n_M, carga_en_A, carga_en_B)
  min_ee <- as.numeric(difftime(Sys.time(), t_ee0, units = "mins"))
  t_carga <- (alpha_A_hat + alpha_B_hat) / (ee$alpha_A + ee$alpha_B)
  ee_cargas <- data.frame(
    proxy  = proxies,
    factor = ifelse(carga_en_A, "theta_A", "theta_B"),
    carga  = alpha_A_hat + alpha_B_hat,
    ee     = ee$alpha_A + ee$alpha_B,
    t      = t_carga,
    sigma  = sigma_eps_hat,
    ee_sigma = ee$sigma_eps,
    stringsAsFactors = FALSE)
  # Direcciones planas de la Hessiana: con X de rango completo, ninguna. Hasta que el B dejó las dummies de
  # región (D-090, 4/11) tenía 35: región y aglomerado juntos dejaban β sin identificar en esas direcciones.
  hessiana <- list(n_parametros = length(par_hat), direcciones_planas = ee$direcciones_planas, es_maximo = ee$es_maximo)
  cat(sprintf("   Errores estándar (Hessiana numérica, %.1f min; %d direcciones planas de %d%s): cargas %s | t %s\n", min_ee,
              ee$direcciones_planas, length(par_hat), if (!ee$es_maximo) "; el punto NO es un máximo" else "",
              paste(sprintf("%.3f", ee_cargas$ee), collapse = " "), paste(sprintf("%.1f", ee_cargas$t), collapse = " ")))
  informe(paste0("I-EE-CARGAS", sufijo_control), ee_cargas$ee, paste0("errores estándar de las cargas (", paste(proxies, collapse = ", "), ")"),
          universo_m, n = N)
  t_B <- abs(t_carga[carga_en_B])
  control(paste0("A-IDENT-B", sufijo_control), min(t_B), DIAG_T_CARGA_B_MIN, ">=", "mín |t| de las cargas de θ_B", universo_m, n = N)

  sin_B  <- ll_sin_thetaB(par_hat, X, M, carga_en_A, carga_en_B)
  lr_B   <- 2 * (mejor$ll - sin_B$ll)
  lr_sin_thetaB <- list(estadistico = lr_B, gl = n_B, p_valor = pchisq(lr_B, df = n_B, lower.tail = FALSE),
                        ll_con = mejor$ll, ll_sin = sin_B$ll)
  cat(sprintf("   LR sin θ_B (cargas en cero, resto en su óptimo): 2·Δ = %.2f con %d gl (p = %.3g)\n",
              lr_B, n_B, lr_sin_thetaB$p_valor))
  informe(paste0("I-LR-SIN-THETAB", sufijo_control), c(lr_B, n_B), "2·Δ logLik con y sin θ_B (cargas en cero, resto en su óptimo) y gl",
          universo_m, n = N)

  control(paste0("A-HEYWOOD", sufijo_control), min(sigma_eps_hat), HF_EXACTA_SIGMA_HEYWOOD, ">=",
          paste0("mín σ_ε de las proxies (", proxies[which.min(sigma_eps_hat)], ")"), universo_m, n = N)

  # ── 7.10 Puntaje de θ sobre base_core: media posterior exacta ─────────────
  # θ | proxies ~ N(μ, v) en forma cerrada (lib/verosimilitud_exacta.R). Reemplaza a la
  # cuadratura de 441 nodos en PyTorch de D-063.

  t_score_start <- Sys.time()
  Nn <- nrow(M)
  pt <- puntaje_exacto(par_hat, X, M, carga_en_A, carga_en_B)
  theta_A_post <- pt$theta_A
  theta_B_post <- pt$theta_B

  cor_A_emp <- NA_real_; cor_B_emp <- NA_real_   # D-046: viajan al contrato (validaciones)
  # Control D-045: θ_A es el factor que carga en las proxies cognitivas, así que
  # debe correlacionar positivamente con emparejamiento_selectivo, y más que θ_B.
  # Hasta D-045 la grilla del puntaje no seguía el orden de la de la verosimilitud y los
  # puntajes salían con los nombres cruzados: era θ_B el que correlacionaba 0,94
  # con el emparejamiento. El control también frena una inversión de signo de las
  # cargas, que dejaría a θ_A con el sentido contrario al que interpreta el cap. 6.
  # Corre dentro de la función: con el Modelo A frena antes de estimar el B.
  if ("emparejamiento_selectivo" %in% factor_structure$theta_A) {
    cor_A_emp <- cor(theta_A_post, base_core$emparejamiento_selectivo, use = "complete.obs")
    cor_B_emp <- cor(theta_B_post, base_core$emparejamiento_selectivo, use = "complete.obs")
    cat(sprintf("   Orientación: cor(θ_A, emparejamiento) = %.3f | cor(θ_B, emparejamiento) = %.3f\n",
                cor_A_emp, cor_B_emp))
    hard_stop(cor_A_emp > 0 && abs(cor_A_emp) > abs(cor_B_emp),
              sprintf(paste0("%s: θ_A no se comporta como el factor cognitivo ",
                             "(cor con emparejamiento_selectivo: θ_A = %.3f, θ_B = %.3f). ",
                             "¿Signo de las cargas de θ_A invertido, o factores cruzados? Ver D-045."),
                      modelo_nombre, cor_A_emp, cor_B_emp),
              id = "F-ORIENTACION-A", valor = c(cor_A_emp, cor_B_emp),
              metrica = "cor(θ_A, emparejamiento) > 0 y > |cor(θ_B, emparejamiento)|", universo = universo_m, n = Nn)
  }

  t_score_min <- as.numeric(difftime(Sys.time(), t_score_start, units = "mins"))
  cat("   ✅ Puntaje exacto:", format(Nn, big.mark = ","), "obs |",
      round(t_score_min, 1), "min\n")

  # ── 7.11 Retornar objeto modelo ───────────────────────────────────────────

  list(
    nombre      = modelo_nombre,
    covariables = covars,
    # D-046: orientación de los factores (control D-045), para el contrato y el cap. 6
    orientacion = c(cor_A_emp = cor_A_emp, cor_B_emp = cor_B_emp),

    meta = list(
      timestamp        = format(Sys.time(), "%Y%m%d_%H%M%S"),
      N_core           = nrow(base_core),
      N_mle            = N,                    # D-090: sin submuestra, = N_core
      N_scoring        = Nn,
      proxies          = proxies,
      factor_structure = factor_structure,
      geo_var          = geo_var,
      geo_levels       = geo_levels,
      estimador        = "exacta",             # D-090
      puntaje          = "media posterior exacta",
      # duraciones en minutos (arranques y errores estándar): no van al contrato, y normalizar()
      # (lib/comparar_contratos.R) ignora los campos tiempo_min al comparar corridas
      tiempo_min       = c(minutos, "errores estándar" = min_ee),
      config           = "verosimilitud exacta en forma cerrada (lib/verosimilitud_exacta.R), BFGS con gradiente analítico; puntaje exacto"
    ),

    optim        = res,
    convergencia = res$convergence,
    loglik       = mejor$ll,

    params = list(
      alpha_m   = alpha_m_hat,
      alpha_A   = alpha_A_hat,
      alpha_B   = alpha_B_hat,
      beta_m    = beta_m_hat,
      sigma_eps = sigma_eps_hat
    ),

    # D-090: la estimación y su identificación
    arranques          = tabla_arranques,
    elegido            = names(fits)[i_mejor],
    otros_modos        = otros_modos,
    ee_cargas          = ee_cargas,
    hessiana           = hessiana,
    lr_sin_thetaB      = lr_sin_thetaB,
    orientacion_thetaB = list(proxy_referencia = HF_ORIENTACION_PROXY_B, invertido = ori$invertido,
                              dif_ll = ori$dif_ll),

    theta_data = base_core %>%
      select(id_individuo_hist, periodo_id) %>%
      mutate(theta_A = theta_A_post, theta_B = theta_B_post)
  )
}

cat("✅ estimar_heterofactor_bifactor() definida\n")


# 🪫 8. Estimación Modelo A (restringido) ------------------------------------

cat("\n═══════════════════════════════════════════════════════\n")
cat("🎯 8. MODELO A RESTRINGIDO: PARSIMONIOSO (verosimilitud exacta, D-090)\n")
cat("═══════════════════════════════════════════════════════\n")

tic("Modelo A restringido")
modelo_A_restr <- estimar_heterofactor_bifactor(
  datos            = datos_restringido,
  proxies          = PROXIES_TODAS,
  factor_structure = FACTOR_STRUCTURE,
  covars           = c("sexo_num", "edad_scaled", "edad_sq"),
  geo_var          = "region_chr",
  modelo_nombre    = "Modelo A Restringido (Parsimonioso)",
  sufijo_control   = "-RESTR",
  universo_core    = "base_core restringido"
)
t_A_r <- toc(quiet = TRUE)
cat("⏱️  Modelo A restringido:", round((t_A_r$toc - t_A_r$tic) / 60, 1), "min\n\n")


# 🪫 9. Estimación Modelo B (restringido) ------------------------------------

cat("═══════════════════════════════════════════════════════\n")
cat("🎯 9. MODELO B RESTRINGIDO: COMPLETO (verosimilitud exacta, arranca del A; D-060, D-090)\n")
cat("═══════════════════════════════════════════════════════\n")

tic("Modelo B restringido")
modelo_B_restr <- estimar_heterofactor_bifactor(
  datos            = datos_restringido,
  proxies          = PROXIES_TODAS,
  factor_structure = FACTOR_STRUCTURE,
  covars           = c("sexo_num", "edad_scaled", "edad_sq", "log_ich", "aglomerado_chr"),
  geo_var          = "region_chr",
  modelo_nombre    = "Modelo B Restringido (Completo)",
  inicio           = modelo_A_restr,   # D-060: el B anida al A y arranca de su solución
  sufijo_control   = "-RESTR",
  universo_core    = "base_core restringido"
)
t_B_r <- toc(quiet = TRUE)
cat("⏱️  Modelo B restringido:", round((t_B_r$toc - t_B_r$tic) / 60, 1), "min\n\n")


# 🪫 10. Likelihood Ratio Test (restringido) ---------------------------------

cat("═══════════════════════════════════════════════════════\n")
cat("📊 10. LR Test — selección Modelo A vs B (restringido)\n")
cat("═══════════════════════════════════════════════════════\n")

loglik_A_r   <- modelo_A_restr$loglik
loglik_B_r   <- modelo_B_restr$loglik
n_params_A_r <- length(modelo_A_restr$optim$par)
n_params_B_r <- length(modelo_B_restr$optim$par)
df_diff_r    <- n_params_B_r - n_params_A_r
LR_stat_r    <- 2 * (loglik_B_r - loglik_A_r)
p_value_r    <- pchisq(LR_stat_r, df = df_diff_r, lower.tail = FALSE)

cat("   LogLik A:", round(loglik_A_r, 2), "(", n_params_A_r, "params)\n")
cat("   LogLik B:", round(loglik_B_r, 2), "(", n_params_B_r, "params)\n")
cat("   LR stat: ", round(LR_stat_r, 2), "| df:", df_diff_r,
    "| p-value:", format(p_value_r, scientific = TRUE, digits = 3), "\n\n")

# D-050 (2026-10-23): la especificación restringida que se compara y se exporta
# (cargas, θ que consume e09c) es la misma que exporta e06c, MODELO_HETEROFACTOR,
# y no la que prefiere el LR restringido. El LR queda como diagnóstico en el
# contrato (lr_stat, lr_prefiere). Antes, si el B restringido ganaba el LR, la
# tabla de cargas, la figura y los θ de e09c pasaban a ser del B sin aviso.
lr_prefiere_r <- if (p_value_r < HF_ALFA_LR) "B" else "A"
modelo_final_restr_nombre <- MODELO_HETEROFACTOR
modelo_final_restr        <- if (MODELO_HETEROFACTOR == "A") modelo_A_restr else modelo_B_restr
informe("I-LR-MODELO",
        paste0("LR restringido prefiere ", lr_prefiere_r, "; se compara y exporta ", modelo_final_restr_nombre, " (D-007)"),
        "modelo preferido por el LR restringido y modelo exportado", "base_core restringido")


# 🪫 Guardar modelo restringido -----------------------------------------------

saveRDS(
  list(
    modelo_A      = modelo_A_restr,
    modelo_B      = modelo_B_restr,
    modelo_final  = modelo_final_restr,
    nombre_final  = modelo_final_restr_nombre,
    lr_prefiere   = lr_prefiere_r,
    periodo_excluido = PERIODOS_EXCLUIDOS,   # D-055: los realmente excluidos
    lr_test = list(LR = LR_stat_r, df = df_diff_r, p_value = p_value_r)
  ),
  PATH_ROBUSTNESS_MODELO
)
cat("✅ Modelo restringido guardado:", basename(PATH_ROBUSTNESS_MODELO), "\n")

theta_restringido <- modelo_final_restr$theta_data
saveRDS(theta_restringido, PATH_ROBUSTNESS_THETA)
cat("✅ Thetas restringidos guardados:", basename(PATH_ROBUSTNESS_THETA), "\n\n")


# 🪫 11. Comparación con modelo original -------------------------------------

cat("═══════════════════════════════════════════════════════\n")
cat("🔍 11. Comparación con modelo original\n")
cat("═══════════════════════════════════════════════════════\n")

# Cargar thetas y modelo original
panel_original    <- readRDS(PATH_06_THETA)
modelo_original   <- readRDS(PATH_06_MODELO_HETERO)
# D-050: el "Original" es el modelo que e06c exporta (MODELO_HETEROFACTOR), no el
# ganador del LR de e06c (modelo_final), que con LR positivo es el Modelo B.
modelo_orig_final <- modelo_original[[paste0("modelo_", MODELO_HETEROFACTOR)]]
hard_stop(!is.null(modelo_orig_final),
          paste0("e06c_modelo_heterofactor.rds no trae modelo_", MODELO_HETEROFACTOR, " (D-050)"))

theta_original <- panel_original %>%
  filter(!is.na(theta_A), !is.na(theta_B)) %>%
  select(id_individuo_hist, periodo_id, theta_A, theta_B)

cat("   θ originales disponibles:   ", format(nrow(theta_original),    big.mark = ","), "\n")
cat("   θ restringidos disponibles: ", format(nrow(theta_restringido), big.mark = ","), "\n")

# Join: solo obs presentes en ambos (inner join)
comparacion <- inner_join(
  theta_restringido %>% rename(theta_A_restr = theta_A, theta_B_restr = theta_B),
  theta_original    %>% rename(theta_A_orig  = theta_A, theta_B_orig  = theta_B),
  by = c("id_individuo_hist", "periodo_id")
) %>%
  mutate(
    # periodo_id es "AAAA_TN": trimestre = ULTIMO digito (substr posicional en la
    # posicion 5 devuelve "_" -> NA; mismo fix que e09b, 2026-07-10). Afecta solo
    # la serie temporal del reporte HTML (la tesis usa 10a_*_barras_04).
    anio = as.integer(sub("^(\\d{4}).*", "\\1", as.character(periodo_id))),
    trim = as.integer(sub(".*?([1-4])$", "\\1", as.character(periodo_id))),
    periodo_label = paste0(anio, "_T", trim)
  )

cat("   Obs en comparación:         ", format(nrow(comparacion), big.mark = ","), "\n\n")

# ── Correlaciones ────────────────────────────────────────────────────────────

cor_A_pearson  <- cor(comparacion$theta_A_orig, comparacion$theta_A_restr,
                      use = "complete.obs", method = "pearson")
cor_A_spearman <- cor(comparacion$theta_A_orig, comparacion$theta_A_restr,
                      use = "complete.obs", method = "spearman")
rmse_A <- sqrt(mean((comparacion$theta_A_orig - comparacion$theta_A_restr)^2, na.rm = TRUE))

cor_B_pearson  <- cor(comparacion$theta_B_orig, comparacion$theta_B_restr,
                      use = "complete.obs", method = "pearson")
cor_B_spearman <- cor(comparacion$theta_B_orig, comparacion$theta_B_restr,
                      use = "complete.obs", method = "spearman")
rmse_B <- sqrt(mean((comparacion$theta_B_orig - comparacion$theta_B_restr)^2, na.rm = TRUE))

cat("   Correlaciones θ_A (orig vs restringido):\n")
cat("     Pearson  =", round(cor_A_pearson,  4), "\n")
cat("     Spearman =", round(cor_A_spearman, 4), "\n")
cat("     RMSE     =", round(rmse_A,         4), "\n\n")

cat("   Correlaciones θ_B (orig vs restringido):\n")
cat("     Pearson  =", round(cor_B_pearson,  4), "\n")
cat("     Spearman =", round(cor_B_spearman, 4), "\n")
cat("     RMSE     =", round(rmse_B,         4), "\n\n")

# ── Tabla de correlaciones para CSV ─────────────────────────────────────────

tbl_cor <- data.frame(
  Factor   = c("theta_A (Cognitivo)", "theta_B (Socioemocional)"),
  Pearson  = round(c(cor_A_pearson,  cor_B_pearson),  4),
  Spearman = round(c(cor_A_spearman, cor_B_spearman), 4),
  RMSE     = round(c(rmse_A,         rmse_B),          4),
  N_obs    = nrow(comparacion)
)

# ── Comparación de cargas factoriales ────────────────────────────────────────

make_loadings_df <- function(modelo, label) {
  params    <- modelo$params
  alpha_A   <- params$alpha_A
  alpha_B   <- params$alpha_B
  data.frame(
    Proxy    = PROXIES_TODAS,
    Factor   = ifelse(PROXIES_TODAS %in% FACTOR_STRUCTURE$theta_A, "theta_A", "theta_B"),
    Carga    = ifelse(PROXIES_TODAS %in% FACTOR_STRUCTURE$theta_A, alpha_A, alpha_B),
    Modelo   = label,
    stringsAsFactors = FALSE
  )
}

df_loadings <- bind_rows(
  make_loadings_df(modelo_orig_final,   "Original"),
  make_loadings_df(modelo_final_restr,  "Restringido")
) %>%
  pivot_wider(names_from = Modelo, values_from = Carga) %>%
  mutate(Diferencia = round(Restringido - Original, 4),
         Original   = round(Original, 4),
         Restringido = round(Restringido, 4))

cat("   Comparación de cargas factoriales:\n")
print(df_loadings)
cat("\n")

# ── Serie temporal: media θ por período ──────────────────────────────────────

ts_data <- comparacion %>%
  group_by(periodo_label) %>%
  summarise(
    theta_A_orig  = mean(theta_A_orig,  na.rm = TRUE),
    theta_A_restr = mean(theta_A_restr, na.rm = TRUE),
    theta_B_orig  = mean(theta_B_orig,  na.rm = TRUE),
    theta_B_restr = mean(theta_B_restr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(periodo_label)

# ── Exportar CSV ─────────────────────────────────────────────────────────────

write.csv(tbl_cor,    PATH_ROBUSTNESS_CSV, row.names = FALSE)
cat("✅ CSV guardado:", basename(PATH_ROBUSTNESS_CSV), "\n")


# 🪫 12. Figuras para el reporte ---------------------------------------------

cat("\n─────────────────────────────────────────────────────\n")
cat("📊 12. Generando figuras\n")
cat("─────────────────────────────────────────────────────\n")

# Función auxiliar: R² en scatter
r2_label <- function(x, y) {
  r2 <- cor(x, y, use = "complete.obs")^2
  sprintf("r = %.4f | R² = %.4f", sqrt(r2), r2)
}

# ── Fig 1: Scatter θ_A ────────────────────────────────────────────────────────
# D-090: sin el sorteo de la submuestra, la semilla se fija acá para los puntos de los scatter
set.seed(SEED_GLOBAL)
fig_A <- ggplot(comparacion %>% slice_sample(n = min(50000, nrow(comparacion))),
                aes(x = theta_A_orig, y = theta_A_restr)) +
  geom_point(alpha = 0.15, size = 0.6, color = COL_GLM) +
  geom_abline(slope = 1, intercept = 0, color = COL_OBSERVADO, linewidth = 0.8, linetype = "dashed") +
  geom_smooth(method = "lm", se = FALSE, color = COL_SLS, linewidth = 0.7) +
  tr_labs(
    title    = expression(paste("Robustness: ", theta[A], " (Cognitivo)")),
    subtitle = paste0(r2_label(comparacion$theta_A_orig, comparacion$theta_A_restr),
                      "  |  N = ", format(nrow(comparacion), big.mark = ",")),
    # as.expression(): tr_labs() arma labs() con do.call(), que evalúa las calls (la de
    # bquote() buscaría un objeto `theta`); una expression se devuelve a sí misma (D-055)
    x = as.expression(bquote(paste(theta[A], " — Modelo Original (", .(PER_ORIG_TXT), ")"))),
    y = as.expression(bquote(paste(theta[A], " — Modelo Restringido (", .(PER_RESTR_TXT), ")")))
  ) +
  theme_paper()

# ── Fig 2: Scatter θ_B ────────────────────────────────────────────────────────
# D-090: sin el sorteo de la submuestra, la semilla se fija acá para los puntos de los scatter
set.seed(SEED_GLOBAL)
fig_B <- ggplot(comparacion %>% slice_sample(n = min(50000, nrow(comparacion))),
                aes(x = theta_B_orig, y = theta_B_restr)) +
  geom_point(alpha = 0.15, size = 0.6, color = COL_LPM) +
  geom_abline(slope = 1, intercept = 0, color = COL_OBSERVADO, linewidth = 0.8, linetype = "dashed") +
  geom_smooth(method = "lm", se = FALSE, color = COL_SLS, linewidth = 0.7) +
  tr_labs(
    title    = expression(paste("Robustness: ", theta[B], " (Socioemocional)")),
    subtitle = paste0(r2_label(comparacion$theta_B_orig, comparacion$theta_B_restr),
                      "  |  N = ", format(nrow(comparacion), big.mark = ",")),
    x = as.expression(bquote(paste(theta[B], " — Modelo Original (", .(PER_ORIG_TXT), ")"))),
    y = as.expression(bquote(paste(theta[B], " — Modelo Restringido (", .(PER_RESTR_TXT), ")")))
  ) +
  theme_paper()

# ── Fig 3: Serie temporal — media θ_A y θ_B por período ──────────────────────
ts_long <- ts_data %>%
  pivot_longer(cols = c(theta_A_orig, theta_A_restr, theta_B_orig, theta_B_restr),
               names_to = "serie", values_to = "valor") %>%
  mutate(
    Factor = ifelse(grepl("theta_A", serie), "theta_A (Cognitivo)", "theta_B (Socioemocional)"),
    Modelo = ifelse(grepl("_orig", serie), "Original", "Restringido")
  )

fig_ts <- ggplot(ts_long, aes(x = periodo_label, y = valor,
                               color = Modelo, group = Modelo)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(~ Factor, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("Original" = COL_GLM, "Restringido" = COL_SLS)) +
  tr_labs(
    title    = "Media trimestral: factores latentes — original vs restringido",
    subtitle = paste0("Original: ", PER_ORIG_TXT, " | Restringido: ", PER_RESTR_TXT,
                      " (sin ", PER_EXCL_TXT, ")"),
    x = "Trimestre", y = "Media θ (Empirical Bayes)", color = "Muestra de estimación"
  ) +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

# ── Fig 4: Cargas factoriales (original vs restringido) ───────────────────────
# Estética canónica (D-018 → default; código del redibujo 04_redibujar_figuras_es.R):
# etiquetas en español (sin snake_case a la vista), mismas que la Fig. 6.3
PRX_ES_10A <- c(rezago_escolar_cohorte   = "Rezago escolar",
                clima_educativo_hogar    = "Clima educativo",
                emparejamiento_selectivo = "Emparej. selectivo",
                calificacion_norm        = "Calificación norm.",
                entropia_estabilidad     = "Entropía estabilidad",
                residual_vivienda        = "Residual vivienda",
                busqueda_formal          = "Búsqueda formal")
FACTOR_ES_10A <- c(theta_A = "Factor θ_A (cognitivo)",
                   theta_B = "Factor θ_B (socioemocional)")

df_load_long <- df_loadings %>%
  mutate(factor_lbl = FACTOR_ES_10A[Factor],
         Proxy = dplyr::coalesce(PRX_ES_10A[Proxy], Proxy)) %>%
  pivot_longer(cols = c(Original, Restringido),
               names_to = "Modelo", values_to = "Carga")

fig_load <- ggplot(df_load_long,
                   aes(x = Carga, y = fct_rev(Proxy), fill = Modelo)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~factor_lbl, ncol = 1, scales = "free") +
  scale_fill_manual(values = c("Original" = COL_GLM, "Restringido" = COL_LPM)) +
  labs(title = "Cargas factoriales: original vs restringido",
       x = "Carga estimada (α)", y = NULL) +
  # D-054: la precisión se elige según los cortes de cada panel. Con lbl_coma(1)
  # el panel socioemocional (cortes cada 0,05) mostraba "0,0 0,0 0,1 0,2 0,2 0,2".
  scale_x_continuous(labels = scales::label_number(accuracy = NULL, decimal.mark = ",",
                                                   big.mark = ".")) +
  theme_paper()

cat("✅ 4 figuras generadas\n")


# 🪫 13. Reporte HTML --------------------------------------------------------

cat("\n─────────────────────────────────────────────────────\n")
cat("📝 13. Generando reporte HTML\n")
cat("─────────────────────────────────────────────────────\n")

# Exportar figuras a PDF (cairo_pdf via guardar_figura)
guardar_figura(fig_A,    DIR_FIGURAS_10A, "scatter",  1, width = ANCHO_FIG, height = ANCHO_FIG * 0.75)
guardar_figura(fig_B,    DIR_FIGURAS_10A, "scatter",  2, width = ANCHO_FIG, height = ANCHO_FIG * 0.75)
guardar_figura(fig_ts,   DIR_FIGURAS_10A, "series",   3, width = ANCHO_FIG * 1.2, height = ALTO_FIG * 1.5)
guardar_figura(fig_load, DIR_FIGURAS_10A, "barras",   4, width = 10, height = 7)  # lienzo canónico del redibujo

# Guardar también PNGs en tempdir para incrustar en HTML (base64)
fig_dir <- tempdir()

fig_paths <- list(
  scatter_A = file.path(fig_dir, "rob_scatter_A.png"),
  scatter_B = file.path(fig_dir, "rob_scatter_B.png"),
  tseries   = file.path(fig_dir, "rob_tseries.png"),
  loadings  = file.path(fig_dir, "rob_loadings.png")
)

# HC documentado: PNGs temporales para HTML report — no para publicación
ggsave(fig_paths$scatter_A, fig_A,   width = 8, height = 6, dpi = 150, bg = "white")
ggsave(fig_paths$scatter_B, fig_B,   width = 8, height = 6, dpi = 150, bg = "white")
ggsave(fig_paths$tseries,   fig_ts,  width = 10, height = 7, dpi = 150, bg = "white")
ggsave(fig_paths$loadings,  fig_load, width = 9, height = 6, dpi = 150, bg = "white")

# Tabla HTML — correlaciones
tbl_cor_html <- kbl(tbl_cor, format = "html", align = "lrrrr",
                    col.names = c("Factor", "Pearson r", "Spearman ρ", "RMSE", "N obs"),
                    caption = "Tabla 1. Correlaciones: θ Original vs θ Restringido") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "left") %>%
  row_spec(0, bold = TRUE)

# Tabla HTML — cargas factoriales
tbl_load_html <- kbl(df_loadings, format = "html", align = "llrrr",
                     col.names = c("Proxy", "Factor", "Original", "Restringido", "Diferencia"),
                     caption = "Tabla 2. Cargas factoriales: Original vs Restringido") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "left") %>%
  row_spec(0, bold = TRUE)

# Tabla HTML — comparación de modelos
# D-090: meta$N_mle conserva el nombre y, sin submuestra, vale N_core (la MLE usa base_core entero)
tbl_meta <- data.frame(
  Métrica    = c("Muestra estimación", "N base_core", "N estimación (base_core)", "LogLik",
                 "Convergencia", "Modelo seleccionado"),
  Original   = c(
    PER_ORIG_TXT,
    format(modelo_orig_final$meta$N_core, big.mark = ","),
    format(modelo_orig_final$meta$N_mle, big.mark = ","),
    round(modelo_orig_final$loglik, 2),
    ifelse(modelo_orig_final$convergencia == 0, "Sí", "No"),
    MODELO_HETEROFACTOR   # D-050: el exportado, no el ganador del LR de e06c
  ),
  Restringido = c(
    paste0(PER_RESTR_TXT, " (sin ", PER_EXCL_TXT, ")"),
    format(modelo_final_restr$meta$N_core, big.mark = ","),
    format(modelo_final_restr$meta$N_mle, big.mark = ","),
    round(modelo_final_restr$loglik, 2),
    ifelse(modelo_final_restr$convergencia == 0, "Sí", "No"),
    modelo_final_restr_nombre
  )
)

tbl_meta_html <- kbl(tbl_meta, format = "html", align = "lll",
                     caption = "Tabla 3. Comparación de modelos") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "left") %>%
  row_spec(0, bold = TRUE)

# Construir HTML via Rmd (estilo proyecto: flatly + toc_float)

# Guardar objetos para el Rmd en un .rds temporal
rds_temp <- tempfile(fileext = ".rds")
saveRDS(list(
  tbl_cor       = tbl_cor,
  tbl_meta      = tbl_meta,
  df_loadings   = df_loadings,
  cor_A_pearson  = cor_A_pearson,
  cor_A_spearman = cor_A_spearman,
  cor_B_pearson  = cor_B_pearson,
  cor_B_spearman = cor_B_spearman,
  rmse_A         = rmse_A,
  rmse_B         = rmse_B,
  fig_paths      = fig_paths,
  TRIMESTRES_FORMALIDAD = TRIMESTRES_FORMALIDAD,
  modelo_orig_final     = modelo_orig_final,
  modelo_final_restr    = modelo_final_restr,
  modelo_original       = modelo_original,
  modelo_final_restr_nombre = modelo_final_restr_nombre
), rds_temp)

rds_path_fwd <- gsub("\\\\", "/", rds_temp)
fig_scatter_A_fwd <- gsub("\\\\", "/", fig_paths$scatter_A)
fig_scatter_B_fwd <- gsub("\\\\", "/", fig_paths$scatter_B)
fig_tseries_fwd   <- gsub("\\\\", "/", fig_paths$tseries)
fig_loadings_fwd  <- gsub("\\\\", "/", fig_paths$loadings)

rmd_temp <- tempfile(fileext = ".Rmd")
con <- file(rmd_temp, open = "wt", encoding = "UTF-8")

# YAML (rango del panel derivado de config, D-098)
cat(paste0('---
title: "Robustness A1+: Heterofactor Bifactorial"
subtitle: "Proyecto EPH Argentina -- Formalidad Laboral ',
  sub("(\\d{4})_T([1-4])", "\\1T\\2", TRIMESTRES_PANEL[1]), '-',
  sub("(\\d{4})_T([1-4])", "\\1T\\2", max(TRIMESTRES_PANEL)), ' | Capa 7 | Robustez"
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

# SETUP chunk
cat(sprintf('```{r setup, include=FALSE}
knitr::opts_chunk$set(echo=FALSE, warning=FALSE, message=FALSE,
                      fig.width=11, fig.height=5.5, dpi=150)
suppressPackageStartupMessages({
  library(tidyverse); library(knitr); library(kableExtra)
  library(ggplot2); library(patchwork); library(scales)
})
dat <- readRDS("%s")
list2env(dat, envir = environment())
source(here::here("lib", "funciones_comunes.R"))
```

', rds_path_fwd), file = con)

# Sección: Objetivo y parámetros
cat(sprintf('# Contexto {-}

**Objetivo:** Re-estimar el heterofactor sin los trimestres desde el primero con
formalidad observada (%s: los de entrenamiento del LASSO, %s, y los posteriores).
Si los factores son estables, el modelo no está sobreajustado al período de training del LASSO.

- **Período original:** %s
- **Período restringido:** %s
- **Estimador:** verosimilitud exacta (forma cerrada) sobre todas las filas de base_core restringido; puntaje = media posterior exacta (D-090)
- **Parámetros:** reltol = %s | máx|∇|/N < %s | N base_core restringido = %s | SEED = %d

', PER_EXCL_TXT, paste(TRIMESTRES_FORMALIDAD, collapse = ", "), PER_ORIG_TXT, PER_RESTR_TXT,
   format(HF_EXACTA_RELTOL), format(HF_EXACTA_GRAD_OBS), format(modelo_final_restr$meta$N_core, big.mark = ","),
   SEED_GLOBAL), file = con)

# Sección 1: Comparación de modelos
cat('# Comparación de modelos

```{r tbl-meta}
kbl(tbl_meta, format = "html", align = "lll",
    caption = "Tabla 3. Comparación de modelos") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "center", font_size = 11) %>%
  row_spec(0, bold = TRUE)
```

', file = con)

# Sección 2: Correlaciones
cat('# Correlaciones: factores originales vs restringidos

```{r cor-highlight, results="asis"}
cat(sprintf("<p style=\\"font-size:1.15em; font-weight:bold; color:#1a6634;\\">
θ<sub>A</sub> (Cognitivo): Pearson r = %.4f | Spearman ρ = %.4f | RMSE = %.4f</p>",
  cor_A_pearson, cor_A_spearman, rmse_A))
cat(sprintf("<p style=\\"font-size:1.15em; font-weight:bold; color:#1a6634;\\">
θ<sub>B</sub> (Socioemocional): Pearson r = %.4f | Spearman ρ = %.4f | RMSE = %.4f</p>",
  cor_B_pearson, cor_B_spearman, rmse_B))
```

```{r tbl-cor}
kbl(tbl_cor, format = "html", align = "lrrrr",
    col.names = c("Factor", "Pearson r", "Spearman ρ", "RMSE", "N obs"),
    caption = "Tabla 1. Correlaciones: θ Original vs θ Restringido") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "center", font_size = 11) %>%
  row_spec(0, bold = TRUE) %>%
  row_spec(1, background = "#eaf4fc") %>%
  row_spec(2, background = "#fef9e7")
```

', file = con)

# Sección 3: Scatter θ_A
cat(sprintf('# Scatter: θ_A (Cognitivo)

Cada punto es una observación (id × trimestre). Línea roja = 45°; azul = regresión OLS.

```{r fig-scatter-a, fig.cap="Scatter θ_A: original vs restringido"}
knitr::include_graphics("%s")
```

', fig_scatter_A_fwd), file = con)

# Sección 4: Scatter θ_B
cat(sprintf('# Scatter: θ_B (Socioemocional)

```{r fig-scatter-b, fig.cap="Scatter θ_B: original vs restringido"}
knitr::include_graphics("%s")
```

', fig_scatter_B_fwd), file = con)

# Sección 5: Serie temporal
cat(sprintf('# Serie temporal: media trimestral de θ

Media ponderada por obs en cada trimestre. Superposición visual de ambas series.

```{r fig-tseries, fig.cap="Serie temporal de θ: original vs restringido"}
knitr::include_graphics("%s")
```

', fig_tseries_fwd), file = con)

# Sección 6: Cargas factoriales
cat(sprintf('# Cargas factoriales

```{r tbl-loadings}
kbl(df_loadings, format = "html", align = "llrrr",
    col.names = c("Proxy", "Factor", "Original", "Restringido", "Diferencia"),
    caption = "Tabla 2. Cargas factoriales: Original vs Restringido") %%>%%
  kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                full_width = FALSE, position = "center", font_size = 11) %%>%%
  row_spec(0, bold = TRUE)
```

```{r fig-loadings, fig.cap="Cargas factoriales: original vs restringido"}
knitr::include_graphics("%s")
```

', fig_loadings_fwd), file = con)

# Sección 7: Conclusión
cat(paste0('# Conclusión

La correlación entre factores original y restringido indica si el heterofactor
es estable ante la exclusión del período de training.

```{r conclusion, results="asis"}
cat(sprintf("- **Correlación Pearson θ_A:** %.4f\\n", cor_A_pearson))
cat(sprintf("- **Correlación Pearson θ_B:** %.4f\\n", cor_B_pearson))
```

> Un r > 0.99 confirma que la estimación del heterofactor no está contaminada
> por los trimestres de entrenamiento del LASSO (desde ', per_q(TRIMESTRES_FORMALIDAD[1]), ').

---

<small>Script: e09a_robustness_heterofactor.R | Proyecto: formalidad_rev | Referato R1 — Observación A1+</small>
'), file = con)

close(con)

rmarkdown::render(
  input       = rmd_temp,
  output_file = PATH_ROBUSTNESS_HTML,
  quiet       = TRUE,
  envir       = new.env(parent = globalenv())
)

unlink(c(rmd_temp, rds_temp))
cat("Reporte HTML guardado:", basename(PATH_ROBUSTNESS_HTML), "\n")


# 📜 Contrato de validación ---------------------------------------------------

cat("\n─────────────────────────────────────────────────────\n")
cat("📜 Generando contrato de validación\n")
cat("─────────────────────────────────────────────────────\n")

# Diferencias máximas en cargas factoriales
max_diff_carga <- max(abs(df_loadings$Diferencia), na.rm = TRUE)

PATH_CONTRATO_10A <- file.path(DIR_CONTRATOS, "e09a_contrato_robustness_hetero.rds")

# D-090: los campos de la estimación exacta van con los mismos nombres y la misma forma que en
# el contrato de e06c, uno por modelo restringido (A, B). Sin duraciones: los tiempos no van al contrato.
modelos_AB_restr <- list(A = modelo_A_restr, B = modelo_B_restr)

contrato_10a <- list(
  script       = "e09a_robustness_heterofactor.R",
  fecha        = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),

  # Correlaciones theta_A (original vs restringido)
  cor_A_pearson  = cor_A_pearson,
  cor_A_spearman = cor_A_spearman,
  rmse_A         = rmse_A,


  # Correlaciones theta_B (original vs restringido)
  cor_B_pearson  = cor_B_pearson,
  cor_B_spearman = cor_B_spearman,
  rmse_B         = rmse_B,

  # Cargas factoriales
  df_loadings       = df_loadings,
  max_diff_carga    = max_diff_carga,

  # Likelihood ratio test (restringido)
  lr_stat       = LR_stat_r,
  lr_df         = df_diff_r,
  lr_pvalue     = p_value_r,
  modelo_final  = modelo_final_restr_nombre,
  lr_prefiere   = lr_prefiere_r,   # D-050: diagnóstico; no decide qué se compara

  # D-050: el B restringido como diagnóstico de su degeneración (antes solo en consola)
  cargas_B_restr = make_loadings_df(modelo_B_restr, "B_restringido")[, c("Proxy", "Factor", "Carga")],
  sigma_B_restr  = setNames(as.numeric(modelo_B_restr$params$sigma_eps), PROXIES_TODAS),

  # Metadata
  n_comparacion    = nrow(comparacion),
  n_full           = n_full,
  n_restr          = n_restr,
  loglik_A_restr   = loglik_A_r,
  loglik_B_restr   = loglik_B_r,
  periodos_excluidos = PERIODOS_EXCLUIDOS,   # D-055: los realmente excluidos

  # D-090: la estimación exacta de los modelos restringidos, por modelo (como en e06c)
  estimador          = "exacta",
  n_estimacion       = vapply(modelos_AB_restr, function(m) as.integer(m$meta$N_mle), integer(1)),
  puntaje            = "media posterior exacta",
  ee_cargas          = lapply(modelos_AB_restr, function(m) m$ee_cargas),
  hessiana           = lapply(modelos_AB_restr, function(m) m$hessiana),   # direcciones planas de la Hessiana (0 con X de rango completo)
  lr_sin_thetaB      = lapply(modelos_AB_restr, function(m) m$lr_sin_thetaB),
  orientacion_thetaB = lapply(modelos_AB_restr, function(m) m$orientacion_thetaB[c("proxy_referencia", "invertido")]),
  otros_modos        = lapply(modelos_AB_restr, function(m) m$otros_modos),
  arranques          = lapply(modelos_AB_restr, function(m) m$arranques),

  # Paths de outputs
  outputs = list(
    modelo = PATH_ROBUSTNESS_MODELO,
    theta  = PATH_ROBUSTNESS_THETA,
    csv    = PATH_ROBUSTNESS_CSV,
    html   = PATH_ROBUSTNESS_HTML,
    figuras = DIR_FIGURAS_10A
  )
)

saveRDS(contrato_10a, PATH_CONTRATO_10A)
cat("✅ Contrato guardado:", basename(PATH_CONTRATO_10A), "\n")


# 📑 CHECKLIST ---------------------------------------------------------------

end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "mins"))

cat("\n═══════════════════════════════════════════════════════\n")
cat("📑 CHECKLIST ROBUSTNESS A1+\n")
cat("═══════════════════════════════════════════════════════\n")
cat("   [✅] Verosimilitud exacta sobre base_core restringido entero (D-090)\n")
cat("   [✅] Modelo A restringido (", nrow(modelo_A_restr$arranques), "arranques; elegido:", modelo_A_restr$elegido,
    ") | conv:", modelo_A_restr$convergencia, "| máx|∇|/N", format(modelo_A_restr$optim$grad_obs, digits = 3),
    "(avisos A-CONV-A-RESTR, A-GRAD-A-RESTR)\n")
cat("   [✅] Modelo B restringido (arranca del A, D-060) | conv:", modelo_B_restr$convergencia,
    "| máx|∇|/N", format(modelo_B_restr$optim$grad_obs, digits = 3), "(avisos A-CONV-B-RESTR, A-GRAD-B-RESTR)\n")
cat("   [i] LR sin θ_B, A restringido:", round(modelo_A_restr$lr_sin_thetaB$estadistico, 2), "con",
    modelo_A_restr$lr_sin_thetaB$gl, "gl (informe I-LR-SIN-THETAB-RESTR; aviso A-IDENT-B-RESTR)\n")
cat("   [✅] Modelo final restringido: Modelo", modelo_final_restr_nombre, "\n")
cat("   [✅] Comparación θ_A: Pearson r =", round(cor_A_pearson,  4), "\n")
cat("   [✅] Comparación θ_B: Pearson r =", round(cor_B_pearson,  4), "\n")
fig_pdfs <- list.files(DIR_FIGURAS_10A, pattern = "\\.pdf$", full.names = TRUE)
for (f in fig_pdfs) cat("   [✅] figura PDF:", basename(f), "\n")
for (f in fig_paths) cat("   [", ifelse(file.exists(f), "✅", "❌"), "] figura HTML:", basename(f), "\n")
cat("   [", ifelse(file.exists(PATH_ROBUSTNESS_MODELO), "✅", "❌"), "]",
    basename(PATH_ROBUSTNESS_MODELO), "\n")
cat("   [", ifelse(file.exists(PATH_ROBUSTNESS_THETA),  "✅", "❌"), "]",
    basename(PATH_ROBUSTNESS_THETA), "\n")
cat("   [", ifelse(file.exists(PATH_ROBUSTNESS_CSV),    "✅", "❌"), "]",
    basename(PATH_ROBUSTNESS_CSV), "\n")
cat("   [", ifelse(file.exists(PATH_ROBUSTNESS_HTML),   "✅", "❌"), "]",
    basename(PATH_ROBUSTNESS_HTML), "\n")
cat("   [", ifelse(file.exists(PATH_CONTRATO_10A),      "✅", "❌"), "]",
    basename(PATH_CONTRATO_10A), "\n")

cat("\n   TIEMPOS:\n")
cat("   • Modelo A restringido:", round((t_A_r$toc - t_A_r$tic) / 60, 1), "min\n")
cat("   • Modelo B restringido:", round((t_B_r$toc - t_B_r$tic) / 60, 1), "min\n")
cat("   • TOTAL:               ", round(elapsed, 1), "min\n")
cat("═══════════════════════════════════════════════════════\n\n")

rm(panel_original, datos_model, datos_restringido); gc()

t_total <- proc.time() - t_inicio
cat("Tiempo total:", round(t_total["elapsed"] / 60, 1), "minutos\n")
toc()

sink()
