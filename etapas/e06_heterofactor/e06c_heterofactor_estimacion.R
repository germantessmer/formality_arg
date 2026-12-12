# 🌟 06_heterofactor_estimacion.R 🌟 ####
# OBJETIVO:  Estimar el modelo heterofactor bi-factorial de Sarzosa & Urzúa
#            (2016) adaptado. Produce factores latentes θ_A (cognitivo) y
#            θ_B (socioemocional) para todo el panel EPH 2016T4–2025T4.
#
# ARQUITECTURA (D-090, 4/11/2026):
#   ✅ MLE:     verosimilitud exacta (forma cerrada, lib/verosimilitud_exacta.R; D-081, D-083)
#               sobre base_core entero, sin submuestra y sin cuadratura; BFGS con gradiente
#               analítico y reinicios hasta que el gradiente por observación baje de
#               HF_EXACTA_GRAD_OBS
#   ✅ FIML:    Maneja NAs por diseño (calificacion_norm 54.9%, busqueda_formal 96.8%)
#   ✅ base_core: filtro por cobertura mínima (≥3 cog, ≥2 socio)
#   ✅ Arranques: el A desde el genérico y desde uno con θ_B dominado por cada proxy
#               socioemocional (se queda el de mayor logLik); el B desde la solución del A (D-060)
#   ✅ Puntaje: media posterior exacta de θ (puntaje_exacto), en forma cerrada
#   ✅ Prior:   θ_A, θ_B ~ N(0, 1)
#   ✅ Orientación: θ_A, freno contra emparejamiento_selectivo (D-045); θ_B, carga de
#               HF_ORIENTACION_PROXY_B ≥ 0 (regla de lib/, la misma en e09a)
#   ✅ Identificación: errores estándar de las cargas, LR «sin θ_B» y caso Heywood, al contrato
#
#   Hasta D-090 la verosimilitud era la cuadratura de Gauss-Hermite de 9 nodos (C++/OpenMP)
#   sobre una submuestra de 20.000, BFGS con reltol 1e-6, y el puntaje, 441 nodos en PyTorch.
#   BFGS paraba a 2Δ ≈ 216-249 de logLik del óptimo exacto y, como la verosimilitud es plana
#   en el bloque de θ_B, el contenido de θ_B dependía del camino del optimizador
#   (docs/evidencia/identificacion_thetaB_D090/).
#
# INPUT:
#   PATH_04_PANEL_PROXIES → rdos/datos/04_panel_con_proxies.rds (1,795,386 × 75)
#   PATH_CONTRATO_05      → rdos/contratos/e06b_contrato_proxies.rds
#
# OUTPUTS:
#   PATH_06_MODELO_HETERO → rdos/modelos/e06c_modelo_heterofactor.rds
#                           (lista: modelo_A, modelo_B, modelo_final, nombre_final)
#   PATH_06_THETA         → rdos/datos/06_theta_predichos.rds
#                           (panel completo + theta_A + theta_B)
#   PATH_CONTRATO_06      → rdos/contratos/e06c_contrato_heterofactor.rds
#
# PROXIES θ_cog  (4): rezago_escolar_cohorte, clima_educativo_hogar,
#                     emparejamiento_selectivo, calificacion_norm
# PROXIES θ_socio(3): entropia_estabilidad, residual_vivienda, busqueda_formal
#
# PARÁMETROS: HF_EXACTA_* y HF_ORIENTACION_PROXY_B (config/parametros.R §12, D-090)
#
# REFERENCIA: LEGACY_06_heterofactor_estimacion.R


# 📚 Librerías ####

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(tictoc)
})


# 🔧 Configuración + Timer ####

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "verosimilitud_exacta.R"))

log_path <- file.path(DIR_REPORTES, "06a_log.txt")
sink(log_path, split = TRUE)   # split=TRUE: muestra en consola Y guarda en archivo

tic("e06c COMPLETO")
start_time <- Sys.time()

cat("═══════════════════════════════════════════════════════\n")
cat("🌟 06_heterofactor_estimacion.R — Heterofactor Bi-factorial\n")
cat("═══════════════════════════════════════════════════════\n")
cat("🚀 INICIO:", as.character(start_time), "\n\n")

# D-074/D-090: la verosimilitud exacta hace sus sumas grandes en la BLAS (X %*% beta y el gradiente,
# crossprod sobre 1,48 M filas), y el número de hilos de OpenBLAS cambia el orden de esas sumas. Lo
# fija el lanzador (o el .Renviron del proyecto) y acá se verifica, como en e06g y las subcorridas.
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)),
          "e06c: OPENBLAS_NUM_THREADS no vale BLAS_HILOS: lanzar con 00_lanzar_corrida.ps1 o desde la carpeta del proyecto (D-074)",
          id = "F-ENTORNO", valor = Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"),
          metrica = "OPENBLAS_NUM_THREADS del proceso que corre la etapa", universo = "entorno de cómputo")


# (Las secciones 1 y 2, compilación del C++ y PyTorch, salieron con D-090.)

# 🪫 3. Parámetros del modelo ####

cat("─────────────────────────────────────────────────────\n")
cat("⚙️  3. Parámetros\n")
cat("─────────────────────────────────────────────────────\n")

set.seed(SEED_GLOBAL)

# D-065: los metaparámetros viven en config/parametros.R (HF_*); acá solo se leen.
N_MIN_CORE <- HF_N_MIN_CORE

# Estructura factorial — 7 proxies
# ⚠️ emparejamiento_selectivo ≡ assortative_mating del LEGACY (decisión Diálogo 4)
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

cat("   Verosimilitud exacta sobre base_core entero (D-090)\n")
cat("   BFGS: reltol =", HF_EXACTA_RELTOL, "| maxit =", HF_EXACTA_MAXIT,
    "| reinicios hasta máx|∇|/N <", HF_EXACTA_GRAD_OBS, "(como mucho", HF_EXACTA_REINICIOS, ")\n")
cat("   Arranques del A: genérico +", length(HF_EXACTA_SIGNOS_CANONICA) * length(FACTOR_STRUCTURE$theta_B),
    "con θ_B dominado (carga", HF_EXACTA_CARGA_DOM, "en una proxy,", HF_EXACTA_CARGA_RESTO, "en las otras)\n")
cat("   Orientación de θ_B: carga de", HF_ORIENTACION_PROXY_B, "≥ 0\n")


# 🪫 4. Funciones auxiliares locales ####

crear_dummies_geo <- function(geo_chr, geo_levels, drop_base = TRUE) {
  f <- factor(geo_chr, levels = geo_levels)
  X <- model.matrix(~ f - 1, na.action = na.pass)
  colnames(X) <- paste0("geo_", seq_len(ncol(X)))
  if (drop_base && ncol(X) >= 2) X <- X[, -1, drop = FALSE]
  X
}


# 🪫 5. Carga de datos ####

cat("\n─────────────────────────────────────────────────────\n")
cat("📂 5. Carga de datos\n")
cat("─────────────────────────────────────────────────────\n")

hard_stop(file.exists(PATH_04_PANEL_PROXIES),
          paste0("No existe 04_panel_con_proxies.rds. Verificar DIR_DATOS: ", DIR_DATOS))
hard_stop(file.exists(PATH_CONTRATO_05),
          "No existe e06b_contrato_proxies.rds. Ejecutar e06b primero.")

panel       <- readRDS(PATH_04_PANEL_PROXIES)
contrato_05 <- readRDS(PATH_CONTRATO_05)

cat("✅ Panel cargado:", format(nrow(panel), big.mark = ","), "obs ×",
    ncol(panel), "vars\n")
cat("   Memoria:", round(object.size(panel) / 1024^2, 1), "MB\n")

# Verificar proxies
proxies_faltantes <- setdiff(PROXIES_TODAS, names(panel))
hard_stop(length(proxies_faltantes) == 0,
          paste0("Proxies faltantes: ", paste(proxies_faltantes, collapse = ", ")))

cat("✅ 7 proxies presentes en el panel\n")

# Resumen de NAs por proxy (referencia)
cat("\n   NA% por proxy (por diseño):\n")
for (p in PROXIES_TODAS) {
  pct    <- round(100 * mean(is.na(panel[[p]])), 1)
  factor <- if (p %in% FACTOR_STRUCTURE$theta_A) "θ_A" else "θ_B"
  cat(sprintf("   %-30s [%s]: %s%%\n", p, factor, pct))
}


# 🪫 6. Ingeniería de variables ####

cat("\n─────────────────────────────────────────────────────\n")
cat("🔨 6. Ingeniería de variables\n")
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
  # Escalar proxies a z-score antes del modelo.
  # Necesario: SDs van de 0.245 (entropia) a 12.779 (residual_vivienda) — rango ~52x.
  # Sin escalar, el gradiente de residual_vivienda domina BFGS y colapsa las cargas.
  # sigma_eps sigue capturando varianza residual, ahora en escala estandarizada.
  mutate(across(all_of(PROXIES_TODAS), ~ safe_scale(as.numeric(.x))))

cat("✅ Covariables preparadas\n")
cat("   sexo_num:    Varones=0, Mujeres=1 (NA si otro)\n")
cat("   edad_scaled: z-score global\n")
cat("   log_ich:     log(max(ich_score, 1))\n")
cat("   7 proxies:   z-score (safe_scale)\n")


# 🪫 7. Función de estimación ####

cat("\n─────────────────────────────────────────────────────\n")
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


# 🪫 8. Estimación — Modelos A y B ####

cat("\n═══════════════════════════════════════════════════════\n")
cat("🎯 8. MODELO A: PARSIMONIOSO\n")
cat("═══════════════════════════════════════════════════════\n")

tic("Modelo A")
modelo_A <- estimar_heterofactor_bifactor(
  datos            = datos_model,
  proxies          = PROXIES_TODAS,
  factor_structure = FACTOR_STRUCTURE,
  covars           = c("sexo_num", "edad_scaled", "edad_sq"),
  geo_var          = "region_chr",
  modelo_nombre    = "Modelo A (Parsimonioso)"
)
t_A <- toc(quiet = TRUE)
cat("⏱️  Modelo A:", round((t_A$toc - t_A$tic) / 60, 1), "min\n\n")


# ── MODELO B: activar tras validar Modelo A ───────────────────────────────────
RUN_MODELO_B <- TRUE

if (RUN_MODELO_B) {
  cat("═══════════════════════════════════════════════════════\n")
  cat("🎯 8. MODELO B: COMPLETO\n")
  cat("═══════════════════════════════════════════════════════\n")

  tic("Modelo B")
  modelo_B <- estimar_heterofactor_bifactor(
    datos            = datos_model,
    proxies          = PROXIES_TODAS,
    factor_structure = FACTOR_STRUCTURE,
    covars           = c("sexo_num", "edad_scaled", "edad_sq", "log_ich", "aglomerado_chr"),
    geo_var          = "region_chr",
    modelo_nombre    = "Modelo B (Completo)",
    inicio           = modelo_A   # D-060: el B anida al A y arranca de su solución
  )
  t_B <- toc(quiet = TRUE)
  cat("⏱️  Modelo B:", round((t_B$toc - t_B$tic) / 60, 1), "min\n\n")
} else {
  cat("\n⏭️  MODELO B: omitido (RUN_MODELO_B = FALSE)\n")
  cat("   Activar: RUN_MODELO_B <- TRUE cuando Modelo A esté validado\n\n")
  modelo_B <- NULL
  t_B      <- list(toc = 0, tic = 0)
}


# 🪫 9. Likelihood Ratio Test ####

cat("═══════════════════════════════════════════════════════\n")
cat("📊 9. Likelihood Ratio Test\n")
cat("═══════════════════════════════════════════════════════\n")

loglik_A   <- modelo_A$loglik
n_params_A <- length(modelo_A$optim$par)

if (!is.null(modelo_B)) {
  loglik_B   <- modelo_B$loglik
  n_params_B <- length(modelo_B$optim$par)
  df_diff    <- n_params_B - n_params_A
  LR_stat    <- 2 * (loglik_B - loglik_A)
  p_value    <- pchisq(LR_stat, df = df_diff, lower.tail = FALSE)

  cat("   LogLik A:", round(loglik_A, 2), "(", n_params_A, "params)\n")
  cat("   LogLik B:", round(loglik_B, 2), "(", n_params_B, "params)\n")
  cat("   LR stat: ", round(LR_stat, 2), "| df:", df_diff,
      "| p-value:", format(p_value, scientific = TRUE, digits = 3), "\n\n")

  if (p_value < HF_ALFA_LR) {
    cat("✅ DECISIÓN: Modelo B significativamente mejor → usar Modelo B\n\n")
    modelo_final        <- modelo_B
    modelo_final_nombre <- "B"
  } else {
    cat("✅ DECISIÓN: Modelo A suficiente (parsimonia) → usar Modelo A\n\n")
    modelo_final        <- modelo_A
    modelo_final_nombre <- "A"
  }
} else {
  cat("   LogLik A:", round(loglik_A, 2), "(", n_params_A, "params)\n")
  cat("   Modelo B no estimado — Modelo A seleccionado por defecto\n\n")
  LR_stat             <- NA_real_
  df_diff             <- NA_integer_
  p_value             <- NA_real_
  modelo_final        <- modelo_A
  modelo_final_nombre <- "A"
}


# 🪫 10. Validaciones ####

cat("═══════════════════════════════════════════════════════\n")
cat("🔎 10. Validaciones (Modelo", modelo_final_nombre, ")\n")
cat("═══════════════════════════════════════════════════════\n")

theta_final <- modelo_final$theta_data

cat("   θ_A: mean =", round(mean(theta_final$theta_A, na.rm = TRUE), 3),
    "| sd =", round(sd(theta_final$theta_A, na.rm = TRUE), 3), "\n")
cat("   θ_B: mean =", round(mean(theta_final$theta_B, na.rm = TRUE), 3),
    "| sd =", round(sd(theta_final$theta_B, na.rm = TRUE), 3), "\n")

cor_AB <- cor(theta_final$theta_A, theta_final$theta_B, use = "complete.obs")
control("A-COR-AB", abs(cor_AB), DIAG_COR_AB_MAX, "<=", "|cor(theta_A, theta_B)|", "base_core (puntaje)",
        n = sum(!is.na(theta_final$theta_A) & !is.na(theta_final$theta_B)))

# R² individual de proxies sobre θ (advertencia temprana — validación completa en 06b)
cat("\n   R² individual de proxies (referencia rápida):\n")
for (p in PROXIES_TODAS) {
  factor_name <- if (p %in% FACTOR_STRUCTURE$theta_A) "θ_A" else "θ_B"

  dat_tmp <- modelo_final$theta_data %>%
    left_join(datos_model %>% select(id_individuo_hist, periodo_id, !!sym(p)),
              by = c("id_individuo_hist", "periodo_id")) %>%
    filter(!is.na(!!sym(p)), !is.na(theta_A), !is.na(theta_B))

  if (nrow(dat_tmp) < DIAG_N_MIN_COR) {
    cat(sprintf("   %-30s [%s]: n insuf.\n", p, factor_name))
    next
  }

  theta_p <- if (p %in% FACTOR_STRUCTURE$theta_A) dat_tmp$theta_A else dat_tmp$theta_B
  r2 <- tryCatch({
    fit <- lm(theta_p ~ dat_tmp[[p]])
    summary(fit)$r.squared
  }, error = function(e) NA_real_)

  informe("I-R2-PROXY", r2,
          paste0("R2 de ", p, " sobre ", factor_name,
                 if (!is.na(r2) && r2 > DIAG_R2_PROXY_DOMINANTE) " (dominante)" else ""),
          "base_core con la proxy observada", n = nrow(dat_tmp))
}


# 🪫 11. Merge con panel completo ####

cat("\n═══════════════════════════════════════════════════════\n")
cat("🔗 11. Merge con panel completo\n")
cat("═══════════════════════════════════════════════════════\n")

# D-007 (default del repro): los θ que consumen las capas de modelado y
# backcasting salen del modelo fijado en config/parametros.R
# (MODELO_HETEROFACTOR; corrida canónica = "A"), NO del seleccionado por el
# LR test. El LR se documenta fielmente en el contrato (lr_test), pero el B
# "gana" verosimilitud sobre las proxies y sus θ degradan el backcasting
# (subpredicción de 4-9 pp). Esto integra el antiguo parche
# 03_swap_theta_modelo_A.R del proyecto original como paso nativo de la etapa.
modelo_export <- switch(MODELO_HETEROFACTOR, A = modelo_A, B = modelo_B)
hard_stop(!is.null(modelo_export),
          paste0("MODELO_HETEROFACTOR = '", MODELO_HETEROFACTOR,
                 "' no disponible (¿RUN_MODELO_B = FALSE?)"))
informe("I-LR-MODELO", paste0("LR prefiere ", modelo_final_nombre, "; se exporta ", MODELO_HETEROFACTOR, " (D-007)"),
        "modelo preferido por el LR y modelo exportado", "base_core")
theta_export <- modelo_export$theta_data

panel_con_theta <- panel %>%
  left_join(
    theta_export %>% select(id_individuo_hist, periodo_id, theta_A, theta_B),
    by = c("id_individuo_hist", "periodo_id")
  )

n_theta   <- sum(!is.na(panel_con_theta$theta_A))
pct_theta <- round(100 * n_theta / nrow(panel_con_theta), 1)

cat("   Panel original:", format(nrow(panel), big.mark = ","), "obs\n")
cat("   θ disponible:  ", format(n_theta,     big.mark = ","),
    "(", pct_theta, "%)\n")

# D-068/D-069: la cobertura se juzga sobre los ocupados, el universo que consume θ
# (D-010); la del panel entero (con menores e inactivos) es un informe citable. La
# tabla por condición de actividad va al contrato (e08a/b la imprimían sin guardarla).
cobertura_por_condicion <- panel_con_theta %>%
  group_by(condicion_actividad) %>%
  summarise(n_total       = n(),
            n_con_theta   = sum(!is.na(theta_A) & !is.na(theta_B)),
            pct_cobertura = round(n_con_theta / n_total * 100, 1),
            .groups = "drop") %>%
  as.data.frame()
cat("   Cobertura θ por condicion_actividad:\n"); print(cobertura_por_condicion)

# D-113 (n.º 47, pedido de Paper 19): media trimestral de θ_A y θ_B, simple y ponderada con pondera,
# sobre las filas con θ. La comparación con el θ de referencia\ no va acá (una etapa no lee referencia\):
# la hace verificar_D113.R.
hard_stop("pondera" %in% names(panel_con_theta), "e06c (D-113): el panel no trae pondera para la media trimestral de θ")
e06c_media_trimestral_theta <- panel_con_theta %>%
  filter(!is.na(theta_A), !is.na(theta_B)) %>%
  group_by(periodo_id) %>%
  summarise(n = n(),
            theta_A = mean(theta_A), theta_B = mean(theta_B),
            theta_A_ponderada = sum(theta_A * pondera) / sum(pondera),
            theta_B_ponderada = sum(theta_B * pondera) / sum(pondera), .groups = "drop") %>%
  as.data.frame()
.ocup <- cobertura_por_condicion$condicion_actividad %in% "Ocupado"
hard_stop(sum(.ocup) == 1, "e06c: no hay categoría 'Ocupado' en condicion_actividad")
pct_theta_ocupados <- 100 * cobertura_por_condicion$n_con_theta[.ocup] / cobertura_por_condicion$n_total[.ocup]
control("A-COB-THETA", pct_theta_ocupados / 100, DIAG_COBERTURA_THETA_OCUPADOS, ">=",
        "cobertura de theta", "ocupados", n = cobertura_por_condicion$n_total[.ocup])
informe("I-COB-PANEL", pct_theta, "cobertura de theta (%)", "panel entero", n = nrow(panel_con_theta))


# 💾 Guardar outputs ####

cat("\n═══════════════════════════════════════════════════════\n")
cat("💾 Guardando outputs\n")
cat("═══════════════════════════════════════════════════════\n")

# Output 1: Panel completo + thetas
saveRDS(panel_con_theta, PATH_06_THETA, compress = FALSE)
cat("✅", basename(PATH_06_THETA),
    "—", format(nrow(panel_con_theta), big.mark = ","), "obs ×",
    ncol(panel_con_theta), "vars\n")

# Output 1b (D-046): el mismo panel con los θ del Modelo B, para la subcorrida
# 01_subcorrida_B.R (que lo lee como PATH_06_THETA con REPRO_MODELO_HETERO=B).
# Reemplaza al insumo congelado insumos/archivo_thetaB: la comparación A/B del
# cap. 6 la produce el pipeline. Misma estructura; solo cambian theta_A/theta_B.
if (!is.null(modelo_B)) {
  gc(verbose = FALSE)
  panel_con_theta_B <- panel %>%
    left_join(modelo_B$theta_data %>% select(id_individuo_hist, periodo_id, theta_A, theta_B),
              by = c("id_individuo_hist", "periodo_id"))
  saveRDS(panel_con_theta_B, PATH_06_THETA_B, compress = FALSE)
  cat("✅", basename(PATH_06_THETA_B), "— θ del Modelo B para la subcorrida B (D-046)\n")
  rm(panel_con_theta_B); gc(verbose = FALSE)
}

# Output 2: Modelos (lista unificada: A + B + final + nombre)
modelo_hetero_obj <- list(
  modelo_A     = modelo_A,
  modelo_B     = modelo_B,
  modelo_final = modelo_final,
  nombre_final = modelo_final_nombre
)
saveRDS(modelo_hetero_obj, PATH_06_MODELO_HETERO)
cat("✅", basename(PATH_06_MODELO_HETERO),
    "— modelo_final =", modelo_final_nombre, "\n")

# Output 3: Contrato
# D-090: los campos de la estimación exacta (estimador, n_estimacion, puntaje, ee_cargas,
# lr_sin_thetaB, orientacion_thetaB, otros_modos) van con nombre estable, uno por modelo
# (A, B): los citan la tesis y el paper.
modelos_AB <- Filter(Negate(is.null), list(A = modelo_A, B = modelo_B))
contrato_06 <- list(
  timestamp = format(Sys.time(), "%Y%m%d_%H%M%S"),
  version   = "06_heterofactor_v3.0 — verosimilitud exacta sobre base_core (D-090)",
  seed      = SEED_GLOBAL,
  media_trimestral_theta       = e06c_media_trimestral_theta,                             # D-113
  celda_estandarizacion_rezago = "cohorte de nacimiento × año de encuesta (D-113)",       # D-113

  inputs = list(
    panel_proxies = basename(PATH_04_PANEL_PROXIES),
    contrato_05   = basename(PATH_CONTRATO_05),
    n_obs_panel   = nrow(panel),
    n_vars_panel  = ncol(panel)
  ),

  config = list(
    estimador           = "exacta",
    RELTOL              = HF_EXACTA_RELTOL,
    MAXIT               = HF_EXACTA_MAXIT,
    GRAD_OBS            = HF_EXACTA_GRAD_OBS,
    REINICIOS           = HF_EXACTA_REINICIOS,
    DIF_MODO            = HF_EXACTA_DIF_MODO,
    CARGA_DOM           = HF_EXACTA_CARGA_DOM,
    CARGA_RESTO         = HF_EXACTA_CARGA_RESTO,
    SIGNOS              = HF_EXACTA_SIGNOS_CANONICA,
    ORIENTACION_PROXY_B = HF_ORIENTACION_PROXY_B,
    SIGMA_HEYWOOD       = HF_EXACTA_SIGMA_HEYWOOD,
    BLAS_HILOS          = BLAS_HILOS,
    fiml                = TRUE,
    base_core_criterio  = "n_cog >= 3 AND n_socio >= 2"
  ),

  proxies          = PROXIES_TODAS,
  factor_structure = FACTOR_STRUCTURE,

  # D-090: la estimación exacta, por modelo
  estimador          = "exacta",
  n_estimacion       = vapply(modelos_AB, function(m) as.integer(m$meta$N_mle), integer(1)),
  puntaje            = "media posterior exacta",
  ee_cargas          = lapply(modelos_AB, function(m) m$ee_cargas),
  hessiana           = lapply(modelos_AB, function(m) m$hessiana),   # direcciones planas de la Hessiana (0 con X de rango completo)
  lr_sin_thetaB      = lapply(modelos_AB, function(m) m$lr_sin_thetaB),
  orientacion_thetaB = lapply(modelos_AB, function(m) m$orientacion_thetaB[c("proxy_referencia", "invertido")]),
  otros_modos        = lapply(modelos_AB, function(m) m$otros_modos),
  arranques          = lapply(modelos_AB, function(m) m$arranques),

  modelos = list(
    A = list(
      nombre       = modelo_A$nombre,
      N_core       = modelo_A$meta$N_core,
      N_mle        = modelo_A$meta$N_mle,
      N_scoring    = modelo_A$meta$N_scoring,
      convergencia = modelo_A$convergencia,
      grad_obs     = modelo_A$optim$grad_obs,
      loglik       = modelo_A$loglik,
      n_params     = n_params_A,
      tiempo_min   = round((t_A$toc - t_A$tic) / 60, 1)
    ),
    B = if (!is.null(modelo_B)) list(
      nombre       = modelo_B$nombre,
      N_core       = modelo_B$meta$N_core,
      N_mle        = modelo_B$meta$N_mle,
      N_scoring    = modelo_B$meta$N_scoring,
      convergencia = modelo_B$convergencia,
      grad_obs     = modelo_B$optim$grad_obs,
      loglik       = modelo_B$loglik,
      n_params     = length(modelo_B$optim$par),
      tiempo_min   = round((t_B$toc - t_B$tic) / 60, 1)
    ) else list(nombre = "no estimado")
  ),

  lr_test = list(
    LR_statistic        = LR_stat,
    df                  = df_diff,
    p_value             = p_value,
    modelo_seleccionado = modelo_final_nombre
  ),

  validaciones = list(
    cor_theta_AB         = cor_AB,
    pct_theta_disponible = pct_theta,
    pct_theta_ocupados   = pct_theta_ocupados,            # D-069: cobertura sobre el universo que consume θ (D-010)
    cobertura_por_condicion = cobertura_por_condicion,    # D-069: la tabla que e08a/b imprimían sin guardar
    # D-046: cor(θ, emparejamiento_selectivo) del modelo exportado (control D-045)
    cor_thetaA_emparejamiento = unname(modelo_export$orientacion[["cor_A_emp"]]),
    cor_thetaB_emparejamiento = unname(modelo_export$orientacion[["cor_B_emp"]]),
    # D-090: el σ_ε más chico de cada modelo (caso Heywood si baja de HF_EXACTA_SIGMA_HEYWOOD)
    sigma_min            = vapply(modelos_AB, function(m) min(m$params$sigma_eps), numeric(1))
  ),

  # Factor loadings for the paper appendix
  loadings = data.frame(
    proxy      = PROXIES_TODAS,
    factor     = c(rep("theta_A", length(FACTOR_STRUCTURE$theta_A)),
                   rep("theta_B", length(FACTOR_STRUCTURE$theta_B))),
    alpha_A_mA = round(modelo_A$params$alpha_A, 3),
    alpha_B_mA = round(modelo_A$params$alpha_B, 3),
    sigma_mA   = round(modelo_A$params$sigma_eps, 3),
    alpha_A_mB = if (!is.null(modelo_B)) round(modelo_B$params$alpha_A, 3) else NA_real_,
    alpha_B_mB = if (!is.null(modelo_B)) round(modelo_B$params$alpha_B, 3) else NA_real_,
    sigma_mB   = if (!is.null(modelo_B)) round(modelo_B$params$sigma_eps, 3) else NA_real_,
    stringsAsFactors = FALSE
  ),

  outputs = list(
    panel_con_theta    = basename(PATH_06_THETA),
    modelo_heterofactor = basename(PATH_06_MODELO_HETERO)
  )
)

saveRDS(contrato_06, PATH_CONTRATO_06)
cat("✅", basename(PATH_CONTRATO_06), "\n")


# 📑 CHECKLIST SCRIPT 06 ####

end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "mins"))

cat("\n═══════════════════════════════════════════════════════\n")
cat("📑 CHECKLIST SCRIPT 06\n")
cat("═══════════════════════════════════════════════════════\n")
cat("   [✅] Verosimilitud exacta sobre base_core entero (D-090)\n")
cat("   [✅] base_core: n_cog ≥", HF_N_MIN_COG, "y n_socio ≥", HF_N_MIN_SOCIO, "\n")
cat("   [✅] Modelo A estimado (", nrow(modelo_A$arranques), "arranques; elegido:", modelo_A$elegido, ")\n")
cat("   [", ifelse(RUN_MODELO_B, "✅", "⏭️"), "] Modelo B estimado (arranca del A, D-060)\n")
cat("   [i] Convergencia A:", modelo_A$convergencia, "| máx|∇|/N", format(modelo_A$optim$grad_obs, digits = 3),
    "(avisos A-CONV-A, A-GRAD-A)\n")
cat("   [i] Convergencia B:", if (!is.null(modelo_B)) paste(modelo_B$convergencia, "| máx|∇|/N",
                                                         format(modelo_B$optim$grad_obs, digits = 3)) else "no estimado",
    "(avisos A-CONV-B, A-GRAD-B)\n")
cat("   [i] LR sin θ_B, A:", round(modelo_A$lr_sin_thetaB$estadistico, 2), "con", modelo_A$lr_sin_thetaB$gl,
    "gl (informe I-LR-SIN-THETAB; aviso A-IDENT-B)\n")
cat("   [i] Cor(θ_A,θ_B):", round(cor_AB, 3), "(aviso A-COR-AB)\n")
cat("   [i] Cobertura θ: panel", pct_theta, "% | ocupados", round(pct_theta_ocupados, 3), "% (aviso A-COB-THETA)\n")
cat("   [✅] 3 outputs guardados\n\n")

cat("   TIEMPOS:\n")
cat("   • Modelo A:", round((t_A$toc - t_A$tic) / 60, 1), "min (",
    paste(sprintf("%s %.1f", names(modelo_A$meta$tiempo_min), modelo_A$meta$tiempo_min), collapse = " | "), ")\n")
cat("   • Modelo B:", if (RUN_MODELO_B && !is.null(modelo_B))
                        paste0(round((t_B$toc - t_B$tic) / 60, 1), " min (",
                               paste(sprintf("%s %.1f", names(modelo_B$meta$tiempo_min), modelo_B$meta$tiempo_min),
                                     collapse = " | "), ")")
                      else "omitido", "\n")
cat("   • TOTAL:   ", round(elapsed, 1), "min\n")
cat("═══════════════════════════════════════════════════════\n\n")

cat("🎯 SIGUIENTE PASO: e06d_diagnostico_theta.R\n")
cat("   Input:  PATH_06_THETA + PATH_06_MODELO_HETERO\n")
cat("   Output: rdos/reportes/e06d_diagnostico_theta.html\n")
cat("   Validación crítica: R² por proxy sobre θ\n")
cat("   (≥3 proxies con R²>10%, ninguna >70%)\n\n")

cat("✅ e06c finalizado:", as.character(end_time), "\n")
cat("═══════════════════════════════════════════════════════\n")

toc()
sink()
