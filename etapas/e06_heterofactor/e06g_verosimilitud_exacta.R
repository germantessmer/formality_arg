# 🌟 e06g_verosimilitud_exacta.R 🌟 ####
# Diagnóstico de la MLE canónica del heterofactor (D-090; hasta D-090, la robustez de D-083) — cap. 6
#
# PREGUNTA: desde D-090 e06c estima el heterofactor por la verosimilitud exacta (forma cerrada,
#   lib/verosimilitud_exacta.R; D-081) sobre base_core entero, sin submuestra y sin cuadratura: la
#   exacta es la canónica y la robustez de D-083 se invierte. ¿El logLik que guarda e06c es el de
#   las matrices que lo producen? ¿Cuánto erraría en esa solución la cuadratura de Gauss-Hermite que
#   se usó hasta D-090? ¿Qué tan preciso es el puntaje (desvío posterior de θ)? ¿Cuánto gana el B
#   sobre el A? Y, en un solo lugar para el cap. 6, lo que e06c ya calculó sobre la estimación.
#
# QUÉ HACE, para el Modelo A y el B de e06c. Un dato, un dueño: lo que e06c ya calcula (arranques,
#   otros modos, errores estándar, LR sin θ_B, Heywood, orientación) no se recalcula: se lee de su
#   modelo y se vuelca al reporte.
#   1. Rearma las matrices de e06c (base_core, X y M) con el texto de sus secciones 4 a 7.3,
#      literal, sin estimar nada. Freno F-FIDELIDAD-EXACTA-{A,B}: la exacta en los parámetros de
#      e06c reproduce su logLik (|Δ| < HF_TOL_LL), con N, niveles geográficos y orden de base_core
#      iguales. En ese punto recalcula el máximo del gradiente por observación (va al contrato; el
#      aviso es A-GRAD de e06c).
#   2. El error de la cuadratura por bloques en la solución canónica: GH con HF_EXACTA_K_SERIE
#      nodos menos la exacta (I-LL-ERROR-{A,B}). Es el error que tendría el número informado si se
#      hubiera calculado con K nodos, no el sesgo de un estimador por cuadratura.
#   3. La precisión del puntaje: el desvío posterior de θ_A y de θ_B en base_core, y el de θ_B con
#      y sin busqueda_formal observada (solo se observa en los desocupados). Verifica que el puntaje
#      recalculado sea el θ que guardó e06c (correlación 1).
#   4. A-LR-EXACTA: 2·(logLik exacta del B − del A), los dos recalculados en el punto 1 (el B anida
#      al A y arranca de su solución, D-060: no puede quedar por debajo).
#   5. Vuelca al reporte, por modelo, lo que trae e06c: arranques, elegido, otros modos, la traza
#      de BFGS, errores estándar de las cargas, LR sin θ_B, orientación, σ mínimo (Heywood) y tiempos.
#   Ya no produce θ ni paneles ni lee e09a/e09b: hasta D-090 hacía la MLE exacta por su cuenta,
#   los paneles de la subcorrida E y la comparación con el restringido de e09a.
#
# INPUTS:
#   rdos/datos/04_panel_con_proxies.rds (PATH_04_PANEL_PROXIES)        — el panel de e06a
#   rdos/modelos/e06c_modelo_heterofactor.rds (PATH_06_MODELO_HETERO)  — modelo_A, modelo_B
# OUTPUTS:
#   rdos/contratos/e06g_contrato_verosimilitud_exacta.rds (PATH_06G_CONTRATO)
#   rdos/reportes/e06g_verosimilitud_exacta.txt (PATH_06G_TXT) — primera línea: resumen
#
# TIEMPO ESTIMADO: ~5-10 minutos (la lectura del panel y la serie de la cuadratura, que con 321
#   nodos recorre 1,48 M filas por tramos; la exacta con su gradiente tarda ~1 s). A medir en la
#   primera corrida.

suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(fastGHQuad)
})


# 🔧 Configuración ---------------------------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "verosimilitud_exacta.R"))

t_inicio_06g <- proc.time()
cat("===================================================================\n")
cat("e06g — DIAGNÓSTICO DE LA MLE CANÓNICA DEL HETEROFACTOR (D-090)\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

hard_stop(MODELO_HETEROFACTOR == "A" && N_TRIMESTRES_TRAINING == 4L,
          "e06g corre en el proceso principal: Modelo A, ventana 4T")
# D-074: los hilos de OpenBLAS cambian el último dígito de los productos de la exacta (X %*% beta y el
# gradiente). Los fija el lanzador (00_lanzar_corrida.ps1 o el de la cadena) y acá se verifican, como en e06c
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)),
          "e06g: OPENBLAS_NUM_THREADS no vale BLAS_HILOS: lanzar con 00_lanzar_corrida.ps1 o con el lanzador de la cadena (D-074)",
          id = "F-ENTORNO", valor = Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"),
          metrica = "OPENBLAS_NUM_THREADS del proceso que corre la etapa", universo = "entorno de cómputo")
# Nada de un intento anterior: si la etapa frena, no queda un contrato viejo que REANUDAR saltee
unlink(c(PATH_06G_CONTRATO, PATH_06G_TXT))

lineas_06g <- character(0)
anotar_06g <- function(...) { m <- paste0(...); cat("   ", m, "\n", sep = ""); lineas_06g <<- c(lineas_06g, m) }
fmt_06g    <- function(x, d = 3) paste(formatC(as.numeric(x), format = "f", digits = d), collapse = " ")

codigo_06g <- c(file.path(RUTA_SCRIPTS, "e06_heterofactor", c("e06c_heterofactor_estimacion.R", "e06g_verosimilitud_exacta.R")),
                file.path(RUTA_PROYECTO, "lib", "verosimilitud_exacta.R"), file.path(RUTA_PROYECTO, "config", "parametros.R"))
md5_codigo_06g <- tools::md5sum(codigo_06g)
names(md5_codigo_06g) <- basename(names(md5_codigo_06g))


# 🪫 1. Modelos de e06c -----------------------------------------------------------

cat("── 1. Modelos de e06c ──────────────────────────────────────────────\n")

hard_stop(file.exists(PATH_06_MODELO_HETERO), "e06g: falta el modelo de e06c (PATH_06_MODELO_HETERO)")
canon_06g <- readRDS(PATH_06_MODELO_HETERO)
m_06g     <- list(A = canon_06g$modelo_A, B = canon_06g$modelo_B)
rm(canon_06g); invisible(gc())
hard_stop(!is.null(m_06g$B), "e06g: el modelo de e06c no tiene el Modelo B")
# D-090: el modelo tiene que ser el de la exacta, con los campos de su estimación (el de antes, de la
# cuadratura sobre la submuestra, no los tiene)
campos_06g <- c("params", "loglik", "optim", "theta_data", "arranques", "elegido", "otros_modos", "ee_cargas",
                "hessiana", "lr_sin_thetaB", "orientacion_thetaB", "orientacion")
hard_stop(all(vapply(m_06g, function(m) identical(m$meta$estimador, "exacta") && all(campos_06g %in% names(m)), logical(1))),
          paste0("e06g: los modelos de e06c no son de la verosimilitud exacta (meta$estimador distinto de \"exacta\" o faltan ",
                 "campos de la estimación): el modelo es anterior a D-090; correr e06c"))


# 🪫 2. Datos de e06c (texto de sus secciones 4 a 7.3, literal) --------------------

cat("── 2. Datos de e06c ────────────────────────────────────────────────\n")

# — e06c, sección 4: crear_dummies_geo(), literal —
crear_dummies_geo <- function(geo_chr, geo_levels, drop_base = TRUE) {
  f <- factor(geo_chr, levels = geo_levels)
  X <- model.matrix(~ f - 1, na.action = na.pass)
  colnames(X) <- paste0("geo_", seq_len(ncol(X)))
  if (drop_base && ncol(X) >= 2) X <- X[, -1, drop = FALSE]
  X
}

# — e06c, secciones 5 y 6: carga e ingeniería de variables, literal salvo los cat(), el contrato de
#   e06b (que e06g no usa) y el nombre de la lista de proxies, que acá sale del modelo de e06c. La
#   línea del panel queda tal cual: el ensayo de equivalencia en modo --humo la reconoce y submuestrea
#   el panel igual que en e06c —
hard_stop(file.exists(PATH_04_PANEL_PROXIES), "e06g: falta 04_panel_con_proxies.rds")
panel <- readRDS(PATH_04_PANEL_PROXIES)
PROXIES_06G  <- m_06g$A$meta$proxies
FACTORES_06G <- m_06g$A$meta$factor_structure
hard_stop(identical(PROXIES_06G, m_06g$B$meta$proxies) && identical(FACTORES_06G, m_06g$B$meta$factor_structure),
          "e06g: el A y el B de e06c no tienen las mismas proxies ni la misma estructura factorial")
proxies_faltantes_06g <- setdiff(PROXIES_06G, names(panel))
hard_stop(length(proxies_faltantes_06g) == 0,
          paste0("e06g: proxies faltantes en el panel: ", paste(proxies_faltantes_06g, collapse = ", ")))
n_panel_06g <- nrow(panel)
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
  mutate(across(all_of(PROXIES_06G), ~ safe_scale(as.numeric(.x))))
rm(panel); invisible(gc())   # e06g no vuelve a usar el panel: ya no arma paneles con θ (D-090)

# — e06c, secciones 7.1 y 7.3 (dentro de estimar_heterofactor_bifactor()), literal salvo los cat(), el
#   informe de NA por proxy y los frenos de tamaño de base_core y de niveles geográficos (F-GEO), que
#   son de e06c: base_core y las matrices de diseño. Sin submuestra (D-090, 7.2): X y M son base_core
#   entero, la muestra de la MLE y la del puntaje —
matrices_06g <- function(datos, proxies, factor_structure, covars, geo_var) {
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

  geo_levels <- sort(unique(base_core[[geo_var]]))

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

  list(X = X, M = M, claves = base_core[, c("id_individuo_hist", "periodo_id")], geo_levels = geo_levels)
}

carga_A_06g <- PROXIES_06G %in% FACTORES_06G$theta_A
carga_B_06g <- PROXIES_06G %in% FACTORES_06G$theta_B
hard_stop(all(xor(carga_A_06g, carga_B_06g)),
          "e06g: cada proxy tiene que cargar en un solo factor; si no, la exacta no se separa en bloques")
n_M_06g <- length(PROXIES_06G); nA_06g <- sum(carga_A_06g); nB_06g <- sum(carga_B_06g)
cat(sprintf("   panel de e06a: %s filas | %d proxies (%d de θ_A, %d de θ_B)\n",
            miles(n_panel_06g), n_M_06g, nA_06g, nB_06g))

# La cuadratura por bloques por tramos de filas. ll_gh_bloques() arma una matriz N × K por bloque: con
# N = 1,48 M y K = 321 son 3,8 GB. La verosimilitud es una suma por filas, así que la suma de los tramos
# es la misma cuenta salvo el orden de la suma (fijo, determinista). e06g_filas_tramo es solo una
# partición de la memoria, no un metaparámetro de la estimación: no cambia ningún resultado más allá
# del redondeo, y por eso no vive en §12 (va al contrato para dejar constancia).
e06g_filas_tramo <- 1e5
ll_gh_tramos_06g <- function(par, X, M, carga_A, carga_B, K) {
  tramos <- split(seq_len(nrow(X)), ceiling(seq_len(nrow(X)) / e06g_filas_tramo))
  sum(vapply(tramos, function(i) ll_gh_bloques(par, X[i, , drop = FALSE], M[i, , drop = FALSE], carga_A, carga_B, K),
             numeric(1)))
}

# El desvío posterior de θ en un grupo de filas: media, rango y 1 − la varianza posterior media (con
# θ ~ N(0, 1), la parte de la varianza de θ que recoge el puntaje: la confiabilidad bajo el modelo)
resumir_sd_06g <- function(theta, grupo, sd, sel) {
  n <- sum(sel)
  data.frame(theta = theta, grupo = grupo, n = n,
             sd_media      = if (n) mean(sd[sel]) else NA_real_,
             sd_min        = if (n) min(sd[sel])  else NA_real_,
             sd_max        = if (n) max(sd[sel])  else NA_real_,
             confiabilidad = if (n) 1 - mean(sd[sel]^2) else NA_real_,
             stringsAsFactors = FALSE)
}

# Lo que e06c ya calculó sobre la estimación, al reporte (un dato, un dueño: no se recalcula)
volcar_e06c_06g <- function(m) {
  anotar_06g(sprintf("De e06c (se lee de su modelo, no se recalcula): logLik %.4f | base_core %s filas, MLE %s, puntaje %s",
                     m$loglik, miles(m$meta$N_core), miles(m$meta$N_mle), miles(m$meta$N_scoring)))
  a <- m$arranques
  anotar_06g(sprintf("   Arranques (%d), BFGS con gradiente analítico y reinicios hasta máx|∇|/N < %.0e:", nrow(a), HF_EXACTA_GRAD_OBS))
  for (i in seq_len(nrow(a)))
    anotar_06g(sprintf("     %-48s logLik %.4f (%+.4f del elegido) | convergencia %d | máx|∇|/N %.2e | reinicios %d | %d/%d eval.",
                       a$arranque[i], a$loglik[i], a$dif_mejor[i], as.integer(a$convergencia[i]), a$grad_obs[i],
                       as.integer(a$reinicios[i]), as.integer(a$n_fn[i]), as.integer(a$n_gr[i])))
  om <- m$otros_modos
  anotar_06g("   Elegido: ", m$elegido, " | otros modos (convergidos, más de ", HF_EXACTA_DIF_MODO, " de logLik por debajo): ",
             if (NROW(om)) paste(sprintf("%s (%+.2f)", om$arranque, om$dif_ll), collapse = "; ") else "ninguno")
  tr <- m$optim$traza
  if (!is.null(tr)) {
    anotar_06g("   BFGS del elegido (cada reinicio parte de donde paró el anterior):")
    for (i in seq_len(nrow(tr)))
      anotar_06g(sprintf("     %-11s logLik %.4f | máx|∇|/N %.2e | %d/%d eval. acumuladas",
                         if (tr$bfgs[i] == 0) "primero" else paste("reinicio", tr$bfgs[i]), tr$loglik[i], tr$grad_obs[i],
                         as.integer(tr$n_fn[i]), as.integer(tr$n_gr[i])))
  }
  ec <- m$ee_cargas
  hs <- m$hessiana
  anotar_06g(sprintf("   Cargas y σ_ε con sus errores estándar (inversa generalizada de la Hessiana numérica del gradiente analítico; %d direcciones planas de %d parámetros%s):",
                     as.integer(hs$direcciones_planas), as.integer(hs$n_parametros),
                     if (!isTRUE(hs$es_maximo)) "; e06c informa que el punto NO es un máximo" else ""))
  if (all(is.na(ec$ee))) anotar_06g("     (sin errores estándar: ninguna carga quedó fuera de las direcciones planas, o el punto no es un máximo)")
  for (i in seq_len(nrow(ec)))
    anotar_06g(sprintf("     %-26s %-7s carga %7.3f (ee %.3f, t %6.1f) | σ_ε %.3f (ee %.3f)",
                       ec$proxy[i], ec$factor[i], ec$carga[i], ec$ee[i], ec$t[i], ec$sigma[i], ec$ee_sigma[i]))
  anotar_06g(sprintf("   Mín |t| de las cargas de θ_B: %.2f (aviso A-IDENT-B de e06c: ≥ %g)",
                     min(abs(ec$t[ec$factor == "theta_B"])), DIAG_T_CARGA_B_MIN))
  lr <- m$lr_sin_thetaB
  anotar_06g(sprintf("   LR sin θ_B (cargas en cero, resto en su óptimo): 2·Δ = %.2f con %d gl (p = %.3g) | logLik con θ_B %.4f, sin θ_B %.4f",
                     lr$estadistico, as.integer(lr$gl), lr$p_valor, lr$ll_con, lr$ll_sin))
  ori <- m$orientacion_thetaB
  anotar_06g(sprintf("   Orientación: θ_B con la carga de %s ≥ 0%s, |Δ logLik| con el bloque invertido %.2e (F-ORIENTACION-B) | cor(θ_A, emparejamiento) %.3f, cor(θ_B, emparejamiento) %.3f (F-ORIENTACION-A)",
                     ori$proxy_referencia, if (isTRUE(ori$invertido)) " (e06c invirtió el bloque)" else "", ori$dif_ll,
                     m$orientacion[["cor_A_emp"]], m$orientacion[["cor_B_emp"]]))
  s <- m$params$sigma_eps; i_min <- which.min(s)
  anotar_06g(sprintf("   σ_ε mínimo: %.4f (%s)%s", s[i_min], m$meta$proxies[i_min],
                     if (s[i_min] < HF_EXACTA_SIGMA_HEYWOOD)
                       sprintf(": caso Heywood, por debajo de %g (aviso A-HEYWOOD; la proxy define sola su factor)", HF_EXACTA_SIGMA_HEYWOOD)
                     else sprintf(", sin caso Heywood (umbral %g)", HF_EXACTA_SIGMA_HEYWOOD)))
  tm <- m$meta$tiempo_min
  if (length(tm)) anotar_06g("   Tiempos de e06c (min): ", paste(sprintf("%s %.1f", names(tm), tm), collapse = " | "))
}


# 🪫 3. Modelos A y B: fidelidad, cuadratura y puntaje ------------------------------

res_06g   <- list()
n_par_06g <- c(A = NA_integer_, B = NA_integer_)
for (mod in c("A", "B")) {
  cat(sprintf("\n── 3. Modelo %s ─────────────────────────────────────────────────────\n", mod))
  m <- m_06g[[mod]]
  universo_06g <- paste0("Modelo ", mod, ", base_core")
  anotar_06g("")
  anotar_06g("── Modelo ", mod, " (", m$nombre, ") ──")
  volcar_e06c_06g(m)
  anotar_06g("Diagnóstico de e06g:")
  t1 <- Sys.time()
  mx <- matrices_06g(datos_model, PROXIES_06G, FACTORES_06G, m$covariables, m$meta$geo_var)
  X <- mx$X; M <- mx$M; N <- nrow(X)

  # 1. Fidelidad: la exacta en los parámetros de e06c reproduce su logLik sobre las matrices rearmadas.
  #    armar_par() ordena las filas de beta_m por las columnas de X; si no son las mismas covariables
  #    el freno sale sin logLik (valor NA) en lugar de un error de lib/
  cols_ok <- !is.null(rownames(m$params$beta_m)) && setequal(rownames(m$params$beta_m), colnames(X))
  par <- if (cols_ok) armar_par(m$params, carga_A_06g, carga_B_06g, colnames(X)) else NULL
  ex  <- if (cols_ok) ll_exacta(par, X, M, carga_A_06g, carga_B_06g, gradiente = TRUE) else list(ll = NA_real_, gr = NA_real_)
  d_ll <- abs(ex$ll - m$loglik)
  fiel <- cols_ok && isTRUE(d_ll < HF_TOL_LL) && isTRUE(N == m$meta$N_core) && isTRUE(N == m$meta$N_mle) &&
    identical(colnames(M), PROXIES_06G) && identical(mx$geo_levels, m$meta$geo_levels) &&
    identical(as.character(mx$claves$id_individuo_hist), as.character(m$theta_data$id_individuo_hist)) &&
    identical(as.character(mx$claves$periodo_id), as.character(m$theta_data$periodo_id))
  hard_stop(fiel, paste0("e06g, Modelo ", mod, ": las matrices rearmadas no son las de e06c (logLik exacta, covariables, ",
                         "tamaños, niveles geográficos u orden de base_core)"),
            id = paste0("F-FIDELIDAD-EXACTA-", mod), valor = d_ll, umbral = HF_TOL_LL,
            metrica = "|ll exacta en los parámetros de e06c − ll de e06c|, con N = N_core = N_mle, niveles y orden de base_core iguales",
            universo = universo_06g, n = N)
  ll_ex    <- ex$ll
  grad_obs <- max(abs(ex$gr)) / N   # el máximo del gradiente por observación en la solución (el aviso es A-GRAD de e06c)
  n_par_06g[[mod]] <- length(par)
  anotar_06g(sprintf("1. Fidelidad: exacta en los parámetros de e06c contra su logLik |Δ| %.2e (tolerancia %.0e) | base_core %s filas = N de la MLE | %d parámetros (%.1f min)",
                     d_ll, HF_TOL_LL, miles(N), length(par), as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  anotar_06g(sprintf("   Gradiente en la solución: máx|∇|/N %.2e (e06c: %.2e; aviso A-GRAD-%s: ≤ %.0e)",
                     grad_obs, m$optim$grad_obs, mod, HF_EXACTA_GRAD_OBS))

  # 2. Error de la cuadratura por bloques en la solución canónica, por tramos de filas
  t2 <- Sys.time()
  er <- vapply(HF_EXACTA_K_SERIE, function(k) ll_gh_tramos_06g(par, X, M, carga_A_06g, carga_B_06g, k) - ll_ex, numeric(1))
  anotar_06g(sprintf("2. Cuadratura por bloques en la solución canónica, GH − exacta con %s nodos: %s (tramos de %s filas; %.1f min)",
                     paste(HF_EXACTA_K_SERIE, collapse = "/"), paste(sprintf("%+.4g", er), collapse = " | "),
                     miles(e06g_filas_tramo), as.numeric(difftime(Sys.time(), t2, units = "mins"))))
  informe(paste0("I-LL-ERROR-", mod), er,
          paste0("logLik GH por bloques − exacta en la solución canónica, con K = ", paste(HF_EXACTA_K_SERIE, collapse = "/"), " nodos"),
          universo_06g, n = N)

  # 3. Precisión del puntaje: el desvío posterior exacto. La búsqueda formal solo se observa en los
  #    desocupados: sin ella, θ_B descansa en dos proxies
  pt <- puntaje_exacto(par, X, M, carga_A_06g, carga_B_06g)
  tabla_sd <- rbind(resumir_sd_06g("theta_A", "base_core", pt$sd_A, rep(TRUE, N)),
                    resumir_sd_06g("theta_B", "base_core", pt$sd_B, rep(TRUE, N)))
  if ("busqueda_formal" %in% FACTORES_06G$theta_B) {
    o_bf <- !is.na(M[, "busqueda_formal"])
    tabla_sd <- rbind(tabla_sd,
                      resumir_sd_06g("theta_B", "con busqueda_formal observada", pt$sd_B, o_bf),
                      resumir_sd_06g("theta_B", "sin busqueda_formal", pt$sd_B, !o_bf))
  }
  rownames(tabla_sd) <- NULL
  anotar_06g("3. Puntaje exacto (media posterior): desvío posterior de θ")
  for (i in seq_len(nrow(tabla_sd)))
    anotar_06g(sprintf("   %-7s %-30s n %11s | desvío posterior medio %.4f (rango %.4f a %.4f) | 1 − varianza posterior media %.4f",
                       tabla_sd$theta[i], tabla_sd$grupo[i], miles(tabla_sd$n[i]), tabla_sd$sd_media[i],
                       tabla_sd$sd_min[i], tabla_sd$sd_max[i], tabla_sd$confiabilidad[i]))
  # Verificación: el puntaje recalculado es el θ de e06c (los mismos parámetros, la misma cuenta)
  cor_pt <- c(theta_A = cor(m$theta_data$theta_A, pt$theta_A, use = "complete.obs"),
              theta_B = cor(m$theta_data$theta_B, pt$theta_B, use = "complete.obs"))
  dif_pt <- c(theta_A = max(abs(m$theta_data$theta_A - pt$theta_A)), theta_B = max(abs(m$theta_data$theta_B - pt$theta_B)))
  alerta_pt <- !isTRUE(all(abs(cor_pt - 1) <= HF_TOL_LL))
  anotar_06g(sprintf("   Puntaje recalculado contra el θ de e06c: cor θ_A %.12f, θ_B %.12f | máx |Δ| θ_A %.2e, θ_B %.2e%s",
                     cor_pt[["theta_A"]], cor_pt[["theta_B"]], dif_pt[["theta_A"]], dif_pt[["theta_B"]],
                     if (alerta_pt) sprintf(" | ALERTA: |cor − 1| > %.0e: el puntaje recalculado no es el de e06c", HF_TOL_LL) else ""))

  res_06g[[mod]] <- list(
    nombre           = m$nombre,
    n                = N,
    ll_exacta        = ll_ex,
    fidelidad_dif_ll = d_ll,
    grad_obs         = grad_obs,
    error_ll_serie   = data.frame(k_nodos = HF_EXACTA_K_SERIE, gh_menos_exacta = er),
    sd_posterior     = tabla_sd
  )
  rm(m, mx, X, M, par, ex, pt, er, tabla_sd); invisible(gc())
}
rm(datos_model); invisible(gc())


# 🪫 4. B contra A ----------------------------------------------------------------------

cat("\n── 4. B contra A ───────────────────────────────────────────────────\n")

lr_06g    <- 2 * (res_06g$B$ll_exacta - res_06g$A$ll_exacta)
gl_lr_06g <- unname(n_par_06g[["B"]] - n_par_06g[["A"]])
anotar_06g("")
anotar_06g(sprintf("Diferencia de verosimilitud exacta B − A en la solución canónica: 2·Δ = %.4f (gl %d; e06c: %.4f) | base_core A %s, B %s filas",
                   lr_06g, gl_lr_06g, 2 * (m_06g$B$loglik - m_06g$A$loglik), miles(res_06g$A$n), miles(res_06g$B$n)))
control("A-LR-EXACTA", lr_06g, -2 * HF_TOL_LL, ">=", "2·(logLik exacta del B − del A) en la solución canónica (el B anida al A)",
        "base_core", n = res_06g$A$n)


# 🪫 5. Contrato y reporte --------------------------------------------------------------

linea1_06g <- sprintf(paste0("e06g (D-090): fidelidad |Δ logLik| A %.1e, B %.1e | GH %d nodos − exacta: A %+.4g, B %+.4g | ",
                             "máx|∇|/N: A %.1e, B %.1e | 2·Δ B − A %.2f (gl %d)"),
                      res_06g$A$fidelidad_dif_ll, res_06g$B$fidelidad_dif_ll, HF_EXACTA_K_SERIE[1],
                      res_06g$A$error_ll_serie$gh_menos_exacta[1], res_06g$B$error_ll_serie$gh_menos_exacta[1],
                      res_06g$A$grad_obs, res_06g$B$grad_obs, lr_06g, gl_lr_06g)
contrato_06g <- list(
  script        = "e06g_verosimilitud_exacta.R",
  fecha         = Sys.time(),
  primera_linea = linea1_06g,
  # el md5 del código va al reporte y no al contrato: comparar_objetos() lo marcaría en cada edición;
  # las duraciones tampoco (dos corridas iguales darían DIFF): van solo al reporte
  parametros    = list(k_serie = HF_EXACTA_K_SERIE, tol_ll = HF_TOL_LL, filas_tramo = e06g_filas_tramo),
  modelos       = res_06g,
  lr_exacta     = list(dos_delta = lr_06g, gl = gl_lr_06g, ll_A = res_06g$A$ll_exacta, ll_B = res_06g$B$ll_exacta)
)
saveRDS(contrato_06g, PATH_06G_CONTRATO)
writeLines(c(linea1_06g, "", "e06g — Diagnóstico de la MLE canónica del heterofactor (D-090)",
             sprintf("Fecha: %s | código: %s", format(Sys.time(), "%Y-%m-%d %H:%M"),
                     paste(sprintf("%s %s", names(md5_codigo_06g), substr(md5_codigo_06g, 1, 8)), collapse = ", ")),
             lineas_06g), PATH_06G_TXT)
cat(sprintf("\n   [✅] %s\n   [✅] %s\n", PATH_06G_CONTRATO, PATH_06G_TXT))
cat(sprintf("\n✅ e06g completado en %.1f min\n", (proc.time() - t_inicio_06g)[["elapsed"]] / 60))
