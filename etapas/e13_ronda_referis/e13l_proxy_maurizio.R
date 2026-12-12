# 🌟 e13l_proxy_maurizio.R 🌟 ####
# La serie de formalidad de los independientes contra el proxy histórico de Maurizio y Monsalvo (2021)
# (pedido de Germán del 7/12/2026: «el broche» del paper; corte del Box 1)
#
# OBJETIVO: para los independientes (patrones, cuentapropistas y familiares sin remuneración) del universo de
#   la serie publicada (ocupados de e11a), por trimestre de 4T2016 a 4T2025:
#   (a) la tasa de formalidad de la serie publicada (regla A: híbrida del panel GLM, = e13d) y la del proxy de
#       Maurizio y Monsalvo (2021, UNU-WIDER WP 2021/19, Box 1), por categoría y para los tres juntos;
#   (b) su brecha en el histórico (con y sin pandemia) y en el rediseño, y la correlación de niveles y de
#       cambios trimestrales;
#   (c) en los trimestres con formalidad observada, el proxy y el modelo (clase calibrada, p ≥ τ de la regla
#       vigente) contra lo observado: brecha agregada por trimestre y clasificación individual (matriz de
#       confusión ponderada), en la ventana, fuera de ella y en los nueve juntos; para el modelo, además, la
#       media de la probabilidad predicha (prob_media), que separa el sesgo del modelo del que agrega el umbral
#       (pedido de Paper 26, D-124, 11/12/2026);
#   (d) el salto de cada serie en la entrada al rediseño: el proxy no usa la pregunta de formalidad, así que
#       su salto mide cuánto cambia la composición de los independientes de 3T2023 a 4T2023.
#   Sin veredicto: informa.
#
# PROXY (Box 1; constantes E13L_* de config/parametros.R):
#   Patrón          formal si el establecimiento tiene más de cinco personas (cantidad_empleados, PP04C; si
#                   no sabe, rango_empleados, PP04C99); informal hasta cinco; sin dato de tamaño, sin clasificar.
#   Cuenta propia   formal si es profesional (nivel_educ_obtenido = universitario completo); informal si no;
#                   sin dato de nivel, sin clasificar.
#   Familiar        informal.
#   Las tasas del proxy van sobre los clasificados; los sin clasificar se informan por trimestre.
#
# INPUTS:  PATH_08_PANEL_GLM (e08b) · PATH_02_PANEL_TAX (e05c) · PATH_SERIE_ESTIMADA (e11a) ·
#          PATH_E13D_CONTRATO (e13d, F-13L-SERIE) · RUTA_BASES (capa 2: E13L_VARS_CAPA2 y la clave)
# OUTPUTS: PATH_E13L_CONTRATO · PATH_E13L_TXT
# FRENOS:  F-13L-REGLA (regla A), F-13L-CAPA2 (cada independiente tiene su fila en la capa 2, con la misma
#          categoría), F-13L-SERIE (la serie por categoría = e13d dentro de TOL_13L_FIDELIDAD), F-13L-MODELO
#          (el modelo tiene clase en todos los observados que entran en (c)).
# TIEMPO ESTIMADO: ~3 minutos; pico de RAM ~2 GB (panel 08 GLM con pocas columnas y la capa 2 de a un trimestre).

suppressPackageStartupMessages(library(here))
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "regla_hibrida.R"))   # bloque_predicho(), HIBRIDA_TIPO_OBSERVADO

t_inicio <- proc.time()
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "| salidas en", RUTA_OUTPUTS, "\n")

# 🚦 0. Entrada --------------------------------------------------------------------------------------
hard_stop(identical(REGLA_NIVEL, "A"), paste0("e13l: la serie publicada es la de la regla A; REGLA_NIVEL = \"", REGLA_NIVEL, "\""),
          id = "F-13L-REGLA", valor = as.numeric(identical(REGLA_NIVEL, "A")), umbral = 1,
          metrica = "regla vigente del bloque (REGLA_NIVEL == A)", universo = "configuración de la corrida")
for (e13l_k in c("E13L_CATEGORIAS", "E13L_TAMANO_CHICO", "E13L_TAMANO_GRANDE", "E13L_RANGO_CHICO", "E13L_RANGO_GRANDE",
                 "E13L_NIVEL_PROFESIONAL", "E13L_VARS_CAPA2", "TOL_13L_FIDELIDAD", "PATH_E13D_CONTRATO",
                 "PATH_E13L_CONTRATO", "PATH_E13L_TXT", "TRIMESTRES_PANDEMIA", "NIVELES_CF_OBSERVADA"))
  hard_stop(exists(e13l_k, inherits = TRUE), paste0("e13l: falta ", e13l_k, " en config/parametros.R"))
rm(e13l_k)
e13l_insumos <- c(panel_08 = PATH_08_PANEL_GLM, panel_02 = PATH_02_PANEL_TAX, e11a = PATH_SERIE_ESTIMADA,
                  e13d = PATH_E13D_CONTRATO)
hard_stop(all(file.exists(e13l_insumos)), paste("e13l: faltan insumos:",
                                                paste(basename(e13l_insumos[!file.exists(e13l_insumos)]), collapse = ", ")))
ID_VAR      <- "id_individuo_hist"   # como e08b, e13a y e13d
E13L_HIST   <- TRIMESTRES_PANEL[TRIMESTRES_PANEL < PRIMER_TRIMESTRE_REDISENO]
E13L_REDIS  <- TRIMESTRES_OBSERVADOS
E13L_ULT_HIST <- max(E13L_HIST)
E13L_GRUPOS <- c("Independientes", E13L_CATEGORIAS)
E13L_FUENTE <- "Maurizio, R. y Monsalvo, A. P. (2021). Informality, labour transitions, and the livelihoods of workers in Latin America. UNU-WIDER Working Paper 2021/19, Box 1"

e13l_wm <- function(x, w) if (length(x) && any(!is.na(x))) 100 * weighted.mean(x[!is.na(x)], w[!is.na(x)]) else NA_real_

# 📥 1. Universo: ocupados de e11a en el panel 08 GLM -------------------------------------------------
cat("\n── 1. Universo (e11a) y panel 08 GLM ──\n")
s11 <- readRDS(PATH_SERIE_ESTIMADA)
s11 <- as.data.frame(s11)[s11$condicion_actividad %in% "Ocupado" & s11$periodo_id %in% TRIMESTRES_PANEL,
                          c(ID_VAR, "periodo_id")]
k11 <- paste(s11[[ID_VAR]], s11$periodo_id); rm(s11); invisible(gc(verbose = FALSE))

pn <- readRDS(PATH_08_PANEL_GLM)
e13l_cols <- c(ID_VAR, "periodo_id", "tipo_estimacion_pea", "formalidad_valida", "pondera", "categoria_ocupacional",
               COL_PROB, COL_CLASE_CAL, COL_HIBRIDA)
hard_stop(all(e13l_cols %in% names(pn)), paste("e13l: al panel 08 GLM le faltan", paste(setdiff(e13l_cols, names(pn)), collapse = ", ")))
pn <- as.data.frame(pn)[, e13l_cols]
invisible(gc(verbose = FALSE))
names(pn)[match(c(COL_PROB, COL_CLASE_CAL, COL_HIBRIDA), names(pn))] <- c("p", "clase_cal", "hib_A")
for (e13l_c in c("tipo_estimacion_pea", "formalidad_valida", "categoria_ocupacional", "clase_cal", "hib_A"))
  pn[[e13l_c]] <- as.character(pn[[e13l_c]])
kpn <- paste(pn[[ID_VAR]], pn$periodo_id)
hard_stop(anyDuplicated(kpn) == 0, "e13l: panel 08 GLM con claves duplicadas")
j11 <- match(k11, kpn)
hard_stop(!anyNA(j11), sprintf("e13l: %d ocupados de e11a sin fila en el panel 08 GLM", sum(is.na(j11))))
pn <- pn[j11, ]; kpn <- kpn[j11]
rm(k11, j11); invisible(gc(verbose = FALSE))
cat("  Ocupados de e11a:", format(nrow(pn), big.mark = ".", decimal.mark = ","), "\n")

# Bloque (condicion_formalidad del panel 02) y lo observado
p2 <- readRDS(PATH_02_PANEL_TAX)[, c(ID_VAR, "periodo_id", "condicion_formalidad")]
pn$cf <- as.character(p2$condicion_formalidad)[match(kpn, paste(p2[[ID_VAR]], p2$periodo_id))]
rm(p2); invisible(gc(verbose = FALSE))
pn$bloque <- bloque_predicho(pn$cf)
pn$obs <- pn$tipo_estimacion_pea %in% HIBRIDA_TIPO_OBSERVADO
pn$y   <- ifelse(pn$obs, as.integer(pn$formalidad_valida == "Formal oficial"), NA_integer_)

# Independientes
ind <- pn[pn$categoria_ocupacional %in% E13L_CATEGORIAS, ]
k_ind <- kpn[pn$categoria_ocupacional %in% E13L_CATEGORIAS]
rm(pn, kpn); invisible(gc(verbose = FALSE))
cat("  Independientes:", format(nrow(ind), big.mark = ".", decimal.mark = ","), "| en el bloque:",
    format(sum(ind$bloque), big.mark = ".", decimal.mark = ","), "\n")

# 📥 2. Capa 2: tamaño, nivel educativo y tipo de empresa ---------------------------------------------
cat("\n── 2. Capa 2 ──\n")
e13l_arch <- file.path(RUTA_BASES, paste0("EPH", periodo_a_anio(TRIMESTRES_PANEL), "_T", periodo_a_trim(TRIMESTRES_PANEL), ".RData"))
hard_stop(all(file.exists(e13l_arch)), paste("e13l: faltan bases de la capa 2:",
                                             paste(basename(e13l_arch[!file.exists(e13l_arch)]), collapse = ", ")))
c2 <- do.call(rbind, lapply(e13l_arch, function(f) {
  e <- new.env(); load(f, envir = e); d <- e$datos; names(d) <- tolower(names(d))
  hard_stop(all(c("codusu", "nro_hogar", "componente", "anio", "trimestre", "categoria_ocupacional", E13L_VARS_CAPA2) %in% names(d)),
            paste("e13l: a", basename(f), "le faltan variables del proxy"), id = "F-13L-CAPA2")
  out <- data.frame(
    clave = paste(paste(zap_chr(d$codusu), as.integer(zap_num(d$nro_hogar)), as.integer(zap_num(d$componente)), sep = "_"),
                  paste0(as.integer(zap_num(d$anio)), "_T", as.integer(zap_num(d$trimestre)))),
    categoria_c2 = as.character(d$categoria_ocupacional), stringsAsFactors = FALSE)
  for (v in E13L_VARS_CAPA2) out[[v]] <- as.character(d[[v]])
  out[out$categoria_c2 %in% E13L_CATEGORIAS, ]
}))
invisible(gc(verbose = FALSE))
hard_stop(anyDuplicated(c2$clave) == 0, "e13l: capa 2 con claves duplicadas entre los independientes", id = "F-13L-CAPA2")
jc <- match(k_ind, c2$clave)
e13l_sin_c2 <- sum(is.na(jc)) + sum(!is.na(jc) & c2$categoria_c2[jc] != ind$categoria_ocupacional)
hard_stop(e13l_sin_c2 == 0L, sprintf("e13l: %d independientes sin fila en la capa 2 o con otra categoría", e13l_sin_c2),
          id = "F-13L-CAPA2", valor = e13l_sin_c2, umbral = 0,
          metrica = "independientes de e11a sin fila en la capa 2 o con categoria_ocupacional distinta",
          universo = "independientes de e11a", n = nrow(ind))
for (v in E13L_VARS_CAPA2) ind[[v]] <- c2[[v]][jc]
rm(c2, jc, k_ind); invisible(gc(verbose = FALSE))

# 🏷️ 3. El proxy (Box 1) ------------------------------------------------------------------------------
ind$tamano <- ifelse(ind$cantidad_empleados %in% E13L_TAMANO_CHICO, "hasta_5",
              ifelse(ind$cantidad_empleados %in% E13L_TAMANO_GRANDE, "mas_de_5",
              ifelse(ind$rango_empleados %in% E13L_RANGO_CHICO, "hasta_5",
              ifelse(ind$rango_empleados %in% E13L_RANGO_GRANDE, "mas_de_5", NA_character_))))
ind$profesional <- ifelse(is.na(ind$nivel_educ_obtenido) | ind$nivel_educ_obtenido %in% c("Ns/Nr", "No corresponde"), NA,
                          ind$nivel_educ_obtenido == E13L_NIVEL_PROFESIONAL)
ind$proxy <- ifelse(ind$categoria_ocupacional == "Familiar", 0L,
             ifelse(ind$categoria_ocupacional == "Patrón", as.integer(ind$tamano == "mas_de_5"),
                    as.integer(ind$profesional)))
ind$serie <- ifelse(is.na(ind$hib_A), NA_integer_, as.integer(ind$hib_A == "Formal"))
ind$modelo <- ifelse(is.na(ind$clase_cal), NA_integer_, as.integer(ind$clase_cal == "Formal"))
cat("  Sin clasificar por el proxy:", sum(is.na(ind$proxy)), "de", nrow(ind), "\n")

# 📈 4. Series por trimestre y grupo ------------------------------------------------------------------
cat("\n── 4. Series ──\n")
en_grupo <- function(g) if (g == "Independientes") rep(TRUE, nrow(ind)) else ind$categoria_ocupacional == g
serie <- do.call(rbind, lapply(E13L_GRUPOS, function(g) do.call(rbind, lapply(TRIMESTRES_PANEL, function(t) {
  m <- en_grupo(g) & ind$periodo_id == t
  data.frame(grupo = g, periodo_id = t, n = sum(m & !is.na(ind$serie)), n_proxy = sum(m & !is.na(ind$proxy)),
             pct_sin_proxy = 100 * sum(ind$pondera[m & is.na(ind$proxy)]) / sum(ind$pondera[m]),
             serie = e13l_wm(ind$serie[m], ind$pondera[m]), proxy = e13l_wm(ind$proxy[m], ind$pondera[m]),
             observada = if (t %in% E13L_REDIS) e13l_wm(ind$y[m & ind$obs], ind$pondera[m & ind$obs]) else NA_real_,
             tramo = if (t %in% E13L_REDIS) "rediseno" else "historico", pandemia = t %in% TRIMESTRES_PANDEMIA,
             stringsAsFactors = FALSE)
}))))
serie$brecha_pp <- serie$proxy - serie$serie

# Fidelidad: la serie por categoría es la de e13d
c13d <- readRDS(PATH_E13D_CONTRATO)
spc  <- as.data.frame(c13d$serie_por_categoria)
mm   <- merge(serie[serie$grupo %in% E13L_CATEGORIAS, c("grupo", "periodo_id", "n", "serie")],
              spc[, c("categoria", "periodo_id", "n", "A")], by.x = c("grupo", "periodo_id"), by.y = c("categoria", "periodo_id"))
e13l_dif <- if (nrow(mm) == length(E13L_CATEGORIAS) * length(TRIMESTRES_PANEL)) max(abs(mm$serie - mm$A), abs(mm$n.x - mm$n.y)) else Inf
hard_stop(e13l_dif <= TOL_13L_FIDELIDAD, sprintf("e13l: la serie por categoría no reproduce la de e13d (máx. %.3g)", e13l_dif),
          id = "F-13L-SERIE", valor = e13l_dif, umbral = TOL_13L_FIDELIDAD,
          metrica = "máx. |serie por categoría − e13d$serie_por_categoria$A| y de los n (pp)", universo = "independientes de e11a",
          n = nrow(mm))
rm(c13d, spc, mm)

# Resumen: brechas y correlaciones
resumir <- function(s) {
  d <- diff(s$serie); dp <- diff(s$proxy)
  # cambios entre trimestres contiguos, sin los que tocan la pandemia
  par_ok <- diff(indice_de_trimestre(s$periodo_id)) == 1L & !(s$pandemia[-1] | s$pandemia[-nrow(s)])
  cor_seg <- function(a, b) if (length(a) > 2 && sd(a) > 0 && sd(b) > 0) cor(a, b) else NA_real_
  data.frame(n_trim = nrow(s), media_serie = mean(s$serie), media_proxy = mean(s$proxy),
             brecha_media = mean(s$brecha_pp), brecha_abs_media = mean(abs(s$brecha_pp)),
             brecha_min = min(s$brecha_pp), brecha_max = max(s$brecha_pp),
             cor_niveles = cor_seg(s$serie, s$proxy), n_cambios = sum(par_ok),
             cor_cambios = cor_seg(d[par_ok], dp[par_ok]),
             pct_sin_proxy_medio = mean(s$pct_sin_proxy))
}
tramos <- list(historico_con_pandemia = E13L_HIST, historico_sin_pandemia = setdiff(E13L_HIST, TRIMESTRES_PANDEMIA),
               rediseno = E13L_REDIS, todos = TRIMESTRES_PANEL)
resumen <- do.call(rbind, lapply(E13L_GRUPOS, function(g) do.call(rbind, lapply(names(tramos), function(tr) {
  s <- serie[serie$grupo == g & serie$periodo_id %in% tramos[[tr]], ]
  s <- s[order(s$periodo_id), ]
  cbind(data.frame(grupo = g, tramo = tr, stringsAsFactors = FALSE), resumir(s))
}))))

# Salto en la entrada al rediseño
salto <- do.call(rbind, lapply(E13L_GRUPOS, function(g) {
  a <- serie[serie$grupo == g & serie$periodo_id == E13L_ULT_HIST, ]; b <- serie[serie$grupo == g & serie$periodo_id == PRIMER_TRIMESTRE_REDISENO, ]
  data.frame(grupo = g, salto_serie = b$serie - a$serie, salto_proxy = b$proxy - a$proxy, n_entrada = b$n,
             stringsAsFactors = FALSE)
}))

# 🎯 5. Proxy y modelo contra lo observado ---------------------------------------------------------------
cat("\n── 5. Contra lo observado ──\n")
ob <- ind[ind$obs & ind$periodo_id %in% E13L_REDIS, ]
hard_stop(!anyNA(ob$y), "e13l: observados sin formalidad_valida")
hard_stop(!anyNA(ob$p), "e13l: observados sin probabilidad predicha del modelo")
hard_stop(!anyNA(ob$modelo), sprintf("e13l: %d observados sin clase del modelo", sum(is.na(ob$modelo))),
          id = "F-13L-MODELO", valor = sum(is.na(ob$modelo)), umbral = 0,
          metrica = "independientes observados sin clase calibrada del modelo", universo = "independientes observados", n = nrow(ob))
metricas_clasif <- function(pred, y, w) {
  tp <- sum(w[pred == 1 & y == 1]); fp <- sum(w[pred == 1 & y == 0]); fn <- sum(w[pred == 0 & y == 1]); tn <- sum(w[pred == 0 & y == 0])
  tot <- tp + fp + fn + tn
  prec <- tp / (tp + fp); rec <- tp / (tp + fn); esp <- tn / (tn + fp)
  den <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  data.frame(accuracy = (tp + tn) / tot, exactitud_balanceada = (rec + esp) / 2, precision = prec, recall = rec,
             especificidad = esp, f1 = 2 * prec * rec / (prec + rec), mcc = if (den > 0) (tp * tn - fp * fn) / den else NA_real_)
}
tramos_obs <- list(ventana = intersect(TRIMESTRES_FORMALIDAD, E13L_REDIS), fuera_ventana = setdiff(E13L_REDIS, TRIMESTRES_FORMALIDAD),
                   observados = E13L_REDIS)
validacion <- do.call(rbind, lapply(E13L_GRUPOS, function(g) do.call(rbind, lapply(names(tramos_obs), function(tr) {
  do.call(rbind, lapply(c("proxy", "modelo"), function(cl) {
    m <- (if (g == "Independientes") TRUE else ob$categoria_ocupacional == g) & ob$periodo_id %in% tramos_obs[[tr]] & !is.na(ob$proxy)
    if (!any(m)) return(NULL)
    pr <- ob[[cl]][m]; y <- ob$y[m]; w <- ob$pondera[m]; per <- ob$periodo_id[m]
    gaps <- vapply(split(seq_along(y), per), function(i) 100 * (weighted.mean(pr[i], w[i]) - weighted.mean(y[i], w[i])), numeric(1))
    cbind(data.frame(grupo = g, tramo = tr, clasificador = cl, n = sum(m), n_trim = length(gaps),
                     tasa_obs = 100 * weighted.mean(y, w), tasa_pred = 100 * weighted.mean(pr, w),
                     delta_pp = 100 * (weighted.mean(pr, w) - weighted.mean(y, w)),
                     # media de la probabilidad predicha (solo el modelo): separa el sesgo del modelo del que agrega el umbral
                     prob_media = if (cl == "modelo") 100 * weighted.mean(ob$p[m], w) else NA_real_,
                     delta_prob_pp = if (cl == "modelo") 100 * (weighted.mean(ob$p[m], w) - weighted.mean(y, w)) else NA_real_,
                     mae_trim_pp = mean(abs(gaps)), sesgo_trim_pp = mean(gaps), stringsAsFactors = FALSE),
          metricas_clasif(pr, y, w))
  }))
}))))
e13l_n_obs_sin_proxy <- sum(is.na(ob$proxy))
rm(ob); invisible(gc(verbose = FALSE))

# Independientes en empresas estatales (el Box 1 no los saca; la p. 7 saca al sector público del sector informal)
n_estatal <- sum(ind$tipo_empresa %in% "Estatal")

# 📢 6. Informes de control (D-068) ---------------------------------------------------------------------
rs <- function(g, tr, campo) resumen[[campo]][resumen$grupo == g & resumen$tramo == tr]
vl <- function(g, tr, cl, campo) validacion[[campo]][validacion$grupo == g & validacion$tramo == tr & validacion$clasificador == cl]
informe("I-13L-BRECHA", rs("Independientes", "historico_sin_pandemia", "brecha_media"),
        "brecha media proxy − serie, histórico sin pandemia (pp)", "independientes de e11a", n = rs("Independientes", "historico_sin_pandemia", "n_trim"))
informe("I-13L-BRECHA", rs("Independientes", "historico_sin_pandemia", "cor_cambios"),
        "correlación de los cambios trimestrales serie-proxy, histórico sin pandemia", "independientes de e11a")
informe("I-13L-OBS", vl("Independientes", "fuera_ventana", "proxy", "mae_trim_pp"),
        "error medio absoluto del proxy contra lo observado, fuera de la ventana (pp)", "independientes observados")
informe("I-13L-OBS", vl("Independientes", "fuera_ventana", "modelo", "mae_trim_pp"),
        "error medio absoluto del modelo contra lo observado, fuera de la ventana (pp)", "independientes observados")
informe("I-13L-SALTO", salto$salto_proxy[salto$grupo == "Independientes"],
        "salto del proxy en la entrada al rediseño (pp)", "independientes de e11a", n = salto$n_entrada[salto$grupo == "Independientes"])

# 📑 7. Contrato --------------------------------------------------------------------------------------
escalares <- list(
  brecha_media_hist_indep          = rs("Independientes", "historico_con_pandemia", "brecha_media"),
  brecha_media_hist_sin_pand_indep = rs("Independientes", "historico_sin_pandemia", "brecha_media"),
  cor_cambios_hist_sin_pand_indep  = rs("Independientes", "historico_sin_pandemia", "cor_cambios"),
  media_serie_hist_indep           = rs("Independientes", "historico_con_pandemia", "media_serie"),
  media_proxy_hist_indep           = rs("Independientes", "historico_con_pandemia", "media_proxy"),
  mae_proxy_obs_fuera_indep        = vl("Independientes", "fuera_ventana", "proxy", "mae_trim_pp"),
  mae_modelo_obs_fuera_indep       = vl("Independientes", "fuera_ventana", "modelo", "mae_trim_pp"),
  mcc_proxy_obs_indep              = vl("Independientes", "observados", "proxy", "mcc"),
  mcc_modelo_obs_indep             = vl("Independientes", "observados", "modelo", "mcc"),
  salto_serie_indep                = salto$salto_serie[salto$grupo == "Independientes"],
  salto_proxy_indep                = salto$salto_proxy[salto$grupo == "Independientes"],
  n_independientes                 = nrow(ind),
  n_sin_proxy                      = sum(is.na(ind$proxy)),
  n_observados_sin_proxy           = e13l_n_obs_sin_proxy,
  n_estatal                        = n_estatal)
contrato <- list(
  script = "e13l_proxy_maurizio.R", fecha = Sys.time(), fuente_proxy = E13L_FUENTE,
  definicion = list(categorias = E13L_CATEGORIAS, tamano_chico = E13L_TAMANO_CHICO, tamano_grande = E13L_TAMANO_GRANDE,
                    rango_chico = E13L_RANGO_CHICO, rango_grande = E13L_RANGO_GRANDE, nivel_profesional = E13L_NIVEL_PROFESIONAL,
                    regla = c(Patrón = "formal si más de cinco personas (PP04C; si Ns/Nr, PP04C99); hasta cinco, informal",
                              `Cuenta Propia` = "formal si universitario completo (NIVEL_ED); si no, informal",
                              Familiar = "informal"),
                    nota = "corte del Box 1 («hasta cinco»); la p. 7 del WP dice «menos de cinco»"),
  universo = "independientes (patrón, cuenta propia, familiar) entre los ocupados de e11a (universo de la serie publicada)",
  trimestres = list(panel = TRIMESTRES_PANEL, historico = E13L_HIST, rediseno = E13L_REDIS, ventana = TRIMESTRES_FORMALIDAD,
                    pandemia = TRIMESTRES_PANDEMIA),
  insumos = data.frame(insumo = names(e13l_insumos), archivo = basename(e13l_insumos), md5 = unname(tools::md5sum(e13l_insumos))),
  serie = serie, resumen = resumen, salto_entrada = salto, validacion_observados = validacion,
  escalares = escalares,
  fidelidad = list(serie_e13d_max_abs = e13l_dif, tol = TOL_13L_FIDELIDAD))
saveRDS(contrato, PATH_E13L_CONTRATO)

# 📝 8. Informe de texto --------------------------------------------------------------------------------
f2 <- function(d) { for (c in names(d)) if (is.numeric(d[[c]]) && !is.integer(d[[c]])) d[[c]] <- formatC(d[[c]], format = "f", digits = 2, decimal.mark = ","); d }
tabla <- function(d) capture.output(print(f2(d), row.names = FALSE))
txt <- c("e13l: serie de los independientes contra el proxy de Maurizio y Monsalvo (2021), Box 1",
         paste("Corrida:", format(Sys.time(), "%Y-%m-%d %H:%M"), "| salidas:", RUTA_OUTPUTS),
         paste("Fuente:", E13L_FUENTE),
         "Proxy: patrón formal si más de 5 personas; cuenta propia formal si universitario completo; familiar informal.",
         "Serie: la publicada (regla A: observada desde 4T2023, modelo antes). Tasas en %, brechas = proxy − serie, en pp.",
         sprintf("Frenos: capa 2 (0 sin fila), serie = e13d (máx. %.1e). Independientes: %s; sin clasificar por el proxy: %s; en empresas estatales: %s.",
                 e13l_dif, format(nrow(ind), big.mark = ".", decimal.mark = ","), sum(is.na(ind$proxy)), n_estatal), "",
         "1. Resumen por tramo", tabla(resumen), "",
         "2. Salto en la entrada al rediseño (3T2023 → 4T2023, pp)", tabla(salto), "",
         "3. Proxy y modelo contra lo observado (matriz ponderada; mae_trim = error medio absoluto de la tasa por trimestre)",
         tabla(validacion), "",
         "4. Serie por trimestre (independientes)", tabla(serie[serie$grupo == "Independientes", ]), "",
         "5. Serie por trimestre y categoría", tabla(serie[serie$grupo != "Independientes", ]))
writeLines(txt, PATH_E13L_TXT, useBytes = TRUE)

rm(ind, serie, resumen, salto, validacion, contrato, txt); invisible(gc(verbose = FALSE))
cat("\n── Checklist ──\n")
for (f in c(PATH_E13L_CONTRATO, PATH_E13L_TXT)) cat(sprintf("   [%s] %s\n", if (file.exists(f)) "✅" else "❌", basename(f)))
cat("Tiempo:", round((proc.time() - t_inicio)["elapsed"] / 60, 1), "minutos\n")
