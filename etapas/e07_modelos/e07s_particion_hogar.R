# 🌟 e07s_particion_hogar.R 🌟 ####
# Test prerregistrado de partición por hogar (D-082) — cap. 7
#
# PREGUNTA: la partición canónica entrenamiento/prueba es por observación, así que una
#   persona (o su hogar) puede caer a la vez en las dos partes. ¿Infla eso el AUC de
#   prueba, o cambia la elección del modelo de θ? Se responde con la subcorrida H
#   (01_subcorrida_H.R), que reestima con hogares enteros afuera, comparando los dos
#   modelos sobre las mismas filas. Esta etapa no estima nada: lee y decide.
#
# REGLA DE LECTURA: los frenos van antes que los umbrales. Si falla uno, el .txt dice
#   «TEST INVÁLIDO: <freno>» y recién después la etapa frena. La primera línea del .txt
#   es siempre el veredicto: al arrancar se borran el contrato y el .txt anteriores y se
#   escribe «TEST INVÁLIDO: e07s no terminó», que pisan el final o un freno.
#   - F-PART-FIDELIDAD: huella y n de prueba de GLM4TH y GLM4TBH = §12, 0 hogares
#     compartidos, claves de A_H = B_H, cada artefacto = su contrato, AUC por rangos =
#     pROC, el glm de e07g reproduce su predicción sobre el X_test de e07f (canónico y
#     H; valida el orden), AUC de e07k_H = e07a_H y n de e07a/b/g/k/l en H = e07f_H.
#   - F-PART-FRESCURA: los archivos H son posteriores al código del test y anteriores a
#     la fila OK de F-PART-AISLAMIENTO de la subcorrida (que la escribe al terminar).
#   - F-PART-SENTIDO: un Δ ≤ −δ es imposible por fuga y apunta a un error de pareo.
#
# UMBRALES (fijados antes de correr, config/parametros.R §12):
#   U1 (aviso A-PART-THETA): criterio_theta() de D-052 sobre la prueba de GLM4TH y GLM4TBH
#      elige B. Chequeo de robustez de la elección de θ, no de fuga.
#   U2 (aviso A-PART-AUC): Δ = AUC canónico − AUC H sobre la muestra pareada I (prueba
#      canónica ∩ prueba H), para el LASSO GLM (e07f) y el post-LASSO GLM (e07g). EE_total
#      = sqrt(EE_par² + sd_canon² + sd_H²) (EE_par: bootstrap pareado por hogar sobre I;
#      sd: auc_boot de los contratos de e07f). Material si Δ ≥ δ y Δ − z·EE > 0;
#      inmaterial si Δ + z·EE < δ; no concluyente el resto. δ = DIAG_PARTICION_DELTA_AUC,
#      z = DIAG_PARTICION_Z. U2 cruza si cruza cualquiera de las dos métricas.
#   Los informes de la sección 1.5 del diseño no cambian el veredicto.
#
# INPUTS:
#   rdos/modelos/e07f_particion_GLM4T.rds, e07g_postlasso_GLM4T.rds  — canónicos
#   rdos/modelos/e07f_particion_GLM4TH.rds, ..._GLM4TBH.rds, e07g_postlasso_GLM4TH.rds — subcorrida H
#   rdos/contratos/: e07a/b/f/g/k/l canónicos, los 7 de la subcorrida H (CONTRATOS_PARTICION_H),
#     e07a/f *4TB (referencia de selección) y e07r (D-052 canónico)
#   rdos/controles/controles.csv — la fila de F-PART-AISLAMIENTO de la subcorrida
# OUTPUTS:
#   rdos/contratos/e07s_contrato_particion_hogar.rds
#   rdos/reportes/e07s_particion_hogar.txt — el reporte, también si la etapa frena
#
# MODO ESPEJO (REPRO_E07S_ESPEJO=1; T4 de D-082): las entradas H se reemplazan por las
#   canónicas (GLM4T en lugar de GLM4TH, GLM4TB en lugar de GLM4TBH), se apagan los frenos
#   propios de H (huella, n de prueba, hogares compartidos, frescura) y todo se escribe en
#   %TEMP%/e07s_espejo/. Tiene que dar Δ = 0 exacto y reproducir el contrato de e07r.
#
# Diseño: docs/evidencia/particion_D082/DISENO_D082.md
# TIEMPO ESTIMADO: ~2 minutos (lee dos glm de e07g de ~700 MB; 2.000 réplicas sobre ~3.300 filas).

suppressPackageStartupMessages({
  library(pROC)
  library(glmnet)
})

# 🔧 Configuración -------------------------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))
source(here::here("lib", "comparar_contratos.R"))   # leer_controles()

t_inicio_07s <- proc.time()
cat("===================================================================\n")
cat("e07s — TEST PRERREGISTRADO DE PARTICIÓN POR HOGAR (D-082)\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

ESPEJO_07S <- identical(Sys.getenv("REPRO_E07S_ESPEJO", "0"), "1")
if (ESPEJO_07S) {
  dir_espejo_07s <- file.path(normalizePath(Sys.getenv("TEMP"), winslash = "/"), "e07s_espejo")
  unlink(dir_espejo_07s, recursive = TRUE)
  dir.create(dir_espejo_07s, recursive = TRUE, showWarnings = FALSE)
  DIR_CONTROLES      <- file.path(dir_espejo_07s, "controles")   # ninguna fila a rdos/controles
  path_txt_07s       <- file.path(dir_espejo_07s, basename(PATH_07S_TXT))
  path_contrato_07s  <- file.path(dir_espejo_07s, basename(PATH_07S_CONTRATO))
} else {
  path_txt_07s       <- PATH_07S_TXT
  path_contrato_07s  <- PATH_07S_CONTRATO
}
prefijo_07s <- if (ESPEJO_07S) "[ESPEJO] " else ""

# Rutas de entrada. Canónicas: las del proceso principal. H: las literales de §8; en
# espejo, las canónicas (y el GLM con los θ de B en el lugar de GLM4TBH).
# D-098: con ETIQUETA_VENTANA ("4T" en la canónica: mismos nombres que antes)
path_c07f_B <- file.path(DIR_CONTRATOS, paste0("e07f_contrato_lasso_GLM", ETIQUETA_VENTANA, "B.rds"))
path_c07a_B <- file.path(DIR_CONTRATOS, paste0("e07a_contrato_lasso_LPM", ETIQUETA_VENTANA, "B.rds"))
canon_07s <- list(
  part_A = PATH_07_PARTICION_GLM_A, glm_e07g = PATH_07_POSTLASSO_GLM,
  contratos = c(lasso_LPM = PATH_07_CONTRATO, lasso_GLM = PATH_07_CONTRATO_GLM, lasso_SLS = PATH_07_CONTRATO_SLS,
                postlasso_LPM = PATH_07B_CONTRATO, postlasso_GLM = PATH_07B_CONTRATO_GLM,
                postlasso_SLS = PATH_07B_CONTRATO_SLS, lasso_GLM_B = path_c07f_B)
)
h_07s <- if (ESPEJO_07S) {
  list(part_A = PATH_07_PARTICION_GLM_A, part_B = PATH_07_PARTICION_GLM_B, glm_e07g = PATH_07_POSTLASSO_GLM,
       contratos = canon_07s$contratos)
} else {
  list(part_A = PATH_07S_PARTICION_A_H, part_B = PATH_07S_PARTICION_B_H, glm_e07g = PATH_07S_POSTLASSO_GLM_H,
       contratos = setNames(file.path(DIR_CONTRATOS, CONTRATOS_PARTICION_H), names(CONTRATOS_PARTICION_H)))
}

# Código del test: los archivos H tienen que ser posteriores (frescura) y su md5 va al contrato
codigo_07s <- c(file.path(RUTA_PROYECTO, "config", "parametros.R"),
                file.path(RUTA_PROYECTO, "lib", "particion.R"),
                file.path(RUTA_PROYECTO, "01_subcorrida_H.R"),
                file.path(RUTA_SCRIPTS, "e07_modelos", setdiff(SCRIPTS_PARTICION_HOGAR, "01_subcorrida_H.R")))
md5_codigo_07s <- tools::md5sum(c(codigo_07s, file.path(RUTA_SCRIPTS, "e07_modelos", "e07s_particion_hogar.R")))
names(md5_codigo_07s) <- basename(names(md5_codigo_07s))


# 🪫 1. Reporte y frenos ---------------------------------------------------------

# El reporte se arma de a poco; si un freno falla, se escribe con «TEST INVÁLIDO» en la
# primera línea y recién después frena la etapa.
lineas_07s   <- character(0)
anotar       <- function(...) { m <- paste0(...); cat("   ", m, "\n", sep = ""); lineas_07s <<- c(lineas_07s, m) }
chequeos_07s <- character(0)

invalido_07s <- function(freno, detalle, metrica, valor = NA, umbral = NA) {
  writeLines(c(paste0(prefijo_07s, "TEST INVÁLIDO: ", freno, " — ", detalle), "", lineas_07s), path_txt_07s)
  hard_stop(FALSE, paste0("e07s: ", freno, ": ", detalle, " (ver ", path_txt_07s, ")"),
            id = freno, valor = valor, umbral = umbral, metrica = metrica, universo = "test de partición por hogar")
}
verificar <- function(cond, que) {
  if (!isTRUE(cond)) invalido_07s("F-PART-FIDELIDAD", que, "chequeo de fidelidad que falló", valor = que)
  chequeos_07s <<- c(chequeos_07s, que)
  invisible(TRUE)
}

if (!(MODELO_HETEROFACTOR == "A" && N_TRIMESTRES_TRAINING == 4L && PARTICION_UNIDAD == "observacion")) {
  writeLines(paste0(prefijo_07s, "TEST INVÁLIDO: configuración — e07s corre en el proceso principal (Modelo A, ventana 4T, partición por observación)"),
             path_txt_07s)
  hard_stop(FALSE, "e07s corre en el proceso principal: Modelo A, ventana 4T, partición por observación")
}
# Nada de un intento anterior: sin contrato (REANUDAR no saltea la etapa) y un .txt
# provisorio que el final y los frenos pisan. Si la etapa muere por otra causa (un error
# no previsto, falta de memoria), la primera línea igual dice que el test no terminó.
unlink(c(path_txt_07s, path_contrato_07s))
writeLines(paste0(prefijo_07s, "TEST INVÁLIDO: e07s no terminó (error no previsto: ver el log de la etapa, rdos/logs/e07s_particion.log)"),
           path_txt_07s)
if (ESPEJO_07S) anotar("MODO ESPEJO: H = canónico (GLM4T, GLM4TB); frenos propios de H apagados (huella, n de prueba, hogares compartidos, frescura)")


# 🪫 2. Artefactos de partición del GLM ------------------------------------------

cat("── 2. Artefactos de partición ──────────────────────────────────────\n")

leer_particion_07s <- function(path, modelo, etiqueta) {
  verificar(file.exists(path), paste0(etiqueta, ": no existe ", basename(path)))
  part <- readRDS(path)
  verificar(identical(part$modelo_theta, modelo), paste0(etiqueta, ": modelo_theta no es ", modelo))
  verificar(identical(part$semilla, SEED_GLOBAL), paste0(etiqueta, ": la semilla no es SEED_GLOBAL"))
  verificar(setequal(unique(part$periodo_test), TRIMESTRES_FORMALIDAD) && all(part$periodo_test %in% TRIMESTRES_FORMALIDAD),
            paste0(etiqueta, ": la prueba no cubre exactamente TRIMESTRES_FORMALIDAD"))
  path_c <- file.path(DIR_CONTRATOS, paste0("e07f_contrato_lasso_", part$sufijo_modelo, ".rds"))
  verificar(file.exists(path_c), paste0(etiqueta, ": no existe ", basename(path_c)))
  c07f <- readRDS(path_c)
  verificar(identical(c07f$auc_test, part$auc_test) && identical(c07f$n_test, length(part$y_test)),
            paste0(etiqueta, ": el artefacto no coincide con ", basename(path_c), " (AUC o n de prueba)"))
  verificar(abs(auc_rangos(part$y_test, part$pred_test) - part$auc_test) <= TOL_PARTICION_AUC,
            paste0(etiqueta, ": el AUC por rangos no reproduce el de pROC"))
  verificar(!anyDuplicated(paste(part$claves_test$id_individuo_hist, part$claves_test$periodo_id, sep = "|")),
            paste0(etiqueta, ": claves de prueba repetidas"))
  part$prueba <- data.frame(id_individuo_hist = as.character(part$claves_test$id_individuo_hist),
                            periodo_id = as.character(part$claves_test$periodo_id),
                            codusu = as.character(part$claves_test$codusu),
                            y = as.numeric(part$y_test), pondera = as.numeric(part$pondera_test),
                            pred = as.numeric(part$pred_test), stringsAsFactors = FALSE)
  cat(sprintf("   %s (%s): prueba %s filas | AUC %.4f\n", basename(path), etiqueta,
              miles(length(part$y_test)), part$auc_test))
  part
}

part_c <- leer_particion_07s(canon_07s$part_A, "A", "canónico")
part_h <- leer_particion_07s(h_07s$part_A, "A", "H")
part_b <- leer_particion_07s(h_07s$part_B, "B", "H con θ de B")
part_b[c("X_train", "X_test")] <- NULL

huella_h <- c(A = particion_huella(part_h$claves_test$codusu), B = particion_huella(part_b$claves_test$codusu))
n_test_h <- c(A = length(part_h$y_test), B = length(part_b$y_test))
if (!ESPEJO_07S) {
  verificar(all(huella_h == PARTICION_H_HUELLA) && all(n_test_h == PARTICION_H_N_TEST),
            "la huella o el n de prueba de GLM4TH / GLM4TBH no son los registrados en §12")
  for (p in list(part_h, part_b))
    verificar(!any(as.character(p$claves_test$codusu) %in% as.character(p$claves_train$codusu)),
              paste0(p$sufijo_modelo, ": hay hogares en entrenamiento y en prueba"))
  # El artefacto es la partición de la función: rehecha sobre su propio universo, da la misma prueba
  u_h <- rbind(part_h$claves_train, part_h$claves_test)
  idx_rehecho <- particion_80_20(c(part_h$y_train, part_h$y_test), u_h$codusu, "hogar",
                                 LASSO_PROP_ENTRENAMIENTO, SEED_GLOBAL, NULL, NA)
  verificar(setequal(paste(u_h$id_individuo_hist, u_h$periodo_id)[-idx_rehecho],
                     paste(part_h$claves_test$id_individuo_hist, part_h$claves_test$periodo_id)),
            "la prueba de GLM4TH no es la que arma particion_80_20() sobre su universo")
}
verificar(identical(part_h$prueba[c("id_individuo_hist", "periodo_id", "codusu", "y", "pondera")],
                    part_b$prueba[c("id_individuo_hist", "periodo_id", "codusu", "y", "pondera")]),
          "A_H y B_H no tienen las mismas filas de prueba en el mismo orden")


# 🪫 3. Contratos ------------------------------------------------------------------

cat("\n── 3. Contratos ────────────────────────────────────────────────────\n")

leer_contrato_07s <- function(path) {
  verificar(file.exists(path), paste0("no existe ", basename(path)))
  readRDS(path)
}
fam_lasso <- c("lasso_LPM", "lasso_GLM", "lasso_SLS", "lasso_GLM_B", "postlasso_LPM", "postlasso_SLS")
c_c <- lapply(canon_07s$contratos[fam_lasso], leer_contrato_07s)   # el post-LASSO GLM va aparte (sección 4)
c_h <- lapply(h_07s$contratos[fam_lasso], leer_contrato_07s)
c07a_B <- leer_contrato_07s(path_c07a_B)
c07r   <- leer_contrato_07s(PATH_07R_CONTRATO)
cat(sprintf("   %d contratos canónicos, %d de H, e07a/f *4TB y e07r\n", length(c_c), length(c_h)))

verificar(identical(c_h$lasso_SLS$auc_test_lasso, c_h$lasso_LPM$auc_test),
          "el AUC del LASSO de e07k (H) no es el de e07a (H): e07k no usó la receta de e07a")
n_h <- c(n_test = c_h$lasso_GLM$n_test, n_train = c_h$lasso_GLM$n_train)
for (k in c("lasso_LPM", "lasso_SLS", "postlasso_LPM", "postlasso_SLS"))
  verificar(identical(c(c_h[[k]]$n_test, c_h[[k]]$n_train), unname(n_h)),
            paste0(k, " (H): n de prueba o de entrenamiento distinto del de e07f (H)"))
verificar(identical(c_h$lasso_GLM_B$n_test, n_h[["n_test"]]), "e07f con θ de B (H): n de prueba distinto")


# 🪫 4. Post-LASSO GLM: predicción del glm de e07g sobre el X_test de e07f ---------

cat("\n── 4. Post-LASSO GLM (e07g) ────────────────────────────────────────\n")

# El contrato de e07g no guarda claves: su pred_test sigue el orden de su df_test. Se
# vuelve a predecir con el glm guardado sobre el X_test del artefacto de e07f (que sí
# tiene claves) y se exige que reproduzca la predicción del contrato: eso valida el orden.
# El glm y el contrato pesan ~700 MB cada uno: se leen de a uno y se sueltan.
leer_e07g_07s <- function(path_glm, path_contrato, part, etiqueta) {
  verificar(file.exists(path_glm) && file.exists(path_contrato), paste0(etiqueta, ": falta el glm o el contrato de e07g"))
  m    <- readRDS(path_glm)
  pred <- as.vector(predict(m, newdata = as.data.frame(part$X_test), type = "response"))
  rm(m); gc(verbose = FALSE)
  c07g <- readRDS(path_contrato)
  ames <- c07g$ames
  r <- list(auc = c07g$auc_roc, n_test = c07g$n_test, n_train = c07g$n_train, hl_pval = c07g$hl_pval,
            umbral_youden = c07g$umbral_youden, vars = c07g$vars_glm,
            ames_theta = if (is.null(ames)) NULL else ames[ames$variable %in% c("theta_A_mA", "theta_B_mA"),
                                                           c("variable", "ame", "se_ame"), drop = FALSE],
            pred = pred)
  pred_contrato <- unname(as.numeric(c07g$pred_test$raw))
  rm(c07g, ames); gc(verbose = FALSE)
  verificar(length(pred) == length(pred_contrato) && max(abs(pred - pred_contrato)) <= TOL_PARTICION_PRED,
            paste0(etiqueta, ": el glm de e07g sobre el X_test de e07f no reproduce la predicción del contrato de e07g"))
  cat(sprintf("   %s: predicción reproducida (máx. |dif| %.1e) | AUC %.4f\n", etiqueta,
              max(abs(pred - pred_contrato)), r$auc))
  r
}
g_c <- leer_e07g_07s(canon_07s$glm_e07g, PATH_07B_CONTRATO_GLM, part_c, "canónico")
g_h <- if (ESPEJO_07S) g_c else leer_e07g_07s(h_07s$glm_e07g, h_07s$contratos[["postlasso_GLM"]], part_h, "H")
verificar(identical(c(g_h$n_test, g_h$n_train), unname(n_h)), "postlasso_GLM (H): n distinto del de e07f (H)")


# 🪫 5. Frescura (solo H) ------------------------------------------------------------

archivos_h_07s <- c(h_07s$part_A, h_07s$part_B, h_07s$glm_e07g, unname(h_07s$contratos))
if (!ESPEJO_07S) {
  # La fila la escribió la subcorrida en la tabla de la corrida (rdos/controles). Se lee
  # de ahí también en el ensayo de equivalencia, que desvía DIR_CONTROLES a un sandbox vacío.
  t_h      <- as.numeric(file.info(archivos_h_07s)$mtime)
  t_codigo <- max(as.numeric(file.info(codigo_07s)$mtime))
  ctl      <- leer_controles(file.path(RUTA_PROYECTO, "rdos", "controles", "controles.csv"))
  ais      <- if (is.null(ctl)) ctl else ctl[ctl$id == "F-PART-AISLAMIENTO" & ctl$proceso == "subcorrida_H", , drop = FALSE]
  t_ais    <- if (is.null(ais) || !nrow(ais)) NA_real_ else
    as.numeric(as.POSIXct(ais$fecha[nrow(ais)], format = "%Y-%m-%d %H:%M:%S"))
  fresco   <- isTRUE(!anyNA(t_h) && !is.na(t_codigo) && min(t_h) > t_codigo && !is.na(t_ais) &&
                       identical(ais$veredicto[nrow(ais)], "OK") && t_ais >= floor(max(t_h)))
  # Las fechas van en valor, que en un freno no se compara entre corridas; en umbral romperían la
  # reproducción de la tabla de controles (comparar_controles() compara veredicto y umbral).
  fechas_07s        <- format(as.POSIXct(c(t_codigo, min(t_h), max(t_h), t_ais), origin = "1970-01-01"), "%Y-%m-%d %H:%M:%S")
  metrica_fresc_07s <- paste("código del test < archivos H ≤ fila OK de F-PART-AISLAMIENTO",
                             "(valor: código, primer archivo H, último archivo H y fila, en ese orden)")
  if (!fresco)
    invalido_07s("F-PART-FRESCURA",
                 paste("los archivos H no son de una subcorrida terminada con el código actual (fechas o fila de F-PART-AISLAMIENTO);",
                       "para rehacerla, borrar rdos/{contratos,modelos,reportes}/*4TH* y *4TBH* (REANUDAR saltea h_particion si están sus contratos)"),
                 metrica_fresc_07s, valor = fechas_07s)
  hard_stop(TRUE, "", id = "F-PART-FRESCURA", valor = fechas_07s, umbral = NA, metrica = metrica_fresc_07s,
            universo = "test de partición por hogar", n = length(archivos_h_07s))
}


# 🪫 6. Muestra pareada I ------------------------------------------------------------

cat("\n── 6. Muestra pareada I ────────────────────────────────────────────\n")

pc <- part_c$prueba; ph <- part_h$prueba
pc$pred_g <- g_c$pred; ph$pred_g <- g_h$pred
clave_c <- paste(pc$id_individuo_hist, pc$periodo_id, sep = "|")
clave_h <- paste(ph$id_individuo_hist, ph$periodo_id, sep = "|")
m_I     <- match(clave_c, clave_h)
en_I    <- !is.na(m_I)
I_07s <- data.frame(codusu = pc$codusu[en_I], periodo_id = pc$periodo_id[en_I], y = pc$y[en_I],
                    pondera = pc$pondera[en_I],
                    f_c = pc$pred[en_I], f_h = ph$pred[m_I[en_I]],
                    g_c = pc$pred_g[en_I], g_h = ph$pred_g[m_I[en_I]], stringsAsFactors = FALSE)
verificar(sum(en_I) > 0 && identical(I_07s$y, ph$y[m_I[en_I]]) && identical(I_07s$codusu, ph$codusu[m_I[en_I]]) &&
            identical(I_07s$pondera, ph$pondera[m_I[en_I]]),
          "en la muestra pareada, y, codusu o pondera difieren entre la prueba canónica y la H")

# Exposición de la partición canónica: el hogar o la persona de la fila de prueba están en entrenamiento
cod_tr_c <- unique(as.character(part_c$claves_train$codusu))
id_tr_c  <- unique(as.character(part_c$claves_train$id_individuo_hist))
pc$exp_hogar   <- pc$codusu %in% cod_tr_c
pc$exp_persona <- pc$id_individuo_hist %in% id_tr_c
I_07s$exp_hogar   <- pc$exp_hogar[en_I]
I_07s$exp_persona <- pc$exp_persona[en_I]
n_I_esperado <- (1 - LASSO_PROP_ENTRENAMIENTO) * nrow(pc)
anotar(sprintf("Muestra pareada I: %s filas en %s hogares (esperado (1 − %s) · %s = %s)",
               miles(nrow(I_07s)), miles(length(unique(I_07s$codusu))), num_coma(LASSO_PROP_ENTRENAMIENTO, 2),
               miles(nrow(pc)), miles(round(n_I_esperado))))


# 🪫 7. U2: el AUC de prueba con y sin hogares compartidos ----------------------------

cat("\n── 7. U2 — Δ AUC pareado ───────────────────────────────────────────\n")

auc_o_na <- function(y, p) if (all(c(0, 1) %in% y)) auc_rangos(y, p) else NA_real_   # subgrupos: NA si falta una clase
ece_07s <- function(p, y) {
  cortes <- unique(quantile(p, probs = seq(0, 1, length.out = ECE_BINS + 1), names = FALSE))
  if (length(cortes) <= 2L)   # mínimo lógico: dos cajas
    invalido_07s("F-PART-FIDELIDAD", "predicciones sin variación suficiente para el ECE", "cortes distintos del ECE",
                 valor = length(cortes), umbral = 3L)
  caja <- cut(p, breaks = cortes, include.lowest = TRUE)
  sum(abs(rowsum(p, caja) - rowsum(y, caja))) / length(p)   # = Σ n_k |media pred − media obs| / N
}
estadisticos_07s <- function(idx) {
  d <- I_07s[idx, , drop = FALSE]
  e <- d$exp_hogar
  c(d_f      = auc_rangos(d$y, d$f_c) - auc_rangos(d$y, d$f_h),
    d_g      = auc_rangos(d$y, d$g_c) - auc_rangos(d$y, d$g_h),
    d_f_exp  = auc_o_na(d$y[e], d$f_c[e])   - auc_o_na(d$y[e], d$f_h[e]),
    d_g_exp  = auc_o_na(d$y[e], d$g_c[e])   - auc_o_na(d$y[e], d$g_h[e]),
    d_f_noex = auc_o_na(d$y[!e], d$f_c[!e]) - auc_o_na(d$y[!e], d$f_h[!e]),
    d_g_noex = auc_o_na(d$y[!e], d$g_c[!e]) - auc_o_na(d$y[!e], d$g_h[!e]),
    brier_c  = mean((d$f_c - d$y)^2), brier_h = mean((d$f_h - d$y)^2),
    brierw_c = sum(d$pondera * (d$f_c - d$y)^2) / sum(d$pondera),
    brierw_h = sum(d$pondera * (d$f_h - d$y)^2) / sum(d$pondera),
    ece_c    = ece_07s(d$f_c, d$y), ece_h = ece_07s(d$f_h, d$y))
}
est_I  <- estadisticos_07s(seq_len(nrow(I_07s)))
boot_I <- bootstrap_hogar(I_07s$codusu, estadisticos_07s, n_boot = N_BOOT_THETA, semilla = SEED_GLOBAL)
if (anyNA(boot_I[, c("d_f", "d_g")]))
  invalido_07s("F-PART-FIDELIDAD", "réplicas del bootstrap pareado con Δ no finito", "réplicas con Δ no finito",
               valor = sum(is.na(boot_I[, c("d_f", "d_g")])), umbral = 0L)

sd_c <- c(f = c_c$lasso_GLM$auc_boot$sd, g = c_c$lasso_GLM$auc_boot$sd)   # para e07g se usa el de e07f (aproximación declarada)
sd_h <- c(f = c_h$lasso_GLM$auc_boot$sd, g = c_h$lasso_GLM$auc_boot$sd)
u2_07s <- do.call(rbind, lapply(c(f = "f", g = "g"), function(k) {
  delta  <- est_I[[paste0("d_", k)]]
  ee_par <- sd(boot_I[, paste0("d_", k)])
  ee_tot <- sqrt(ee_par^2 + sd_c[[k]]^2 + sd_h[[k]]^2)
  data.frame(metrica = if (k == "f") "LASSO GLM (e07f, λ.1se)" else "post-LASSO GLM (e07g)",
             delta = delta, ee_par = ee_par, sd_canon = sd_c[[k]], sd_H = sd_h[[k]], ee_total = ee_tot,
             lim_inf = delta - DIAG_PARTICION_Z * ee_tot, lim_sup = delta + DIAG_PARTICION_Z * ee_tot,
             estado = estado_materialidad(delta, ee_tot, DIAG_PARTICION_DELTA_AUC, DIAG_PARTICION_Z),
             stringsAsFactors = FALSE)
}))
for (i in seq_len(nrow(u2_07s)))
  anotar(sprintf("U2 %-26s Δ = %+.5f | EE_par %.5f, sd canónico %.5f, sd H %.5f → EE_total %.5f | Δ ± z·EE = [%+.5f; %+.5f] | %s",
                 u2_07s$metrica[i], u2_07s$delta[i], u2_07s$ee_par[i], u2_07s$sd_canon[i], u2_07s$sd_H[i],
                 u2_07s$ee_total[i], u2_07s$lim_inf[i], u2_07s$lim_sup[i], toupper(u2_07s$estado[i])))

# Freno de sentido: por fuga, el AUC canónico no puede quedar materialmente por debajo del H
if (any(u2_07s$delta <= -DIAG_PARTICION_DELTA_AUC))
  invalido_07s("F-PART-SENTIDO", "un Δ ≤ −δ: imposible por fuga, revisar el emparejamiento",
               "Δ AUC mínimo (canónico − H) sobre I", valor = min(u2_07s$delta), umbral = -DIAG_PARTICION_DELTA_AUC)
hard_stop(TRUE, "", id = "F-PART-SENTIDO", valor = min(u2_07s$delta), umbral = -DIAG_PARTICION_DELTA_AUC,
          metrica = "Δ AUC mínimo (canónico − H) sobre I, mayor que −δ", universo = "muestra pareada I", n = nrow(I_07s))
hard_stop(TRUE, "", id = "F-PART-FIDELIDAD", valor = length(chequeos_07s),
          metrica = paste0("chequeos de fidelidad del test que pasaron",
                           if (ESPEJO_07S) " (espejo: sin los propios de H)" else ""),
          universo = "artefactos y contratos del test")

u2_cruza  <- any(u2_07s$estado == "material")
u2_estado <- if (u2_cruza) "material" else if (all(u2_07s$estado == "inmaterial")) "inmaterial" else "no concluyente"


# 🪫 8. U1: D-052 con hogares enteros -------------------------------------------------

cat("\n── 8. U1 — D-052 con la partición por hogar ────────────────────────\n")

res_h <- criterio_theta(part_h$prueba, part_b$prueba, n_boot = N_BOOT_THETA, semilla = SEED_GLOBAL)
u1_cruza <- identical(res_h$modelo_elegido, "B")
anotar(sprintf("U1 D-052 con hogares enteros: MAE A %.4f | MAE B %.4f | B − A %+.4f, IC 95 %% [%+.4f; %+.4f] → elige %s",
               res_h$mae_A, res_h$mae_B, res_h$dif_B_menos_A, res_h$ic95_dif[1], res_h$ic95_dif[2], res_h$modelo_elegido))
anotar(sprintf("   canónico (e07r): MAE A %.4f | MAE B %.4f | B − A %+.4f, IC 95 %% [%+.4f; %+.4f] → elige %s",
               c07r$mae_A, c07r$mae_B, c07r$dif_B_menos_A, c07r$ic95_dif[1], c07r$ic95_dif[2], c07r$modelo_elegido))


# 🪫 9. Controles del ciclo (D-068) ----------------------------------------------------

cat("\n── 9. Controles ────────────────────────────────────────────────────\n")

control("A-PART-THETA", as.integer(u1_cruza), 0L, "==",
        "D-052 con la partición por hogar elige B (1) o A (0)", "prueba de GLM4TH y GLM4TBH", n = res_h$n_test)
control("A-PART-AUC", as.integer(u2_cruza), 0L, "==",
        "Δ AUC pareado material en el LASSO o el post-LASSO GLM (1) o no (0)", "muestra pareada I", n = nrow(I_07s))
for (i in seq_len(nrow(u2_07s))) {
  informe("I-PART-DELTA",   u2_07s$delta[i], paste0("Δ AUC canónico − H, ", u2_07s$metrica[i]), "muestra pareada I", n = nrow(I_07s))
  informe("I-PART-EE",      c(u2_07s$ee_par[i], u2_07s$ee_total[i]), paste0("EE pareado y EE total de Δ, ", u2_07s$metrica[i]), "muestra pareada I", n = nrow(I_07s))
  informe("I-PART-LIMITES", c(u2_07s$lim_inf[i], u2_07s$lim_sup[i]), paste0("Δ ∓ z·EE_total, ", u2_07s$metrica[i]), "muestra pareada I", n = nrow(I_07s))
  informe("I-PART-ESTADO",  u2_07s$estado[i], paste0("estado de U2, ", u2_07s$metrica[i]), "muestra pareada I", n = nrow(I_07s))
}
informe("I-PART-PAREADA", c(nrow(I_07s), length(unique(I_07s$codusu))), "filas y hogares de la muestra pareada I", "prueba canónica ∩ prueba H")
informe("I-PART-EXPOSICION", c(mean(pc$exp_hogar), mean(pc$exp_persona), mean(I_07s$exp_hogar), mean(I_07s$exp_persona)),
        "filas de prueba canónica con su hogar / su persona en entrenamiento: toda la prueba y en I", "prueba canónica", n = nrow(pc))
informe("I-PART-THETA", c(res_h$dif_B_menos_A, res_h$ic95_dif), "D-052 con hogares enteros: B − A (pp) e IC 95 %", "prueba de GLM4TH y GLM4TBH", n = res_h$n_test)


# 🪫 10. Informes sin umbral (diseño, sección 1.5) --------------------------------------

cat("\n── 10. Informes sin umbral ─────────────────────────────────────────\n")

# 10.2 Tamaños de la partición H
u_h_tam <- data.frame(codusu = c(as.character(part_h$claves_train$codusu), as.character(part_h$claves_test$codusu)),
                      y = c(part_h$y_train, part_h$y_test),
                      prueba = rep(c(FALSE, TRUE), c(length(part_h$y_train), length(part_h$y_test))))
hog_h <- particion_hogares(u_h_tam$y, u_h_tam$codusu)
hog_h$prueba <- hog_h$codusu %in% u_h_tam$codusu[u_h_tam$prueba]
estratos_h <- do.call(rbind, lapply(PARTICION_ESTRATOS, function(e) {
  h <- hog_h[hog_h$estrato == e, ]
  data.frame(estrato = e, hogares = nrow(h), hogares_prueba = sum(h$prueba),
             filas_prueba = sum(h$n[h$prueba]), stringsAsFactors = FALSE)
}))
filas_trim_h <- table(part_h$periodo_test)

# 10.3 AUC sin parear de las seis estimaciones (referencia de ruido: desvío de la
# diferencia sin parear del LASSO GLM, DeLong de las dos pruebas más el término de modelo)
auc_de <- function(cc, campo) campo_contrato(cc, campo, "e07s")
auc_6 <- data.frame(
  estimacion = c("e07a LASSO LPM", "e07b post-LASSO LPM", "e07f LASSO GLM", "e07g post-LASSO GLM",
                 "e07k LASSO SLS", "e07l post-LASSO SLS"),
  canonico = c(auc_de(c_c$lasso_LPM, "auc_test"), auc_de(c_c$postlasso_LPM, "auc_roc"), auc_de(c_c$lasso_GLM, "auc_test"),
               g_c$auc, auc_de(c_c$lasso_SLS, "auc_test_lasso"), auc_de(c_c$postlasso_SLS, "auc_roc")),
  H        = c(auc_de(c_h$lasso_LPM, "auc_test"), auc_de(c_h$postlasso_LPM, "auc_roc"), auc_de(c_h$lasso_GLM, "auc_test"),
               g_h$auc, auc_de(c_h$lasso_SLS, "auc_test_lasso"), auc_de(c_h$postlasso_SLS, "auc_roc")),
  stringsAsFactors = FALSE)
auc_6$dif <- auc_6$canonico - auc_6$H
var_delong <- function(p) as.numeric(var(roc(p$y, p$pred, levels = c(0, 1), direction = "<", quiet = TRUE), method = "delong"))
sd_sin_parear <- sqrt(var_delong(pc) + var_delong(ph) + sd_c[["f"]]^2 + sd_h[["f"]]^2)

# 10.4 Δ por subgrupo de exposición (en las no expuestas ningún modelo vio el hogar)
subgrupos <- data.frame(
  subgrupo = c("expuestas (hogar en el entrenamiento canónico)", "no expuestas"),
  filas    = c(sum(I_07s$exp_hogar), sum(!I_07s$exp_hogar)),
  hogares  = c(length(unique(I_07s$codusu[I_07s$exp_hogar])), length(unique(I_07s$codusu[!I_07s$exp_hogar]))),
  d_f      = c(est_I[["d_f_exp"]], est_I[["d_f_noex"]]),
  ee_f     = c(sd(boot_I[, "d_f_exp"], na.rm = TRUE), sd(boot_I[, "d_f_noex"], na.rm = TRUE)),
  d_g      = c(est_I[["d_g_exp"]], est_I[["d_g_noex"]]),
  ee_g     = c(sd(boot_I[, "d_g_exp"], na.rm = TRUE), sd(boot_I[, "d_g_noex"], na.rm = TRUE)),
  stringsAsFactors = FALSE)

# 10.6 Calibración del LASSO GLM pareada sobre I (IC por percentiles del bootstrap por hogar,
# bilateral con el z de U2)
probs_ic <- c(pnorm(-DIAG_PARTICION_Z), pnorm(DIAG_PARTICION_Z))
calib <- do.call(rbind, lapply(c(brier = "brier", brier_ponderado = "brierw", ece = "ece"), function(k) {
  dif_b <- boot_I[, paste0(k, "_c")] - boot_I[, paste0(k, "_h")]
  ic    <- quantile(dif_b, probs = probs_ic, names = FALSE, type = 7)
  data.frame(canonico = est_I[[paste0(k, "_c")]], H = est_I[[paste0(k, "_h")]],
             dif = est_I[[paste0(k, "_c")]] - est_I[[paste0(k, "_h")]], ee = sd(dif_b), ic_inf = ic[1], ic_sup = ic[2])
}))
calib <- cbind(medida = rownames(calib), calib, stringsAsFactors = FALSE); rownames(calib) <- NULL

# 10.7 Selección
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))
seleccion <- data.frame(
  familia = c("GLM (e07f)", "LPM (e07a)"),
  lambda_1se_canon = c(c_c$lasso_GLM$lambda_1se, c_c$lasso_LPM$lambda_1se),
  lambda_1se_H     = c(c_h$lasso_GLM$lambda_1se, c_h$lasso_LPM$lambda_1se),
  n_sel_canon      = c(c_c$lasso_GLM$n_vars_sel_1se, c_c$lasso_LPM$n_vars_sel_1se),
  n_sel_H          = c(c_h$lasso_GLM$n_vars_sel_1se, c_h$lasso_LPM$n_vars_sel_1se),
  n_estables_canon = c(c_c$lasso_GLM$n_vars_estables_80, c_c$lasso_LPM$n_vars_estables_80),
  n_estables_H     = c(c_h$lasso_GLM$n_vars_estables_80, c_h$lasso_LPM$n_vars_estables_80),
  jaccard_canon_H  = c(jaccard(c_c$lasso_GLM$vars_seleccionadas, c_h$lasso_GLM$vars_seleccionadas),
                       jaccard(c_c$lasso_LPM$vars_seleccionadas, c_h$lasso_LPM$vars_seleccionadas)),
  jaccard_ref_A_B  = c(jaccard(c_c$lasso_GLM$vars_seleccionadas, c_c$lasso_GLM_B$vars_seleccionadas),
                       jaccard(c_c$lasso_LPM$vars_seleccionadas, c07a_B$vars_seleccionadas)),
  stringsAsFactors = FALSE)

# 10.8 Hosmer-Lemeshow, umbral de Youden y AME de θ del post-LASSO
post <- data.frame(
  familia      = c("LPM (e07b)", "GLM (e07g)", "SLS (e07l)"),
  hl_p_canon   = c(c_c$postlasso_LPM$hl_pval, g_c$hl_pval, c_c$postlasso_SLS$hl_pval),
  hl_p_H       = c(c_h$postlasso_LPM$hl_pval, g_h$hl_pval, c_h$postlasso_SLS$hl_pval),
  youden_canon = c(c_c$postlasso_LPM$umbral_youden, g_c$umbral_youden, c_c$postlasso_SLS$umbral_youden),
  youden_H     = c(c_h$postlasso_LPM$umbral_youden, g_h$umbral_youden, c_h$postlasso_SLS$umbral_youden),
  stringsAsFactors = FALSE)
ames_theta <- if (is.null(g_c$ames_theta) || is.null(g_h$ames_theta)) NULL else
  merge(g_c$ames_theta, g_h$ames_theta, by = "variable", suffixes = c("_canon", "_H"))

# 10.9 Brecha entrenamiento − prueba del LASSO GLM canónico y cota orientativa de la fuga
cv_fit_c <- readRDS(PATH_07_MODELO_GLM)
auc_train_c <- auc_rangos(part_c$y_train,
                          as.vector(predict(cv_fit_c, newx = part_c$X_train, s = "lambda.1se", type = "response")))
G_07s    <- auc_train_c - part_c$auc_test
e_07s    <- mean(pc$exp_hogar)
Lmax_07s <- e_07s * G_07s / (1 - e_07s)
rm(cv_fit_c)
part_c[c("X_train", "X_test")] <- NULL; part_h[c("X_train", "X_test")] <- NULL
gc(verbose = FALSE)

# 10.10 Enunciados del texto que dependen de la prueba (si cambian con H, se reescriben
# citando las dos particiones, sin cambio de especificación)
es_post <- grepl("post-LASSO", auc_6$estimacion)
rango_auc_post <- c(canon = diff(range(auc_6$canonico[es_post])), H = diff(range(auc_6$H[es_post])))


# 🪫 11. Veredicto, reporte y contrato ---------------------------------------------------

veredicto_07s <- if (u1_cruza && u2_cruza) "CRUZAN U1 Y U2" else if (u1_cruza) "CRUZA U1" else
  if (u2_cruza) "CRUZA U2" else "NO CRUZA NINGUNO"
linea1_07s <- sprintf("%sVEREDICTO D-082: %s | U2 %s (Δ AUC LASSO %+.4f, post-LASSO %+.4f; δ = %s) | U1: D-052 con hogares enteros elige %s",
                      prefijo_07s, veredicto_07s, u2_estado, u2_07s$delta[1], u2_07s$delta[2],
                      num_coma(DIAG_PARTICION_DELTA_AUC, 3), res_h$modelo_elegido)

f4 <- function(x) sprintf("%.4f", x)
reporte_07s <- c(
  linea1_07s,
  "",
  "e07s — Test prerregistrado de partición por hogar (D-082)",
  sprintf("Fecha: %s | umbrales (§12): δ = %s, z = %s | bootstrap: %d réplicas por hogar, semilla %d",
          format(Sys.time(), "%Y-%m-%d %H:%M"), format(DIAG_PARTICION_DELTA_AUC), format(DIAG_PARTICION_Z),
          N_BOOT_THETA, SEED_GLOBAL),
  sprintf("Huella de la prueba H: %s (registrada %s) | n de prueba H %s (registrado %s)",
          huella_h[["A"]], PARTICION_H_HUELLA, miles(n_test_h[["A"]]), miles(PARTICION_H_N_TEST)),
  sprintf("Frenos en verde: F-PART-FIDELIDAD (%d chequeos)%s, F-PART-SENTIDO", length(chequeos_07s),
          if (ESPEJO_07S) "" else ", F-PART-FRESCURA"),
  "",
  "── UMBRALES ──",
  lineas_07s,
  "",
  "── INFORMES (no cambian el veredicto) ──",
  "1. Exposición de la partición canónica (filas de prueba con su hogar / su persona en entrenamiento)",
  sprintf("   toda la prueba: hogar %s, persona %s | en I: hogar %s, persona %s",
          pct_coma(1)(mean(pc$exp_hogar)), pct_coma(1)(mean(pc$exp_persona)),
          pct_coma(1)(mean(I_07s$exp_hogar)), pct_coma(1)(mean(I_07s$exp_persona))),
  "2. Tamaños de la partición H",
  sprintf("   entrenamiento %s filas | prueba %s filas, %s hogares | %% formal: entrenamiento %s, prueba %s",
          miles(length(part_h$y_train)), miles(length(part_h$y_test)), miles(sum(hog_h$prueba)),
          pct_coma(1)(mean(part_h$y_train)), pct_coma(1)(mean(part_h$y_test))),
  sprintf("   %s: %s hogares, %s a prueba (%s filas)", estratos_h$estrato, miles(estratos_h$hogares),
          miles(estratos_h$hogares_prueba), miles(estratos_h$filas_prueba)),
  sprintf("   filas de prueba por trimestre: %s", paste(per_corto(names(filas_trim_h)), miles(as.integer(filas_trim_h)), collapse = " | ")),
  sprintf("   |I| = %s contra (1 − %s) · %s = %s", miles(nrow(I_07s)), num_coma(LASSO_PROP_ENTRENAMIENTO, 2),
          miles(nrow(pc)), miles(round(n_I_esperado))),
  sprintf("3. AUC sin parear, canónico | H | dif (desvío de referencia de una diferencia sin parear, LASSO GLM: %s; no se lee como sesgo)",
          f4(sd_sin_parear)),
  sprintf("   %-22s %s | %s | %+.4f", auc_6$estimacion, f4(auc_6$canonico), f4(auc_6$H), auc_6$dif),
  "4. Δ AUC pareado dentro de I por exposición (EE: desvío del bootstrap por hogar)",
  sprintf("   %-47s %s filas, %s hogares | LASSO %+.5f (EE %.5f) | post-LASSO %+.5f (EE %.5f)",
          subgrupos$subgrupo, miles(subgrupos$filas), miles(subgrupos$hogares), subgrupos$d_f, subgrupos$ee_f,
          subgrupos$d_g, subgrupos$ee_g),
  "5. D-052 completo con la partición H (MAE con H no se compara con el canónico: es otra muestra)",
  sprintf("   %s | n %s | observada %.2f | A %.2f | B %.2f", per_corto(res_h$por_trimestre$periodo),
          miles(res_h$por_trimestre$n_test), res_h$por_trimestre$tasa_obs, res_h$por_trimestre$tasa_pred_A,
          res_h$por_trimestre$tasa_pred_B),
  sprintf("6. Calibración del LASSO GLM sobre I: canónico | H | dif (EE; IC %s por percentiles)",
          pct_coma(0)(probs_ic[2] - probs_ic[1])),
  sprintf("   %-16s %.5f | %.5f | %+.5f (%.5f; [%+.5f; %+.5f])", calib$medida, calib$canonico, calib$H, calib$dif,
          calib$ee, calib$ic_inf, calib$ic_sup),
  "7. Selección (referencia: Jaccard A contra B de la corrida canónica)",
  sprintf("   %s: λ.1se %.6f | %.6f; seleccionadas %d | %d; estables %d | %d; Jaccard canónico-H %.3f (A-B %.3f)",
          seleccion$familia, seleccion$lambda_1se_canon, seleccion$lambda_1se_H, seleccion$n_sel_canon,
          seleccion$n_sel_H, seleccion$n_estables_canon, seleccion$n_estables_H, seleccion$jaccard_canon_H,
          seleccion$jaccard_ref_A_B),
  "8. Post-LASSO: Hosmer-Lemeshow (p; con este n rechaza casi siempre) y umbral de Youden, canónico | H",
  sprintf("   %s: HL p %.4g | %.4g; Youden %.4f | %.4f", post$familia, post$hl_p_canon, post$hl_p_H,
          post$youden_canon, post$youden_H),
  if (is.null(ames_theta)) "   AME de θ (e07g): no disponible en un contrato" else
    sprintf("   AME de %s (e07g): %.4f (EE %.4f) | %.4f (EE %.4f); EE del modelo, no agrupado por hogar",
            ames_theta$variable, ames_theta$ame_canon, ames_theta$se_ame_canon, ames_theta$ame_H, ames_theta$se_ame_H),
  "9. Brecha entrenamiento − prueba del LASSO GLM canónico (sin ponderar; ruido ≈ 0,003: solo referencia)",
  sprintf("   G = %.4f − %.4f = %+.4f | exposición e = %s | L_max = e·G/(1 − e) = %+.4f",
          auc_train_c, part_c$auc_test, G_07s, pct_coma(1)(e_07s), Lmax_07s),
  "10. Enunciados del texto que dependen de la prueba (si cambian con H, se reescriben citando las dos particiones)",
  "   «el GLM es la única familia que HL no rechaza al 1 %»: ver las p del punto 8",
  sprintf("   «las tres familias coinciden hasta el segundo o tercer decimal» (post-LASSO): rango del AUC canónico %.4f | H %.4f",
          rango_auc_post[["canon"]], rango_auc_post[["H"]])
)
cat("\n", paste0("   ", reporte_07s, collapse = "\n"), "\n", sep = "")

contrato_07s <- list(
  script        = "e07s_particion_hogar.R",
  fecha         = Sys.time(),
  modo          = if (ESPEJO_07S) "espejo" else "hogar",
  veredicto     = veredicto_07s,
  primera_linea = linea1_07s,
  umbrales      = list(delta_auc = DIAG_PARTICION_DELTA_AUC, z = DIAG_PARTICION_Z, n_boot = N_BOOT_THETA,
                       semilla = SEED_GLOBAL, prop_entrenamiento = LASSO_PROP_ENTRENAMIENTO,
                       tol_auc = TOL_PARTICION_AUC, tol_pred = TOL_PARTICION_PRED),
  huella        = list(registrada = PARTICION_H_HUELLA, n_test_registrado = PARTICION_H_N_TEST,
                       observada = huella_h, n_test = n_test_h),
  md5_codigo    = md5_codigo_07s,
  inputs        = basename(c(canon_07s$part_A, canon_07s$glm_e07g, unname(canon_07s$contratos), archivos_h_07s)),
  chequeos_fidelidad = chequeos_07s,
  u1            = list(cruza = u1_cruza, criterio_H = res_h,
                       canonico = c07r[c("modelo_elegido", "mae_A", "mae_B", "dif_B_menos_A", "ic95_dif", "n_test")]),
  u2            = u2_07s,
  u2_cruza      = u2_cruza,
  u2_estado     = u2_estado,
  pareada       = list(n = nrow(I_07s), n_hogares = length(unique(I_07s$codusu)), n_esperado = n_I_esperado),
  exposicion    = c(prueba_hogar = mean(pc$exp_hogar), prueba_persona = mean(pc$exp_persona),
                    I_hogar = mean(I_07s$exp_hogar), I_persona = mean(I_07s$exp_persona)),
  tamanos_H     = list(estratos = estratos_h, n_train = length(part_h$y_train), n_test = length(part_h$y_test),
                       pct_formal_train = mean(part_h$y_train), pct_formal_test = mean(part_h$y_test),
                       filas_por_trimestre = filas_trim_h),
  auc_sin_parear = auc_6,
  sd_sin_parear  = sd_sin_parear,
  subgrupos      = subgrupos,
  calibracion    = calib,
  seleccion      = seleccion,
  post_lasso     = post,
  ames_theta     = ames_theta,
  brecha         = list(auc_train = auc_train_c, auc_test = part_c$auc_test, G = G_07s, exposicion = e_07s, L_max = Lmax_07s),
  rango_auc_post = rango_auc_post
)
saveRDS(contrato_07s, path_contrato_07s)
writeLines(reporte_07s, path_txt_07s)   # después del contrato: el veredicto en el .txt implica contrato escrito
cat(sprintf("\n   [✅] %s\n   [✅] %s\n", path_contrato_07s, path_txt_07s))

cat(sprintf("\n✅ e07s completado en %.1f s — %s\n", (proc.time() - t_inicio_07s)[["elapsed"]], veredicto_07s))
