# 🌟 e13f_regla_vs_empleo.R 🌟 ####
# D-104 (aprobada por Germán el 27/11/2026, «Sí, aprobado», texto de 3bb113e; agregado de la regla del INDEC aprobado:
# «Si, apruebo»): la regla reconstruida del paper y la secuencia del INDEC frente a EMPLEO, en todos los ocupados de
# los nueve trimestres observados.
#
# ORDEN (D-104, «Cómo y cuándo»): primero la FIDELIDAD con e02a y el COTEJO, después las MEDIDAS.
#   1. Fidelidad: la regla tal como la programa e02a, aplicada a la tabla conjunta de la capa 2 de la ventana,
#      reproduce del contrato de e02a de referencia\ n_indep_overlap y la distribución de combinaciones de indicadores
#      (exactas) y las tasas any_of por trimestre (0,05 pp). Si no reproduce, frena antes de leer ninguna medida.
#   2. Cotejo: la tabla conjunta del microdato y la de la capa 2, combinación por combinación, en cantidad de registros
#      y suma del ponderador, con las equivalencias de D-103 y D-104 (etiquetas de eph_full, script/new/03.condiciona.R).
#   3. Freno: entre los asalariados, la tabla PP07H × EMPLEO de la tabla conjunta es la de la medida (c) de D-103.
#   4. Medidas por trimestre y categoría ocupacional (asalariados, patrones, cuentapropistas, patrones y cuentapropistas
#      juntos, familiares, todos): (e1) discordantes por sentido y por combinación de PP05I, PP05B3, PP05K y PP06E1;
#      (e2) clasificados por una sola de las dos; (e3) coincidencia sin ponderar; (e4) diferencia de tasas ponderada en
#      pp; (e5) discordantes sobre los ocupados con EMPLEO 1 o 2; (f) no asalariados sin clasificación en EMPLEO.
#      Con la lectura (i) del indicador de facturación (la de e02a) se definen los resultados; (ii) y (iii) informan su
#      cantidad de discordantes. La secuencia del INDEC (agregado del 27/11) se mide aparte, con «ignorado» = EMPLEO 9.
#   5. Regla de resultados de D-104, como texto en el contrato.
#   «Indicador sin respuesta»: código 9, celda vacía u otro literal. El 0 (no corresponde) cuenta como respuesta.
#
# INPUTS:  insumos/indec/tabla_conjunta_D104_20261127_231219.csv y conteos_D103_20261127_231219.csv (MANIFEST.md)
#          referencia/contratos/e02a_contrato_sensibilidad_reglas.rds (fidelidad)
# OUTPUTS: DIR_CONTRATOS/e13f_contrato_regla_vs_empleo.rds; DIR_REPORTES/e13f_regla_vs_empleo.txt
# FRENOS:  F-13F-SHA, F-13F-FIDELIDAD, F-13F-C103 (asalariados = medida (c) de D-103)
# USO:     REPRO_RUTA_OUTPUTS=C:/formality_doc/rdos_prueba_D103 (suelta, D-104) y dentro de la corrida canónica.
# TIEMPO ESTIMADO: segundos.

suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(digest)
})
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

e13f_csv2 <- here::here("insumos", "indec", "tabla_conjunta_D104_20261127_231219.csv")
e13f_csv1 <- here::here("insumos", "indec", "conteos_D103_20261127_231219.csv")
e13f_e02a <- here::here("referencia", "contratos", "e02a_contrato_sensibilidad_reglas.rds")
e13f_out  <- file.path(DIR_CONTRATOS, "e13f_contrato_regla_vs_empleo.rds")
e13f_txt  <- file.path(DIR_REPORTES, "e13f_regla_vs_empleo.txt")
L <- character(0)
lin <- function(...) { x <- paste0(...); L <<- c(L, x); cat(x, "\n") }
lin("e13f: regla reconstruida y secuencia del INDEC frente a EMPLEO (D-104)")
lin("")

# ── 0. Insumos ───────────────────────────────────────────────────────────────────────────────────────────
manifest <- readLines(here::here("MANIFEST.md"), encoding = "UTF-8", warn = FALSE)
sha_ok <- vapply(c(e13f_csv2, e13f_csv1), function(f) {
  fila <- grep(paste0("^\\| *", basename(f), " *\\|"), manifest, value = TRUE)
  length(fila) == 1 && toupper(digest::digest(file = f, algo = "sha256")) ==
    toupper(sub(".*\\| *([0-9A-Fa-f]{64}) *\\|\\s*$", "\\1", fila))
}, logical(1))
hard_stop(all(sha_ok), "SHA-256 de los insumos distinto de MANIFEST.md", id = "F-13F-SHA",
          metrica = "insumos con SHA-256 igual a MANIFEST.md", valor = sum(sha_ok), umbral = 2)
hard_stop(file.exists(e13f_e02a), paste("Falta", e13f_e02a))
VENT <- VENTANA_BASE_4T
OTROS <- setdiff(TRIMESTRES_OBSERVADOS, VENT)
OBS <- TRIMESTRES_OBSERVADOS
hard_stop(length(VENT) == 4 && length(OTROS) == 5, "Los grupos de D-104 tienen que ser 4 y 5 trimestres")
GRUPOS <- list(ventana = VENT, otros = OTROS)

j <- fread(e13f_csv2, colClasses = "character", encoding = "UTF-8", na.strings = NULL)
j[, `:=`(n = as.numeric(n), suma_pondera = as.numeric(suma_pondera))]
hard_stop(setequal(unique(j$trimestre), OBS) && all(table(j$trimestre, j$fuente) > 0),
          "La tabla conjunta no tiene micro y capa 2 en los nueve trimestres observados")
jm <- j[fuente == "microdato"]; jc <- j[fuente == "capa2"]
lin("Insumos con SHA-256 igual a MANIFEST.md; tabla conjunta con ", nrow(jm), " combinaciones del microdato y ",
    nrow(jc), " de la capa 2")

# ── 1. Fidelidad con e02a (capa 2 de la ventana, regla tal como la programa e02a) ────────────────────────────
NA2 <- "(NA)"
e02a_regla <- function(x) {   # x: filas de la capa 2; "(NA)" es el NA de R
  es_asal <- x$cat_ocup == "Empleado"; es_ind <- x$cat_ocup %in% c("Cuenta Propia", "Patrón")
  aporta <- x$pp05i %in% c("Monotributista", "Monotributista social", "Autonomo o profesional")
  factura <- x$pp05b3 == "Si" | x$pp05k == "Si"
  contador <- ifelse(x$pp06e1 == NA2, NA, x$pp06e1 == "Si")
  npos <- as.integer(aporta) + as.integer(factura) + as.integer(contador)
  formal <- ifelse(x$cat_ocup == NA2, FALSE,
            ifelse(es_asal, ifelse(x$pp07h == NA2, NA, x$pp07h == "Si"),
            ifelse(es_ind, npos >= 1, FALSE)))
  list(es_ind = es_ind & x$cat_ocup != NA2, aporta = aporta, factura = factura, contador = contador, formal = formal)
}
c02 <- readRDS(e13f_e02a)
xv <- jc[trimestre %in% VENT]; r02 <- e02a_regla(xv)
ind <- data.table(aporta = r02$aporta, factura = r02$factura, contador = r02$contador, n = xv$n)[r02$es_ind]
dist <- ind[, .(n = sum(n)), by = .(contributes = ifelse(aporta, "Yes", "No"), invoices = ifelse(factura, "Yes", "No"),
                                       accounting = ifelse(contador, "Yes", "No"))]
ref_dist <- as.data.table(c02$distribucion)[, .(contributes, invoices, accounting, n_ref = as.numeric(n))]
cmp_dist <- merge(dist, ref_dist, by = c("contributes", "invoices", "accounting"), all = TRUE)
cmp_dist[is.na(n), n := 0][is.na(n_ref), n_ref := 0]
tasa <- xv[, .(formal = r02$formal, n, suma_pondera, trimestre)][!is.na(formal),
         .(any_of = 100 * sum(suma_pondera[formal]) / sum(suma_pondera)), by = trimestre]
tasa[, quarter := sub("_T", "Q", trimestre)]
ref_t <- as.data.table(c02$tasas)[quarter != "Mean", .(quarter, any_of_ref = any_of)]
cmp_t <- merge(tasa, ref_t, by = "quarter", all = TRUE)
fid_ok <- c(n_indep = sum(ind$n) == c02$n_indep_overlap,
            distribucion = all(cmp_dist$n == cmp_dist$n_ref),
            tasas = nrow(cmp_t) == 4 && all(abs(cmp_t$any_of - cmp_t$any_of_ref) <= 0.05 + 1e-9))
lin("── 1. Fidelidad con e02a (capa 2 de la ventana) ──")
lin("Independientes: ", sum(ind$n), " (referencia ", c02$n_indep_overlap, ")")
for (i in seq_len(nrow(cmp_dist))) with(cmp_dist[i], lin(sprintf("   aporta %-3s factura %-3s contador %-3s %6.0f (referencia %6.0f)",
                                                                  contributes, invoices, accounting, n, n_ref)))
for (i in seq_len(nrow(cmp_t))) with(cmp_t[i], lin(sprintf("   %s any_of %.3f %% (referencia %.1f)", quarter, any_of, any_of_ref)))
hard_stop(all(fid_ok), paste("La regla de e02a no reproduce su contrato de referencia en:",
                             paste(names(fid_ok)[!fid_ok], collapse = ", "), "(D-104: no se lee ninguna medida)"),
          id = "F-13F-FIDELIDAD", metrica = "partes de la fidelidad con e02a que reproducen", valor = sum(fid_ok), umbral = 3)

# ── 2. Cotejo microdato contra capa 2 ────────────────────────────────────────────────────────────────────
SINO <- c("1" = "Si", "2" = "No", "9" = "Ns/Nr", "0" = "No corresponde")
MAPAS <- list(cat_ocup = c("1" = "Patrón", "2" = "Cuenta Propia", "3" = "Empleado", "4" = "Familiar"),
              pp07h = SINO,
              pp05i = c("1" = "Monotributista", "2" = "Monotributista social", "3" = "Autonomo o profesional",
                        "4" = "Ninguno", "9" = "Ns/Nr", "0" = "No corresponde"),
              pp05b3 = SINO, pp05k = SINO, pp06e1 = SINO, pp06a = SINO,
              pp06e = c("1" = "Jurídica", "2" = "Otra forma legal", "3" = "De hecho", "9" = "Ns/Nr", "0" = "No corresponde"),
              pp05j = c("1" = "No inscripto", "2" = "Dejo de pagar", "3" = "Otro", "9" = "Ns/Nr", "0" = "No corresponde"),
              empleo = c("1" = "Formal oficial", "2" = "Informal oficial", "9" = "Ns/Nr", "0" = "No corresponde"))
VARS <- names(MAPAS)
mm <- copy(jm); cc <- copy(jc)
for (v in VARS) {
  x <- unname(MAPAS[[v]][mm[[v]]]); x[is.na(x)] <- "(faltante)"; set(mm, j = v, value = x)
  y <- cc[[v]]; y[!y %in% MAPAS[[v]]] <- "(faltante)"; set(cc, j = v, value = y)
}
agg <- function(t) t[, .(n = sum(n), p = sum(suma_pondera)), by = c("trimestre", VARS)]
cot <- merge(agg(mm), agg(cc), by = c("trimestre", VARS), all = TRUE, suffixes = c("_micro", "_capa2"))
for (k in c("n_micro", "p_micro", "n_capa2", "p_capa2")) set(cot, which(is.na(cot[[k]])), k, 0)
cot[, ok := n_micro == n_capa2 & abs(p_micro - p_capa2) < 1e-6]
cot_trim <- cot[, .(combinaciones = .N, distintas = sum(!ok)), by = trimestre]
cot_ver <- lapply(GRUPOS, function(g) all(cot[trimestre %in% g]$ok))
lin("")
lin("── 2. Cotejo de las tablas conjuntas (combinación por combinación, registros y ponderador) ──")
for (g in names(GRUPOS)) lin(sprintf("%-8s %s", g, if (cot_ver[[g]]) "cierra" else "NO CIERRA"))
for (i in seq_len(nrow(cot_trim))) with(cot_trim[i], lin(sprintf("   %s %4d combinaciones, %d distintas", trimestre, combinaciones, distintas)))
if (any(!cot$ok)) { lin("   Combinaciones distintas (primeras 30):")
  x <- cot[ok == FALSE][seq_len(min(30, sum(!cot$ok)))]
  for (i in seq_len(nrow(x))) lin("   ", paste(unlist(x[i, c("trimestre", VARS), with = FALSE]), collapse = " | "),
                                  sprintf(" : micro %g, capa 2 %g", x$n_micro[i], x$n_capa2[i])) }

# ── 3. Asalariados: la tabla de (e1) es la de la medida (c) de D-103 ──────────────────────────────────────
c1 <- fread(e13f_csv1, colClasses = "character", encoding = "UTF-8", na.strings = NULL)[
  fuente == "microdato" & universo == "asalariados" & variable == "PP07H" & variable2 == "EMPLEO",
  .(trimestre, pp07h = codigo, empleo = codigo2, n_103 = as.numeric(n))]
c104 <- jm[cat_ocup == "3", .(n_104 = sum(n)), by = .(trimestre, pp07h, empleo)]
x <- merge(c1, c104, by = c("trimestre", "pp07h", "empleo"), all = TRUE)
x[is.na(n_103), n_103 := 0][is.na(n_104), n_104 := 0]
hard_stop(all(x$n_103 == x$n_104), "Entre los asalariados, PP07H × EMPLEO de la tabla conjunta no es la medida (c) de D-103",
          id = "F-13F-C103", metrica = "celdas distintas", valor = sum(x$n_103 != x$n_104), umbral = 0)

# ── 4. Clases y medidas (microdato) ──────────────────────────────────────────────────────────────────────
SINRESP <- function(v) !v %in% c("0", "1", "2", "3", "4")   # 9, vacía u otro literal (los códigos válidos de estas preguntas)
m <- copy(jm)
m[, cat := fcase(cat_ocup == "3", "asalariados", cat_ocup == "1", "patrones", cat_ocup == "2", "cuentapropistas",
                 cat_ocup == "4", "familiares", default = "otra")]
m[, emp := fcase(empleo == "1", "F", empleo == "2", "I", empleo == "9", "G", default = NA_character_)]
pycp <- m$cat %in% c("patrones", "cuentapropistas")
aporta <- m$pp05i %in% c("1", "2", "3"); cont <- m$pp06e1 == "1"
fact <- list(i = m$pp05b3 == "1" | m$pp05k == "1",
             ii = m$pp05b3 == "1" & m$pp05k != "2",
             iii = m$pp05b3 == "1" | (m$pp05k == "1" & m$pp05b3 %in% c("0", "(vacia)")))
regla_paper <- function(f) fcase(m$cat == "asalariados" & m$pp07h == "1", "F", m$cat == "asalariados" & m$pp07h == "2", "I",
                                 pycp & (aporta | f | cont), "F", pycp, "I", m$cat == "familiares", "I", default = NA_character_)
for (k in names(fact)) set(m, j = paste0("r_", k), value = regla_paper(fact[[k]]))
# Secuencia del INDEC (agregado del 27/11 a D-104)
sec <- rep(NA_character_, nrow(m)); paso <- rep(NA_character_, nrow(m))
sec[m$cat == "asalariados"] <- fcase(m$pp07h[m$cat == "asalariados"] == "1", "F", m$pp07h[m$cat == "asalariados"] == "2", "I", default = "G")
sec[m$cat == "familiares"] <- "I"
idx <- which(pycp)
s <- rep(NA_character_, length(idx)); p <- rep(NA_character_, length(idx)); x <- m[idx]
r1 <- x$pp06a == "1" & x$pp06e %in% c("1", "2"); s[r1] <- "F"; p[r1] <- "1"
r2 <- is.na(s) & x$pp05i %in% c("1", "2", "3"); s[r2] <- "F"; p[r2] <- "2"
r3 <- is.na(s) & x$pp05i == "4" & x$pp05j == "1"; s[r3] <- "I"; p[r3] <- "3"
r4f <- is.na(s) & x$pp05k == "1"; s[r4f] <- "F"; p[r4f] <- "4"
r4i <- is.na(s) & x$pp05k == "2"; s[r4i] <- "I"; p[r4i] <- "4"
r5 <- is.na(s) & x$pp06a == "1" & !x$pp06e %in% c("1", "2")
s[r5] <- fcase(x$pp06e1[r5] == "1", "F", x$pp06e1[r5] == "2", "I", default = "G"); p[r5] <- "5"
s[is.na(s)] <- "G"; p[is.na(p)] <- "5_sin_socios"
sec[idx] <- s; paso[idx] <- p
m[, `:=`(r_indec = sec, paso_indec = paso, llega_3 = pycp & pp05i == "4")]
rm(x, s, p)

CATS <- list(asalariados = "asalariados", patrones = "patrones", cuentapropistas = "cuentapropistas",
             patrones_y_cuentapropistas = c("patrones", "cuentapropistas"), familiares = "familiares", todos = unique(m$cat))
medidas <- function(col, clases_validas = c("F", "I")) rbindlist(lapply(OBS, function(q) rbindlist(lapply(names(CATS), function(k) {
  x <- m[trimestre == q & cat %in% CATS[[k]]]
  r <- x[[col]]; both <- x$emp %in% clases_validas & r %in% clases_validas
  disc <- both & x$emp != r
  emp_fi <- x$emp %in% c("F", "I"); r_fi <- r %in% c("F", "I")
  data.table(trimestre = q, categoria = k, n = sum(x$n), con_ambas = sum(x$n[both]),
             disc = sum(x$n[disc]), disc_regla_F_emp_I = sum(x$n[disc & r == "F" & x$emp == "I"]),
             disc_regla_I_emp_F = sum(x$n[disc & r == "I" & x$emp == "F"]),
             e3 = sum(x$n[both & !disc]) / sum(x$n[both]),
             e4_pp = 100 * (sum(x$suma_pondera[r_fi & r == "F"]) / sum(x$suma_pondera[r_fi]) -
                              sum(x$suma_pondera[emp_fi & x$emp == "F"]) / sum(x$suma_pondera[emp_fi])),
             e5 = sum(x$n[disc]) / sum(x$n[emp_fi]),
             solo_emp = sum(x$n[emp_fi & !r_fi]),
             solo_regla_F = sum(x$n[r_fi & !emp_fi & r == "F"]),
             solo_regla_I_validas = sum(x$n[r_fi & !emp_fi & r == "I" & x$cat %in% c("patrones", "cuentapropistas") &
                                            !SINRESP(x$pp05i) & !SINRESP(x$pp05b3) & !SINRESP(x$pp05k) & !SINRESP(x$pp06e1)]),
             solo_regla_I_sin_resp = sum(x$n[r_fi & !emp_fi & r == "I" & x$cat %in% c("patrones", "cuentapropistas") &
                                             (SINRESP(x$pp05i) | SINRESP(x$pp05b3) | SINRESP(x$pp05k) | SINRESP(x$pp06e1))]),
             solo_regla_I_familiares = sum(x$n[r_fi & !emp_fi & r == "I" & x$cat == "familiares"]),
             disc_imputa_1 = sum(x$n[disc & x$imputa == "1"]))
}))))
med_i <- medidas("r_i")
med_ii <- medidas("r_ii"); med_iii <- medidas("r_iii")
med_indec <- medidas("r_indec", c("F", "I", "G"))
f_med <- rbindlist(lapply(OBS, function(q) rbindlist(lapply(c("patrones", "cuentapropistas", "familiares", "no_asalariados"), function(k) {
  x <- m[trimestre == q & (if (k == "no_asalariados") cat %in% c("patrones", "cuentapropistas", "familiares") else cat == k)]
  sin <- !x$emp %in% c("F", "I")
  data.table(trimestre = q, categoria = k, num = sum(x$n[sin]), den = sum(x$n), f_uw = sum(x$n[sin]) / sum(x$n),
             num_p = sum(x$suma_pondera[sin]), den_p = sum(x$suma_pondera), f_w = sum(x$suma_pondera[sin]) / sum(x$suma_pondera))
}))))
combos_disc <- m[!is.na(emp) & emp %in% c("F", "I") & r_i %in% c("F", "I") & emp != r_i,
                 .(n = sum(n)), by = .(trimestre, cat, sentido = paste0("regla ", r_i, " / EMPLEO ", emp), pp05i, pp05b3, pp05k, pp06e1)][order(trimestre, -n)]
lecturas <- data.table(lectura = c("i", "ii", "iii"),
                       disc_ventana = c(sum(med_i[trimestre %in% VENT & categoria == "todos"]$disc),
                                        sum(med_ii[trimestre %in% VENT & categoria == "todos"]$disc),
                                        sum(med_iii[trimestre %in% VENT & categoria == "todos"]$disc)))
indec_pasos <- m[cat %in% c("patrones", "cuentapropistas"), .(n = sum(n)), by = .(trimestre, paso_indec, r_indec, emp)][order(trimestre, paso_indec)]
fam_emp <- m[cat == "familiares", .(n = sum(n)), by = .(trimestre, empleo)]
inf_tablas <- list(
  pp05b3_x_pp05k = m[pycp, .(n = sum(n)), by = .(trimestre, pp05b3, pp05k)],
  pp05i_x_pp05b3 = m[pycp, .(n = sum(n)), by = .(trimestre, pp05i, pp05b3)],
  pp05i_x_pp05k = m[pycp, .(n = sum(n)), by = .(trimestre, pp05i, pp05k)],
  pp06e1 = m[pycp, .(n = sum(n)), by = .(trimestre, pp06e1)])

# ── 5. Informe y regla de resultados ─────────────────────────────────────────────────────────────────────
res_grupo <- function(mm, g) mm[trimestre %in% GRUPOS[[g]], .(disc = sum(disc), e3_min = min(e3), e4_max_abs = max(abs(e4_pp)),
                                                              e5_max = max(e5)), by = categoria]
lin("")
lin("── 4. Medidas, regla reconstruida del paper con la lectura (i) de facturación ──")
lin(sprintf("%-8s %-27s %6s %6s %5s %5s %5s %8s %8s %7s", "trim", "categoría", "n", "ambas", "disc", "F/I", "I/F", "(e3)%", "(e4)pp", "(e5)%"))
for (i in seq_len(nrow(med_i))) with(med_i[i], lin(sprintf("%-8s %-27s %6.0f %6.0f %5.0f %5.0f %5.0f %8.3f %8.3f %7.3f", trimestre,
  categoria, n, con_ambas, disc, disc_regla_F_emp_I, disc_regla_I_emp_F, 100 * e3, e4_pp, 100 * e5)))
lin("")
lin("(e2), clasificados por una sola de las dos (lectura i, todos los ocupados):")
for (i in which(med_i$categoria == "todos")) with(med_i[i], lin(sprintf("   %s solo EMPLEO %4.0f | solo regla: formales %4.0f, informales con respuestas válidas %4.0f, informales con algún indicador sin respuesta %4.0f, familiares %4.0f",
  trimestre, solo_emp, solo_regla_F, solo_regla_I_validas, solo_regla_I_sin_resp, solo_regla_I_familiares)))
lin("")
lin("(f), no asalariados sin clasificación en EMPLEO:")
for (i in seq_len(nrow(f_med))) with(f_med[i], lin(sprintf("   %s %-16s %4.0f de %5.0f (%.3f %% sin ponderar, %.3f %% ponderado)",
  trimestre, categoria, num, den, 100 * f_uw, 100 * f_w)))
lin("")
lin("Lecturas del indicador de facturación, discordantes en la ventana: ", paste(lecturas$lectura, lecturas$disc_ventana, sep = " = ", collapse = " | "),
    " (menos discordantes: ", paste(lecturas$lectura[lecturas$disc_ventana == min(lecturas$disc_ventana)], collapse = ", "), ")")
lin("Secuencia del INDEC, discordantes (con «ignorado» = EMPLEO 9): ventana ", sum(med_indec[trimestre %in% VENT & categoria == "todos"]$disc),
    " | otros ", sum(med_indec[trimestre %in% OTROS & categoria == "todos"]$disc))
lin("Patrones y cuentapropistas que llegan a la elección (3) (PP05I = 4): ventana ", sum(m[trimestre %in% VENT & llega_3]$n),
    " | a la elección (5): ", sum(m[trimestre %in% VENT & paso_indec == "5"]$n), " | sin socios al final: ", sum(m[trimestre %in% VENT & paso_indec == "5_sin_socios"]$n))
lin("Discordantes con IMPUTA = 1 (lectura i, ventana): ", sum(med_i[trimestre %in% VENT & categoria == "todos"]$disc_imputa_1))

disc_vent <- sum(med_i[trimestre %in% VENT & categoria == "todos"]$disc)
leible <- cot_ver$ventana
resultado <- list(
  ventana = if (!leible) "no se lee: el cotejo de la ventana no cierra (rige lo que fija D-103 para ese caso)" else
    if (disc_vent == 0) "resultado 1, ningún discordante en la ventana: el modelo sigue prediciendo EMPLEO y la corrida canónica no cambia; el paper corrige las l. 458, 969, 979 y 1298 y la l. 965 cita el contrato" else
      paste0("resultado 2, ", disc_vent, " discordantes en la ventana: la regla reconstruida no reproduce EMPLEO; se saca «This replicates the official INDEC algorithm» (l. 965) y cambia la l. 458; Germán elige, antes de la corrida canónica, qué clasificación extiende el modelo hacia atrás (recomendación de Paper 13, escrita antes de ver la tabla: EMPLEO)"),
  otros = "el contrato guarda las mismas medidas; el paper las cita en la oración propia que D-103 fija para esos cinco trimestres",
  todos = paste0("la l. 2412 cambia «below 4%» por (f) de la ventana, ponderada, con su cantidad de registros (máximo ",
                 sprintf("%.2f %%", 100 * max(f_med[trimestre %in% VENT & categoria == "no_asalariados"]$f_w)), "); en la l. 969 «Non-wage agreement is also high» se reemplaza por (e3) de patrones y cuentapropistas (mínimo de la ventana ",
                 sprintf("%.3f %%", 100 * min(med_i[trimestre %in% VENT & categoria == "patrones_y_cuentapropistas"]$e3)), ")"))
lin("")
lin("── Resultado (regla de D-104) ──")
for (k in names(resultado)) lin(k, ": ", resultado[[k]])

contrato_e13f <- list(
  script = "e13f_regla_vs_empleo.R", decision = "D-104",
  insumos = basename(c(e13f_csv2, e13f_csv1)),
  sha256_insumos = toupper(vapply(c(e13f_csv2, e13f_csv1), function(f) digest::digest(file = f, algo = "sha256"), "")),
  grupos = GRUPOS,
  fidelidad_e02a = list(ok = fid_ok, distribucion = cmp_dist, tasas = cmp_t, n_indep = sum(ind$n)),
  cotejo = list(veredicto = cot_ver, por_trimestre = cot_trim, distintas = cot[ok == FALSE]),
  medidas_lectura_i = med_i, medidas_lectura_ii = med_ii, medidas_lectura_iii = med_iii, lecturas_facturacion = lecturas,
  medidas_secuencia_indec = med_indec, pasos_secuencia_indec = indec_pasos,
  f_no_asalariados = f_med, discordantes_por_combinacion = combos_disc,
  resumen = lapply(names(GRUPOS), function(g) list(lectura_i = res_grupo(med_i, g), secuencia_indec = res_grupo(med_indec, g))) |>
    setNames(names(GRUPOS)),
  informativas = c(inf_tablas, list(familiares_empleo = fam_emp)),
  resultado = resultado)
saveRDS(contrato_e13f, e13f_out)
writeLines(L, e13f_txt, useBytes = FALSE)
cat("\nContrato: ", e13f_out, "\nInforme:  ", e13f_txt, "\n")
