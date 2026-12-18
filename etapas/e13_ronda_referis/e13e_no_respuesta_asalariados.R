# 🌟 e13e_no_respuesta_asalariados.R 🌟 ####
# D-103 (aprobada por Germán el 27/11/2026, «Sí, aprobado», texto de 3d2ebf3): no respuesta de PP07H y de EMPLEO entre
# los asalariados, en el microdato del INDEC, con el cotejo contra la capa 2.
#
# OBJETIVO: sobre los conteos congelados (insumos/indec/conteos_D103_20261127_231219.csv, SHA-256 en MANIFEST.md),
#   1. el COTEJO microdato contra capa 2, celda por celda, en cantidad de registros y suma del ponderador: ocupados,
#      asalariados, PP07H contra desc_jubilatorio_asalariado, condicion_formalidad sobre todos los ocupados y, en los
#      trimestres observados, EMPLEO contra formalidad_empleo. Veredicto por grupo de trimestres y por variable;
#   2. las MEDIDAS por trimestre, sin ponderar y ponderadas, con numerador y denominador:
#      (a) asalariados sin «sí» ni «no» en PP07H, abierta en 9, celda vacía, 0 y otro literal;
#      (b) asalariados sin clasificación en EMPLEO, misma apertura (trimestres observados);
#      (c) coincidencia entre PP07H y EMPLEO, sin ponderar (observados), con la tabla cruzada completa;
#      (d) cota del efecto sobre la tasa de formalidad de los ocupados, en pp (observados);
#   3. las INFORMATIVAS (IMPUTA, ESTADO 0, CAT_OCUP 0 o 9, no asalariados con PP07H 1 o 2, asalariados de la ventana
#      frente al log de e09h; desde Tesis 43, no asalariados en total y con PP07H 0, y cuentapropistas con PP07H 2);
#   4. la REGLA DE RESULTADOS de D-103 («Qué pasa con cada resultado»), como texto en el contrato.
#   Grupos: ventana (VENTANA_BASE_4T), otros observados (TRIMESTRES_OBSERVADOS fuera de la ventana), anteriores al
#   rediseño (TRIMESTRES_PANEL antes de PRIMER_TRIMESTRE_REDISENO). (a), (b) y (d): máximo del grupo; (c): mínimo.
#   Las comparaciones usan la fracción exacta; una medida es cero cuando su numerador es cero registros.
#
# INPUTS:  insumos/indec/conteos_D103_20261127_231219.csv (MANIFEST.md, sección insumos\indec\)
# OUTPUTS: DIR_CONTRATOS/e13e_contrato_no_respuesta.rds   (sin fecha: dos pasadas dan el mismo archivo)
#          DIR_REPORTES/e13e_no_respuesta.txt
# FRENOS:  F-13E-SHA (insumo distinto del congelado), F-13E-GRUPOS (4, 5 y 28 trimestres), F-13E-CSV (cada trimestre
#          con todas sus tablas y sin códigos de CAT_OCUP fuera de 1 a 4, 0 y 9).
# USO:     D-103 la corre dos veces: suelta, con REPRO_RUTA_OUTPUTS=C:/formality_doc/rdos_prueba_D103, y dentro de la
#          corrida canónica con la etapa e13_ronda_referis (§3.9 del plan de la regla A).
# TIEMPO ESTIMADO: segundos; memoria mínima.

suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(digest)
})
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

e13e_csv  <- here::here("insumos", "indec", "conteos_D103_20261127_231219.csv")
e13e_out  <- file.path(DIR_CONTRATOS, "e13e_contrato_no_respuesta.rds")
e13e_txt  <- file.path(DIR_REPORTES, "e13e_no_respuesta.txt")
E13E_ASAL_E09H <- c("2024_T4" = 15292L, "2025_T1" = 14627L, "2025_T2" = 14752L, "2025_T3" = 14430L)  # D-103: log de e09h del 22/09 (vintage D-020)
L <- character(0)
lin <- function(...) { x <- paste0(...); L <<- c(L, x); cat(x, "\n") }

lin("e13e: no respuesta de PP07H y EMPLEO entre los asalariados (D-103)")
lin("")

# ── 1. Insumo y grupos ───────────────────────────────────────────────────────────────────────────────────
manifest <- readLines(here::here("MANIFEST.md"), encoding = "UTF-8", warn = FALSE)
fila <- grep(paste0("^\\| *", basename(e13e_csv), " *\\|"), manifest, value = TRUE)
hard_stop(length(fila) == 1, paste("MANIFEST.md no tiene una sola fila de", basename(e13e_csv)))
sha_esp <- toupper(sub(".*\\| *([0-9A-Fa-f]{64}) *\\|\\s*$", "\\1", fila))
sha_obs <- toupper(digest::digest(file = e13e_csv, algo = "sha256"))
hard_stop(sha_obs == sha_esp, paste("SHA-256 del insumo distinto de MANIFEST.md:", basename(e13e_csv)),
          id = "F-13E-SHA", metrica = "SHA-256 igual a MANIFEST.md", valor = as.numeric(sha_obs == sha_esp), umbral = 1)

VENT <- VENTANA_BASE_4T
OTROS <- setdiff(TRIMESTRES_OBSERVADOS, VENT)
PREV <- TRIMESTRES_PANEL[TRIMESTRES_PANEL < PRIMER_TRIMESTRE_REDISENO]
OBS <- c(OTROS[OTROS < VENT[1]], VENT, OTROS[OTROS > VENT[length(VENT)]])
hard_stop(length(VENT) == 4 && length(OTROS) == 5 && length(PREV) == 28 && all(VENT %in% TRIMESTRES_OBSERVADOS),
          "Los grupos de D-103 tienen que ser 4, 5 y 28 trimestres", id = "F-13E-GRUPOS",
          metrica = "trimestres por grupo", valor = length(VENT) * 100 + length(OTROS) * 10 + length(PREV), umbral = 478)
GRUPOS <- list(ventana = VENT, otros = OTROS, anteriores = PREV)

d <- fread(e13e_csv, colClasses = "character", encoding = "UTF-8", na.strings = NULL)
d[, `:=`(n = as.numeric(n), suma_pondera = as.numeric(suma_pondera))]
# data.table: una columna taparía a un argumento homónimo; se filtra con vectores lógicos explícitos
tab <- function(q, f, u, v1, v2 = "") d[d$trimestre == q & d$fuente == f & d$universo == u & d$variable == v1 & d$variable2 == v2]
for (q in TRIMESTRES_PANEL) {
  necesarias <- list(c("microdato", "todos", "ESTADO", ""), c("microdato", "ocupados", "CAT_OCUP", "PP07H"),
                     c("microdato", "ocupados", "CAT_OCUP", "IMPUTA"), c("microdato", "asalariados", "PP07H", "IMPUTA"),
                     c("capa2", "todos", "condicion_actividad", ""),
                     c("capa2", "ocupados", "categoria_ocupacional", "desc_jubilatorio_asalariado"),
                     c("capa2", "ocupados", "categoria_ocupacional", "condicion_formalidad"))
  if (q %in% OBS) necesarias <- c(necesarias, list(c("microdato", "ocupados", "CAT_OCUP", "EMPLEO"),
                                                  c("microdato", "asalariados", "PP07H", "EMPLEO"),
                                                  c("capa2", "ocupados", "categoria_ocupacional", "formalidad_empleo")))
  faltan <- vapply(necesarias, function(x) nrow(tab(q, x[1], x[2], x[3], x[4])) == 0, logical(1))
  hard_stop(!any(faltan), paste0(q, ": faltan tablas en el CSV"), id = NULL)
  cats <- unique(tab(q, "microdato", "ocupados", "CAT_OCUP", "PP07H")$codigo)
  hard_stop(all(cats %in% c("1", "2", "3", "4", "0", "9")), paste0(q, ": CAT_OCUP con códigos inesperados: ", paste(cats, collapse = ", ")))
}
hard_stop(TRUE, "", id = "F-13E-CSV", metrica = "trimestres con todas sus tablas", valor = length(TRIMESTRES_PANEL),
          umbral = 37)
lin("Insumo ", basename(e13e_csv), ": SHA-256 igual a MANIFEST.md; ", nrow(d), " filas; 37 trimestres con todas sus tablas")
lin("Grupos: ventana ", paste(VENT, collapse = ", "), " | otros observados ", paste(OTROS, collapse = ", "),
    " | anteriores al rediseño ", PREV[1], " a ", PREV[length(PREV)], " (", length(PREV), ")")

# ── 2. Cotejo microdato contra capa 2 ────────────────────────────────────────────────────────────────────
MAP_PP07H  <- c("1" = "Si", "2" = "No", "9" = "Ns/Nr", "0" = "No corresponde")
MAP_EMPLEO <- c("1" = "Formal oficial", "2" = "Informal oficial", "9" = "Ns/Nr", "0" = "No corresponde")
mapear <- function(cod, mapa) { x <- unname(mapa[cod]); x[is.na(x)] <- "(faltante)"; x }
a_faltante <- function(lab, validos) { lab[!lab %in% validos] <- "(faltante)"; lab }
agregar <- function(lab, n, p) { t <- data.table(celda = lab, n = n, p = p)[, .(n = sum(n), p = sum(p)), by = celda]; t }
comparar <- function(m, c2) {
  x <- merge(m, c2, by = "celda", all = TRUE, suffixes = c("_micro", "_capa2"))
  for (k in c("n_micro", "p_micro", "n_capa2", "p_capa2")) set(x, which(is.na(x[[k]])), k, 0)
  x[, ok := n_micro == n_capa2 & abs(p_micro - p_capa2) < 1e-6]
  x
}
cotejo <- list()
for (q in TRIMESTRES_PANEL) {
  mo  <- tab(q, "microdato", "ocupados", "CAT_OCUP", "PP07H")
  c2o <- tab(q, "capa2", "ocupados", "categoria_ocupacional", "desc_jubilatorio_asalariado")
  c2t <- tab(q, "capa2", "todos", "condicion_actividad")
  c2f <- tab(q, "capa2", "ocupados", "categoria_ocupacional", "condicion_formalidad")
  base <- comparar(
    data.table(celda = c("ocupados", "asalariados"), n = c(sum(mo$n), sum(mo[codigo == "3"]$n)),
               p = c(sum(mo$suma_pondera), sum(mo[codigo == "3"]$suma_pondera))),
    data.table(celda = c("ocupados", "asalariados"), n = c(sum(c2t[codigo == "Ocupado"]$n), sum(c2o[codigo == "Empleado"]$n)),
               p = c(sum(c2t[codigo == "Ocupado"]$suma_pondera), sum(c2o[codigo == "Empleado"]$suma_pondera))))
  ma <- mo[codigo == "3"]; ca <- c2o[codigo == "Empleado"]
  pp <- comparar(agregar(mapear(ma$codigo2, MAP_PP07H), ma$n, ma$suma_pondera),
                 agregar(a_faltante(ca$codigo2, MAP_PP07H), ca$n, ca$suma_pondera))
  cf_micro <- ifelse(mo$codigo == "3" & mo$codigo2 == "1", "Formal",
              ifelse(mo$codigo2 == "2", "No formal", ifelse(mo$codigo2 == "0", "No corresponde", "(resto)")))
  cf <- comparar(agregar(cf_micro, mo$n, mo$suma_pondera),
                 agregar(a_faltante(c2f$codigo2, c("Formal", "No formal", "No corresponde")) |>
                           (\(x) { x[x == "(faltante)"] <- "(resto)"; x })(), c2f$n, c2f$suma_pondera))
  em <- NULL
  if (q %in% OBS) {
    me <- tab(q, "microdato", "ocupados", "CAT_OCUP", "EMPLEO")[codigo == "3"]
    ce <- tab(q, "capa2", "ocupados", "categoria_ocupacional", "formalidad_empleo")[codigo == "Empleado"]
    em <- comparar(agregar(mapear(me$codigo2, MAP_EMPLEO), me$n, me$suma_pondera),
                   agregar(a_faltante(ce$codigo2, MAP_EMPLEO), ce$n, ce$suma_pondera))
  }
  cotejo[[q]] <- list(base = base, pp07h = pp, condicion_formalidad = cf, empleo = em,
                      ok_base = all(base$ok), ok_pp07h = all(pp$ok) && all(cf$ok), ok_empleo = if (is.null(em)) NA else all(em$ok))
}
veredicto <- lapply(GRUPOS, function(g) {
  v <- list(base = all(vapply(cotejo[g], `[[`, logical(1), "ok_base")),
            pp07h = all(vapply(cotejo[g], `[[`, logical(1), "ok_pp07h")),
            empleo = if (all(g %in% OBS)) all(vapply(cotejo[g], `[[`, logical(1), "ok_empleo")) else NA)
  v$habilita_a <- v$base && v$pp07h
  v$habilita_b <- if (is.na(v$empleo)) NA else v$base && v$empleo
  v$habilita_cd <- if (is.na(v$empleo)) NA else v$base && v$pp07h && v$empleo
  v
})
lin("")
lin("── Cotejo microdato contra capa 2 (cantidad de registros y suma del ponderador, celda por celda) ──")
for (g in names(GRUPOS)) {
  v <- veredicto[[g]]
  lin(sprintf("%-10s ocupados y asalariados: %s | PP07H y condicion_formalidad: %s | EMPLEO: %s", g,
              if (v$base) "cierra" else "NO CIERRA", if (v$pp07h) "cierra" else "NO CIERRA",
              if (is.na(v$empleo)) "no corresponde" else if (v$empleo) "cierra" else "NO CIERRA"))
}
for (q in TRIMESTRES_PANEL) for (k in c("base", "pp07h", "condicion_formalidad", "empleo")) {
  x <- cotejo[[q]][[k]]
  if (!is.null(x) && !all(x$ok)) for (i in which(!x$ok))
    lin(sprintf("   %s %s, celda %s: microdato %g registros (%.0f) | capa 2 %g registros (%.0f)", q, k, x$celda[i],
                x$n_micro[i], x$p_micro[i], x$n_capa2[i], x$p_capa2[i]))
}

# ── 3. Medidas por trimestre ─────────────────────────────────────────────────────────────────────────────
COMP <- function(cod) ifelse(cod == "9", "codigo_9", ifelse(cod == "(vacia)", "vacia", ifelse(cod == "0", "codigo_0", "otro")))
apertura <- function(t) {
  t <- t[!codigo2 %in% c("1", "2")]
  comp <- c("codigo_9", "vacia", "codigo_0", "otro")
  data.table(componente = comp,
             n = vapply(comp, function(k) sum(t$n[COMP(t$codigo2) == k]), numeric(1)),
             p = vapply(comp, function(k) sum(t$suma_pondera[COMP(t$codigo2) == k]), numeric(1)))
}
med <- rbindlist(lapply(TRIMESTRES_PANEL, function(q) {
  mo <- tab(q, "microdato", "ocupados", "CAT_OCUP", "PP07H"); ma <- mo[codigo == "3"]
  n_ocu <- sum(mo$n); p_ocu <- sum(mo$suma_pondera); n_as <- sum(ma$n); p_as <- sum(ma$suma_pondera)
  aa <- apertura(ma)
  r <- data.table(trimestre = q, grupo = names(GRUPOS)[vapply(GRUPOS, function(g) q %in% g, logical(1))],
                  n_ocupados = n_ocu, p_ocupados = p_ocu, n_asal = n_as, p_asal = p_as,
                  a_num_n = sum(aa$n), a_num_p = sum(aa$p), a_nr_n = sum(aa$n[1:2]), a_nr_p = sum(aa$p[1:2]),
                  a_9 = aa$n[1], a_vacia = aa$n[2], a_0 = aa$n[3], a_otro = aa$n[4],
                  b_num_n = NA_real_, b_num_p = NA_real_, b_9 = NA_real_, b_vacia = NA_real_, b_0 = NA_real_, b_otro = NA_real_,
                  c_coinc_n = NA_real_, c_den_n = NA_real_, d_num_p = NA_real_)
  if (q %in% OBS) {
    me <- tab(q, "microdato", "ocupados", "CAT_OCUP", "EMPLEO")[codigo == "3"]; bb <- apertura(me)
    x <- tab(q, "microdato", "asalariados", "PP07H", "EMPLEO")
    r[, `:=`(b_num_n = sum(bb$n), b_num_p = sum(bb$p), b_9 = bb$n[1], b_vacia = bb$n[2], b_0 = bb$n[3], b_otro = bb$n[4],
             c_coinc_n = sum(x[(codigo == "1" & codigo2 == "1") | (codigo == "2" & codigo2 == "2")]$n), c_den_n = sum(x$n),
             d_num_p = sum(x[!codigo %in% c("1", "2") | !codigo2 %in% c("1", "2")]$suma_pondera))]
  }
  r
}))
med[, `:=`(a_uw = a_num_n / n_asal, a_w = a_num_p / p_asal, a_nr_uw = a_nr_n / n_asal, a_nr_w = a_nr_p / p_asal,
           b_uw = b_num_n / n_asal, b_w = b_num_p / p_asal, c_uw = c_coinc_n / c_den_n, d_pp = 100 * d_num_p / p_ocupados)]
lin("")
lin("── Medidas por trimestre (a y b en % de los asalariados; c en % sin ponderar; d en puntos porcentuales) ──")
lin(sprintf("%-8s %-10s %6s | %-24s | %-24s | %-14s | %s", "trim", "grupo", "asal", "(a) n  sin pond / pond", "(b) n  sin pond / pond",
            "(c) coinc.", "(d) pp"))
for (i in seq_len(nrow(med))) with(med[i], lin(sprintf("%-8s %-10s %6.0f | %4.0f %8.4f / %8.4f | %s | %s | %s", trimestre, grupo,
  n_asal, a_num_n, 100 * a_uw, 100 * a_w,
  if (is.na(b_num_n)) sprintf("%-24s", "") else sprintf("%4.0f %8.4f / %8.4f", b_num_n, 100 * b_uw, 100 * b_w),
  if (is.na(c_uw)) sprintf("%-14s", "") else sprintf("%6.0f %7.3f", c_den_n - c_coinc_n, 100 * c_uw),
  if (is.na(d_pp)) "" else sprintf("%.4f", d_pp))))

# ── 4. Informativas ──────────────────────────────────────────────────────────────────────────────────────
inf <- rbindlist(lapply(TRIMESTRES_PANEL, function(q) {
  es <- tab(q, "microdato", "todos", "ESTADO"); mo <- tab(q, "microdato", "ocupados", "CAT_OCUP", "PP07H")
  ai <- tab(q, "microdato", "asalariados", "PP07H", "IMPUTA")
  data.table(trimestre = q, estado_0 = sum(es[codigo == "0"]$n), estado_no_4 = sum(es[codigo != "4"]$n),
             cat_0_9 = sum(mo[codigo %in% c("0", "9")]$n),
             noasal_pp07h_1 = sum(mo[codigo != "3" & codigo2 == "1"]$n), noasal_pp07h_2 = sum(mo[codigo != "3" & codigo2 == "2"]$n),
             # Tesis 43: apertura por categoría para el cap. 2 (l. 37 y nota de tbl-legacy): CAT_OCUP 1 patrón,
             # 2 cuentapropista, 4 trabajador familiar; PP07H 0 es «No corresponde»
             noasal_n = sum(mo[codigo != "3"]$n), noasal_pp07h_0 = sum(mo[codigo != "3" & codigo2 == "0"]$n),
             cprop_pp07h_2 = sum(mo[codigo == "2" & codigo2 == "2"]$n),
             imputa_0 = sum(ai[codigo2 == "0"]$n), imputa_1 = sum(ai[codigo2 == "1"]$n), imputa_vacia = sum(ai[codigo2 == "(vacia)"]$n),
             imputa_no_disponible = sum(ai[codigo2 == "(no disponible)"]$n),
             imputa_1_pp07h = paste(ai[codigo2 == "1"]$codigo, ai[codigo2 == "1"]$n, sep = "=", collapse = " "))
}))
e09h <- data.table(trimestre = names(E13E_ASAL_E09H), asal_e09h = unname(E13E_ASAL_E09H))[
  med[trimestre %in% VENT, .(trimestre, asal_microdato = n_asal)], on = "trimestre"][, dif := asal_microdato - asal_e09h]
lin("")
lin("── Informativas ──")
lin("ESTADO 0 (sin entrevista individual), máximo por trimestre: ", max(inf$estado_0), " registros; proporción máxima sobre ESTADO distinto de 4: ",
    sprintf("%.4f %%", 100 * max(inf$estado_0 / inf$estado_no_4)))
lin("Ocupados con CAT_OCUP 0 o 9, total de los 37 trimestres: ", sum(inf$cat_0_9))
lin("Ocupados no asalariados con PP07H = 1, total: ", sum(inf$noasal_pp07h_1), " | con PP07H = 2, total: ", sum(inf$noasal_pp07h_2),
    " (máximo por trimestre en los anteriores al rediseño: ", max(inf[trimestre %in% PREV]$noasal_pp07h_2), ")")
lin("Anteriores al rediseño: no asalariados ", sum(inf[trimestre %in% PREV]$noasal_n), ", con PP07H = 0 ",
    sum(inf[trimestre %in% PREV]$noasal_pp07h_0), "; cuentapropistas con PP07H = 2 ", sum(inf[trimestre %in% PREV]$cprop_pp07h_2),
    " de ", sum(inf[trimestre %in% PREV]$noasal_pp07h_2), " no asalariados con PP07H = 2")
lin("Asalariados de la ventana, microdato D-098 menos log de e09h (vintage D-020): ",
    paste(e09h$trimestre, e09h$dif, sep = " = ", collapse = " | "))

# ── 5. Resúmenes por grupo y regla de resultados (D-103, «Qué pasa con cada resultado») ─────────────────
extremo <- function(m, col, fun) { i <- if (fun == "max") which.max(m[[col]]) else which.min(m[[col]]); list(valor = m[[col]][i], trimestre = m$trimestre[i]) }
resumen <- lapply(names(GRUPOS), function(g) {
  m <- med[grupo == g]
  r <- list(a_uw = extremo(m, "a_uw", "max"), a_w = extremo(m, "a_w", "max"), a_num_max = max(m$a_num_n))
  if (g != "anteriores") r <- c(r, list(b_uw = extremo(m, "b_uw", "max"), b_w = extremo(m, "b_w", "max"), b_num_max = max(m$b_num_n),
                                         c_uw = extremo(m, "c_uw", "min"), d_pp = extremo(m, "d_pp", "max")))
  if (g == "anteriores") r <- c(r, list(a_uw_min = extremo(m, "a_uw", "min"), a_w_min = extremo(m, "a_w", "min"),
                                         a_nr_w = extremo(m, "a_nr_w", "max"), a_nr_w_min = extremo(m, "a_nr_w", "min"),
                                         noasal_pp07h_2_max = max(inf[trimestre %in% PREV]$noasal_pp07h_2)))
  r
})
names(resumen) <- names(GRUPOS)

rv <- veredicto$ventana; mv <- med[grupo == "ventana"]
resultado <- list(
  ventana = list(
    a = if (!rv$habilita_a) "no se lee: el cotejo no cierra (D-103: se explica y Germán aprueba la explicación)" else
      if (all(mv$a_num_n == 0)) "cero en los cuatro trimestres: la l. 963 dice que todos los asalariados de la ventana tienen «sí» o «no» en PP07H" else
        "mayor que cero: la l. 963 cita su máximo, con cada componente, y describe el tratamiento",
    b = if (!isTRUE(rv$habilita_b)) "no se lee: el cotejo no cierra" else
      if (all(mv$b_num_n == 0)) "cero en los cuatro trimestres: la l. 969 dice que todos los asalariados de la ventana tienen clasificación en EMPLEO" else
        "mayor que cero: la l. 969 cita su máximo",
    d = if (!isTRUE(rv$habilita_cd)) "no se lee: el cotejo no cierra" else
      if (all(mv$a_num_n == 0) && all(mv$b_num_n == 0)) "no hay cota que citar: (a) y (b) son cero" else "el paper cita el máximo de (d) en lugar de la oración del peor caso",
    c = if (!isTRUE(rv$habilita_cd)) "no se lee: el cotejo no cierra" else
      if (all(mv$c_coinc_n == mv$c_den_n)) "todos los asalariados de la ventana en las dos celdas coincidentes: las oraciones de las l. 969 y 2410 quedan y citan el contrato" else
        "coincidencia parcial: las l. 969 y 2410 se corrigen con la menor proporción y se sacan la oración «There is no scope for divergence…» y la cláusula «where both rules use desc_jubilatorio_asalariado»"),
  otros = "el contrato guarda el máximo de (a), (b) y (d) y el mínimo de (c); el paper los cita en una oración propia, cualquiera sea su valor",
  anteriores = paste0("el paper (junto a la l. 460) y la tesis (09-validacion.qmd:143-145) citan el rango ponderado de (a) y, aparte, el de su no respuesta, cualquiera sea su valor",
                      if (resumen$anteriores$a_num_max > 0) "; con máximo mayor que cero dicen que a esos asalariados los clasifica el modelo" else ""),
  no_asalariados_con_no = if (resumen$anteriores$noasal_pp07h_2_max > 0)
    "mayor que cero en algún trimestre anterior al rediseño: la tesis documenta su máximo por trimestre y el paper no dice, junto a la l. 460, que la medida anterior clasifica solo a asalariados" else
      "cero en los 28 trimestres anteriores al rediseño")
lin("")
lin("── Resultado (regla de D-103) ──")
for (k in names(resultado$ventana)) lin("Ventana (", k, "): ", resultado$ventana[[k]])
lin("Otros observados: ", resultado$otros)
lin("Anteriores al rediseño: ", resultado$anteriores)
lin("No asalariados con «no» en PP07H: ", resultado$no_asalariados_con_no)

# ── 6. Contrato ──────────────────────────────────────────────────────────────────────────────────────────
contrato_e13e <- list(
  script = "e13e_no_respuesta_asalariados.R", decision = "D-103",
  insumo = basename(e13e_csv), sha256_insumo = sha_obs,
  grupos = GRUPOS,
  cotejo_por_trimestre = cotejo, cotejo_veredicto = veredicto,
  medidas = med, resumen = resumen, informativas = inf, asalariados_ventana_vs_e09h = e09h,
  resultado = resultado)
saveRDS(contrato_e13e, e13e_out)
writeLines(L, e13e_txt, useBytes = FALSE)
cat("\nContrato: ", e13e_out, "\nInforme:  ", e13e_txt, "\n")
