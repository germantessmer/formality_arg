# 🌟 e07q_recorrido_variables.R 🌟 ####
# Recorrido de variables previo al LASSO — caps. 4 a 7 (paso 2; D-041, D-042, D-043)
#
# OBJETIVO: contar, de manera reproducible, cuántas variables hay en cada etapa del
#   recorrido que va de la EPH publicada por el INDEC a la matriz del LASSO, y
#   explicar por qué no entra cada variable de la EPH que no llega al modelo, con
#   las reglas de config/criterios_exclusion.csv. No re-estima nada ni modifica
#   contratos existentes: lee lo que las etapas anteriores ya produjeron.
#
# UNIVERSO (D-042): los motivos se declaran sobre las variables de la EPH tal como
#   las publica el INDEC (capa 0: origin == "original" en el diccionario de capa 1).
#   Lo demás son construcciones (del Observatorio, de su capa 2 o de este pipeline):
#   no se excluyen, se tratan (reglas T).
#
# INPUTS:
#   insumos/diccionario/eph_dict_capa{1,2}__variables.csv  (SHA-256 en MANIFEST.md)
#   insumos/capa2/ — trimestres de TRIMESTRES_FORMALIDAD (cobertura entre ocupados)
#   rdos/datos/01…06 — paneles de cada etapa (solo los nombres de columnas)
#   rdos/modelos/e07{a,f,k}_recipe_lasso_*.rds — recetas preparadas: qué variables
#     entran de verdad y qué quitan step_zv y step_corr
#   rdos/contratos/e07f_contrato_lasso_*.rds — n_vars_candidatas (control de las columnas)
#   etapas/e05_ich/e05b_carga_panel.R y etapas/e07_modelos/e07f_lasso_GLM.R — las
#     listas blancas tal como están escritas, para registrar los nombres que no
#     existen en los datos (horas_trabajadas)
#   config/criterios_exclusion.csv — reglas T (tratamiento), C (exclusión), H (omisión)
#
# OUTPUTS:
#   rdos/contratos/e07q_contrato_recorrido.rds
#   rdos/datos/e07q_inventario_variables.csv  — una fila por variable, con su regla
#   rdos/datos/e07q_recorrido_conteos.csv     — el recorrido etapa por etapa
#   rdos/datos/e07q_cobertura_ocupados.csv    — cobertura por grupo (evidencia C9/C10)
#
# ACEPTACIÓN (hard_stop): el n del diccionario de capa 1 según DICC_CAPA1_N_POR_MD5;
#   los predictores de VARS_MODELO_LASSO menos VARS_MODELO_NOMBRES_INEXISTENTES (44 desde
#   D-101), idénticos en las tres familias; columnas finales iguales a n_vars_candidatas
#   de e07f; toda variable que no llega al modelo tiene exactamente una regla.
#
# TIEMPO ESTIMADO: ~3 minutos (seis paneles para leer nombres y cuatro bases).

# 📚 Librerías -----------------------------------------------------------------

suppressPackageStartupMessages(library(recipes))

# 🔧 Configuración -------------------------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

t_inicio <- proc.time()
cat("===================================================================\n")
cat("e07q — RECORRIDO DE VARIABLES PREVIO AL LASSO (caps. 4 a 7)\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")

# D-064/D-065: los predictores esperados salen de la lista central de config/parametros.R
# (menos los nombres que no existen, que registra la regla T0), y las columnas de la
# matriz se cotejan con el contrato de e07f, no con un número escrito a mano (hasta
# D-065 eran 111, y 112 desde D-045 porque el ICH pasó a quedar en la matriz).
# D-098 (24/11/2026): 413 con el diccionario del vintage D-098 (eph_full d31a45a). Salen
# id_hogar_trim, id_individuo e id_individuo_hist, variables creadas; las 319 originales no cambian.
# Fase 1 de D-098: el n esperado del diccionario de capa 1 sale de una tabla fija por md5
# (DICC_CAPA1_N_POR_MD5, config §12: 416 el D-087, 413 el D-098), sin umbral variable; un
# diccionario que no está en la tabla frena. Así corre con REPRO_RUTA_DICCIONARIO (ensayo
# de equivalencia contra la corrida 10, diccionario D-087) y con el vigente.
e07q_md5_dic1 <- unname(tools::md5sum(PATH_DIC_CAPA1))
ESPERADO <- c(diccionario_capa1 = unname(DICC_CAPA1_N_POR_MD5[e07q_md5_dic1]),
              predictores = length(setdiff(VARS_MODELO_LASSO, VARS_MODELO_NOMBRES_INEXISTENTES)))

PANELES <- c(e05b_carga     = PATH_01_PANEL_RAW,
             e05c_taxonomia = PATH_02_PANEL_TAX,
             e05d_ingresos  = PATH_03A_PANEL_ING,
             e05e_ich       = PATH_03B_PANEL_BASE,
             e06a_proxies   = PATH_04_PANEL_PROXIES,
             e06c_factores  = PATH_06_THETA)
RECETAS <- c(LPM = PATH_07_RECIPE_LPM, GLM = PATH_07_RECIPE_GLM, SLS = PATH_07_RECIPE_SLS)
SCRIPTS_CONSTRUCCION <- c(
  e05b = file.path(RUTA_SCRIPTS, "e05_ich", "e05b_carga_panel.R"),
  e05c = file.path(RUTA_SCRIPTS, "e05_ich", "e05c_taxonomia.R"),
  e05d = file.path(RUTA_SCRIPTS, "e05_ich", "e05d_ingresos_limpieza.R"),
  e05e = file.path(RUTA_SCRIPTS, "e05_ich", "e05e_ich.R"),
  e06a = file.path(RUTA_SCRIPTS, "e06_heterofactor", "e06a_proxies.R"),
  e06c = file.path(RUTA_SCRIPTS, "e06_heterofactor", "e06c_heterofactor_estimacion.R"),
  e07f = file.path(RUTA_SCRIPTS, "e07_modelos", "e07f_lasso_GLM.R")
)
for (f in c(PATH_DIC_CAPA1, PATH_DIC_CAPA2, PATH_CRITERIOS_EXCLUSION, PANELES, RECETAS,
            PATH_07_CONTRATO_GLM, SCRIPTS_CONSTRUCCION)) {
  hard_stop(file.exists(f), paste("Falta el insumo:", f))
}


# 🪫 1. Diccionarios publicados -----------------------------------------------
cat("── 1. Diccionarios ─────────────────────────────────────────────────\n")

d1 <- read.csv(PATH_DIC_CAPA1, encoding = "UTF-8", stringsAsFactors = FALSE)
d2 <- read.csv(PATH_DIC_CAPA2, encoding = "UTF-8", stringsAsFactors = FALSE)
DERIVADAS_CAPA2 <- c("nivel_educ_obtenido2", "condicion_formalidad")
hard_stop(!is.na(ESPERADO[["diccionario_capa1"]]) && nrow(d1) == ESPERADO[["diccionario_capa1"]],
          sprintf("El diccionario de capa 1 (%s, md5 %s) tiene %d variables; se esperaban %s (DICC_CAPA1_N_POR_MD5: %s)",
                  PATH_DIC_CAPA1, e07q_md5_dic1, nrow(d1),
                  if (is.na(ESPERADO[["diccionario_capa1"]])) "un md5 registrado" else ESPERADO[["diccionario_capa1"]],
                  paste(names(DICC_CAPA1_N_POR_MD5), DICC_CAPA1_N_POR_MD5, sep = " = ", collapse = "; ")))
hard_stop(all(DERIVADAS_CAPA2 %in% d2$name), "Faltan derivadas de capa 2 en su diccionario")
cat(sprintf("   Capa 1: %d variables (%d de la EPH, %d creadas por el Observatorio)\n",
            nrow(d1), sum(d1$origin == "original"), sum(d1$origin != "original")))

# Las 10 variables que el cap. 4 reconstruye (tbl-reconstruccion): son de la EPH
RECONSTRUIDAS <- c("vive_jubilacion", "vive_aguinaldo", "vive_retroactivo",
                   "vive_subsidio_dinero", "vive_beca", "ingreso_jubilacion",
                   "ingreso_aguinaldo", "ingreso_retroactivo", "ingreso_subsidio",
                   "ingreso_beca")


# 🪫 2. Listas blancas nombradas en el código ------------------------------------
# Solo para registrar los nombres que las listas piden y que no existen en los datos:
# lo que entra de verdad se lee de la receta (sección 3).
cat("── 2. Listas blancas nombradas ─────────────────────────────────────\n")

lee_lista <- function(archivo, objeto) {
  l <- readLines(archivo, encoding = "UTF-8", warn = FALSE)
  i <- grep(paste0("^", objeto, " *<- *c[(]"), l)[1]
  hard_stop(!is.na(i), paste("No se encuentra", objeto, "en", archivo))
  j <- i + which(grepl("^[)]", l[(i + 1):length(l)]))[1]
  cuerpo <- sub("#.*$", "", l[i:j])
  gsub('"', "", unlist(regmatches(cuerpo, gregexpr('"[^"]+"', cuerpo))))
}
META        <- c("formalidad_empleo", "pondera", "codusu")
MAPA_THETA  <- c(theta_A_mA = "theta_A", theta_B_mA = "theta_B")   # e07 renombra los θ
a_panel     <- function(v) ifelse(v %in% names(MAPA_THETA), MAPA_THETA[v], v)
lista_carga <- lee_lista(SCRIPTS_CONSTRUCCION[["e05b"]], "vars_a_conservar")
modelo_nombrado <- a_panel(VARS_MODELO_LASSO)   # D-065: la lista central de config/parametros.R


# 🪫 3. Recetas preparadas: lo que entra al LASSO --------------------------------
cat("── 3. Recetas preparadas ───────────────────────────────────────────\n")

lee_receta <- function(ruta) {
  r <- readRDS(ruta)
  hard_stop(inherits(r, "recipe"), paste("No es una receta preparada:", ruta))
  pasos <- vapply(r$steps, function(s) class(s)[1], "")
  quita <- function(tipo) {
    s <- r$steps[pasos == tipo]
    if (!length(s)) character(0) else s[[1]]$removals
  }
  corr <- r$steps[pasos == "step_corr"]
  list(predictores = r$var_info$variable[r$var_info$role == "predictor"],
       columnas    = r$term_info$variable[r$term_info$role == "predictor"],
       quita_zv    = quita("step_zv"),
       quita_corr  = quita("step_corr"),
       umbral_corr = if (length(corr)) corr[[1]]$threshold else NA_real_,
       pasos       = pasos)
}
recetas <- lapply(RECETAS, lee_receta)
invisible(gc())

pred <- recetas$GLM$predictores
for (fam in names(recetas)) {
  hard_stop(setequal(recetas[[fam]]$predictores, pred),
            paste("Los predictores de la receta", fam, "no coinciden con los de GLM"))
}
hard_stop(length(pred) == ESPERADO[["predictores"]],
          sprintf("La receta tiene %d predictores; se esperaban %d", length(pred), ESPERADO[["predictores"]]))

c07f <- readRDS(PATH_07_CONTRATO_GLM)
n_columnas  <- length(recetas$GLM$columnas)
n_quita_zv  <- length(recetas$GLM$quita_zv)
n_quita_cor <- length(recetas$GLM$quita_corr)
n_dummies   <- n_columnas + n_quita_zv + n_quita_cor   # step_dummy → step_zv → step_corr
hard_stop(n_columnas == c07f$n_vars_candidatas,
          sprintf("La receta deja %d columnas y el contrato de e07f dice %d", n_columnas, c07f$n_vars_candidatas))
hard_stop(identical(tail(recetas$GLM$pasos, 3), c("step_dummy", "step_zv", "step_corr")),
          "La receta no termina en step_dummy → step_zv → step_corr: revisar el conteo de columnas")
cat(sprintf("   %d predictores, idénticos en LPM, GLM y SLS\n", length(pred)))
cat(sprintf("   step_dummy: %d columnas → step_zv: −%d → step_corr (umbral %s): −%d → %d\n",
            n_dummies, n_quita_zv, format(recetas$GLM$umbral_corr), n_quita_cor, n_columnas))

modelo_panel <- a_panel(pred)


# 🪫 4. Columnas de cada etapa ------------------------------------------------
cat("── 4. Columnas de cada etapa ───────────────────────────────────────\n")

cols <- lapply(PANELES, function(f) { x <- readRDS(f); n <- names(x); rm(x); invisible(gc()); n })
hard_stop(all(modelo_panel %in% cols$e06c_factores),
          "Hay predictores de la receta que no están en el panel de e06c")
modelo_ausente <- setdiff(modelo_nombrado, modelo_panel)
carga_ausente  <- setdiff(lista_carga, c(d1$name, d2$name, cols$e05b_carga))
cat(sprintf("   Nombres de la lista del modelo que no existen: %s\n", paste(modelo_ausente, collapse = ", ")))
cat(sprintf("   Nombres de la lista de carga que no existen:  %s\n", paste(carga_ausente, collapse = ", ")))


# 🪫 5. Inventario: una fila por variable --------------------------------------
cat("── 5. Inventario ───────────────────────────────────────────────────\n")

universo <- unique(c(d1$name, DERIVADAS_CAPA2, unlist(cols), modelo_nombrado))
inv <- data.frame(variable = universo, stringsAsFactors = FALSE)
i1 <- match(inv$variable, d1$name)
i2 <- match(inv$variable, d2$name)
es_capa2 <- inv$variable %in% DERIVADAS_CAPA2

inv$etiqueta     <- ifelse(!is.na(i1), d1$label[i1], ifelse(es_capa2, d2$label[i2], ""))
inv$codigo_indec <- ifelse(!is.na(i1), d1$original_var[i1], "")
inv$categoria    <- ifelse(!is.na(i1), d1$category[i1], ifelse(es_capa2, d2$group[i2], ""))
inv$origen <- ifelse(!is.na(i1),
                     ifelse(d1$origin[i1] == "original", "EPH original", "Observatorio (capa 1)"),
                     ifelse(es_capa2, "capa 2", "pipeline"))
inv$universo_criterios <- ifelse(inv$origen == "EPH original", "EPH (capa 0)", "construcción")
inv$reconstruida <- ifelse(inv$variable %in% RECONSTRUIDAS, "sí", "")
met <- ifelse(!is.na(i1), d1$methodology[i1], ifelse(es_capa2, d2$methodology[i2], NA))
inv$metodologia <- ifelse(is.na(met), "—", ifelse(met == "both", "ambas", "solo rediseño"))
inv$disponible_ambas <- ifelse(inv$metodologia == "solo rediseño", "no", "sí")

for (k in names(PANELES)) inv[[k]] <- ifelse(inv$variable %in% cols[[k]], "✓", "")
inv$e07_modelo <- ifelse(inv$variable %in% modelo_panel, "✓", "")

IDS <- c("codusu", "nro_hogar", "componente", "anio", "id_hogar", "id_individuo",
         "id_individuo_hist", "id_hogar_trim", "periodo", "periodo_id", "periodo_num")
TECNICAS <- c("pea_flag", "rv_imputado", "anio_aprobado_num")
VIVIENDA_RAW <- c("tipo_vivienda", "nro_ambientes_vivienda", "tipo_piso", "tipo_techo",
                  "revestimiento_techo", "suministro_agua", "acceso_agua", "banio",
                  "lugar_banio", "caract_banio", "tipo_desague", "combustible_cocina",
                  "regimen_tenencia", "garage", "lavadero")
cargada <- inv$e05b_carga == "✓" | inv$origen == "pipeline"
inv$rol <- with(inv, ifelse(variable == "formalidad_empleo", "resultado",
                ifelse(variable == "pondera", "peso",
                ifelse(variable %in% IDS, "identificador",
                ifelse(e07_modelo == "✓", "predictor candidato",
                ifelse(variable %in% modelo_ausente, "listada en el modelo, ausente del panel",
                ifelse(!cargada, "no cargada",
                ifelse(variable %in% TECNICAS, "auxiliar",
                ifelse(variable %in% VIVIENDA_RAW, "insumo de construcción",
                       "auxiliar")))))))))

etapas_orden <- c(names(PANELES), "e07_modelo")
presencia <- as.matrix(inv[, etapas_orden]) == "✓"
inv$etapa_alta <- apply(presencia, 1, function(p) if (!any(p)) "" else etapas_orden[which(p)[1]])
inv$etapa_alta[inv$origen != "pipeline" & inv$etapa_alta != ""] <- "universo"
inv$etapa_baja <- mapply(function(p, met, rol) {
  if (rol == "predictor candidato") return("— (llega al LASSO)")
  if (!any(p)) return(if (met == "solo rediseño") "disponibilidad" else "lista de carga")
  ultima <- max(which(p))
  if (ultima == length(etapas_orden)) return("— (llega al LASSO)")
  etapas_orden[ultima + 1]
}, split(presencia, row(presencia)), inv$metodologia, inv$rol)
inv$etapa_baja[inv$etapa_baja == "e07_modelo"] <- "lista del modelo"

# En qué scripts de construcción aparece cada nombre (la usa la regla T1)
codigo <- vapply(SCRIPTS_CONSTRUCCION, function(f) paste(readLines(f, encoding = "UTF-8", warn = FALSE), collapse = " "), "")
inv$referenciada_en <- vapply(inv$variable, function(v) {
  pat <- paste0("(^|[^A-Za-z0-9_])", v, "($|[^A-Za-z0-9_])")
  paste(names(codigo)[grepl(pat, codigo)], collapse = ", ")
}, "")
cat(sprintf("   %d variables en el inventario\n", nrow(inv)))


# 🪫 6. Cobertura entre los ocupados de la ventana ------------------------------
# Para cada variable de la EPH disponible en ambas metodologías: porcentaje de los
# ocupados de la ventana con dato real, en total y por grupo de categoría ocupacional,
# y concentración de la respuesta más frecuente. "Dato real" excluye faltantes,
# "No corresponde" y "Ns/Nr"; en las numéricas, la EPH usa 0 para "no corresponde" en
# muchas preguntas, así que las reglas cuentan como dato solo un valor mayor que cero
# (cob_*) y se registra aparte la cobertura sin faltantes (cob_nona_*).
cat("── 6. Cobertura entre los ocupados de la ventana ───────────────────\n")

NO_INFO <- c("No corresponde", "Ns/Nc", "Ns/Nr", "Ns./Nr.", "ns/nc", "ns/nr", "")
univ_cob <- inv$variable[inv$universo_criterios == "EPH (capa 0)" & inv$disponible_ambas == "sí"]
con_dato <- function(x) {
  if (is.numeric(x)) return(!is.na(x) & x > 0)
  ch <- trimws(as.character(x))
  !is.na(x) & !(ch %in% NO_INFO)
}
acum <- NULL; tot <- NULL
for (p in TRIMESTRES_FORMALIDAD) {
  e <- new.env()
  load(file.path(RUTA_BASES, sprintf("EPH%s.RData", p)), envir = e)
  d <- as.data.frame(get(ls(e)[1], envir = e)); rm(e)
  d <- d[d$condicion_actividad %in% "Ocupado" &
           d$formalidad_empleo %in% c("Formal oficial", "Informal oficial"), , drop = FALSE]
  grupo <- ifelse(d$categoria_ocupacional == "Empleado", "asal",
           ifelse(d$categoria_ocupacional %in% c("Patrón", "Cuenta Propia"), "indep", "otro"))
  n <- c(ocup = nrow(d), asal = sum(grupo == "asal"), indep = sum(grupo == "indep"))
  m <- t(vapply(univ_cob, function(v) {
    if (!v %in% names(d)) return(c(ocup = NA, asal = NA, indep = NA, nona = NA, num = NA, moda = NA))
    x <- d[[v]]
    if (inherits(x, "haven_labelled")) x <- as.vector(unclass(x))   # base, sin la clase de haven
    ok <- con_dato(x)
    moda <- if (is.numeric(x) || !any(ok)) NA else max(table(as.character(x[ok])))
    c(ocup = sum(ok), asal = sum(ok[grupo == "asal"]), indep = sum(ok[grupo == "indep"]),
      nona = sum(!is.na(x)), num = as.numeric(is.numeric(x)), moda = moda)
  }, numeric(6)))
  if (is.null(acum)) { acum <- m; tot <- n } else {
    s <- c("ocup", "asal", "indep", "nona", "moda"); acum[, s] <- acum[, s] + m[, s]; tot <- tot + n
  }
  cat(sprintf("   %s: %s ocupados\n", p, format(n[["ocup"]], big.mark = ".", decimal.mark = ",")))
  rm(d); invisible(gc())
}
cob <- data.frame(
  variable          = univ_cob,
  numerica          = ifelse(acum[, "num"] == 1, "sí", ""),
  cob_ocupados      = round(acum[, "ocup"]  / tot[["ocup"]]  * 100, 1),
  cob_asalariados   = round(acum[, "asal"]  / tot[["asal"]]  * 100, 1),
  cob_independ      = round(acum[, "indep"] / tot[["indep"]] * 100, 1),
  cob_nona_ocupados = round(acum[, "nona"]  / tot[["ocup"]]  * 100, 1),
  moda_pct          = round(acum[, "moda"]  / acum[, "ocup"] * 100, 2),
  stringsAsFactors = FALSE
)
inv <- merge(inv, cob, by = "variable", all.x = TRUE, sort = FALSE)
inv$numerica[is.na(inv$numerica)] <- ""


# 🪫 7. Reglas: por qué no entra cada una ---------------------------------------
# Se aplican en el orden del archivo y gana la primera que coincide (D-043). Las
# variables que llegan al modelo no se evalúan.
cat("── 7. Reglas de tratamiento, exclusión y omisión ───────────────────\n")

crit <- read.csv(PATH_CRITERIOS_EXCLUSION, encoding = "UTF-8", stringsAsFactors = FALSE)
inv$regla <- ""; inv$familia <- ""; inv$criterio_a_justificar <- ""
evaluable <- inv$rol != "predictor candidato"
for (i in seq_len(nrow(crit))) {
  cumple <- tryCatch(with(inv, eval(parse(text = crit$selector[i]))),
                     error = function(e) stop("Selector inválido en ", crit$id[i], ": ", conditionMessage(e)))
  hard_stop(length(cumple) == nrow(inv), paste("El selector de", crit$id[i], "no es vectorial"))
  asigna <- !is.na(cumple) & cumple & evaluable & inv$regla == ""
  inv$regla[asigna]   <- crit$id[i]
  inv$familia[asigna] <- crit$familia[i]
  inv$criterio_a_justificar[asigna] <- paste0("[", crit$id[i], "] ", crit$texto[i])
}

es_eph    <- inv$universo_criterios == "EPH (capa 0)"
no_modelo <- inv$rol != "predictor candidato"
sin_regla <- inv$variable[no_modelo & inv$regla == ""]
hard_stop(length(sin_regla) == 0,
          paste("Variables que no llegan al modelo sin regla:", paste(sin_regla, collapse = ", ")))
hard_stop(all(substr(inv$regla[no_modelo & !es_eph], 1, 1) == "T"),
          "Hay construcciones cubiertas por una regla que no es de tratamiento")
hard_stop(!any(substr(inv$regla[no_modelo & es_eph], 1, 1) == "T"),
          "Hay variables de la EPH cubiertas por una regla de tratamiento")

por_regla   <- vapply(crit$id, function(k) sum(inv$regla == k), integer(1))
FAMILIAS    <- c("posibilidad", "representacion", "cobertura", "coherencia", "omision")
por_familia <- vapply(FAMILIAS, function(f) sum(inv$familia == f & es_eph), integer(1))
n_eph_no_modelo <- sum(es_eph & no_modelo)
hard_stop(sum(por_familia) == n_eph_no_modelo, "Las familias no suman las variables de la EPH excluidas")
for (k in crit$id) cat(sprintf("   [%-3s] %-62s %3d\n", k, substr(crit$regla[crit$id == k], 1, 62), por_regla[[k]]))
# D-078: el conteo por criterio va al contrato (columna n_variables de criterios, para el paper);
# por familia suma lo mismo que por_familia, porque las construcciones solo reciben reglas T
n_por_criterio <- unname(por_regla[crit$id])
hard_stop(all(vapply(FAMILIAS, function(f) sum(n_por_criterio[crit$familia == f]) == por_familia[[f]], logical(1))),
          "El conteo por criterio no reproduce por_familia")


# 🪫 8. El recorrido en conteos ----------------------------------------------
# Desde la lista de carga se cuentan "variables de información": sin identificadores,
# peso, resultado, columnas técnicas ni variables que existen solo desde el rediseño.
# Una sola definición para todas las etapas, o el contador mostraría subidas y bajadas
# que son artefactos de la definición y no del pipeline.
cat("── 8. Recorrido ────────────────────────────────────────────────────\n")

no_info <- c("identificador", "peso", "resultado")
es_info <- function(k) inv[[k]] == "✓" & !(inv$rol %in% no_info) &
  !(inv$variable %in% TECNICAS) & inv$disponible_ambas == "sí"
info_en <- function(k) sum(es_info(k))
cambio <- function(a, b) {
  al <- setdiff(cols[[b]], cols[[a]]); ba <- setdiff(cols[[a]], cols[[b]])
  paste0(if (length(al)) paste0("+", length(al), ": ", paste(al, collapse = ", ")) else "",
         if (length(al) && length(ba)) " | " else "",
         if (length(ba)) paste0("−", length(ba), ": ", paste(ba, collapse = ", ")) else "")
}

n_eph        <- sum(d1$origin == "original")
n_obs        <- sum(d1$origin != "original")
n_eph_ambas  <- sum(d1$origin == "original" & d1$methodology == "both")
n_pipeline   <- sum(inv$origen == "pipeline" & !(inv$variable %in% modelo_ausente))
s_carga      <- es_info("e05b_carga")
en_dic_carga <- inv$e05b_carga == "✓" & inv$origen != "pipeline"
carga_nuevas <- setdiff(inv$variable[en_dic_carga & inv$disponible_ambas == "no"], "formalidad_empleo")
n_ids_peso   <- sum(inv$e05b_carga == "✓" & inv$rol %in% c("identificador", "peso"))
es_pred      <- inv$e07_modelo == "✓"

recorrido <- data.frame(
  orden = 1:13,
  etapa = c("Variables de la EPH (capa 0)", "Disponibles en ambas metodologías",
            "Construcciones disponibles", "Lista de carga (e05b)",
            "Taxonomía (e05c)", "Ingresos (e05d)", "ICH (e05e)", "Proxies (e06a)",
            "Factores latentes (e06c)", "Lista del modelo (receta e07)",
            "Variables indicadoras (step_dummy)", "Sin varianza (step_zv)",
            "Correlación (step_corr)"),
  capitulo = c("4", "3–4", "4–6", "4", "5", "5", "5", "6", "6", "7", "7", "7", "7"),
  variables = c(n_eph, n_eph_ambas, n_obs + length(DERIVADAS_CAPA2), info_en("e05b_carga"),
                info_en("e05c_taxonomia"), info_en("e05d_ingresos"), info_en("e05e_ich"),
                info_en("e06a_proxies"), info_en("e06c_factores"), length(pred), NA, NA, NA),
  columnas = c(NA, NA, NA, length(cols$e05b_carga), length(cols$e05c_taxonomia),
               length(cols$e05d_ingresos), length(cols$e05e_ich), length(cols$e06a_proxies),
               length(cols$e06c_factores), NA, n_dummies, n_dummies - n_quita_zv, n_columnas),
  que_pasa = c(
    "Universo sobre el que se declaran los motivos. Incluye las 10 reconstruidas del cap. 4, que son variables del INDEC rearmadas",
    sprintf("−%d existen solo desde el rediseño", n_eph - n_eph_ambas),
    sprintf("%d del Observatorio (capa 1) y %d derivadas de su capa 2; el pipeline construye otras %d. No integran el universo de los motivos: se explican como construcciones",
            n_obs, length(DERIVADAS_CAPA2), n_pipeline),
    paste0(sprintf("De la EPH: %d. Construcciones: %d. Además se cargan %d identificadores y peso, el resultado y %d solo del rediseño que no se usan (%s).",
                   sum(s_carga & es_eph), sum(s_carga & !es_eph), n_ids_peso, length(carga_nuevas),
                   paste(carga_nuevas, collapse = ", ")),
           if (length(carga_ausente)) paste0(" La lista pide además nombres que no existen: ",
                                             paste(carga_ausente, collapse = ", ")) else ""),
    cambio("e05b_carga", "e05c_taxonomia"), cambio("e05c_taxonomia", "e05d_ingresos"),
    cambio("e05d_ingresos", "e05e_ich"), cambio("e05e_ich", "e06a_proxies"),
    cambio("e06a_proxies", "e06c_factores"),
    sprintf("%d de la EPH y %d construcciones, idénticas en LPM, GLM y SLS. La lista del código nombra además: %s",
            sum(es_pred & es_eph), sum(es_pred & !es_eph), paste(modelo_ausente, collapse = ", ")),
    "Expansión de las categóricas en variables indicadoras",
    sprintf("−%d sin varianza: %s", n_quita_zv, paste(recetas$GLM$quita_zv, collapse = ", ")),
    sprintf("−%d por correlación mayor que %s: %s", n_quita_cor, format(recetas$GLM$umbral_corr),
            paste(recetas$GLM$quita_corr, collapse = ", "))
  ),
  stringsAsFactors = FALSE
)
for (r in seq_len(nrow(recorrido))) {
  cat(sprintf("   %2d %-40s %5s %5s\n", recorrido$orden[r], recorrido$etapa[r],
              ifelse(is.na(recorrido$variables[r]), "", recorrido$variables[r]),
              ifelse(is.na(recorrido$columnas[r]), "", recorrido$columnas[r])))
}

# Cobertura de las variables de la EPH que sí entraron (evidencia de C9). En las
# numéricas del modelo el 0 es un valor válido (miembros, menores), así que se usa la
# cobertura sin faltantes.
m_eph <- inv[es_pred & es_eph, ]
cob_mod <- ifelse(m_eph$numerica == "sí", m_eph$cob_nona_ocupados, pmin(m_eph$cob_asalariados, m_eph$cob_independ))
modelo_cob_parcial <- m_eph$variable[cob_mod < 99]


# 💾 9. Guardado ---------------------------------------------------------------
cat("── 9. Guardado ─────────────────────────────────────────────────────\n")

orden_rol <- c("predictor candidato", "listada en el modelo, ausente del panel", "resultado",
               "peso", "identificador", "insumo de construcción", "auxiliar", "no cargada")
inv <- inv[order(match(inv$rol, orden_rol),
                 match(inv$origen, c("EPH original", "Observatorio (capa 1)", "capa 2", "pipeline")),
                 inv$variable), ]
write.csv(inv, PATH_07Q_INVENTARIO, row.names = FALSE, fileEncoding = "UTF-8", na = "")
write.csv(recorrido, PATH_07Q_RECORRIDO, row.names = FALSE, fileEncoding = "UTF-8", na = "")
write.csv(cob, PATH_07Q_COBERTURA, row.names = FALSE, fileEncoding = "UTF-8", na = "")

contrato <- list(
  script = "e07q_recorrido_variables.R",
  fecha  = Sys.time(),
  md5_diccionarios = tools::md5sum(c(PATH_DIC_CAPA1, PATH_DIC_CAPA2)),
  ventana = TRIMESTRES_FORMALIDAD,
  # Diccionario publicado
  n_dic_capa1 = nrow(d1), n_eph = n_eph, n_observatorio = n_obs,
  n_derivadas_capa2 = length(DERIVADAS_CAPA2), n_construidas_pipeline = n_pipeline,
  n_eph_ambas = n_eph_ambas, n_eph_solo_rediseno = n_eph - n_eph_ambas,
  # Carga del panel
  n_carga = sum(s_carga), n_carga_eph = sum(s_carga & es_eph), n_carga_construcciones = sum(s_carga & !es_eph),
  n_carga_columnas = length(cols$e05b_carga), carga_nombres_inexistentes = carga_ausente,
  # Lo que cada etapa resume o agrega (variables de información)
  n_sale_ich      = length(setdiff(cols$e05d_ingresos, cols$e05e_ich)),   # vivienda cruda → ICH
  n_suma_proxies  = info_en("e06a_proxies") - info_en("e05e_ich"),
  n_suma_factores = info_en("e06c_factores") - info_en("e06a_proxies"),
  # Modelo
  n_modelo = length(pred), n_modelo_eph = sum(es_pred & es_eph), n_modelo_construcciones = sum(es_pred & !es_eph),
  predictores = pred, modelo_identico_familias = TRUE, modelo_nombres_inexistentes = modelo_ausente,
  n_columnas_dummies = n_dummies, n_quita_zv = n_quita_zv, n_quita_corr = n_quita_cor,
  quita_zv = recetas$GLM$quita_zv, quita_corr = recetas$GLM$quita_corr,
  umbral_corr = recetas$GLM$umbral_corr, n_columnas = n_columnas,
  recorrido = recorrido,
  # Por qué no entra cada una (D-043)
  n_eph_no_modelo = n_eph_no_modelo, n_construcciones_no_modelo = sum(!es_eph & no_modelo),
  por_regla = por_regla, por_familia = por_familia, n_omisiones = por_familia[["omision"]],
  criterios = cbind(crit[, c("id", "tipo", "familia", "regla")], n_variables = n_por_criterio),
  # Evidencia de cobertura (ventana de entrenamiento)
  n_ocupados_ventana = tot[["ocup"]], n_asalariados_ventana = tot[["asal"]],
  n_independientes_ventana = tot[["indep"]],
  n_modelo_eph_cobertura_total = nrow(m_eph) - length(modelo_cob_parcial),
  modelo_eph_cobertura_parcial = modelo_cob_parcial
)
saveRDS(contrato, PATH_07Q_CONTRATO)

cat(sprintf("   [✅] %s\n   [✅] %s\n   [✅] %s\n   [✅] %s\n", basename(PATH_07Q_CONTRATO),
            basename(PATH_07Q_INVENTARIO), basename(PATH_07Q_RECORRIDO), basename(PATH_07Q_COBERTURA)))
cat(sprintf("\nAceptación: %d variables en capa 1 · %d predictores · %d columnas · %d de la EPH sin modelo, todas con regla (%d omisión declarada)\n",
            nrow(d1), length(pred), n_columnas, n_eph_no_modelo, por_familia[["omision"]]))
cat(sprintf("Tiempo: %.1f s\n", (proc.time() - t_inicio)[["elapsed"]]))
