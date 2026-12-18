# ==============================================================================
# parametros.R — formality_doc
# Configuración ÚNICA del paquete de replicación de la tesis (D-019).
#
# Adaptación de formality_doc/pipeline/script/config/parametros.R con dos reglas:
#   1. TODAS las rutas son relativas al proyecto (nada apunta fuera de él).
#   2. Las decisiones vigentes van como DEFAULT, no como parche posterior:
#      ventana 4T (D-005), Modelo A de heterofactor (D-007), IDIOMA español (D-003).
# Convención de nombres D-022: todo objeto creado por el proyecto lleva el prefijo
# eNN+letra de su script creador (ej. e06b_contrato_proxies.rds ← e06b_reporte_proxies.R).
# EXCEPCIÓN: los datasets (rdos/datos/**) conservan el nombre del proyecto original.
# El test de equivalencia (99_verificar.R) mapea nombre de referencia ↔ nombre repro
# (ver docs/MAPEO_NOMBRES.md).
# ==============================================================================

suppressPackageStartupMessages({
  library(here)  # raíz del proyecto: detecta el archivo .here / .git
})

# ── Rutas del proyecto (RELATIVAS) ───────────────────────────────────────────
RUTA_PROYECTO <- here::here()                      # C:/formality_doc
RUTA_SCRIPTS  <- file.path(RUTA_PROYECTO, "etapas")

# Insumos congelados del vintage D-098 (ver MANIFEST.md, sección «insumos\capa2\»)
# Trailing slash preservado: hay scripts que concatenan con paste0().
# D-125 (Tesis 43, 13/12/2026): la copia canónica es una sola, compartida con el paper. Su carpeta la da
# REPRO_RUTA_BASES_CANONICA (en esta máquina, .Renviron: C:/oes/vintages/capa2_D098); sin la variable, la de
# siempre, insumos/capa2 del proyecto (la del paquete de réplica). Lo que garantiza el vintage es el contenido, no
# la ruta: F-13B-SHA compara los 37 archivos leídos con los SHA-256 de MANIFEST.md.
# D-098 (fase 1): REPRO_RUTA_BASES apunta a otro vintage (el archivado D-087, solo para el
# ensayo de equivalencia y la prueba de mecanismo) y es un ajuste NO canónico (F-AJUSTES-CANONICOS).
# Registro: docs/METAPARAMETROS.md, "Datos y ventana".
RUTA_BASES_DEFAULT <- if (nzchar(Sys.getenv("REPRO_RUTA_BASES_CANONICA", ""))) {
  paste0(sub("/+$", "", normalizePath(Sys.getenv("REPRO_RUTA_BASES_CANONICA"), winslash = "/", mustWork = FALSE)), "/")
} else paste0(file.path(RUTA_PROYECTO, "insumos", "capa2"), "/")
if (!dir.exists(RUTA_BASES_DEFAULT))
  stop("RUTA_BASES_DEFAULT no existe: ", RUTA_BASES_DEFAULT, if (nzchar(Sys.getenv("REPRO_RUTA_BASES_CANONICA", "")))
    " (REPRO_RUTA_BASES_CANONICA apunta a una carpeta inexistente)" else
    " (sin REPRO_RUTA_BASES_CANONICA se lee insumos/capa2 del proyecto; definirla en .Renviron si la capa 2 está en otro lado)",
    call. = FALSE)
RUTA_BASES <- if (nzchar(Sys.getenv("REPRO_RUTA_BASES", ""))) {
  paste0(sub("/+$", "", normalizePath(Sys.getenv("REPRO_RUTA_BASES"), winslash = "/", mustWork = FALSE)), "/")
} else RUTA_BASES_DEFAULT
if (!dir.exists(RUTA_BASES)) stop("RUTA_BASES no existe: ", RUTA_BASES, " (REPRO_RUTA_BASES)", call. = FALSE)
PATH_SIPA_XLSX <- file.path(RUTA_PROYECTO, "insumos", "sipa",
                            "trabajoregistrado_2512_estadisticas.xlsx")  # lo consume e09f (validación SIPA)

# Outputs DENTRO del proyecto. D-098 (fase 1): REPRO_RUTA_OUTPUTS desvía todo rdos/ a otra carpeta
# (la noche de prueba de D-099 escribe en rdos_prueba_D099/); relativa se toma desde la raíz del
# proyecto, y tiene que quedar ADENTRO de él (nunca en %TEMP%: el freno lo impide).
RUTA_OUTPUTS_DEFAULT <- file.path(RUTA_PROYECTO, "rdos")
RUTA_OUTPUTS <- if (nzchar(Sys.getenv("REPRO_RUTA_OUTPUTS", ""))) local({
  r <- gsub("\\\\", "/", Sys.getenv("REPRO_RUTA_OUTPUTS"))
  if (!grepl("^([A-Za-z]:)?/", r)) r <- file.path(RUTA_PROYECTO, r)
  r <- sub("/+$", "", normalizePath(r, winslash = "/", mustWork = FALSE))
  raiz <- sub("/+$", "", normalizePath(RUTA_PROYECTO, winslash = "/", mustWork = TRUE))
  if (!startsWith(tolower(r), paste0(tolower(raiz), "/")))
    stop("REPRO_RUTA_OUTPUTS tiene que estar dentro del proyecto (", raiz, "): ", r, call. = FALSE)
  if (tolower(r) == tolower(normalizePath(RUTA_OUTPUTS_DEFAULT, winslash = "/", mustWork = FALSE))) return(RUTA_OUTPUTS_DEFAULT)
  # fuera de la canónica, solo un sandbox de la raíz cubierto por .gitignore (rdos_prueba_*/, rdos_humo_*/):
  # nada adentro de rdos/ (saltearía F-AJUSTES-CANONICOS y entraría al overlay del ensayo) ni de insumos/, tesis/, .git/
  if (tolower(dirname(r)) != tolower(raiz) || !grepl("^rdos_(prueba|humo)_[A-Za-z0-9_]+$", basename(r)))
    stop("REPRO_RUTA_OUTPUTS tiene que ser rdos o una carpeta rdos_prueba_*/rdos_humo_* en la raíz del proyecto (.gitignore): ",
         r, call. = FALSE)
  r
}) else RUTA_OUTPUTS_DEFAULT

# Subdirectorios de outputs (se crean automáticamente si no existen)
DIR_DATOS     <- file.path(RUTA_OUTPUTS, "datos")
DIR_MODELOS   <- file.path(RUTA_OUTPUTS, "modelos")
DIR_CONTRATOS <- file.path(RUTA_OUTPUTS, "contratos")
DIR_REPORTES  <- file.path(RUTA_OUTPUTS, "reportes")
DIR_CACHE     <- file.path(RUTA_OUTPUTS, "cache")
DIR_LOGS      <- file.path(RUTA_OUTPUTS, "logs")
DIR_INPUTS    <- file.path(RUTA_OUTPUTS, "inputs")
DIR_CONTROLES <- file.path(RUTA_OUTPUTS, "controles")   # tabla de controles de la corrida (D-068)

# Subdirectorios de diccionarios
DIR_DICC     <- file.path(DIR_INPUTS, "diccionarios")
DIR_DICC_OBS <- file.path(DIR_INPUTS, "diccionarios", "observed")

for (dir in c(DIR_DATOS, DIR_MODELOS, DIR_CONTRATOS, DIR_REPORTES,
              DIR_CACHE, DIR_LOGS, DIR_INPUTS, DIR_CONTROLES,
              DIR_DICC, DIR_DICC_OBS)) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
}

# ── Idioma (D-003) ────────────────────────────────────────────────────────────
# La tesis se produce en español; tr()/tr_labs() devuelven el string original.
IDIOMA <- "es"

# ── Configuración temporal ────────────────────────────────────────────────────
ANIO_INI <- 2016
TRIM_INI <- 4
ANIO_FIN <- 2025
TRIM_FIN <- 4   # Panel extendido a 2025_T4 (D-001): mismo panel para 4T y 5T

PERIODO_INI <- ANIO_INI * 10L + TRIM_INI  # 20164
PERIODO_FIN <- ANIO_FIN * 10L + TRIM_FIN  # 20254

# ── Ventana, observados e inicio del rediseño (D-098, D-099; registro: METAPARAMETROS.md) ──
# Clases de trimestre (docs/evidencia/fase1_D098/ESPEC.md §0):
#   VENTANA      TRIMESTRES_FORMALIDAD   entrenamiento del LASSO
#   OBSERVADOS   TRIMESTRES_OBSERVADOS   todo trimestre con formalidad oficial válida (e05b lo frena contra el dato)
#   REDISEÑO     PRIMER_TRIMESTRE_REDISENO  frontera del cuestionario nuevo (bandas, eras pre/post)
#   VALIDACIÓN   TRIMESTRES_VALIDACION   ventana + observados posteriores (lo «Observado» de comp_por_trimestre hasta D-098)
#   POSTERIORES  TRIMESTRES_POSTERIORES  observados después de la ventana (el hold-out)
#   PREVIOS      TRIMESTRES_PREVIOS      observados antes de la ventana (fuera de muestra hacia atrás, nuevo)
# periodo_id "AAAA_Tq" <-> índice entero (año*4 + q - 1); el orden de texto es el cronológico.
trimestre_de_indice  <- function(k) sprintf("%d_T%d", as.integer(k %/% 4L), as.integer(k %% 4L + 1L))
indice_de_trimestre  <- function(p) as.integer(substr(p, 1, 4)) * 4L + as.integer(substr(p, 7, 7)) - 1L
trimestre_siguiente  <- function(p) trimestre_de_indice(indice_de_trimestre(p) + 1L)
trimestre_anterior   <- function(p) trimestre_de_indice(indice_de_trimestre(p) - 1L)
TRIMESTRES_PANEL <- trimestre_de_indice((ANIO_INI * 4L + TRIM_INI - 1L):(ANIO_FIN * 4L + TRIM_FIN - 1L))  # 37
stopifnot(TRIMESTRES_PANEL[1] == sprintf("%d_T%d", ANIO_INI, TRIM_INI),
          max(TRIMESTRES_PANEL) == sprintf("%d_T%d", ANIO_FIN, TRIM_FIN),
          identical(indice_de_trimestre(TRIMESTRES_PANEL), as.integer(seq_along(TRIMESTRES_PANEL) + indice_de_trimestre(TRIMESTRES_PANEL[1]) - 1L)))

# Inicio del cuestionario rediseñado con formalidad oficial (D-098: 4T2023; con el vintage D-087 era 4T2024)
PRIMER_TRIMESTRE_REDISENO_DEFAULT <- "2023_T4"
PRIMER_TRIMESTRE_REDISENO <- Sys.getenv("REPRO_PRIMER_REDISENO", PRIMER_TRIMESTRE_REDISENO_DEFAULT)
if (!PRIMER_TRIMESTRE_REDISENO %in% TRIMESTRES_PANEL)
  stop("REPRO_PRIMER_REDISENO = '", PRIMER_TRIMESTRE_REDISENO, "' no es un trimestre del panel (AAAA_Tq, ",
       TRIMESTRES_PANEL[1], "..", max(TRIMESTRES_PANEL), ")", call. = FALSE)
TRIMESTRES_OBSERVADOS <- TRIMESTRES_PANEL[TRIMESTRES_PANEL >= PRIMER_TRIMESTRE_REDISENO]   # e05b lo frena contra el dato

# Ventana de entrenamiento. Dos mecanismos, excluyentes:
#  (a) REPRO_VENTANA_T = 4 | 5 (D-005): la canónica 4T2024..3T2025; la sub-corrida de robustez T5
#      (01_subcorrida_ventana.R, caso T5) le suma el trimestre siguiente; los outputs *5T coexisten con los *4T (D-001);
#  (b) REPRO_VENTANA = "AAAA_Tq,..." con REPRO_VENTANA_ETIQUETA = "V<dígitos>" (D-099, subcorrida de ventana).
VENTANA_BASE_4T    <- c("2024_T4", "2025_T1", "2025_T2", "2025_T3")
TRIMESTRE_EXTRA_T5 <- trimestre_siguiente(max(VENTANA_BASE_4T))          # "2025_T4" (e09p)
REPRO_VENTANA_T    <- suppressWarnings(as.integer(Sys.getenv("REPRO_VENTANA_T", "4")))
if (!isTRUE(REPRO_VENTANA_T %in% c(4L, 5L)))
  stop("REPRO_VENTANA_T tiene que ser 4 o 5: '", Sys.getenv("REPRO_VENTANA_T"), "'", call. = FALSE)
VENTANA_EXPLICITA  <- trimws(Sys.getenv("REPRO_VENTANA", ""))
if (nzchar(VENTANA_EXPLICITA)) {
  if (REPRO_VENTANA_T != 4L) stop("REPRO_VENTANA y REPRO_VENTANA_T=5 no se combinan", call. = FALSE)
  TRIMESTRES_FORMALIDAD <- trimws(strsplit(VENTANA_EXPLICITA, ",", fixed = TRUE)[[1]])
  ETIQUETA_VENTANA      <- Sys.getenv("REPRO_VENTANA_ETIQUETA", "")
  if (!grepl("^V[0-9]+$", ETIQUETA_VENTANA))
    stop("REPRO_VENTANA exige REPRO_VENTANA_ETIQUETA = V<dígitos> (p. ej. V23); vale '", ETIQUETA_VENTANA, "'", call. = FALSE)
  if (!all(TRIMESTRES_FORMALIDAD %in% TRIMESTRES_PANEL))
    stop("REPRO_VENTANA trae trimestres que no son del panel (AAAA_Tq): ",
         paste(setdiff(TRIMESTRES_FORMALIDAD, TRIMESTRES_PANEL), collapse = ", "), call. = FALSE)
} else {
  if (nzchar(Sys.getenv("REPRO_VENTANA_ETIQUETA", "")))
    stop("REPRO_VENTANA_ETIQUETA sin REPRO_VENTANA: la etiqueta solo nombra una ventana explícita", call. = FALSE)
  TRIMESTRES_FORMALIDAD <- VENTANA_BASE_4T
  if (REPRO_VENTANA_T == 5L) TRIMESTRES_FORMALIDAD <- c(TRIMESTRES_FORMALIDAD, TRIMESTRE_EXTRA_T5)
  ETIQUETA_VENTANA <- paste0(REPRO_VENTANA_T, "T")                     # "4T" | "5T": nombres de hoy
}
local({
  k_v <- indice_de_trimestre(TRIMESTRES_FORMALIDAD)
  if (!all(TRIMESTRES_FORMALIDAD %in% TRIMESTRES_OBSERVADOS))          # la ventana tiene formalidad observada
    stop("la ventana (", paste(TRIMESTRES_FORMALIDAD, collapse = ", "), ") sale de TRIMESTRES_OBSERVADOS (desde ",
         PRIMER_TRIMESTRE_REDISENO, ")", call. = FALSE)
  if (anyDuplicated(k_v) || any(diff(k_v) != 1L))                      # ordenada y contigua
    stop("la ventana (", paste(TRIMESTRES_FORMALIDAD, collapse = ", "), ") no es ordenada y contigua", call. = FALSE)
})
TRIMESTRES_PREVIOS     <- TRIMESTRES_OBSERVADOS[TRIMESTRES_OBSERVADOS < min(TRIMESTRES_FORMALIDAD)]
TRIMESTRES_POSTERIORES <- TRIMESTRES_OBSERVADOS[TRIMESTRES_OBSERVADOS > max(TRIMESTRES_FORMALIDAD)]
TRIMESTRES_VALIDACION  <- c(TRIMESTRES_FORMALIDAD, TRIMESTRES_POSTERIORES)  # = lo «Observado» de hoy

# Universo de calibración del umbral τ de e08a/b/c: QUÉ TRIMESTRES calibran τ. Decisión tomada el
# 27/11/2026 (D-099 con la regla del bloque de D-093): la ventana, V24. "observados" reproduce la
# calibración vigente hasta D-098 (todo lo observado) y es un ajuste no canónico.
TAU_UNIVERSO_DEFAULT <- "ventana"
TAU_UNIVERSO <- Sys.getenv("REPRO_TAU_UNIVERSO", TAU_UNIVERSO_DEFAULT)
if (!TAU_UNIVERSO %in% c("ventana", "observados"))
  stop("REPRO_TAU_UNIVERSO tiene que ser 'ventana' u 'observados': '", TAU_UNIVERSO, "'", call. = FALSE)
TRIMESTRES_TAU     <- if (TAU_UNIVERSO == "ventana") TRIMESTRES_FORMALIDAD else TRIMESTRES_OBSERVADOS
TAU_UNIVERSO_ALT   <- setdiff(c("ventana", "observados"), TAU_UNIVERSO)        # se informa como alternativa (D-099)
TRIMESTRES_TAU_ALT <- if (TAU_UNIVERSO_ALT == "ventana") TRIMESTRES_FORMALIDAD else TRIMESTRES_OBSERVADOS

# Regla del nivel de la serie (D-093, decisión del 27/11/2026; implementación D-100, DD-1). Un solo
# interruptor, ortogonal a TAU_UNIVERSO: aquel dice qué trimestres calibran τ, este dice SOBRE QUÉ
# FILAS se calibra τ y cómo se arma la serie.
#   "A" (canónica, regla del bloque): τ calibrado sobre el bloque no asalariado (condicion_formalidad
#       fuera de NIVELES_CF_OBSERVADA, NA incluido) y, desde PRIMER_TRIMESTRE_REDISENO, la serie es la
#       clasificación observada con la regla dual (oficial_a_binario(formalidad_valida)).
#   "B" (robustez, la regla hasta D-099): τ calibrado sobre todos los ocupados y la híbrida (medida
#       vieja + clase del modelo) en todos los trimestres. Con los ajustes viejos reproduce la corrida 10.
# Con "B" la corrida es no canónica (AJUSTES_NO_CANONICOS) y el runner no la deja escribir en rdos/.
REGLA_NIVEL_DEFAULT <- "A"
REGLA_NIVEL <- Sys.getenv("REPRO_REGLA_NIVEL", REGLA_NIVEL_DEFAULT)
if (!REGLA_NIVEL %in% c("A", "B"))
  stop("REPRO_REGLA_NIVEL tiene que ser 'A' o 'B': '", REGLA_NIVEL, "'", call. = FALSE)
TAU_POBLACION            <- if (REGLA_NIVEL == "A") "bloque" else "ocupados"  # filas que calibran el τ vigente
SERIE_OBSERVADA_REDISENO <- REGLA_NIVEL == "A"   # desde el rediseño la serie es lo observado (regla dual)
# Bloque observado de la híbrida: condicion_formalidad en estos niveles = asalariado con medida vieja.
# Fuera de ellos, NA incluido, está el bloque no asalariado que el modelo predice (D-100, DD-2: hasta
# D-099 vivía en config/placebo_config.R; con la regla A elige las filas que calibran τ).
NIVELES_CF_OBSERVADA <- c("Formal", "No formal")
# Trimestres en que la serie usa el modelo (D-100, DD-8). Con A, los anteriores al rediseño (28 en la
# canónica); con B, todos. Las medidas que describen al modelo dentro de la serie (expansión,
# correlaciones entre híbridas, anchos de banda, históricos del placebo) se calculan sobre estos.
TRIMESTRES_SERIE_MODELO <- if (SERIE_OBSERVADA_REDISENO)
  TRIMESTRES_PANEL[TRIMESTRES_PANEL < PRIMER_TRIMESTRE_REDISENO] else TRIMESTRES_PANEL

# Trimestres pandemia (exclusión en métricas de coherencia histórica)
TRIMESTRES_PANDEMIA <- c("2020_T1", "2020_T2", "2020_T3", "2020_T4", "2021_T1", "2021_T2")

# ── Heterofactor: selección de modelo (D-007) ─────────────────────────────────
# La regla automática (LR test) elige el Modelo B, pero sus theta degradan el
# backcasting (subpredicción de 4-9 pp); la corrida canónica usa el Modelo A.
# La etapa e06 debe respetar este default al exportar 06_theta_predichos.rds
# (integra el antiguo parche 03_swap_theta_modelo_A.R del proyecto original).
# D-046: la comparación A/B del cap. 6 se produce DENTRO del pipeline con la
# subcorrida 01_subcorrida_B.R (proceso hijo con REPRO_MODELO_HETERO=B), que
# re-estima e07a/f/k, e07b/g/l y e08a/b/c con los θ del Modelo B y escribe sus
# contratos con sufijo "4TB". Reemplaza al insumo congelado insumos/archivo_thetaB.
MODELO_HETEROFACTOR <- Sys.getenv("REPRO_MODELO_HETERO", "A")
stopifnot(MODELO_HETEROFACTOR %in% c("A", "B"))

# (D-090: sale DEVICE_SCORING. El puntaje de θ es la media posterior exacta, en R; el
# scoring en PyTorch, CPU o GPU, ya no existe.)

# ── Seeds y performance ───────────────────────────────────────────────────────
SEED_GLOBAL <- 123
set.seed(SEED_GLOBAL)

N_CORES <- max(1, parallel::detectCores(logical = FALSE) - 1)

# Árboles de los bosques de imputación de e05 (D-049, 2026-10-23): CONSTANTES.
# Antes se elegían según la RAM libre del momento ("RAM adaptativa": 10/30,
# 15/40 o 20/50), y la imputación de ingresos (e05d) y de los indicadores de
# vivienda previos a la MCA (e05e) cambiaba con la máquina del día. Los valores
# fijos son los de todas las corridas citadas (modo "BAJO"). Si la RAM libre es
# menor que RAM_MINIMA_GB, e05d/e05e se detienen (hard_stop): nunca degradan.
RF_TREES_MISSRANGER_INGRESOS <- 10L
RF_TREES_RANGER_INGRESOS     <- 30L
RF_TREES_MISSRANGER_ICH      <- 10L
RAM_MINIMA_GB                <- 2.5

# ── 5. SUFIJOS DE MODELO ──────────────────────────────────────────────────────
# CRÍTICO: precede a todos los paths que usan paste0(sufijo)
N_TRIMESTRES_TRAINING <- length(TRIMESTRES_FORMALIDAD)  # D-005: 4 en la principal; 5 solo vía 01_subcorrida_ventana.R (caso T5); la explícita de D-099, su largo
# D-046: la subcorrida del Modelo B agrega "B" al sufijo ("LPM4TB"); la canónica no lleva nada.
SUFIJO_HETERO     <- if (MODELO_HETEROFACTOR == "B") "B" else ""
# D-082: unidad de la partición entrenamiento/prueba (particion_80_20(), lib/particion.R).
# La canónica es por observación, estratificada por formalidad. El test prerregistrado
# de partición por hogar corre en un proceso hijo (01_subcorrida_H.R, REPRO_PARTICION=hogar)
# que parte por codusu y agrega "H" detrás del sufijo de θ (LPM4TH, GLM4TH, SLS4TH, GLM4TBH):
# sus salidas coexisten con las canónicas, como las de B y T5.
PARTICION_UNIDAD <- Sys.getenv("REPRO_PARTICION", "observacion")
stopifnot(PARTICION_UNIDAD %in% c("observacion", "hogar"))
# Los únicos scripts que llaman a particion_80_20(); las otras 8 copias del sorteo
# (e07c/d/h/i/m/n, e09e, e12b) siguen escritas por observación.
SCRIPTS_PARTICION_HOGAR <- c("01_subcorrida_H.R",
                             "e07a_lasso_LPM.R", "e07b_postlasso_LPM.R",
                             "e07f_lasso_GLM.R", "e07g_postlasso_GLM.R",
                             "e07k_lasso_SLS.R", "e07l_postlasso_SLS.R")
if (PARTICION_UNIDAD == "hogar") {
  # Guarda: por hogar solo con la ventana 4T, solo en la subcorrida H o en el ensayo de
  # equivalencia, y solo en los scripts que usan la función: las 8 copias sin migrar no
  # pueden correr con la partición por hogar sin enterarse. REPRO_SCRIPT tiene que estar
  # fijado ANTES de cargar este archivo (el ensayo de equivalencia lo inyecta después del
  # source() del script: el lanzador lo exporta).
  if (ETIQUETA_VENTANA != "4T")   # D-098: cubre también la ventana explícita de D-099
    stop("REPRO_PARTICION=hogar solo corre con la ventana 4T (D-082); ventana: ", ETIQUETA_VENTANA, call. = FALSE)
  if (!Sys.getenv("REPRO_PROCESO", "principal") %in% c("subcorrida_H", "ensayo_equivalencia"))
    stop("REPRO_PARTICION=hogar solo corre en la subcorrida H o en el ensayo de equivalencia (D-082); proceso: ",
         Sys.getenv("REPRO_PROCESO", "principal"), call. = FALSE)
  if (!basename(Sys.getenv("REPRO_SCRIPT", "")) %in% SCRIPTS_PARTICION_HOGAR)
    stop("REPRO_PARTICION=hogar: ", if (nzchar(Sys.getenv("REPRO_SCRIPT", ""))) basename(Sys.getenv("REPRO_SCRIPT")) else "REPRO_SCRIPT sin fijar",
         " no es un script que use particion_80_20() y partiría por observación (D-082)", call. = FALSE)
}
SUFIJO_PARTICION  <- if (PARTICION_UNIDAD == "hogar") "H" else ""
# D-090: los θ que leen e07 y e08 son los de e06c, que estima por la verosimilitud exacta
# (lib/verosimilitud_exacta.R) sobre base_core entero. Con eso se retiran la subcorrida E
# (01_subcorrida_E.R, REPRO_THETA=exacta, sufijo "E") y e06h, la robustez de D-083 que
# comparaba los θ exactos con los de la cuadratura.
# D-098 (fase 1): el sufijo lleva ETIQUETA_VENTANA ("4T" | "5T" | "V<dígitos>"): con 4T y 5T, los
# nombres de siempre; con una ventana explícita de D-099, GLMV23, GLMV24, GLMV2324 (sin choque con B/H/T).
SUFIJO_MODELO_LPM <- paste0("LPM", ETIQUETA_VENTANA, SUFIJO_HETERO, SUFIJO_PARTICION)  # "LPM4T"
SUFIJO_MODELO_GLM <- paste0("GLM", ETIQUETA_VENTANA, SUFIJO_HETERO, SUFIJO_PARTICION)  # "GLM4T"
SUFIJO_MODELO_SLS <- paste0("SLS", ETIQUETA_VENTANA, SUFIJO_HETERO, SUFIJO_PARTICION)  # "SLS4T"

# D-094 (1/12/2026): benchmark sin factores latentes (referí 3, c. 3). La subcorrida N (01_subcorrida_N.R,
# REPRO_SIN_FACTORES=1) re-estima e07a/b/f/g/k/l y e08a/b/c SIN θ_A ni θ_B entre las candidatas del LASSO
# (§12: VARS_MODELO_LASSO menos VARS_THETA_LASSO) y agrega "N" al final del sufijo (LPM4TN, GLM4TN, SLS4TN):
# sus salidas coexisten con las canónicas, como las de B, H y T5. El universo no cambia: θ sigue en el
# panel y define «Sin_theta» en e08a/b/c. La lee e13h_sin_factores.R en el proceso principal. Apagado (sin
# la variable, vacía o "0") la configuración es la de siempre: ningún objeto previo cambia de valor.
local({
  v <- Sys.getenv("REPRO_SIN_FACTORES", "")
  if (!v %in% c("", "0", "1"))
    stop("REPRO_SIN_FACTORES tiene que ser 1 (modelo sin factores, D-094), 0 o vacía: '", v, "'", call. = FALSE)
})
SIN_FACTORES    <- identical(Sys.getenv("REPRO_SIN_FACTORES", ""), "1")
THETA_EN_MODELO <- !SIN_FACTORES   # e07a/f/k, e08a: θ entre las candidatas (canónica) o no (subcorrida N)
# Los únicos scripts que corren sin θ: los de la subcorrida N (como la B). Cualquier otro leería una lista
# de candidatas que no es la suya (e13d frena por F-13D-BLOQUES, e12 la usa como X nominal, e09 la deriva).
SCRIPTS_SIN_FACTORES <- c("01_subcorrida_N.R",
                          "e07a_lasso_LPM.R", "e07b_postlasso_LPM.R",
                          "e07f_lasso_GLM.R", "e07g_postlasso_GLM.R",
                          "e07k_lasso_SLS.R", "e07l_postlasso_SLS.R",
                          "e08a_backcasting_LPM.R", "e08b_backcasting_GLM.R", "e08c_backcasting_SLS.R")
# Literales, iguales en todo proceso: los arma la subcorrida N y los lee e13h en el proceso principal
SUFIJOS_MODELO_N <- c(LPM = "LPM4TN", GLM = "GLM4TN", SLS = "SLS4TN")
CONTRATOS_SIN_FACTORES <- c(   # los 9 contratos de la subcorrida N (checkpoint de la etapa n_sin_factores)
  lasso_LPM     = "e07a_contrato_lasso_LPM4TN.rds",
  lasso_GLM     = "e07f_contrato_lasso_GLM4TN.rds",
  lasso_SLS     = "e07k_contrato_lasso_SLS4TN.rds",
  postlasso_LPM = "e07b_contrato_postlasso_LPM4TN.rds",
  postlasso_GLM = "e07g_contrato_postlasso_GLM4TN.rds",
  postlasso_SLS = "e07l_contrato_postlasso_SLS4TN.rds",
  backcast_LPM  = "e08a_contrato_backcasting_LPM4TN.rds",
  backcast_GLM  = "e08b_contrato_backcasting_GLM4TN.rds",
  backcast_SLS  = "e08c_contrato_backcasting_SLS4TN.rds"
)
PATH_07_PARTICION_GLM_N <- file.path(DIR_MODELOS,   "e07f_particion_GLM4TN.rds")
PATH_08_PANEL_SLS_N     <- file.path(DIR_DATOS,     "08_panel_formalidad_SLS4TN.rds")   # trae las columnas de las tres familias
PATH_13H_CONTRATO       <- file.path(DIR_CONTRATOS, "e13h_contrato_sin_factores.rds")
if (SIN_FACTORES) {
  # Guarda: sin factores solo con la ventana 4T, el Modelo A y la partición por observación (sin
  # combinaciones), solo en la subcorrida N o en el ensayo de equivalencia, y solo en sus scripts.
  # REPRO_SCRIPT tiene que estar fijado ANTES de cargar este archivo (como la guarda de H).
  if (ETIQUETA_VENTANA != "4T" || MODELO_HETEROFACTOR != "A" || PARTICION_UNIDAD != "observacion")
    stop("REPRO_SIN_FACTORES=1 solo corre con la ventana 4T, el Modelo A y la partición por observación (D-094); ",
         "ventana ", ETIQUETA_VENTANA, ", modelo ", MODELO_HETEROFACTOR, ", partición ", PARTICION_UNIDAD, call. = FALSE)
  if (!Sys.getenv("REPRO_PROCESO", "principal") %in% c("subcorrida_N", "ensayo_equivalencia"))
    stop("REPRO_SIN_FACTORES=1 solo corre en la subcorrida N o en el ensayo de equivalencia (D-094); proceso: ",
         Sys.getenv("REPRO_PROCESO", "principal"), call. = FALSE)
  if (!basename(Sys.getenv("REPRO_SCRIPT", "")) %in% SCRIPTS_SIN_FACTORES)
    stop("REPRO_SIN_FACTORES=1: ", if (nzchar(Sys.getenv("REPRO_SCRIPT", ""))) basename(Sys.getenv("REPRO_SCRIPT")) else "REPRO_SCRIPT sin fijar",
         " no es un script de la subcorrida N y leería una lista de candidatas sin θ (D-094)", call. = FALSE)
  SUFIJO_MODELO_LPM <- paste0(SUFIJO_MODELO_LPM, "N")   # "LPM4TN" (B y H no se combinan con N: va al final)
  SUFIJO_MODELO_GLM <- paste0(SUFIJO_MODELO_GLM, "N")   # "GLM4TN"
  SUFIJO_MODELO_SLS <- paste0(SUFIJO_MODELO_SLS, "N")   # "SLS4TN"
  stopifnot("D-094: los sufijos de la subcorrida N no son SUFIJOS_MODELO_N" =
              identical(unname(c(SUFIJO_MODELO_LPM, SUFIJO_MODELO_GLM, SUFIJO_MODELO_SLS)), unname(SUFIJOS_MODELO_N)))
}
# ── D-097: candidatas del LASSO GLM sin la entropía de estabilidad (pregunta 7 de los referís) ──
# REPRO_CANDIDATAS = "todas" (por defecto y en la canónica) | "sin_entropia". Con "sin_entropia", e07f
# saca VARS_EXCLUIDAS_SE de sus candidatas (VARS_CANDIDATAS_07F, §12) y el sufijo del GLM suma "SE"
# (GLM4TSE): las salidas coexisten con las canónicas, como las de B, H y T5. Corre en un proceso hijo
# (01_subcorrida_SE.R) o en el ensayo de equivalencia, solo con la ventana 4T, el Modelo A y la partición
# por observación, sin el modo sin factores de D-094 y solo en e07f/e07g: guarda calcada de la de H. Es
# una subcorrida canónica como B, H y T5: no entra a AJUSTES_NO_CANONICOS (la guarda ya impide encenderla
# en el proceso principal). Se suma al sufijo acá, en un bloque aparte, para no tocar las tres líneas de
# arriba. Apagado, nada cambia: SUFIJO_CANDIDATAS = "" y VARS_EXCLUIDAS_07F vacío.
CANDIDATAS_07F_DEFAULT <- "todas"
CANDIDATAS_07F <- Sys.getenv("REPRO_CANDIDATAS", CANDIDATAS_07F_DEFAULT)
if (!CANDIDATAS_07F %in% c("todas", "sin_entropia"))
  stop("REPRO_CANDIDATAS tiene que ser 'todas' o 'sin_entropia': '", CANDIDATAS_07F, "'", call. = FALSE)
SCRIPTS_CANDIDATAS_SE <- c("01_subcorrida_SE.R", "e07f_lasso_GLM.R", "e07g_postlasso_GLM.R")
if (CANDIDATAS_07F != CANDIDATAS_07F_DEFAULT) {
  if (ETIQUETA_VENTANA != "4T" || MODELO_HETEROFACTOR != "A" || PARTICION_UNIDAD != "observacion")
    stop("REPRO_CANDIDATAS=", CANDIDATAS_07F, " solo corre con la ventana 4T, el Modelo A y la partición por observación (D-097); ",
         "ventana ", ETIQUETA_VENTANA, ", modelo ", MODELO_HETEROFACTOR, ", partición ", PARTICION_UNIDAD, call. = FALSE)
  if (!Sys.getenv("REPRO_SIN_FACTORES", "") %in% c("", "0"))
    stop("REPRO_CANDIDATAS (D-097) y REPRO_SIN_FACTORES (D-094) no se combinan", call. = FALSE)
  if (!Sys.getenv("REPRO_PROCESO", "principal") %in% c("subcorrida_SE", "ensayo_equivalencia"))
    stop("REPRO_CANDIDATAS=", CANDIDATAS_07F, " solo corre en la subcorrida SE o en el ensayo de equivalencia (D-097); proceso: ",
         Sys.getenv("REPRO_PROCESO", "principal"), call. = FALSE)
  if (!basename(Sys.getenv("REPRO_SCRIPT", "")) %in% SCRIPTS_CANDIDATAS_SE)
    stop("REPRO_CANDIDATAS=", CANDIDATAS_07F, ": ", if (nzchar(Sys.getenv("REPRO_SCRIPT", ""))) basename(Sys.getenv("REPRO_SCRIPT")) else "REPRO_SCRIPT sin fijar",
         " no es e07f, e07g ni la subcorrida SE (D-097)", call. = FALSE)
}
SUFIJO_CANDIDATAS    <- if (CANDIDATAS_07F == "sin_entropia") "SE" else ""
SUFIJO_MODELO_GLM    <- paste0(SUFIJO_MODELO_GLM, SUFIJO_CANDIDATAS)   # "GLM4T"; "GLM4TSE" en la subcorrida SE
SUFIJO_MODELO_GLM_SE <- "GLM4TSE"   # literal, igual en todo proceso: e13k lo lee desde el principal (como PATH_07S_*)
CONTRATOS_SIN_ENTROPIA <- c(        # checkpoint de la subcorrida SE y de la etapa se_candidatas del runner
  lasso_GLM     = paste0("e07f_contrato_lasso_",     SUFIJO_MODELO_GLM_SE, ".rds"),
  postlasso_GLM = paste0("e07g_contrato_postlasso_", SUFIJO_MODELO_GLM_SE, ".rds"))

# ── 6. PATHS CAPA 0-2 (sin sufijo) ───────────────────────────────────────────
PATH_DICCIONARIOS     <- file.path(DIR_INPUTS, "diccionarios", "e05a_diccionarios.rds")
PATH_00_DICCIONARIOS  <- PATH_DICCIONARIOS
PATH_01_PANEL_RAW     <- file.path(DIR_DATOS, "01_panel_historico_raw.rds")
PATH_02_PANEL_TAX      <- file.path(DIR_DATOS, "02_panel_con_taxonomia.rds")
PATH_02_PANEL_TAXONOMIA <- PATH_02_PANEL_TAX
PATH_03A_PANEL_ING      <- file.path(DIR_DATOS, "03a_panel_ingresos_limpio.rds")
PATH_03A_PANEL_INGRESOS <- PATH_03A_PANEL_ING
PATH_03B_PANEL_BASE     <- file.path(DIR_DATOS, "03b_panel_base_completo.rds")
PATH_03B_PANEL_ICH      <- PATH_03B_PANEL_BASE
PATH_CONTRATO_03B       <- file.path(DIR_CONTRATOS, "e05e_contrato_ich.rds")
PATH_03B_MCA_FIT     <- file.path(DIR_MODELOS,  "e05e_mca_fit.rds")
PATH_03C_HTML        <- file.path(DIR_REPORTES, "e05f_reporte_ich.html")
PATH_03C_DIAG_RDS    <- file.path(DIR_REPORTES, "e05f_diagnostico_ich.rds")
PATH_03C_CONTRIB_CSV <- file.path(DIR_REPORTES, "e05f_tabla_contribuciones.csv")
PATH_03C_ESTAB_CSV   <- file.path(DIR_REPORTES, "e05f_estabilidad_temporal.csv")
PATH_04_PANEL_PROXIES <- file.path(DIR_DATOS, "04_panel_con_proxies.rds")
PATH_CONTRATO_05      <- file.path(DIR_CONTRATOS, "e06b_contrato_proxies.rds")
PATH_05_HTML          <- file.path(DIR_REPORTES, "e06b_reporte_proxies.html")
PATH_05_CSV_DESC      <- file.path(DIR_REPORTES, "e06b_tabla_descriptiva_proxies.csv")
PATH_05_CSV_COR       <- file.path(DIR_REPORTES, "e06b_matriz_correlaciones.csv")
PATH_05_CSV_TESTS     <- file.path(DIR_REPORTES, "e06b_tests_kotlarski.csv")
PATH_05_CSV_TEMPORAL  <- file.path(DIR_REPORTES, "e06b_evolucion_temporal_proxies.csv")
PATH_05_DIAG_RDS      <- file.path(DIR_REPORTES, "e06b_diagnostico_proxies.rds")
PATH_05_RMD           <- file.path(RUTA_SCRIPTS, "e06_heterofactor", "e06b_reporte_proxies.Rmd")

# UMBRALES FRAMEWORK KOTLARSKI (usados en e06b_reporte_proxies.R)
UMBRAL_INTRA_COR <- 0.85
UMBRAL_CROSS_COR <- 0.50
UMBRAL_SD_MIN    <- 0.10

# ── 7. PATHS CAPA 3 — HETEROFACTOR ───────────────────────────────────────────
# D-046: e06c exporta dos paneles con θ: el canónico (Modelo A, D-007) y el del
# Modelo B (06_theta_predichos_B.rds). La subcorrida 01_subcorrida_B.R lee el
# segundo a través de este mismo PATH, así e07/e08 no cambian de código.
# D-090: e06g es el diagnóstico de la MLE canónica de e06c (fidelidad, error de la cuadratura
# por bloques en la solución); escribe solo su contrato y su reporte.
PATH_06G_CONTRATO     <- file.path(DIR_CONTRATOS, "e06g_contrato_verosimilitud_exacta.rds")
PATH_06G_TXT          <- file.path(DIR_REPORTES,  "e06g_verosimilitud_exacta.txt")
PATH_06_THETA         <- file.path(DIR_DATOS, if (MODELO_HETEROFACTOR == "B")
                                     "06_theta_predichos_B.rds" else "06_theta_predichos.rds")
PATH_06_THETA_B       <- file.path(DIR_DATOS,     "06_theta_predichos_B.rds")
PATH_06_MODELO_HETERO <- file.path(DIR_MODELOS,   "e06c_modelo_heterofactor.rds")
PATH_CONTRATO_06      <- file.path(DIR_CONTRATOS, "e06c_contrato_heterofactor.rds")
PATH_CONTRATO_06B     <- file.path(DIR_CONTRATOS, "e06d_contrato_diagnostico_theta.rds")
PATH_CONTRATO_06C     <- file.path(DIR_CONTRATOS, "e06e_contrato_comparativo.rds")
PATH_HTML_06D         <- file.path(DIR_REPORTES,  "e06f_reporte_heterofactor.html")
PATH_TXT_06D          <- file.path(DIR_REPORTES,  "e06f_notas_paper.txt")

# ── 8. PATHS CAPA 4 — MODELADO (con sufijo dinámico) ─────────────────────────
# Letras D-022 según el orden del runner: LPM = e07a-e07e, GLM = e07f-e07j,
# SLS = e07k-e07o, comparativo = e07p. El sufijo (LPM4T/…5T) sigue vigente.

# — LPM —
PATH_07_MODELO_LASSO   <- file.path(DIR_MODELOS,   paste0("e07a_modelo_lasso_",            SUFIJO_MODELO_LPM, ".rds"))
PATH_07_RECIPE_LASSO   <- file.path(DIR_MODELOS,   paste0("e07a_recipe_lasso_",            SUFIJO_MODELO_LPM, ".rds"))
PATH_07_CONTRATO       <- file.path(DIR_CONTRATOS, paste0("e07a_contrato_lasso_",          SUFIJO_MODELO_LPM, ".rds"))
PATH_07B_CONTRATO      <- file.path(DIR_CONTRATOS, paste0("e07b_contrato_postlasso_",      SUFIJO_MODELO_LPM, ".rds"))
PATH_07C_CONTRATO      <- file.path(DIR_CONTRATOS, paste0("e07c_contrato_tiempo_",         SUFIJO_MODELO_LPM, ".rds"))
PATH_07D_CONTRATO      <- file.path(DIR_CONTRATOS, paste0("e07d_contrato_interacciones_",  SUFIJO_MODELO_LPM, ".rds"))
PATH_07E_HTML          <- file.path(DIR_REPORTES,  paste0("e07e_reporte_LPM_",             SUFIJO_MODELO_LPM, ".html"))
PATH_07E_TXT_LPM       <- file.path(DIR_REPORTES,  paste0("e07e_notas_paper_",             SUFIJO_MODELO_LPM, ".txt"))
PATH_07_MODELO_LPM     <- PATH_07_MODELO_LASSO
PATH_07_RECIPE_LPM     <- PATH_07_RECIPE_LASSO
PATH_07_POSTLASSO_LPM  <- file.path(DIR_MODELOS,   paste0("e07b_postlasso_",               SUFIJO_MODELO_LPM, ".rds"))
PATH_07A_CONTRATO_LPM  <- PATH_07_CONTRATO
PATH_07B_CONTRATO_LPM  <- PATH_07B_CONTRATO
PATH_07C_CONTRATO_LPM  <- PATH_07C_CONTRATO
PATH_07D_CONTRATO_LPM  <- PATH_07D_CONTRATO

# — GLM —
PATH_07_MODELO_GLM     <- file.path(DIR_MODELOS,   paste0("e07f_modelo_lasso_",            SUFIJO_MODELO_GLM, ".rds"))
PATH_07_RECIPE_GLM     <- file.path(DIR_MODELOS,   paste0("e07f_recipe_lasso_",            SUFIJO_MODELO_GLM, ".rds"))
PATH_07_CONTRATO_GLM   <- file.path(DIR_CONTRATOS, paste0("e07f_contrato_lasso_",          SUFIJO_MODELO_GLM, ".rds"))
PATH_07B_CONTRATO_GLM  <- file.path(DIR_CONTRATOS, paste0("e07g_contrato_postlasso_",      SUFIJO_MODELO_GLM, ".rds"))
PATH_07C_CONTRATO_GLM  <- file.path(DIR_CONTRATOS, paste0("e07h_contrato_tiempo_",         SUFIJO_MODELO_GLM, ".rds"))
PATH_07D_CONTRATO_GLM  <- file.path(DIR_CONTRATOS, paste0("e07i_contrato_interacciones_",  SUFIJO_MODELO_GLM, ".rds"))
# Paper 36 (14/12/2026): la receta y el LASSO de e07i, para retroproyectar con interacciones (e08b --variante interacciones)
PATH_07D_RECIPE_GLM    <- file.path(DIR_MODELOS,   paste0("e07i_recipe_interacciones_",    SUFIJO_MODELO_GLM, ".rds"))
PATH_07D_MODELO_GLM    <- file.path(DIR_MODELOS,   paste0("e07i_modelo_interacciones_",    SUFIJO_MODELO_GLM, ".rds"))
PATH_07E_HTML_GLM      <- file.path(DIR_REPORTES,  paste0("e07j_reporte_GLM_",             SUFIJO_MODELO_GLM, ".html"))
PATH_07E_TXT_GLM       <- file.path(DIR_REPORTES,  paste0("e07j_notas_paper_",             SUFIJO_MODELO_GLM, ".txt"))
PATH_07A_CONTRATO_GLM  <- PATH_07_CONTRATO_GLM
PATH_07_POSTLASSO_GLM  <- file.path(DIR_MODELOS,   paste0("e07g_postlasso_",               SUFIJO_MODELO_GLM, ".rds"))
# D-052: artefacto de partición del GLM (claves, matrices y predicción de prueba),
# que leen la etapa de θ (e07r) y el contraste con random forest (e09o)
PATH_07_PARTICION_GLM  <- file.path(DIR_MODELOS,   paste0("e07f_particion_",               SUFIJO_MODELO_GLM, ".rds"))

# — Selección del modelo de θ por retropredicción (e07r, D-052) —
# Compara el GLM con los θ de A (GLM4T) y de B (GLM4TB, subcorrida B) sobre la
# misma muestra de prueba. Sin sufijo: hay un solo contrato por corrida.
PATH_07_PARTICION_GLM_A <- file.path(DIR_MODELOS,   paste0("e07f_particion_GLM", ETIQUETA_VENTANA, ".rds"))
PATH_07_PARTICION_GLM_B <- file.path(DIR_MODELOS,   paste0("e07f_particion_GLM", ETIQUETA_VENTANA, "B.rds"))
PATH_07R_CONTRATO       <- file.path(DIR_CONTRATOS, "e07r_contrato_seleccion_theta.rds")
N_BOOT_THETA            <- 2000L   # réplicas del bootstrap pareado por hogar (fijo, D-049)

# — Test prerregistrado de partición por hogar (e07s, D-082) —
# Rutas literales, iguales en todo proceso: e07s corre en el proceso principal (A, 4T,
# observación) y lee lo que escribió la subcorrida H (01_subcorrida_H.R). Con
# REPRO_PARTICION=hogar, las rutas de arriba arman estas mismas (T2 de D-082).
PATH_07S_PARTICION_A_H   <- file.path(DIR_MODELOS, "e07f_particion_GLM4TH.rds")
PATH_07S_PARTICION_B_H   <- file.path(DIR_MODELOS, "e07f_particion_GLM4TBH.rds")
PATH_07S_POSTLASSO_GLM_H <- file.path(DIR_MODELOS, "e07g_postlasso_GLM4TH.rds")
CONTRATOS_PARTICION_H <- c(   # los 7 contratos de la subcorrida H (checkpoint de la etapa h_particion)
  lasso_LPM     = "e07a_contrato_lasso_LPM4TH.rds",
  lasso_GLM     = "e07f_contrato_lasso_GLM4TH.rds",
  lasso_SLS     = "e07k_contrato_lasso_SLS4TH.rds",
  postlasso_LPM = "e07b_contrato_postlasso_LPM4TH.rds",
  postlasso_GLM = "e07g_contrato_postlasso_GLM4TH.rds",
  postlasso_SLS = "e07l_contrato_postlasso_SLS4TH.rds",
  lasso_GLM_B   = "e07f_contrato_lasso_GLM4TBH.rds"
)
PATH_07S_CONTRATO <- file.path(DIR_CONTRATOS, "e07s_contrato_particion_hogar.rds")
PATH_07S_TXT      <- file.path(DIR_REPORTES,  "e07s_particion_hogar.txt")

# — Contraste con random forest (e09o, D-054; igual que el 10o del paper) —
# Los hilos se fijan acá y no dependen de la máquina (D-049).
N_HILOS_RF_BENCH        <- 4L

# — SLS —
PATH_07_MODELO_SLS     <- file.path(DIR_MODELOS,   paste0("e07k_modelo_lasso_",            SUFIJO_MODELO_SLS, ".rds"))
PATH_07_RECIPE_SLS     <- file.path(DIR_MODELOS,   paste0("e07k_recipe_lasso_",            SUFIJO_MODELO_SLS, ".rds"))
PATH_07_CONTRATO_SLS   <- file.path(DIR_CONTRATOS, paste0("e07k_contrato_lasso_",          SUFIJO_MODELO_SLS, ".rds"))
PATH_07A_CONTRATO_SLS  <- PATH_07_CONTRATO_SLS
PATH_07_POSTLASSO_SLS  <- file.path(DIR_MODELOS,   paste0("e07l_postlasso_",               SUFIJO_MODELO_SLS, ".rds"))
PATH_07B_CONTRATO_SLS  <- file.path(DIR_CONTRATOS, paste0("e07l_contrato_postlasso_",      SUFIJO_MODELO_SLS, ".rds"))
PATH_07C_CONTRATO_SLS  <- file.path(DIR_CONTRATOS, paste0("e07m_contrato_tiempo_",         SUFIJO_MODELO_SLS, ".rds"))
PATH_07D_CONTRATO_SLS  <- file.path(DIR_CONTRATOS, paste0("e07n_contrato_interacciones_",  SUFIJO_MODELO_SLS, ".rds"))
PATH_07E_HTML_SLS      <- file.path(DIR_REPORTES,  paste0("e07o_reporte_SLS_",             SUFIJO_MODELO_SLS, ".html"))
PATH_07E_TXT_SLS       <- file.path(DIR_REPORTES,  paste0("e07o_notas_paper_",             SUFIJO_MODELO_SLS, ".txt"))

# — Recorrido de variables previo al LASSO (e07q, caps. 4 a 7; D-041…D-043) —
# Cuenta las variables en cada etapa, desde la EPH publicada hasta la matriz del
# LASSO, y aplica las reglas que explican por qué no entra cada una. Sin sufijo:
# describe la especificación canónica (lee las recetas de SUFIJO_MODELO_*).
# D-098 (fase 1): REPRO_RUTA_DICCIONARIO apunta a otro par de diccionarios (el archivado D-087, para el
# ensayo de equivalencia contra la corrida 10); el freno de e07q los distingue por md5 (DICC_CAPA1_N_POR_MD5, §12).
RUTA_DICCIONARIO_DEFAULT <- file.path(RUTA_PROYECTO, "insumos", "diccionario")
DIR_DICCIONARIO          <- if (nzchar(Sys.getenv("REPRO_RUTA_DICCIONARIO", "")))
  sub("/+$", "", normalizePath(Sys.getenv("REPRO_RUTA_DICCIONARIO"), winslash = "/", mustWork = FALSE)) else RUTA_DICCIONARIO_DEFAULT
if (!dir.exists(DIR_DICCIONARIO)) stop("DIR_DICCIONARIO no existe: ", DIR_DICCIONARIO, " (REPRO_RUTA_DICCIONARIO)", call. = FALSE)
PATH_DIC_CAPA1           <- file.path(DIR_DICCIONARIO, "eph_dict_capa1__variables.csv")
PATH_DIC_CAPA2           <- file.path(DIR_DICCIONARIO, "eph_dict_capa2__variables.csv")
PATH_CRITERIOS_EXCLUSION <- file.path(RUTA_PROYECTO, "config", "criterios_exclusion.csv")
PATH_07Q_CONTRATO        <- file.path(DIR_CONTRATOS, "e07q_contrato_recorrido.rds")
PATH_07Q_INVENTARIO      <- file.path(DIR_DATOS,     "e07q_inventario_variables.csv")
PATH_07Q_RECORRIDO       <- file.path(DIR_DATOS,     "e07q_recorrido_conteos.csv")
PATH_07Q_COBERTURA       <- file.path(DIR_DATOS,     "e07q_cobertura_ocupados.csv")

# ── 9. PATHS CAPA 5 — BACKCASTING ────────────────────────────────────────────
# Cadena de paneles: LPM → GLM → SLS (cada familia agrega columnas al anterior)
# Letras D-022: backcasting = e08a/b/c, reportes = e08d/e/f, híbridos = e08g/h/i,
# comparativos = e08j/k. Los paneles 08_panel_formalidad_* son datasets (exentos).

# — LPM —
PATH_08_PANEL_LPM      <- file.path(DIR_DATOS,     paste0("08_panel_formalidad_",         SUFIJO_MODELO_LPM, ".rds"))
PATH_08_PANEL_BACKCAST <- PATH_08_PANEL_LPM
PATH_08_CONTRATO_LPM   <- file.path(DIR_CONTRATOS, paste0("e08a_contrato_backcasting_",   SUFIJO_MODELO_LPM, ".rds"))
PATH_08B_HTML_LPM      <- file.path(DIR_REPORTES,  paste0("e08d_reporte_backcasting_",    SUFIJO_MODELO_LPM, ".html"))
PATH_08C_HTML_LPM      <- file.path(DIR_REPORTES,  paste0("e08g_reporte_hibrido_",        SUFIJO_MODELO_LPM, ".html"))

# — GLM —
PATH_08_PANEL_GLM      <- file.path(DIR_DATOS,     paste0("08_panel_formalidad_",         SUFIJO_MODELO_GLM, ".rds"))
PATH_08_CONTRATO_GLM   <- file.path(DIR_CONTRATOS, paste0("e08b_contrato_backcasting_",   SUFIJO_MODELO_GLM, ".rds"))
# e08b --variante interacciones: comparación de la serie retroproyectada base contra la de e07i (no escribe panel)
PATH_08_CONTRATO_INTER_GLM <- file.path(DIR_CONTRATOS, paste0("e08b_contrato_interacciones_", SUFIJO_MODELO_GLM, ".rds"))
PATH_08B_HTML_GLM      <- file.path(DIR_REPORTES,  paste0("e08e_reporte_backcasting_",    SUFIJO_MODELO_GLM, ".html"))
PATH_08C_HTML_GLM      <- file.path(DIR_REPORTES,  paste0("e08h_reporte_hibrido_",        SUFIJO_MODELO_GLM, ".html"))

# — SLS — (panel más completo: columnas LPM + GLM + SLS)
PATH_08_PANEL_SLS      <- file.path(DIR_DATOS,     paste0("08_panel_formalidad_",         SUFIJO_MODELO_SLS, ".rds"))
PATH_08_CONTRATO_SLS   <- file.path(DIR_CONTRATOS, paste0("e08c_contrato_backcasting_",   SUFIJO_MODELO_SLS, ".rds"))
PATH_08B_HTML_SLS      <- file.path(DIR_REPORTES,  paste0("e08f_reporte_backcasting_",    SUFIJO_MODELO_SLS, ".html"))
PATH_08C_HTML_SLS      <- file.path(DIR_REPORTES,  paste0("e08i_reporte_hibrido_",        SUFIJO_MODELO_SLS, ".html"))

PATH_08_PANEL_CONSOLIDADO <- PATH_08_PANEL_SLS

# ── 10. PATHS CAPA 6 — REPORTE FINAL (por modelo) ────────────────────────────
# LEGADO: ningún script del plan de etapas produce estos objetos (tampoco en el
# proyecto original hay contratos 09a_calculos). Se conservan por compatibilidad;
# si algún script migrado en R3 los usa, asignarles letra D-022 en ese momento.
PATH_09A_CONTRATO      <- file.path(DIR_CONTRATOS, paste0("09a_contrato_calculos_",      SUFIJO_MODELO_LPM, ".rds"))
PATH_09B_HTML          <- file.path(DIR_REPORTES,  paste0("09b_reporte_",                SUFIJO_MODELO_LPM, ".html"))
PATH_09A_CONTRATO_GLM  <- file.path(DIR_CONTRATOS, paste0("09a_contrato_calculos_",      SUFIJO_MODELO_GLM, ".rds"))
PATH_09B_HTML_GLM      <- file.path(DIR_REPORTES,  paste0("09b_reporte_",                SUFIJO_MODELO_GLM, ".html"))
PATH_09A_CONTRATO_SLS  <- file.path(DIR_CONTRATOS, paste0("09a_contrato_calculos_",      SUFIJO_MODELO_SLS, ".rds"))
PATH_09B_HTML_SLS      <- file.path(DIR_REPORTES,  paste0("09b_reporte_",                SUFIJO_MODELO_SLS, ".html"))

# ── 11. PATHS CAPA 6 — REPORTES COMPARATIVOS ─────────────────────────────────
# En el repro los comparativos se reparten: 09a → etapas/e07_modelos;
# 09b/09c → etapas/e08_backcasting; 09d → etapas/e09_validacion.
# DIR_COMPARATIVO se redefine por etapa al migrar (R3); default provisorio:
DIR_COMPARATIVO     <- RUTA_SCRIPTS

PATH_09A_COMP_HTML  <- file.path(DIR_REPORTES, "e07p_comp_modelado.html")
PATH_09A_COMP_NOTAS <- file.path(DIR_REPORTES, "e07p_comp_modelado_notas.txt")

PATH_09B_COMP_HTML     <- file.path(DIR_REPORTES,  "e08j_comp_retropredictivo.html")
PATH_09B_COMP_NOTAS    <- file.path(DIR_REPORTES,  "e08j_comp_retropredictivo_notas.txt")
PATH_09B_COMP_CONTRATO <- file.path(DIR_CONTRATOS, "e08j_contrato_comp_retropredictivo.rds")

PATH_09C_COMP_HTML     <- file.path(DIR_REPORTES,  "e08k_comp_hibrido.html")
PATH_09C_COMP_NOTAS    <- file.path(DIR_REPORTES,  "e08k_comp_hibrido_notas.txt")
PATH_09C_COMP_CONTRATO <- file.path(DIR_CONTRATOS, "e08k_contrato_comp_hibrido.rds")

PATH_09A_HTML       <- PATH_09A_COMP_HTML
PATH_09A_NOTAS      <- PATH_09A_COMP_NOTAS
PATH_09B_HTML       <- PATH_09B_COMP_HTML
PATH_09B_NOTAS      <- PATH_09B_COMP_NOTAS
PATH_09C_HTML       <- PATH_09C_COMP_HTML
PATH_09C_NOTAS      <- PATH_09C_COMP_NOTAS

# ── Niveles esperados de variables categóricas ────────────────────────────────
SECCION_LEVELS <- c(
  "Admin Publica y Defensa",
  "Agro y Mineria",
  "Comercio",
  "Construccion",
  "Enseñanza",
  "Financieras e Inmobiliarias",
  "Hoteleria y Gastronomia",
  "Industria",
  "Informatica y Comunicaciones",
  "Organismos Extraterritoriales",
  "Otros/Desconocido",
  "Profesionales y Administrativas",
  "Salud",
  "Servicio Domestico",
  "Servicios Personales y Comunitarios",
  "Transporte",
  "No aplica (No PEA)",
  "Sin Experiencia Previa"
)

CALIFICACION_LEVELS <- c(
  "Anómalo",
  "No calificado",
  "Ns/Nc",
  "Operativo",
  "Profesional",
  "Técnico",
  "No aplica (No PEA)",
  "Sin Calificación"
)

# ── 12. FIGURAS ───────────────────────────────────────────────────────────────
DIR_FIGURAS         <- file.path(RUTA_OUTPUTS, "figuras")

DIR_FIGURAS_03C     <- file.path(DIR_FIGURAS, "e05f_reporte_base")
DIR_FIGURAS_05      <- file.path(DIR_FIGURAS, "e06b_reporte_proxies")
DIR_FIGURAS_06D     <- file.path(DIR_FIGURAS, "e06f_reporte_heterofactor")

DIR_FIGURAS_07E_LPM <- file.path(DIR_FIGURAS, "e07e_lasso_reporte_LPM")
DIR_FIGURAS_07E_GLM <- file.path(DIR_FIGURAS, "e07j_lasso_reporte_GLM")
DIR_FIGURAS_07E_SLS <- file.path(DIR_FIGURAS, "e07o_lasso_reporte_SLS")

DIR_FIGURAS_08B_LPM <- file.path(DIR_FIGURAS, "e08d_reporte_backcasting_LPM")
DIR_FIGURAS_08B_GLM <- file.path(DIR_FIGURAS, "e08e_reporte_backcasting_GLM")
DIR_FIGURAS_08B_SLS <- file.path(DIR_FIGURAS, "e08f_reporte_backcasting_SLS")
DIR_FIGURAS_08C_LPM <- file.path(DIR_FIGURAS, "e08g_reporte_hibrido_LPM")
DIR_FIGURAS_08C_GLM <- file.path(DIR_FIGURAS, "e08h_reporte_hibrido_GLM")
DIR_FIGURAS_08C_SLS <- file.path(DIR_FIGURAS, "e08i_reporte_hibrido_SLS")

DIR_FIGURAS_09A     <- file.path(DIR_FIGURAS, "e07p_comp_modelado")
DIR_FIGURAS_09B     <- file.path(DIR_FIGURAS, "e08j_comp_retropredictivo")
DIR_FIGURAS_09C     <- file.path(DIR_FIGURAS, "e08k_comp_hibrido")

DIR_FIGURAS_10A     <- file.path(DIR_FIGURAS, "e09a_robustness_heterofactor")
DIR_FIGURAS_10B     <- file.path(DIR_FIGURAS, "e09b_comparacion_modeloA")
DIR_FIGURAS_10J     <- file.path(DIR_FIGURAS, "e09j_loco_aglomerado")
DIR_FIGURAS_10N     <- file.path(DIR_FIGURAS, "e09n_subgroup_stability")
DIR_FIGURAS_10O     <- file.path(DIR_FIGURAS, "e09o_ml_benchmark")
DIR_FIGURAS_10P     <- file.path(DIR_FIGURAS, "e10a_perfiles_error")

for (dir in c(
  DIR_FIGURAS,
  DIR_FIGURAS_03C, DIR_FIGURAS_05, DIR_FIGURAS_06D,
  DIR_FIGURAS_07E_LPM, DIR_FIGURAS_07E_GLM, DIR_FIGURAS_07E_SLS,
  DIR_FIGURAS_08B_LPM, DIR_FIGURAS_08B_GLM, DIR_FIGURAS_08B_SLS,
  DIR_FIGURAS_08C_LPM, DIR_FIGURAS_08C_GLM, DIR_FIGURAS_08C_SLS,
  DIR_FIGURAS_09A, DIR_FIGURAS_09B, DIR_FIGURAS_09C,
  DIR_FIGURAS_10A, DIR_FIGURAS_10B, DIR_FIGURAS_10J, DIR_FIGURAS_10N, DIR_FIGURAS_10O,
  DIR_FIGURAS_10P
)) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
}

# ── 13. MENSAJES INFORMATIVOS ─────────────────────────────────────────────────
cat("═══════════════════════════════════════════════════\n")
cat("📂 CONFIGURACIÓN GLOBAL CARGADA (formality_doc)\n")
cat("═══════════════════════════════════════════════════\n")
cat("Proyecto:  ", RUTA_PROYECTO, "\n")
cat("rdos/:     ", RUTA_OUTPUTS,  "\n")
cat("Bases EPH: ", RUTA_BASES,    " (vintage congelado, ver MANIFEST.md)\n")
cat("Diccion.:  ", DIR_DICCIONARIO, "\n")
cat("Rango:     ", ANIO_INI, "T", TRIM_INI, " -> ", ANIO_FIN, "T", TRIM_FIN, "\n", sep = "")
cat("Ventana:   ", ETIQUETA_VENTANA, " (", paste(TRIMESTRES_FORMALIDAD, collapse = ", "), ")\n", sep = "")
cat("Rediseño:  desde ", PRIMER_TRIMESTRE_REDISENO, " | observados: ", length(TRIMESTRES_OBSERVADOS),
    " (previos ", length(TRIMESTRES_PREVIOS), ", posteriores ", length(TRIMESTRES_POSTERIORES), ")\n", sep = "")
cat("Umbral τ:  calibrado sobre '", TAU_UNIVERSO, "' (", length(TRIMESTRES_TAU), " trimestres), población '",
    TAU_POBLACION, "'; alternativa '", TAU_UNIVERSO_ALT, "'\n", sep = "")
cat("Regla:     ", REGLA_NIVEL, if (SERIE_OBSERVADA_REDISENO) " (observada desde el rediseño" else " (híbrida en todo el panel",
    "; modelo en ", length(TRIMESTRES_SERIE_MODELO), " trimestres)\n", sep = "")
# D-098 (fase 1): todo ajuste del entorno que se aparta del valor por defecto (insumo del freno
# F-AJUSTES-CANONICOS del runner; T5, B y H son subcorridas canónicas y no figuran acá)
AJUSTES_NO_CANONICOS <- c(
  RUTA_BASES                = if (RUTA_BASES != RUTA_BASES_DEFAULT) RUTA_BASES,
  DIR_DICCIONARIO           = if (DIR_DICCIONARIO != RUTA_DICCIONARIO_DEFAULT) DIR_DICCIONARIO,
  RUTA_OUTPUTS              = if (RUTA_OUTPUTS != RUTA_OUTPUTS_DEFAULT) RUTA_OUTPUTS,
  PRIMER_TRIMESTRE_REDISENO = if (PRIMER_TRIMESTRE_REDISENO != PRIMER_TRIMESTRE_REDISENO_DEFAULT) PRIMER_TRIMESTRE_REDISENO,
  ventana                   = if (nzchar(VENTANA_EXPLICITA)) paste0(ETIQUETA_VENTANA, " = ", VENTANA_EXPLICITA),
  TAU_UNIVERSO              = if (TAU_UNIVERSO != TAU_UNIVERSO_DEFAULT) TAU_UNIVERSO,
  REGLA_NIVEL               = if (REGLA_NIVEL != REGLA_NIVEL_DEFAULT) REGLA_NIVEL)   # D-100, DD-1
# (D-105, DP-1: la impresión de AJUSTES_NO_CANONICOS pasó al final de §12, después de sumar AJUSTE_PROYECCION)
cat("Modelos:   ", SUFIJO_MODELO_LPM, "/", SUFIJO_MODELO_GLM, "/", SUFIJO_MODELO_SLS, "\n")
cat("Heterofactor forzado: Modelo", MODELO_HETEROFACTOR, "(D-007)\n")
cat("Idioma:    ", IDIOMA, "\n")
cat("Cores:     ", N_CORES,  "\n")
cat("Seed:      ", SEED_GLOBAL, "\n")
cat("═══════════════════════════════════════════════════\n\n")

# ── 14. ETAPA e11 — DESCRIPTIVO ARGENTINA ─────────────────────────────────────
# Parámetros del descriptivo del cap. 11 (origen: 00_config.R del proyecto
# descriptivo de la tesis). La etapa da a la serie ESTIMADA por el modelo
# elegido (GLM; sufijo = SUFIJO_MODELO_GLM, ya definido en la sección 5) el
# mismo tratamiento que eph_full da a condicion_formalidad / formalidad_empleo
# (capa2 -> capa3 b05). Insumos: el panel de backcasting del PROPIO repro
# (PATH_08_PANEL_GLM, producido por e08b), la taxonomía (PATH_02_PANEL_TAX,
# producida por e05c) y la capa2 congelada (RUTA_BASES). Estilo maestro del
# capítulo: lib/estilo_informe.R (theme_obs; SOLO lo cargan los scripts e11).

# ── NOTA CRÍTICA SOBRE EL UNIVERSO (D-010) ────────────────────────────────────
# `UNIVERSO = "pea"` selecciona las columnas de predicción con sufijo `_pea` del
# panel de backcasting (p. ej. formalidad_clase_cal_GLM4T_pea). Ese `_pea`
# indica BAJO QUÉ UNIVERSO el modelo generó la predicción (es la columna que usa
# el script 08c del paper), NO el universo de agregación.
#
# El UNIVERSO DE ANÁLISIS del capítulo es OCUPADOS: e11c filtra
# `condicion_actividad == "Ocupado"`, descartando desocupados e inactivos. Por
# lo tanto TODA agregación (tasas país/aglomerado, anatomía e11e, figuras e11i)
# es sobre ocupados. En síntesis: predicción de origen `_pea` + universo de
# análisis ocupados = la serie "PEA filtrada a ocupados" (D-010).
UNIVERSO <- "pea"   # ⚠️ ORIGEN de la predicción, NO universo de análisis

# Nombres dinámicos de las columnas estimadas del panel de backcasting
# (sufijo `_pea` = origen de la predicción; el análisis es sobre ocupados)
COL_PROB_RAW   <- paste0("prob_formal_raw_", SUFIJO_MODELO_GLM, "_", UNIVERSO)
COL_PROB       <- paste0("prob_formal_",     SUFIJO_MODELO_GLM, "_", UNIVERSO)
COL_CLASE_YOU  <- paste0("formalidad_clase_",     SUFIJO_MODELO_GLM, "_", UNIVERSO)  # umbral Youden
COL_CLASE_CAL  <- paste0("formalidad_clase_cal_", SUFIJO_MODELO_GLM, "_", UNIVERSO)  # umbral calibración (τ de la regla vigente)
# D-100 (DD-3, DD-7): gemela con el τ de todos los ocupados, y la híbrida con su origen
# ("medida_vieja" | "observado_dual" | "modelo"), escritas por e08a/b/c para todas las filas del panel.
COL_CLASE_CAL_OCUP <- paste0("formalidad_clase_cal_ocup_", SUFIJO_MODELO_GLM, "_", UNIVERSO)
COL_HIBRIDA        <- paste0("formalidad_hibrida_",        SUFIJO_MODELO_GLM, "_", UNIVERSO)
COL_ORIGEN_HIBRIDA <- paste0("origen_hibrida_",            SUFIJO_MODELO_GLM, "_", UNIVERSO)
# Columnas del universo etario (información intermedia, se conservan)
COL_PROB_EDAD  <- paste0("prob_formal_",          SUFIJO_MODELO_GLM, "_edad")
COL_CLASE_EDAD <- paste0("formalidad_clase_cal_", SUFIJO_MODELO_GLM, "_edad")   # siempre τ de todos los ocupados (D-100, DD-3): sin gemela

# ── Paths de productos e11 (D-022; datasets de microdatos conservan nombre) ───
PATH_SERIE_ESTIMADA <- file.path(DIR_DATOS, "e11a_serie_estimada_formalidad.rds")
PATH_SERIE_EST_CSV  <- file.path(DIR_DATOS, "e11a_serie_estimada_formalidad.csv")
PATH_BASE_EPH       <- file.path(DIR_DATOS, "02_base_eph_relevante.rds")   # microdato: conserva nombre
PATH_CAPA2_EST      <- file.path(DIR_DATOS, "03_capa2_estimada.rds")       # microdato: conserva nombre
PATH_CAPA3_EST      <- file.path(DIR_DATOS, "e11d_capa3_formalidad_estimada.rds")
PATH_CAPA3_ANATOMIA <- file.path(DIR_DATOS, "e11e_capa3_anatomia_presente.rds")
PATH_POBREZA_FORM   <- file.path(DIR_DATOS, "e11f_pobreza_formalidad.rds")
PATH_AGLO_COD_MAPA  <- file.path(DIR_DATOS, "e11g_aglo_cod_mapa.rds")
PATH_ANALISIS_AGLOS <- file.path(DIR_REPORTES,  "e11h_analisis_aglomerados.csv")
PATH_CONTRATO_E11   <- file.path(DIR_CONTRATOS, "e11i_contrato_capitulo_argentina.rds")

# Insumos geo estáticos (cartografía EPH-INDEC + siluetas Natural Earth ya
# derivadas; congelados en insumos/geo, ver MANIFEST.md) y figuras de la etapa
DIR_GEO_E11      <- file.path(RUTA_PROYECTO, "insumos", "geo")
DIR_FIGURAS_E11G <- file.path(DIR_FIGURAS, "e11g_mapas_aglomerados")
DIR_FIGURAS_E11I <- file.path(DIR_FIGURAS, "e11i_figuras_tesis")  # figuras del cap. (nombres fig10_* originales)
for (dir in c(DIR_FIGURAS_E11G, DIR_FIGURAS_E11I)) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
}

# ── Variables relevantes a traer desde capa2 de eph_full (e11b) ───────────────
# Se seleccionan con any_of() para tolerar diferencias legacy/new.
VARS_CAPA2_RELEVANTES <- c(
  # identificadores y tiempo
  "id_individuo", "id_individuo_hist", "anio", "trimestre",
  # ponderador y geografía
  "pondera", "aglomerado", "region", "mas_500",
  # demografía / educación
  "sexo", "edad", "edad_categoria_intervalo", "edad_categoria",
  "nivel_educ_obtenido2", "nivel_educ_obtenido3",
  # laborales
  "condicion_actividad", "categoria_ocupacional2", "tipo_empleo", "asalariado",
  # rama de actividad (CAES) — para composición por sector al estilo Schteingart
  "seccion_ocupado", "division_ocupado", "codigo_actividad",
  # formalidad oficial (para comparación)
  "condicion_formalidad", "formalidad_empleo", "sector_formalidad", "fit_formalidad"
)

# ── Dimensiones de cruce (convención de sufijos de eph_full / b05) ────────────
# Compartidas por e11c (dummies cruzadas a nivel individuo) y e11d (tasas capa3).
DIMENSIONES_CRUCE <- list(
  sexo = list(var = "sexo", cats = c(Mujeres = "_M", Varones = "_H")),
  educacion = list(var = "nivel_educ_obtenido2", cats = c(
    "Primaria Completa" = "_EdPC", "Primaria Incompleta" = "_EdPI",
    "Secundaria Completa" = "_EdSC", "Secundaria Incompleta" = "_EdSI",
    "Sin instrucción" = "_EdNo", "Terciario Completo" = "_EdTC",
    "Terciario Incompleto" = "_EdTI", "Universitaria Completa" = "_EdUC",
    "Universitaria Incompleta" = "_EdUI")),
  edad = list(var = "edad_categoria_intervalo", cats = c(
    "10-13" = "_ReMe", "14-18" = "_ReJov", "19-25" = "_ReJu", "26-35" = "_ReSemi",
    "36-45" = "_ReSen", "46-55" = "_ReEsp1", "56-65" = "_ReEsp2", "66+" = "_ReJub")),
  categoria_ocup = list(var = "categoria_ocupacional2", cats = c(
    "Cuenta Propia" = "_CatCta", "Empleado" = "_CatEmpl",
    "Familiar" = "_CatFam", "Patrón" = "_CatPatr")),
  tipo_empleo = list(var = "tipo_empleo", cats = c(
    "Público" = "_EmPubl", "Privado" = "_EmPriv", "Otro tipo" = "_EmOtro"))
)

# Prefijos de las dummies de formalidad estimada (espejo de eph_full: formal/informal)
PREFIJOS_EST     <- c(Formal = "formal_est",     Informal = "informal_est")      # serie pura
PREFIJOS_EST_HIB <- c(Formal = "formal_est_hib", Informal = "informal_est_hib")  # serie híbrida

# ── Helpers e11 ───────────────────────────────────────────────────────────────

# Trimestre/año a partir de periodo_id "YYYY_TN"
periodo_a_anio  <- function(p) as.integer(substr(p, 1, 4))
periodo_a_trim  <- function(p) as.integer(substr(p, 7, 7))

# Tasa de formalidad ponderada: formales / (formales + informales)
# Recibe vectores de clase ("Formal"/"Informal") y ponderador.
tasa_formal <- function(clase, w) {
  ok <- !is.na(clase) & !is.na(w)
  if (!any(ok)) return(NA_real_)
  cl <- clase[ok]; ww <- w[ok]
  sum(ww[cl == "Formal"]) / sum(ww)
}

# Recodifica formalidad_empleo oficial ("Formal oficial"/"Informal oficial") a
# la escala binaria "Formal"/"Informal" usada por la serie estimada.
oficial_a_binario <- function(x) {
  dplyr::case_when(
    x == "Formal oficial"   ~ "Formal",
    x == "Informal oficial" ~ "Informal",
    TRUE ~ NA_character_
  )
}

# condicion_formalidad ("Formal"/"No formal"/"No corresponde") a binario sobre
# asalariados ("No corresponde" = no asalariado -> NA).
condform_a_binario <- function(x) {
  dplyr::case_when(
    x == "Formal"    ~ "Formal",
    x == "No formal" ~ "Informal",
    TRUE ~ NA_character_
  )
}

# Construye la dimensión de cruce 'rama' (seccion_ocupado) usando todas las
# categorías observadas en los datos (sin sufijo b05; alta cardinalidad ~21).
dim_rama <- function(data, var = "seccion_ocupado") {
  if (!var %in% names(data)) return(list())
  levs <- sort(unique(stats::na.omit(as.character(data[[var]]))))
  if (length(levs) == 0) return(list())
  stats::setNames(list(list(var = var,
                            cats = stats::setNames(rep("", length(levs)), levs))),
                  "rama")
}


# ── 12. METAPARÁMETROS DE LA ESTIMACIÓN (D-063 a D-065, 2026-10-27) ──────────
# Una sola lista para todo el pipeline, igual en la tesis y en el paper
# (script/config/parametros.R). Ningún script de etapa escribe estos valores a
# mano: el que los necesita los lee de acá. Registro con el motivo de cada uno:
# docs/METAPARAMETROS.md. Cambiar uno es una decisión (docs/DECISIONES.md) y
# exige un par de corridas desde cero en los dos proyectos.

# — e05c: imputación de sección y calificación (missRanger + ranger) —
RF_TAX_TREES_MISSRANGER <- 50L
RF_TAX_TREES_RANGER     <- 100L
RF_TAX_MTRY             <- 3L
RF_TAX_MIN_NODE         <- 10L
# — e05d: imputación de ingresos (los árboles están en la sección 4, D-049) —
RF_ING_MTRY             <- 3L
RF_ING_MIN_NODE         <- 20L
# — e05c/e05d/e05e: donantes del predictive mean matching de missRanger —
PMM_K                   <- 3L
# — e05e: dimensiones retenidas en la MCA del ICH —
MCA_NCP                 <- 5L

# — e06a: escala de la proxy de calificación del factor cognitivo (D-088, 2/11/2026). Orden
#   del CNO, de menor a mayor complejidad de la tarea; los niveles que no informan una
#   calificación valen NA. Hasta D-088 e06a tomaba as.numeric() del factor, cuyos niveles
#   (CALIFICACION_LEVELS) van en orden alfabético: técnico quedaba por encima de
#   profesional. Entre las dos listas cubren CALIFICACION_LEVELS, sin repetir (F-CALIF-CNO). —
CALIFICACION_ORDEN_CNO       <- c("No calificado" = 1, "Operativo" = 2, "Técnico" = 3, "Profesional" = 4)
CALIFICACION_NO_INFORMATIVOS <- c("Anómalo", "Ns/Nc", "No aplica (No PEA)", "Sin Calificación")

# — e06c/e09a: heterofactor por la verosimilitud exacta sobre base_core entero (D-090, 4/11/2026).
#   Hasta D-090: cuadratura de Gauss-Hermite de 9 nodos (C++) sobre una submuestra de 20.000
#   (HF_N_MAX_MLE, HF_K_NODES), BFGS con reltol 1e-6 (HF_TOL, HF_MAXIT_A/B) y puntaje de 441
#   nodos en PyTorch (HF_K_NODES_PUNTAJE, HF_FILAS_PUNTAJE, DEVICE_SCORING); salieron todos.
#   Los HF_EXACTA_* eran los de la robustez de e06g (D-083) y pasan a ser los de la canónica. —
HF_N_MIN_CORE           <- 5000L    # mínimo de personas-trimestre con proxies suficientes
HF_ALFA_LR              <- 0.05     # nivel del test LR entre A y B (diagnóstico: no elige, D-052)
HF_EXACTA_RELTOL        <- 1e-12    # reltol de cada BFGS (con 1e-6 relativo sobre |logLik|, BFGS paraba lejos del óptimo: D-090)
HF_EXACTA_MAXIT         <- 100000L  # iteraciones de cada BFGS (corta antes reltol)
HF_EXACTA_GRAD_OBS      <- 1e-6     # máx |gradiente| / N para dar por convergido un óptimo; mientras no baje, se reinicia BFGS (calibrado el 4/11: un BFGS del A llega a 4e-8 y el logLik ya está a 2e-9; docs/METAPARAMETROS.md)
HF_EXACTA_REINICIOS     <- 20L      # reinicios de BFGS desde donde paró, como mucho
HF_EXACTA_DIF_MODO      <- 0.01     # dos óptimos convergidos que difieren en más que esto de logLik son modos distintos
HF_EXACTA_SIGMA_HEYWOOD <- 0.05     # σ_ε por debajo de esto: la proxy define sola su factor (caso Heywood; aviso A-HEYWOOD)
HF_EXACTA_CARGA_DOM     <- 0.9      # arranques del A con θ_B dominado por una proxy (bloque apenas identificado): carga de esa proxy
HF_EXACTA_CARGA_RESTO   <- 0.2      # ídem, carga de las otras dos
HF_EXACTA_SIGNOS_CANONICA <- list(c(1, 1, 1))   # patrones de signo de esos arranques en e06c/e09a: uno por proxy de θ_B y patrón (con +++, tres; más el genérico, cuatro)
HF_ORIENTACION_PROXY_B  <- "busqueda_formal"    # θ_B se orienta con la carga de esta proxy ≥ 0 (lib/verosimilitud_exacta.R, orientar_thetaB)
# — e06g: diagnóstico de la MLE canónica (D-090) —
HF_EXACTA_K_SERIE       <- c(9L, 21L, 41L, 81L, 161L, 321L)   # nodos de GH contra los que se mide el error de la cuadratura en la solución canónica

# — e07 (LASSO de las tres familias y sus variantes), e09e/g/j/k/m —
LASSO_PROP_ENTRENAMIENTO <- 0.80   # partición entrenamiento/prueba: por observación estratificada por formalidad en la canónica; por hogar (codusu) en el test prerregistrado de D-082 (PARTICION_UNIDAD, §5)
LASSO_N_FOLDS            <- 10L    # pliegues de la validación cruzada, asignados por hogar (codusu)
LASSO_UMBRAL_CORR        <- 0.85   # step_corr de la receta
LASSO_N_BOOT             <- 200L   # réplicas del bootstrap de coeficientes (semilla = número de réplica)
SLS_MAX_ITER             <- 50L    # iteraciones del recorte del post-LASSO SLS (e07l)
SLS_UMBRAL_PCT_LOSS      <- 20     # % de pérdida muestral del SLS que dispara la alerta (e07l)
TOL_VERIF_COMPARATIVO    <- 1e-4   # tolerancia de las verificaciones de e07p
CAL_P_COTA               <- 1e-6   # e09e: cota de p antes del logit en la pendiente de calibración (p en [CAL_P_COTA, 1 − CAL_P_COTA]); las filas en la cota se excluyen en cal_slope_sin_cota_* (D-113, n.º 49; era literal, mismo valor)

# — e08: retropredicción —
BACKCAST_EDAD_MIN        <- 18L
BACKCAST_EDAD_MAX        <- 60L
GRILLA_UMBRAL_CALIBRACION <- seq(0.30, 0.75, by = 0.005)   # umbral que iguala la tasa predicha a la observada (una sola grilla para LPM, GLM y SLS; hasta D-065 LPM y SLS llegaban a 0,70). D-100: la usan los dos τ de regla, el del bloque y el de todos los ocupados; F-TAU-GRILLA frena si alguno cae en un extremo

# — e09/e10: validación y anatomía del error —
LOCO_N_MIN_TEST          <- 100L   # e09j: observaciones mínimas de prueba por aglomerado
RF_BENCH_TREES           <- 500L   # e09o: random forest del contraste (mtry = floor(sqrt(p)))
RF_BENCH_MIN_NODE        <- 20L
ECE_BINS                 <- 10L    # e09o: cajas del error de calibración esperado
ARBOL_ERROR_MAXDEPTH     <- 3L     # e10a: árbol de los casos mal clasificados
ARBOL_ERROR_CP           <- 0.002
ARBOL_ERROR_MINBUCKET    <- 2000L
ARBOL_ERROR_BANDAS       <- c(0.05, 0.10, 0.15)   # e10a: distancias al umbral

# — Variables candidatas al LASSO (D-064: entra vive_ayuda_personas, V7) —
# Una sola lista para las tres familias (e07a/f/k). Las variantes de tiempo
# (e07c/h/m) e interacciones (e07d/i/n) y las de la validación (e09g/j/k/m)
# derivan de esta, con las diferencias que cada una tenía hasta D-065, a la
# vista. El orden se conserva (es el orden de las columnas de la receta).
VARS_META_LASSO <- c("formalidad_empleo", "pondera", "codusu")   # no entran a la receta
VARS_MODELO_LASSO <- c(
  "theta_A_mA", "theta_B_mA",                                     # θ: penalty.factor = 0
  "edad", "edad_cuadrado", "sexo", "estado_civil", "lugar_nacimiento", "parentesco",
  "nivel_educ_obtenido2", "asistencia_escuela", "tipo_escuela", "alfabetizacion",
  "aglomerado",                                                   # region excluida: función determinista de aglomerado (D30); mas_500 también, atributo del aglomerado (D-101, criterio C6)
  "seccion", "calificacion", "antiguedad", "categoria_ocupacional",
  "horas_trabajadas",                                             # nombre inexistente, registrado por e07q (T0)
  "trimestre",                                                    # regresor estacional
  "nbi", "miembros_hogar", "menores10", "mayores10", "principal_tareas_hogar", "otros_tareas_hogar",
  "ich_score", "residual_vivienda",
  "rezago_escolar_cohorte", "clima_educativo_hogar", "emparejamiento_selectivo",
  "calificacion_norm", "entropia_estabilidad", "busqueda_formal",
  "vive_alquiler", "vive_ganancias_negocio", "vive_renta_financiera",
  "vive_beca", "vive_cuota_alimenticia", "vive_ayuda_personas", "vive_ahorros",
  "vive_prestamos_personas", "vive_prestamos_financieros",
  "vive_financiamiento", "vive_venta_bienes", "vive_otro_ingreso"
)
VARS_MODELO_NOMBRES_INEXISTENTES <- "horas_trabajadas"   # los únicos nombres de la lista que pueden faltar en el panel
# D-094: los factores latentes de la lista. Con REPRO_SIN_FACTORES=1 (solo la subcorrida N, guarda de §5)
# salen de las candidatas, y las variantes de abajo lo heredan; la canónica no cambia.
VARS_THETA_LASSO <- c("theta_A_mA", "theta_B_mA")
stopifnot("D-094: VARS_THETA_LASSO tiene que estar en VARS_MODELO_LASSO" = all(VARS_THETA_LASSO %in% VARS_MODELO_LASSO))
if (SIN_FACTORES) VARS_MODELO_LASSO <- setdiff(VARS_MODELO_LASSO, VARS_THETA_LASSO)
# Variantes de tiempo (e07c/h/m) e interacciones (e07d/i/n): la misma lista que la
# base (D-067, 27/10/2026). Hasta D-065 cada una tenía su propia lista, copiada de
# una base anterior: con region, sin busqueda_formal y, la de interacciones, sin
# trimestre; las comparaciones del cap. 7 mezclaban los términos extra con esas
# diferencias. Solo se quita el nombre inexistente.
VARS_MODELO_TIEMPO        <- setdiff(VARS_MODELO_LASSO, "horas_trabajadas")
VARS_MODELO_INTERACCIONES <- VARS_MODELO_TIEMPO
# Validación: LOCO por trimestre y por aglomerado y estabilidad de coeficientes
# (sin trimestre: no se estima con un trimestre afuera); sensibilidad a la
# sparsidad (con trimestre). Todas sin horas_trabajadas y con periodo_id como clave.
VARS_MODELO_LOCO      <- setdiff(VARS_MODELO_LASSO, c("horas_trabajadas", "trimestre"))
VARS_MODELO_SPARSIDAD <- setdiff(VARS_MODELO_LASSO, "horas_trabajadas")
# D-097: candidatas de e07f. VARS_MODELO_LASSO no se redefine (la leen e12b, e13d y el humo de listas): con
# REPRO_CANDIDATAS=sin_entropia (§5) e07f lee la base menos VARS_EXCLUIDAS_SE; apagado, la base tal cual
# (setdiff con un vector vacío devuelve la misma lista, que no tiene repetidos). Si otra variante redefine
# VARS_MODELO_LASSO (D-094), esa redefinición va ANTES de estas líneas: e07f frena si no coinciden.
VARS_EXCLUIDAS_SE   <- "entropia_estabilidad"   # e07f (subcorrida SE), e13k: la proxy de θ_B que la pregunta 7 saca de las candidatas
VARS_EXCLUIDAS_07F  <- if (CANDIDATAS_07F == "sin_entropia") VARS_EXCLUIDAS_SE else character(0)
VARS_CANDIDATAS_07F <- setdiff(VARS_MODELO_LASSO, VARS_EXCLUIDAS_07F)
stopifnot("VARS_EXCLUIDAS_SE tiene que ser un nombre de VARS_MODELO_LASSO (D-097)" =
            length(VARS_EXCLUIDAS_SE) == 1 && VARS_EXCLUIDAS_SE %in% VARS_MODELO_LASSO)

# — Criterios de los diagnósticos y controles (D-066, 2026-10-27). No deciden
#   resultados; sí las etiquetas ✅/⚠️ de los reportes y los campos de control de
#   los contratos. Valores idénticos a los que estaban escritos en cada script. —
AUC_MINIMO_ACEPTACION       <- 0.70   # e07a/f/k: AUC de prueba mínimo del LASSO
UMBRAL_VIF                  <- 10     # e07b/g/l: VIF (GVIF^(1/gl)) alto
UMBRAL_VIF_ADJ              <- 3.16   # e07d/i/n: GVIF^(1/(2·gl)) alto (≈ sqrt(10), como estaba escrito)
DIAG_COR_ICH_INGRESO        <- c(min = 0.20, max = 0.60)   # e05f: cor(ICH, ingreso) esperable
DIAG_R2_PROXY_DOMINANTE     <- 0.70   # e06c: R² de una proxy sobre su factor que la vuelve dominante
DIAG_COR_ING_ALTO           <- 0.70   # e06d: |cor(θ, ingreso)| alta
DIAG_D_COHEN                <- c(min = 0.30, pequeno = 0.10)   # e06e/e06f: d de Cohen formal − informal
DIAG_DELTA_R2_MIN           <- 0.02   # e06d/e06e: ΔR² de θ en la formalidad
DIAG_COR_DECIL_MAX          <- 0.80   # e06e/e06f: cor(decil de ingreso, θ_A) máxima aceptable
DIAG_COR_DECIL_ALTO         <- 0.70   # e06e: aviso
DIAG_COR_TB_ALTO            <- 0.95   # e06e: |cor(decil, θ_B)| alta
DIAG_R_MAG                  <- c(ok = 0.20, min = 0.05)   # e06e: magnitud de las correlaciones externas
DIAG_DIF_R2_BASE            <- 0.005  # e06e: diferencia tolerada con el R² base de e06b
DIAG_TOL_AUC_TRAIN_TEST     <- 0.01   # e08c: diferencia tolerada entre el AUC de entrenamiento y el de prueba
DIAG_LOCO_RANGO_AUC         <- 0.02   # e09g: rango de AUC entre pliegues para declarar estabilidad
DIAG_LOCO_RANGO_CAL_PP      <- 2      # e09g: ídem, calibración (puntos)
DIAG_LOCO_AUC_MIN           <- 0.80   # e09j: mediana de AUC por aglomerado
DIAG_LOCO_RANGO_AUC_AGLO    <- 0.15   # e09j: rango de AUC entre aglomerados (el texto del reporte decía 0,10)
DIAG_D_NEGLIGIBLE           <- 0.20   # e09l: d de Cohen despreciable
SENSIBILIDAD_PCT_NSNC_PP07H <- 0.018  # e09h: cota superior de no respuesta de PP07H entre asalariados (referato R1: < 2 %); es un supuesto del análisis de sensibilidad, no un resultado

# — Controles de la corrida (D-068 / D-069, 27/10/2026): umbrales de los avisos,
#   tolerancias y mínimos de los frenos y convenciones de reporte que eran
#   literales. Tipo, universo, observado y motivo de cada uno:
#   docs/METAPARAMETROS.md, "Controles de la corrida"; doctrina: docs/CICLO_CONTROLES.md.
#   Un aviso nunca cambia el camino de la estimación: la corrida sigue y el
#   veredicto va a rdos/controles/controles.csv. —
# Avisos (control(); umbral calibrado contra la corrida 1 del 26/10)
DIAG_COBERTURA_THETA_OCUPADOS <- 0.99    # e06c: cobertura de θ entre ocupados, el universo que consume θ (D-010); observado 0,99997
DIAG_COR_AB_MAX               <- 0.60    # e06c: |cor(θ_A, θ_B)| máxima en base_core (observado 0,319; más alto, los dos factores colapsan en uno)
DIAG_T_CARGA_B_MIN            <- 2       # e06c/e09a (D-090, A-IDENT-B): mín |t| de las cargas de θ_B; con |t| < 2 una carga no se distingue de cero al 5 % (submuestra de la corrida 8: t 0,7 / 0,7 / 0,7; panel completo: a medir)
DIAG_AUC_HOLDOUT_MIN          <- 0.75    # e08a/b/c: AUC mínimo en el hold-out (trimestre fuera de la ventana de entrenamiento)
DIAG_DELTA_CAL_MAX_PP         <- 5       # e08a/b/c (A-DELTA-CAL): delta máximo |tasa predicha con Youden − observada| sobre TRIMESTRES_VALIDACION, ventana y observados posteriores, todos los ocupados (pp), las tres familias. No depende de τ ni de la regla (D-100)
DIAG_DELTA_CAL_NOTA_PP        <- 2       # e08a/b/c: por encima de esto el informe lo anota (era "excelente" / "aceptable")
DIAG_ICH_COMPLETITUD_MIN      <- 95      # e05e: completitud del ICH (% del panel)
DIAG_MCA_DIM1_MIN             <- 10      # e05e: varianza explicada por la dimensión 1 de la MCA (%)
DIAG_COR_CALIF_EDUC_MIN       <- 0.42    # e06a (D-088): cor(calificacion_norm, años de educación) mínima; panel de la corrida 6: 0,391 con la escala alfabética, 0,455 con la del CNO (punto medio 0,423)
PROXY_NA_MAX <- c(rezago_escolar_cohorte = 30, clima_educativo_hogar = 30, emparejamiento_selectivo = 30,
                  calificacion_norm = 60, entropia_estabilidad = 30, residual_vivienda = 30,
                  busqueda_formal = 98)  # e06a/e06b: NA máximo por proxy (%); busqueda_formal solo existe para desocupados (por diseño)
# Frenos (hard_stop con id; tolerancias y mínimos que eran literales, mismo valor)
HF_TOL_LL                     <- 1e-6    # e06c/e09a: |ll inicial del B − ll del A| (F-ARRANQUE-B, D-060) y |ll con θ_B invertido − ll| (F-ORIENTACION-B, D-090); e06g: |ll exacta rearmada − ll de e06c| (F-FIDELIDAD-EXACTA)
DIAG_NA_RESIDUO_VIVIENDA      <- c(min = 15, max = 30)   # e06a: % del panel sin residual_vivienda antes de imputar (D-045; ~22 % esperado)
LASSO_N_MIN_TRAIN             <- 10000L  # e07a/f/k: universo mínimo de entrenamiento (observado 81.586)
DIAG_COBERTURA_JOIN_MIN       <- 50      # e06e: cobertura mínima de θ_mA tras el join (%)
DIAG_N_MIN_TEST3              <- 1000L   # e06e: muestra mínima del test 3 (decil de ingreso)
DIAG_NCOL_MIN_PANEL           <- 100L    # e08c: columnas mínimas del panel GLM que lee
DIAG_CONCORDANCIA_MIN         <- 0.999   # e10a: la clase calibrada reproduce el umbral del contrato
BACKCAST_N_MIN_HOLDOUT        <- 50L     # e08a/b/c: observaciones mínimas con formalidad fuera de la ventana para medir el hold-out
# Convenciones de reporte (etiquetas de los diagnósticos del cap. 6; mismo valor)
DIAG_DELTA_R2_MARGINAL        <- 0.005   # e06d/e06e: ΔR² "marginal" (sustancial: DIAG_DELTA_R2_MIN)
DIAG_VEREDICTO_UTIL           <- c(delta_r2 = 0.02, d = 0.20, cor_ing = 0.50)   # e06d: "θ útil" (ΔR², |d| y cor con el ingreso)
DIAG_VEREDICTO_MARGINAL       <- c(delta_r2 = 0.005, d = 0.10)                 # e06d: "θ marginal"
DIAG_COR_ING_ENDOGENA         <- 0.95    # e06d/e06e: |cor(decil de ingreso, θ)| que sugiere endogeneidad ("demasiado alto")
DIAG_N_MIN_COR                <- 100L    # e06c/e06d/e06e: observaciones mínimas para informar una correlación o un R² por proxy

# — Literales de la estimación que D-065 había dejado en los scripts (D-068, secciones A
#   y B de docs/evidencia/refactor_D068/PENDIENTE_LITERALES.md): mismo valor, verificado
#   por el ensayo de equivalencia. Deciden la muestra o el arranque, no un resultado;
#   cambiar uno es una decisión y un par de corridas en los dos proyectos. —
HF_N_MIN_COG        <- 3L      # e06c/e09a: cognitivas observadas (de 4) para entrar a base_core
HF_N_MIN_SOCIO      <- 2L      # e06c/e09a: socioemocionales observadas (de 3) para entrar a base_core
HF_CARGA_INICIAL    <- 0.3     # e06c/e09a: carga inicial de cada proxy en el arranque de BFGS
HF_SIGMA_PISO       <- 0.1     # e06c/e09a: piso del σ_ε inicial (desvío de cada proxy, acotado por abajo)
HF_COEF_MAX_INICIAL <- 10      # e06c/e09a: un coeficiente OLS inicial mayor que esto en valor absoluto arranca en 0
HF_SIGMA_MIN        <- 1e-6    # e06c/e09a: cotas de σ_ε dentro de la verosimilitud; fuera de ellas (o con
HF_SIGMA_MAX        <- 1e6     #   parámetros no finitos) la verosimilitud vale HF_LL_PENAL
HF_LL_PENAL         <- -1e12
LASSO_PCT_ESTABLE            <- 80   # e07a/f/k (vars_estables), e07d/i/n, e09m (reajuste disperso): % de réplicas del bootstrap para "estable"
LASSO_PCT_SELECCION_MODERADA <- 50   # e07c/h/m: banda "selección moderada" de la tabla temporal
LASSO_PCT_SELECCIONADA       <- 10   # e07c/h/m, e07d/i/n: % de réplicas desde el que una variable cuenta como seleccionada
IMPUTACION_N_MIN_TRAIN       <- 50L  # e05c/e05d: casos de entrenamiento mínimos para imputar una celda con ranger

# — e12: validación placebo por pseudo-retropredicción (D-071, 2026-10-28). El protocolo
#   pre-registrado es docs/placebo/PROTOCOLO.md (copia intacta del paper); los targets, las
#   lecturas y las etiquetas están en config/placebo_config.R. Mismo valor que en el paper. —
N_BOOT_PLACEBO        <- 200L                           # e12b: réplicas del bootstrap por hogar (solo el target principal; protocolo 4.5)
GRILLA_UMBRAL_PLACEBO <- seq(0.005, 0.995, by = 0.005)  # e12b: grilla del umbral de calibración; más ancha que GRILLA_UMBRAL_CALIBRACION por la prevalencia baja de los targets (desvío n.º 1 del protocolo, §10). Con la regla del bloque calibra un τ por lectura, el del bloque y el de todos los ocupados (desvío n.º 4, D-100)
TOL_FID_LAMBDA_REL    <- 1e-6   # e12b: test de fidelidad, λ.1se (diferencia relativa contra e07f)
TOL_FID_AUC           <- 1e-4   # e12b/e12c: AUC de prueba (diferencia absoluta contra e07f / e12b)
TOL_FID_UMBRAL        <- 1e-4   # e12b: umbrales de Youden y de calibración contra e07g / e08b. Desde D-100 la usa el freno F-PLACEBO-TAU-REGLA (τ de calibración, solo con TAU_UNIVERSO "ventana"): cubre el punto flotante entre GRILLA_UMBRAL_PLACEBO y GRILLA_UMBRAL_CALIBRACION
TOL_FID_PROB          <- 1e-8   # e12c: probabilidad fila por fila contra la que e08b guardó en el panel
TOL_FID_TASA          <- 1e-4   # e12c: tasas por trimestre (e08b las redondea a 4 decimales)
TOL_FID_MAE           <- 1e-6   # e12c: MAE global de entrenamiento contra e08b
TOL_THETA_PANEL       <- 1e-8   # e12c: θ del panel de e08b contra theta_data del Modelo A de e06c
GRUPOS_EDAD_BREAKS    <- c(-Inf, 24, 34, 44, 54, Inf)          # e12c: grupos de edad de los correlatos (como e09n)
GRUPOS_EDAD_LABELS    <- c("18-24", "25-34", "35-44", "45-54", "55+")
PROBS_IC_PLACEBO      <- c(0.025, 0.975, 0.050, 0.950)         # e12c: cuantiles de las bandas bootstrap (95 % y 90 %, como e09d)
PLACEBO_N_MIN_GRUPO_FIG <- 100L                                # e12d: tamaño mínimo de grupo para mostrarlo en la figura de correlatos (cosmético)

# — e13d: robustez de la regla del umbral y campos de D-093 sobre la serie nueva (D-100, DD-11 y DD-12). —
TOL_13D_SERIE   <- 0.0051   # e13d (F-13D-SERIE): serie A sin redondear contra 100 · estimada_hibrida de serie_nacional de e11i, en pp. La capa 3 redondea la tasa a cuatro decimales (e11d), así que la diferencia llega a 0,005 por construcción: es el motivo y la tolerancia con que generar_variables.R compara e09d con e11i. Si se supera, la diferencia es de universo y se corrige, no se agranda (D-068)
TOL_13D_PLACEBO <- 1e-9     # e13d (F-13D-TAU, F-13D-PLACEBO): τ y brechas del placebo contra e12c, que no las redondea (como e13a)
TOL_13D_INTERNA <- 1e-12    # e13d (F-13D-SERIE, control interno): serie A del panel y B de hibrida_regla() contra la fórmula de e13a (l. 141-158); mismas filas y pesos, solo cambia el orden de la suma (DD-11)
E13D_PROBS_SALTO <- c(0.05, 0.95)   # e13d (I-SALTO-REDISENO): cuantiles de los cambios trimestrales de la medida vieja que se informan al lado del salto de entrada (p5 y p95 de DD-12, como e13a l. 273)
# e13d (A4 de §3.13, tabla_bloques; F-13D-BLOQUES): reparto de VARS_MODELO_LASSO en los bloques de la tabla
# tab:oa-lasso-by-block del paper, que es la que lee el campo; cada variable en un solo bloque. e13d frena si no cubre
# VARS_MODELO_LASSO exactamente, así que mas_500 salió también de acá con D-101 (Tesis 24, 29/11)
E13D_BLOQUES_PREDICTORES <- list(
  `Factores latentes`            = c("theta_A_mA", "theta_B_mA"),
  `Demográficas`                 = c("edad", "edad_cuadrado", "sexo", "estado_civil", "lugar_nacimiento", "parentesco", "aglomerado"),
  `Educación y capital humano`   = c("nivel_educ_obtenido2", "asistencia_escuela", "tipo_escuela", "alfabetizacion"),
  `Situación laboral`            = c("categoria_ocupacional", "seccion", "calificacion"),
  `Características del puesto`   = c("antiguedad", "horas_trabajadas"),
  `Estacional`                   = "trimestre",
  `Hogar y fuentes de ingreso`   = c("nbi", "miembros_hogar", "menores10", "mayores10", "principal_tareas_hogar", "otros_tareas_hogar",
                                     "vive_alquiler", "vive_ganancias_negocio", "vive_renta_financiera", "vive_beca",
                                     "vive_cuota_alimenticia", "vive_ayuda_personas", "vive_ahorros", "vive_prestamos_personas",
                                     "vive_prestamos_financieros", "vive_financiamiento", "vive_venta_bienes", "vive_otro_ingreso"),
  `Proxies longitudinales e ICH` = c("ich_score", "residual_vivienda", "rezago_escolar_cohorte", "clima_educativo_hogar",
                                     "emparejamiento_selectivo", "calificacion_norm", "entropia_estabilidad", "busqueda_formal"))
TOL_ORACULO_SERIE <- 1e-9   # docs/evidencia/fase1_D098/oraculo_regla_A.R (V7 y V8): series de ocupados (0 a 100) contra serie$A y serie$B de e13a; §4 del plan, como e13a l. 200

# — D-097: GLM sin la entropía de estabilidad (pregunta 7 de los referís). Interruptor y sufijo en §5 (REPRO_CANDIDATAS,
#   SUFIJO_CANDIDATAS); listas arriba, con las candidatas (VARS_EXCLUIDAS_SE, VARS_CANDIDATAS_07F). Registro:
#   docs/METAPARAMETROS.md, «e13k». —
AME_N_SUBMUESTRA <- 10000L   # e07g, e13k: filas de entrenamiento sobre las que se promedian los efectos marginales (sorteo con SEED_GLOBAL). Mismo valor que el literal que e07g tenía en l. 305; e13k tiene que usar la misma submuestra para reproducir el −7,14 publicado
TOL_13K_FIDELIDAD <- 1e-9    # e13k (F-13K-FIDELIDAD): log-odds, su EE agrupado, efecto marginal y su EE del glm vuelto a ajustar desde la partición de e07f contra el CSV de e07g. Mismo X, mismas filas y mismos hilos de BLAS: se espera 0; readr escribe el doble con ida y vuelta exacta. Una muestra o una lista distinta mueve el efecto de θ_B en 1e-3 o más

# — e13l: la serie de los independientes contra el proxy histórico de Maurizio y Monsalvo (2021), UNU-WIDER WP 2021/19,
#   Box 1 (pedido de Germán del 7/12/2026: corte del Box 1). Formal: patrones en establecimientos de más de cinco
#   ocupados y cuentapropistas profesionales; informal: patrones hasta cinco, cuentapropistas no profesionales y
#   familiares sin remuneración. Profesional = universitario completo (WP p. 7). Niveles de la capa 2 confirmados con
#   eph_full el 7/12 (iguales a ambos lados del rediseño). —
E13L_CATEGORIAS      <- c("Patrón", "Cuenta Propia", "Familiar")   # e13l: niveles de categoria_ocupacional (CAT_OCUP 1, 2 y 4) que el Box 1 clasifica como independientes
E13L_TAMANO_CHICO    <- c("1 persona", "2 personas", "3 personas", "4 personas", "5 personas")   # e13l: cantidad_empleados (PP04C 1-5) «hasta cinco», el corte del Box 1 (la p. 7 dice «menos de cinco»; manda el Box 1)
E13L_TAMANO_GRANDE   <- c("6 a 10 personas", "11 a 25 personas", "26 a 40 personas", "41 a 100 personas",
                          "101 a 200 personas", "201 a 500 personas", "Más de 500 personas")   # e13l: PP04C 6-12
E13L_RANGO_CHICO     <- "Hasta 5"                       # e13l: rango_empleados (PP04C99), solo para quien no sabe PP04C
E13L_RANGO_GRANDE    <- c("De 6 a 40", "Más de 40")     # e13l: ídem
E13L_NIVEL_PROFESIONAL <- "Universitaria Completa"      # e13l: nivel_educ_obtenido (NIVEL_ED 6), el original y no el recodificado nivel_educ_obtenido2
E13L_VARS_CAPA2      <- c("cantidad_empleados", "rango_empleados", "nivel_educ_obtenido", "tipo_empresa")   # e13l: lo que lee de la capa 2 (el resto sale del panel)
TOL_13L_FIDELIDAD    <- 1e-9   # e13l (F-13L-SERIE): la serie por categoría recalculada de e11a contra serie_por_categoria de e13d; mismas filas y pesos: se espera 0
PATH_E13D_CONTRATO   <- file.path(DIR_CONTRATOS, "e13d_contrato_regla_umbral.rds")   # lo lee e13l (e13d y e13g lo arman en su propio script)
PATH_E13L_CONTRATO   <- file.path(DIR_CONTRATOS, "e13l_contrato_proxy_maurizio.rds")
PATH_E13L_TXT        <- file.path(DIR_REPORTES,  "e13l_proxy_maurizio.txt")
# D-121: e13m dibuja la figura del cap. 11 (serie, criterio productivo y observada por categoría) desde el contrato de e13l
PATH_E13M_CONTRATO   <- file.path(DIR_CONTRATOS, "e13m_contrato_figura_proxy_maurizio.rds")
DIR_FIGURAS_E13M     <- file.path(DIR_FIGURAS,   "e13m_figura_proxy_maurizio")
E13M_GRUPOS          <- c("Independientes", "Patrón", "Cuenta Propia")   # e13m: paneles de la figura (D-119); Familiar queda fuera porque el criterio la clasifica informal por definición
# D-111: e13n, placebo inverso (P1), panel rotante (P2) y descriptivos (P3). El umbral de la regla es D111_UMBRAL_PP (placebo_config.R)
E13N_TARGET          <- "cobertura_paga"                                  # e13n P1: solo el target principal (D-111)
E13N_VENTANA         <- c("2022_T4", "2023_T1", "2023_T2", "2023_T3")    # e13n P1: ventana inversa de entrenamiento y de τ, con el cuestionario viejo (D-111)
E13N_SUFIJO          <- "_inv"                                            # e13n P1: sufijo_ventana de e12b/e12c (salidas propias, no pisan la canónica)
E13N_N_TRIM_TRAMO    <- 4L                                                # e13n P1: trimestres de B_adel y de B_atr (h = 1 a 4 de cada lado de la ventana)
E13N_PASO_DESDE      <- "2022_T3"                                         # e13n P2/P3: primer t de los nueve pasos consecutivos (3T2022→4T2022 … 3T2024→4T2024)
E13N_PASO_HASTA      <- "2024_T3"                                         # e13n P2/P3: último t
E13N_ENLACE_MIN_REL  <- 0.80                                              # e13n P2: la tasa de enlace de la frontera, al menos el 80 % de la mediana de los otros pares (D-111)
PATH_E13N_CONTRATO   <- file.path(DIR_CONTRATOS, "e13n_contrato_placebo_inverso.rds")
PATH_E13N_TXT        <- file.path(DIR_REPORTES,  "e13n_placebo_inverso.txt")
DIR_E13N_CONTROLES   <- file.path(DIR_REPORTES,  "e13n_controles")            # e13n P1: desvía las filas de controles.csv de e12b/e12c inversos (la tabla canónica no se toca)

# — Entorno de cómputo (D-074, 2026-10-29). El número de hilos con que OpenBLAS (el Rblas.dll
#   de R 4.5.2 es OpenBLAS 0.3.31) ejecuta lm()/glm() cambia el orden de las sumas y el último
#   dígito de los coeficientes; en las subcorridas se amplifica (errores estándar de los AME,
#   recorte iterativo del SLS). Las corridas 2 y 3 corrieron los hijos con 8 (un .Renviron de
#   usuario) y la 4 con 16. Lo fijan el lanzador y el .Renviron del proyecto en todos los
#   procesos; el runner y las subcorridas frenan (F-ENTORNO) si la variable no vale esto. —
BLAS_HILOS <- 16L   # OPENBLAS_NUM_THREADS exigido en padre, hijos y ensayos: lo que usó siempre el proceso principal

# — Ventana, observados, rediseño y universo de τ (D-098, D-099, 24/11/2026), y regla del nivel de la
#   serie (REGLA_NIVEL, NIVELES_CF_OBSERVADA y TRIMESTRES_SERIE_MODELO: D-093 y D-100, 27/11/2026):
#   viven en el bloque temporal del principio (§2, "Ventana, observados e inicio del rediseño"),
#   porque los sufijos y todas las rutas dependen de la ventana. Registro: docs/METAPARAMETROS.md,
#   "Datos y ventana". —
# — e07q: filas esperadas del diccionario de capa 1, por md5 del archivo (D-098). Tabla fija: nada
#   variable en el umbral de un freno (D-084); un diccionario que no figura acá frena. —
DICC_CAPA1_N_POR_MD5 <- c("2231685bd4b8cb83b41e8ffb8c845051" = 416L,   # D-087 (insumos/archivo_diccionario_D087)
                          "46e518d7676aeb0c3d426df9c9fddcb7" = 413L)   # D-098 (insumos/diccionario)

# — e13c: criterio de lectura de la prueba de ventanas (D-099). Registrado el 24/11/2026, ANTES de
#   correr la noche de prueba (Germán: «Si, 1»; docs/DECISIONES.md, D-099, «Criterio registrado el
#   24/11, antes de correr»). Los textos son los de D-099, palabra por palabra. Solo la tesis: la
#   prueba de ventanas no tiene par en el paper. Cambiar cualquiera de estos valores es una decisión
#   nueva, registrada antes de ver resultados; e13c frena (F-13C-CRITERIO) si el estado no es
#   CONFIRMADO. Registro: docs/METAPARAMETROS.md, "e13: prueba de ventanas". —
E13C_CRITERIO_ESTADO <- "CONFIRMADO"   # e13c (F-13C-CRITERIO): D-099, confirmado por Germán el 24/11/2026
E13C_MEDIDA_PRINCIPAL <- list(         # e13c: medida principal; los nombres son los de lib/fuera_muestra.R
  medida      = "(ii) intercambio de años",
  tramo       = "anio_opuesto",            # el año contiguo a la ventana, del otro lado (sin el trimestre de control)
  familia     = "GLM",                     # la de la serie; LPM y SLS se informan como contexto
  muestra     = "no_vistos",               # hogares (vivienda: codusu limpio) que no aparecen en la ventana (rotación 2-2-2)
  universo    = "bloque_predicho",         # condicion_formalidad fuera de {Formal, No formal}: los no asalariados (D-093)
  estadistico = "media_abs_delta_cal_pp",  # media, entre los 4 trimestres del año no visto, de |tasa predicha con τ − tasa observada|, en pp
  descripcion = paste(
    "Intercambio de años. La ventana de un año entrena con su año y se mide en el otro año del solapamiento",
    "(4T2023 a 3T2024 contra 4T2024 a 3T2025, en las dos direcciones). Estadístico: error medio absoluto, en",
    "puntos porcentuales, entre la tasa de formalidad predicha con el umbral calibrado de la propia ventana y la",
    "tasa observada, promediado sobre los cuatro trimestres del año no visto. Familia GLM (la de la serie). Solo",
    "hogares que no aparecen en la ventana de entrenamiento (vivienda, rotación 2-2-2) y solo el bloque que la",
    "serie predice (los no asalariados, D-093)."))
E13C_CONTEXTO <- paste(               # e13c: medidas de control y contexto (D-099)
  "Medidas de control y contexto: el error en 4T2025, que ninguna ventana usa, y el error del placebo en los 28",
  "trimestres comunes, con y sin pandemia. MPL y SLS se informan como contexto.")
E13C_REGLA_LECTURA <- paste(          # e13c: regla de lectura (D-099); el script informa, no decide
  "Gana la ventana con menor error. La medida principal ordena el primer año nuevo contra el año vigente. La",
  "ventana de dos años no tiene un año sin usar dentro del solapamiento: se compara con la ganadora de un año en",
  "las dos medidas de control. No hay umbral automático de empate: el análisis informa y la decisión es de los",
  "autores. Las tres medidas se informan juntas, con todos los hogares y con los no vistos, para que se vea si la",
  "conclusión depende de la muestra.")
E13C_VENTANAS_REGISTRADAS <- list(    # e13c (F-13C-VENTANAS): las tres ventanas de D-099
  V23   = c("2023_T4", "2024_T1", "2024_T2", "2024_T3"),
  V24   = c("2024_T4", "2025_T1", "2025_T2", "2025_T3"),
  V2324 = c("2023_T4", "2024_T1", "2024_T2", "2024_T3", "2024_T4", "2025_T1", "2025_T2", "2025_T3"))
E13C_VENTANAS_PRUEBA <- list(         # e13c --prueba: M1 (V24 sobre el vintage viejo) y M2 (V99: ventana artificial, solo prueba de código)
  V24 = c("2024_T4", "2025_T1", "2025_T2", "2025_T3"),
  V99 = c("2025_T1", "2025_T2", "2025_T3", "2025_T4"))
E13C_VARIANTE_PLACEBO   <- "con_theta"    # e13c, medida (iii): variante del placebo (VARIANTES_PLACEBO de placebo_config.R)
E13C_AGREGACION_PLACEBO <- "umbral_cal"   # ídem: agregación por umbral calibrado (AGREGACIONES_PLACEBO)
E13C_LECTURAS_PLACEBO   <- c("total", "no_asal_hibrida", "pseudo_hibrida")   # ídem: lecturas (LECTURAS_PLACEBO)
E13C_TOL_TASA_OBS       <- 1e-12          # e13c (F-13C-TASA-OBS): la del ensayo de equivalencia; mismas filas y pesos, se espera 0
stopifnot("E13C_VENTANAS_REGISTRADAS$V24 tiene que ser la ventana base de 4 trimestres" =
            identical(E13C_VENTANAS_REGISTRADAS$V24, VENTANA_BASE_4T),
          "V2324 tiene que ser V23 seguida de V24" =
            identical(E13C_VENTANAS_REGISTRADAS$V2324, c(E13C_VENTANAS_REGISTRADAS$V23, E13C_VENTANAS_REGISTRADAS$V24)),
          "E13C_CRITERIO_ESTADO: PROPUESTA o CONFIRMADO" = E13C_CRITERIO_ESTADO %in% c("PROPUESTA", "CONFIRMADO"))
# D-124 (10/12/2026): las ventanas de D-099 entran a la escalera canónica. La que coincide con la ventana base es la
# corrida canónica y sus archivos llevan la etiqueta de la base ("4T"): no se estima dos veces. Las otras salen de su
# subcorrida de ventana (01_subcorrida_ventana.R, etapas ventana_<et> del runner), con su etiqueta en el sufijo.
# e13a y e13c arman los nombres de archivo con esta tabla; sus resultados siguen rotulados V23, V24 y V2324.
ETIQUETA_VENTANA_BASE <- paste0(length(VENTANA_BASE_4T), "T")   # "4T": la que arma la rama (a) de arriba
E13C_ETIQUETA_ARCHIVO <- vapply(E13C_VENTANAS_REGISTRADAS, function(v)
  if (identical(v, VENTANA_BASE_4T)) ETIQUETA_VENTANA_BASE else NA_character_, "")
E13C_ETIQUETA_ARCHIVO[is.na(E13C_ETIQUETA_ARCHIVO)] <- names(E13C_ETIQUETA_ARCHIVO)[is.na(E13C_ETIQUETA_ARCHIVO)]
E13C_VENTANAS_SUBCORRIDA <- names(E13C_ETIQUETA_ARCHIVO)[E13C_ETIQUETA_ARCHIVO != ETIQUETA_VENTANA_BASE]   # V23, V2324
stopifnot("D-124: exactamente una ventana registrada es la canónica" =
            sum(E13C_ETIQUETA_ARCHIVO == ETIQUETA_VENTANA_BASE) == 1L)
PATH_13A_CONTRATO <- file.path(DIR_CONTRATOS, "e13a_contrato_umbral_bloque.rds")    # D-124: salidas de e13a y e13c,
PATH_13A_TXT      <- file.path(DIR_REPORTES,  "e13a_umbral_bloque.txt")             # acá para que el runner las use
PATH_13C_CONTRATO <- file.path(DIR_CONTRATOS, "e13c_contrato_prueba_ventanas.rds")  # como checkpoint de la etapa
PATH_13C_TXT      <- file.path(DIR_REPORTES,  "e13c_prueba_ventanas.txt")           # e13_prueba_ventanas

# — Test prerregistrado de partición por hogar (D-082, 31/10/2026). Umbrales fijados antes de
#   correr; diseño completo en docs/evidencia/particion_D082/DISENO_D082.md. La huella y el n de
#   prueba salen del preflight (T3), que solo lee la partición canónica: la partición por hogar
#   depende de {(codusu, y)} y de la semilla, no de ningún modelo. Se reusan N_BOOT_THETA,
#   SEED_GLOBAL y LASSO_PROP_ENTRENAMIENTO. El paper lleva el mismo bloque (D-065; el espejo se
#   verifica antes del congelamiento). —
DIAG_PARTICION_DELTA_AUC <- 0.005    # e07s (U2): sesgo material del AUC de prueba; ≈ semiamplitud del IC DeLong publicado de los post-LASSO (0,0054-0,0055)
DIAG_PARTICION_Z         <- 1.645    # e07s (U2): z unilateral al 95 % (TOST de equivalencia)
PARTICION_H_HUELLA       <- "faaa5bb26db4b3766b2ad97bd099b2d47827cbb47579e7cf69d916428b4c68ee"   # e07a/b/f/g/k/l (F-PART-HUELLA), e07s: sha256 de los codusu de prueba de la partición por hogar, ordenados (radix); T3 del 31/10
PARTICION_H_N_TEST       <- 16379L   # ídem: filas de prueba de la partición por hogar (6.401 hogares; T3 del 31/10)
TOL_PARTICION_AUC        <- 1e-10    # e07s (F-PART-FIDELIDAD): AUC por rangos contra el AUC de pROC del artefacto
TOL_PARTICION_PRED       <- 1e-12    # e07s (F-PART-FIDELIDAD): predicción del glm de e07g sobre el X_test de e07f contra la del contrato de e07g

# — Ajuste con que se proyecta la serie (D-102 eligió el posterior; implementación D-105, DP-1 a DP-14, 29/11/2026).
#   "posterior":  (el valor por defecto) el modelo re-estimado sin penalizar sobre las columnas que retuvo el LASSO
#                 (e07b, e07g), que es el que la tesis y el paper presentan. Pasan a él la serie (e08a, e08b), sus
#                 bandas (e09d) y el placebo (e12b, e12c); la selección y las demás validaciones siguen con el LASSO (DP-2).
#   "penalizado": el LASSO en λ 1se con ponderadores, el ajuste de la corrida 10 y de V1 a V8. Es un ajuste no
#                 canónico (AJUSTES_NO_CANONICOS): los ensayos contra la corrida 10 lo fijan explícito
#                 (ensayos_ajustes_viejos.ps1 -Entorno viejos, como REPRO_REGLA_NIVEL=B).
#   El valor por defecto pasó de "penalizado" a "posterior" en un commit propio, después de V5 a V8 y antes de V9
#   (DP-1). No cambia sufijos ni rutas: el rastro va en el campo ajuste_proyeccion de los contratos de
#   CONTRATOS_AJUSTE (DP-4). —
AJUSTE_PROYECCION_DEFAULT <- "posterior"   # D-105 (DP-1): el modelo que se presenta es el que proyecta
AJUSTE_PROYECCION <- Sys.getenv("REPRO_AJUSTE_PROYECCION", AJUSTE_PROYECCION_DEFAULT)
if (!AJUSTE_PROYECCION %in% c("penalizado", "posterior"))
  stop("REPRO_AJUSTE_PROYECCION tiene que ser 'penalizado' o 'posterior': '", AJUSTE_PROYECCION, "'", call. = FALSE)
CONTRATOS_AJUSTE       <- c("e07b", "e07f", "e07g", "e08a", "e08b", "e08c", "e09d", "e12b", "e12c")  # DP-4: productores cuyo contrato lleva ajuste_proyeccion (e07f, e09d, e12b y e12c entraron con la tanda 2, D-106). F-AJUSTE-COHERENTE y los checkpoints miran solo estos
CORRIDA_PRINCIPAL      <- !grepl("^subcorrida_", Sys.getenv("REPRO_PROCESO", "principal"))  # e07f (DP-10): el bootstrap del posterior se calcula solo donde corre e09d (no en las subcorridas B, T5, H ni de ventana), D-106
TOL_POST_BOOT_REPLICA  <- 1e-12   # e07f (DP-10): la réplica 1 regenerada con glmnet reproduce coef_boot[1, ]; los índices son los mismos, así que la tolerancia es de punto flotante (D-106)
PATH_07F_COEF_BOOT_POST <- file.path(DIR_MODELOS, paste0("e07f_coef_boot_post_", SUFIJO_MODELO_GLM, ".rds"))  # e07f lo escribe, e09d lo lee (DP-10, DP-12)
DIAG_POST_BETA_GRANDE  <- 10      # e07g, e08b (I-POST-SEPARACION): |β| del posterior que se cuenta como grande; el valor con que D-102 midió la separación
DIAG_POST_PROB_EXTREMA <- 0.01    # ídem: probabilidad por debajo de este valor o por encima de 1 menos este valor; la medida de exposición de D-102
POST_MAXIT             <- 25L     # e07f, e12b (DP-10): iteraciones de glm.fit del posterior en cada réplica; el valor por defecto de glm.control
LABELS_NO_APLICA       <- c("No aplica (No PEA)", "No aplica", "Sin Experiencia Previa", "Sin Calificación")  # e08a/b/c §5d, e12c (LABELS_NO_APLICA_PROD), e09d con el posterior: «No aplica» → NA antes del bake (DP-8: era una copia a mano en cada script)
POST_BOOT_MAX_NO_CONV  <- 10L     # e09d, e12c (DP-11): réplicas del posterior que no convergen admitidas antes de frenar; el 5 % de LASSO_N_BOOT (200)
AJUSTES_NO_CANONICOS <- c(AJUSTES_NO_CANONICOS,
                          AJUSTE_PROYECCION = if (AJUSTE_PROYECCION != AJUSTE_PROYECCION_DEFAULT) AJUSTE_PROYECCION)  # D-105, DP-1
cat("Ajuste:    ", AJUSTE_PROYECCION, if (AJUSTE_PROYECCION == "posterior") " (posterior sin penalizar, D-105)" else
      " (LASSO penalizado en λ 1se)", "\n", sep = "")
if (length(AJUSTES_NO_CANONICOS))
  cat("AJUSTES NO CANÓNICOS: ", paste(names(AJUSTES_NO_CANONICOS), AJUSTES_NO_CANONICOS, sep = " = ", collapse = " | "), "\n", sep = "")

# — Combinación de familias (D-095; referí 2, comentario 3). Desvío n.º 3 del protocolo del placebo, aprobado por
#   Germán el 1/12/2026 («Lo apruebo»; docs/placebo/PROTOCOLO.md §10, MD5 a80f2dba…): reglas R0 a R7, pérdida,
#   criterio y lugar de la medida, fijados antes de ver ningún resultado del LPM o del SLS. Registro:
#   docs/METAPARAMETROS.md, "e13: combinación de familias (D-095)"; texto de la decisión:
#   docs/evidencia/D095/REGISTRO_D095.md. Nada de este bloque cambia una salida canónica. —
# Familias del placebo (e12b, e12c, bucle interno por familia). La canónica corre solo el GLM, con las salidas de
# siempre (byte a byte, ensayo de equivalencia); la etapa e13_combinacion del runner fija REPRO_FAMILIAS_PLACEBO =
# "LPM,SLS" solo mientras corren sus scripts (el GLM ya corrió en e12_placebo). Fijada en el proceso principal la
# frena F-AJUSTES-CANONICOS del runner (salida en rdos/). El GLM, si está, va primero (su salida no depende de las otras).
FAMILIAS_PLACEBO_VALIDAS <- c("GLM", "LPM", "SLS")   # e12b, e12c: familias que sabe correr el arnés del placebo
FAMILIAS_PLACEBO_DEFAULT <- "GLM"                    # e12b, e12c: la canónica (protocolo §4.2, «Familia: GLM»)
FAMILIAS_PLACEBO <- trimws(strsplit(Sys.getenv("REPRO_FAMILIAS_PLACEBO", FAMILIAS_PLACEBO_DEFAULT), ",", fixed = TRUE)[[1]])
FAMILIAS_PLACEBO <- FAMILIAS_PLACEBO[nzchar(FAMILIAS_PLACEBO)]
if (!length(FAMILIAS_PLACEBO) || !all(FAMILIAS_PLACEBO %in% FAMILIAS_PLACEBO_VALIDAS) || anyDuplicated(FAMILIAS_PLACEBO) > 0 ||
    ("GLM" %in% FAMILIAS_PLACEBO && FAMILIAS_PLACEBO[1] != "GLM"))
  stop("REPRO_FAMILIAS_PLACEBO tiene que ser una lista sin repetidos de ", paste(FAMILIAS_PLACEBO_VALIDAS, collapse = ", "),
       ", con el GLM primero si está; vale '", Sys.getenv("REPRO_FAMILIAS_PLACEBO"), "'", call. = FALSE)
SUFIJO_MODELO_FAMILIA <- c(GLM = SUFIJO_MODELO_GLM, LPM = SUFIJO_MODELO_LPM, SLS = SUFIJO_MODELO_SLS)   # e12b, e12c, e13i, e13j
# e13i: familias cuyas réplicas del posterior regenera (las del GLM ya existen: e07f, DP-10). Las réplicas del LASSO
# se regeneran con la semilla de cada réplica y tienen que reproducir boot_summary de e07a y e07k (F-13I-BOOT-FIEL)
E13I_FAMILIAS_REGENERA <- c("LPM", "SLS")
# e13j: reglas del desvío n.º 3 (los textos son los del registro). R0 a R2 son una familia cada una
E13J_FAMILIA_REGLA <- c(R0 = "GLM", R1 = "LPM", R2 = "SLS")
E13J_REGLAS <- c(
  R0 = "GLM clasificado con su τ del bloque (la regla vigente)",
  R1 = "LPM solo, clasificado con su τ del bloque (contexto)",
  R2 = "SLS solo, clasificado con su τ del bloque (contexto)",
  R3 = "promedio simple de las tasas del bloque de las tres familias, cada una clasificada con su τ del bloque",
  R4 = paste("varianza inversa sobre las mismas tasas, con pesos fijos proporcionales a 1/var_f; var_f es la varianza",
             "bootstrap de la tasa trimestral del bloque de la familia f, promediada en los trimestres históricos, con el",
             "ajuste posterior reestimado en cada réplica y τ fijo"),
  R5 = paste("informativa: probabilidad media de las tres familias (LPM y SLS recortadas a [0, 1]) con τ recalibrado",
             "sobre el bloque de la ventana con la grilla y la regla de producción"),
  R6 = "informativa: retropredicción pura del GLM, cada fila del bloque clasificada con el τ calibrado sobre todos los ocupados",
  R7 = "informativa: suma de probabilidades del GLM")
E13J_REGLA_BASE     <- "R0"            # e13j: la regla vigente, contra la que se mide D
E13J_REGLAS_DECIDEN <- c("R3", "R4")   # e13j: las únicas que se comparan contra R0 (desvío n.º 3, punto 5)
E13J_MEDIDA_PRINCIPAL <- list(         # e13j: dónde decide D = MAE(Rk) − MAE(R0); nombres de lib/fuera_muestra.R
  tramo    = "anio_opuesto",           # los cuatro observados anteriores a la ventana (4T2023 a 3T2024)
  muestra  = "no_vistos",              # viviendas que no aparecen en la ventana
  universo = "bloque_predicho",        # el bloque no asalariado (la combinación solo opera ahí)
  perdida  = "mae_pp",                 # error absoluto medio de la tasa trimestral ponderada contra la observada, en pp
  descripcion = paste(
    "D = MAE(Rk) − MAE(R0) en los cuatro trimestres observados anteriores a la ventana (4T2023 a 3T2024), viviendas no",
    "vistas, bloque no asalariado; bootstrap pareado por vivienda de N_BOOT_THETA réplicas e intervalo BC al 95 % (como",
    "D-102). Solo R3 y R4 contra R0. Si el intervalo incluye el cero, queda R0. La ventana se informa como dentro de",
    "muestra y 4T2025 como control: no deciden. Una combinación que supere a R0 se declara; adoptarla es otra decisión."))
E13J_Z_BC   <- 1.96    # e13j: límites del intervalo BC en Φ(2·z0 ± 1,96), los de D-102 (comparar_ajustes_D102.R)
E13J_PROB_IC_SIMPLE <- c(0.025, 0.975)   # e13j: cuantiles del percentil simple, los de D-102; mismo nivel (95 %) que E13J_Z_BC (F-13J-INSUMOS lo frena si no)
E13J_TOL_FM <- 1e-12   # e13i (F-13I-PRED-FIEL, tasas), e13j (F-13J-FM, F-13J-SERIE, F-13J-BOOT): mismas filas y pesos que e08a/b/c y e13i; la de F-13A-FM y D-102
E13J_LECTURAS_PLACEBO    <- c("no_asal_hibrida", "pseudo_hibrida")   # e13j: lecturas del placebo (desvío n.º 3, punto 4)
E13J_AGREGACION_PLACEBO  <- "umbral_cal"        # e13j: agregación que se combina; la suma de probabilidades es la R7, informativa
E13J_LECTURA_VAR_PLACEBO <- "no_asal_hibrida"   # e13j: lectura de cuyas bandas de e12c salen las var_f de la R4 del placebo (la del bloque)
PATH_E13I_CONTRATO <- file.path(DIR_CONTRATOS, "e13i_contrato_replicas.rds")
PATH_E13I_COEF_BOOT_POST <- function(familia) {   # e13i lo escribe (réplicas del posterior del LPM y del SLS)
  file.path(DIR_MODELOS, paste0("e13i_coef_boot_post_", SUFIJO_MODELO_FAMILIA[[familia]], ".rds"))
}
PATH_E13J_CONTRATO <- file.path(DIR_CONTRATOS, "e13j_contrato_combinacion.rds")
PATH_E13J_TXT      <- file.path(DIR_REPORTES,  "e13j_combinacion.txt")

# ── 15. ETAPA e12 — VALIDACIÓN PLACEBO (D-071) ───────────────────────────────
# Pseudo-retropredicción sobre variables observadas punta a punta (pedido del
# editor de JAE y Referee 3 al paper, MS 16765): el mismo procedimiento, el mismo
# X, otro Y. Protocolo pre-registrado: docs/placebo/PROTOCOLO.md.
# REGLA: la etapa LEE de lo consolidado y escribe solo sus propios objetos (prefijo
# e12x, D-022) en las carpetas estándar de rdos/.
PATH_PLACEBO_CONFIG    <- here::here("config", "placebo_config.R")
PATH_PLACEBO_PROTOCOLO <- here::here("docs", "placebo", "PROTOCOLO.md")

# — e12a: targets —
# D-098 (fase 1): sin sufijo en la canónica (GLM4T, los nombres de siempre); con otra ventana o variante,
# "_<SUFIJO_MODELO_GLM>" (las subcorridas de ventana de D-099 no se pisan entre sí ni con la canónica)
SUFIJO_E12A        <- if (SUFIJO_MODELO_GLM == "GLM4T") "" else paste0("_", SUFIJO_MODELO_GLM)
PATH_E12A_TARGETS  <- file.path(DIR_DATOS,     paste0("e12a_targets_placebo", SUFIJO_E12A, ".rds"))
PATH_E12A_CONTRATO <- file.path(DIR_CONTRATOS, paste0("e12a_contrato_targets", SUFIJO_E12A, ".rds"))

# — e12b: LASSO por target (variantes con/sin θ) —
# target ∈ {"fidelidad", names(TARGETS_PLACEBO)} | variante ∈ VARIANTES_PLACEBO
# D-095: `sufijo` es el de la familia (SUFIJO_MODELO_FAMILIA); por defecto el del GLM, así que toda llamada de antes
# arma la misma ruta
PATH_E12B_MODELO <- function(target, variante, sufijo = SUFIJO_MODELO_GLM) {
  file.path(DIR_MODELOS, paste0("e12b_lasso_", target, "_", variante, "_", sufijo, ".rds"))
}
PATH_E12B_COEF_BOOT <- function(target, sufijo = SUFIJO_MODELO_GLM) {
  file.path(DIR_MODELOS, paste0("e12b_coef_boot_", target, "_", sufijo, ".rds"))
}
PATH_E12B_CONTRATO <- function(target, sufijo = SUFIJO_MODELO_GLM) {
  file.path(DIR_CONTRATOS, paste0("e12b_contrato_lasso_", target, "_", sufijo, ".rds"))
}

# — e12c: retropredicción por target (predicciones individuales + contrato) —
PATH_E12C_PRED <- function(target, sufijo = SUFIJO_MODELO_GLM) {
  file.path(DIR_DATOS, paste0("e12c_pred_", target, "_", sufijo, ".rds"))
}
PATH_E12C_CONTRATO <- function(target, sufijo = SUFIJO_MODELO_GLM) {
  file.path(DIR_CONTRATOS, paste0("e12c_contrato_backcast_", target, "_", sufijo, ".rds"))
}

# — e12d: reporte HTML + figuras (lee solo los contratos e12a/e12b/e12c) —
DIR_FIGURAS_12D    <- file.path(DIR_FIGURAS, "e12d_reporte_placebo")
dir.create(DIR_FIGURAS_12D, showWarnings = FALSE, recursive = TRUE)
PATH_E12D_HTML     <- file.path(DIR_REPORTES,  paste0("e12d_reporte_placebo_", SUFIJO_MODELO_GLM, ".html"))
PATH_E12D_CONTRATO <- file.path(DIR_CONTRATOS, paste0("e12d_contrato_reporte_", SUFIJO_MODELO_GLM, ".rds"))
