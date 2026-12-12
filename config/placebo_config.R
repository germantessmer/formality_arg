# ==============================================================================
# placebo_config.R — especificación de los targets de la validación placebo
# (etapa e12_placebo, scripts e12a-e12d; D-071)
# ==============================================================================
# FUENTE DE VERDAD: docs/placebo/PROTOCOLO.md (sección 3), copia intacta del
# protocolo pre-registrado del paper. Este archivo solo traduce el protocolo a
# código. Cambiar un target = decisión en docs/DECISIONES.md primero (el registro
# de desvíos del protocolo, sección 10, es del paper y no se edita acá).
#
# Los metaparámetros del placebo (N_BOOT_PLACEBO, GRILLA_UMBRAL_PLACEBO, las
# tolerancias del test de fidelidad, los grupos de edad y los cuantiles de las
# bandas) viven en config/parametros.R §12, como todos los demás (D-065).
#
# Cada target declara:
#   var_fuente : nombre de la variable en las bases capa2 (RUTA_BASES)
#   eph_code   : código original INDEC
#   rol        : principal | caso_dificil | piso_error
#   label      : etiqueta en español (figuras y tablas de la tesis, D-003)
#   label_en   : etiqueta en inglés (capa de presentación del paper)
#   niveles_1 / niveles_0 / niveles_na : binarización exhaustiva. Toda categoría
#     observada debe estar en alguno de los tres; e12a frena si aparece otra.
#   c3         : C3(Y*) — variables de X que son el target o parte de su definición
#     (protocolo sección 3). ÚNICA exclusión admisible por target.
#
# Cargar con: source(PATH_PLACEBO_CONFIG, encoding = "UTF-8")
# ==============================================================================

TARGETS_PLACEBO <- list(

  # Principal — excluida de X por C11 (depende de la situación laboral)
  cobertura_paga = list(
    var_fuente = "cobertura_salud",
    eph_code   = "CH08",
    rol        = "principal",
    label      = "Cobertura de salud paga",
    label_en   = "Paid health coverage",
    niveles_1  = c("Obra Social", "Prepaga", "OS y Prepaga", "OS y Seguro Público",
                   "Prepaga y Seguro Público", "OS, Prepaga y Seguro Público"),
    niveles_0  = c("No paga", "Seguro Público"),
    niveles_na = c("Ns/Nr"),
    c3         = character(0)
  ),

  # Caso difícil — excluida de X por C12. Reproduce el numerador del indicador
  # oficial de INDEC (INTENSI == 1): "Ocupado no trabajó" va a 0, no a NA.
  subocupacion = list(
    var_fuente = "intensidad_trabajo",
    eph_code   = "INTENSI",
    rol        = "caso_dificil",
    label      = "Subocupación horaria",
    label_en   = "Time-related underemployment",
    niveles_1  = c("Subocupado"),
    niveles_0  = c("Ocupado", "Sobreocupado", "Ocupado no trabajó"),
    niveles_na = character(0),
    c3         = character(0)   # horas_trabajadas sería C3, pero nunca entró al X efectivo
  ),

  # Piso de error — excluida de X por C13 (rasgo de la unidad económica)
  empleo_estatal = list(
    var_fuente = "tipo_empresa",
    eph_code   = "PP04A",
    rol        = "piso_error",
    label      = "Empleo estatal",
    label_en   = "Public-sector employment",
    niveles_1  = c("Estatal"),
    niveles_0  = c("Privada", "Otro tipo"),
    niveles_na = c("Ns/Nr", "No corresponde"),
    c3         = character(0)   # X intacto (decisión D2 del protocolo)
  )
)

# Prefijo de las columnas binarizadas: y_<nombre del target>
PREFIJO_Y_PLACEBO <- "y_"

# Rol de cada target (sirve para las etiquetas de los reportes)
ROLES_PLACEBO_LABEL <- c(principal = "principal", caso_dificil = "caso difícil", piso_error = "piso de error")


# ── Arnés LASSO (e12b) ────────────────────────────────────────────────────────
# X nominal de producción = la lista central de e07f (VARS_MODELO_LASSO, D-065), sin
# las meta-variables. El X EFECTIVO es la intersección con las columnas del panel
# (horas_trabajadas no existe en el panel: nunca entró). e12b verifica el resultado
# contra n_vars_candidatas del contrato de e07f en el test de fidelidad.
VARS_THETA_PROD <- c("theta_A_mA", "theta_B_mA")
VARS_PROT_PROD  <- c(VARS_THETA_PROD, "edad", "edad_cuadrado")   # exentas de step_corr (como e07f)
VARS_X_NOMINAL_PROD <- VARS_MODELO_LASSO

MODO_FIDELIDAD_PLACEBO <- "fidelidad"                  # Y = formalidad_empleo
VARIANTES_PLACEBO      <- c("con_theta", "sin_theta")  # protocolo 4.2 / 4.3

# Orden de corrida dentro de e12b y e12c: la fidelidad primero (condición previa, protocolo 4.1)
TARGETS_CORRIDA_PLACEBO <- c(MODO_FIDELIDAD_PLACEBO, names(TARGETS_PLACEBO))

# Trimestres posteriores a la ventana de entrenamiento — desvío n.º 2 del protocolo
# (sección 10; decisión de Germán del 23/10/2026). Con P37 el 2025_T4 tiene la verdad
# observada pero queda DESPUÉS de la ventana, del lado opuesto a la retropredicción. Se
# reporta como lectura aparte, hacia adelante, y queda fuera de todas las métricas
# pre-registradas (secciones 6 y 7), que son solo los trimestres anteriores a la ventana
# (h ≥ 1). «Adelante» = posterior a la ventana, sea cual sea la ventana (entre los
# observados, TRIMESTRES_POSTERIORES; con una ventana que empieza en 4T2023, D-099, son
# cinco). Los observados ANTERIORES a la ventana (TRIMESTRES_PREVIOS, D-098) no son
# «adelante»: en el placebo son históricos (h ≥ 1) como los demás, y la fidelidad de e12c
# los excluye (§2f). periodo_id tiene formato "AAAA_Tq": el orden de texto es el cronológico.
# Desvío n.º 4 (D-093, D-100 DD-10): con la regla del bloque la serie es observada desde
# PRIMER_TRIMESTRE_REDISENO, así que los históricos de las métricas son además los de
# TRIMESTRES_SERIE_MODELO (28 en la canónica): los previos a la ventana posteriores a 3T2023 salen
# de las métricas y quedan como lectura informativa (marca serie_modelo de e12c). Sin función nueva.
es_trimestre_adelante <- function(periodo_id) periodo_id > max(TRIMESTRES_FORMALIDAD)

# Bootstrap (protocolo 4.5): solo el target principal; N_BOOT_PLACEBO en parametros.R §12
TARGETS_BOOT_PLACEBO <- names(Filter(function(s) s$rol == "principal", TARGETS_PLACEBO))


# ── Retropredicción y métricas (e12c) ─────────────────────────────────────────
# Lecturas del protocolo (sección 5). El bloque "no asalariados" primario es el que
# la híbrida predice y conserva: condicion_formalidad ∉ {Formal, No formal}
# (e08k). La lectura por categoría ocupacional se computa además y el contrato
# reporta el cruce entre ambas definiciones.
LECTURAS_PLACEBO <- c("total", "no_asal_hibrida", "no_asal_categoria", "pseudo_hibrida")
LECTURAS_DETALLE <- c("total", "no_asal_hibrida")   # horizonte y correlatos
# NIVELES_CF_OBSERVADA vive desde D-100 (DD-2) en config/parametros.R, junto a REGLA_NIVEL: con la
# regla del bloque elige las filas que calibran τ, así que es un metaparámetro (D-065).
stopifnot("NIVELES_CF_OBSERVADA tiene que venir de config/parametros.R (D-100)" =
            exists("NIVELES_CF_OBSERVADA", inherits = TRUE))
CATEGORIA_ASALARIADO <- "Empleado"                   # réplica de e09n
AGREGACIONES_PLACEBO <- c("umbral_cal", "suma_prob") # protocolo sección 6

# Correlatos (sección 6); los grupos de edad (GRUPOS_EDAD_*) están en parametros.R §12
VARS_CORRELATOS_PLACEBO <- c("sexo", "grupo_edad", "nivel_educ_obtenido2",
                             "region", "categoria_ocupacional")

# Modo fidelidad de e12c: universo de validación de e08b = tipo_estimacion_pea ==
# "Observado" en la ventana y los trimestres posteriores (TRIMESTRES_VALIDACION, el mask_obs
# de e08b). El tipo se filtra con esta constante; los observados anteriores a la ventana
# (TRIMESTRES_PREVIOS, D-098) los excluye e12c §2f, con el freno F-FID-UNIVERSO contra
# comp_por_trimestre de c08. Labels que e08b §5d convierte a NA antes del bake: en modo
# placebo NO se aplica la conversión porque e12b entrenó sin ella.
TIPO_OBSERVADO_PROD   <- "Observado"                 # réplica de e08b
LABELS_NO_APLICA_PROD <- LABELS_NO_APLICA   # la de e08b §5d: config/parametros.R §12 (D-105, DP-8)


# ── Placebo inverso (e13n, D-111) ─────────────────────────────────────────────
# Umbral de la regla de lectura de C (punto 4 de la fila del 2026-12-02 del registro de
# desvíos de docs/placebo/PROTOCOLO.md). Fijado por Germán el 9/12/2026 (fila del
# 2026-12-09): la mitad del salto en valor absoluto de la corrida de D-113 (e12c$horizonte),
# (|1,02| − |−0,43|) / 2 = 0,30 pp, el mismo para C con τ y con suma de probabilidades.
D111_UMBRAL_PP <- 0.30

# ── Reporte (e12d): etiquetas ─────────────────────────────────────────────────
# Las figuras de la tesis van en español (D-003). Las etiquetas en inglés quedan para la
# capa de presentación del paper, que traduce desde los objetos ggplot (D-071).
LECTURAS_LABEL <- c(
  total             = "Todos los ocupados",
  no_asal_hibrida   = "Bloque no asalariado (regla híbrida)",
  no_asal_categoria = "No asalariados (categoría ocupacional)",
  pseudo_hibrida    = "Serie pseudo-híbrida"
)
# Eje y de las series de e12d según el denominador de cada lectura (T1-13 del paper, 4/12/2026: la serie del
# bloque no asalariado es una tasa entre los no asalariados, no entre los ocupados)
LECTURAS_EJE_Y <- c(
  total             = "Tasa (% de los ocupados)",
  no_asal_hibrida   = "Tasa (% de los no asalariados)",
  no_asal_categoria = "Tasa (% de los no asalariados)",
  pseudo_hibrida    = "Tasa (% de los ocupados)"
)
AGREGACIONES_LABEL <- c(umbral_cal = "Umbral calibrado", suma_prob = "Suma de probabilidades")
VARIANTES_LABEL    <- c(con_theta = "Con factores latentes", sin_theta = "Sin factores latentes")
BENCHMARKS_LABEL   <- c(N1 = "N1: constante (media del solapamiento)", N2 = "N2: mismo trimestre calendario")
VARS_CORRELATOS_LABEL <- c(sexo = "Sexo", grupo_edad = "Grupo de edad",
                           nivel_educ_obtenido2 = "Nivel educativo", region = "Región",
                           categoria_ocupacional = "Categoría ocupacional")

LECTURAS_LABEL_EN <- c(
  total             = "All employed",
  no_asal_hibrida   = "Non-wage block (hybrid rule)",
  no_asal_categoria = "Non-wage (occupational category)",
  pseudo_hibrida    = "Pseudo-hybrid series"
)
AGREGACIONES_LABEL_EN <- c(umbral_cal = "Calibrated threshold", suma_prob = "Sum of probabilities")
VARIANTES_LABEL_EN    <- c(con_theta = "With latent factors", sin_theta = "Without latent factors")
BENCHMARKS_LABEL_EN   <- c(N1 = "N1: constant (overlap mean)", N2 = "N2: same calendar quarter")
VARS_CORRELATOS_LABEL_EN <- c(sexo = "Sex", grupo_edad = "Age group",
                              nivel_educ_obtenido2 = "Education", region = "Region",
                              categoria_ocupacional = "Occupational category")

# Estética de las dos agregaciones (misma familia GLM), con la paleta de la tesis
# (lib/theme_paper.R): producción (umbral calibrado) = canon GLM sólido/círculo; suma de
# probabilidades = versión clara + dashed + triángulo (mismo tono, claro + dashed;
# legible en B/N; docs/CONVENCIONES_GRAFICAS.md).
if (!exists("COL_GLM")) stop("placebo_config.R requiere theme_paper.R cargado (via funciones_comunes.R).")
COLORES_AGREGACION   <- c(umbral_cal = COL_GLM,  suma_prob = COL_GLM_CLARO)
LINETYPES_AGREGACION <- c(umbral_cal = "solid",  suma_prob = "dashed")
SHAPES_AGREGACION    <- c(umbral_cal = 16L,      suma_prob = 17L)
