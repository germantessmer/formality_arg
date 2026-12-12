# ==============================================================================
# lib/regla_hibrida.R — bloque no asalariado y serie híbrida según la regla del nivel
# (D-093, decisión de los autores del 27/11/2026; implementación D-100, DD-2 y DD-7)
# ==============================================================================
# Una sola definición del bloque y de la híbrida, para que los productores (e08a/b/c,
# que escriben la híbrida y su origen en el panel 08) y los que la verifican (e13d y
# las pruebas de docs/evidencia/fase1_D098) no la vuelvan a escribir a mano. Hasta
# D-099 la regla estaba repetida en e08k, e08g/h/i, e09d, e11a y el exportador de
# Dataverse, con el mismo valor y etiquetas distintas.
#
# Requiere config/parametros.R cargado: NIVELES_CF_OBSERVADA, REGLA_NIVEL,
# TRIMESTRES_OBSERVADOS, oficial_a_binario() y condform_a_binario().
#
# bloque_predicho(cf)
#   TRUE si condicion_formalidad está fuera de NIVELES_CF_OBSERVADA, NA incluido: los
#   no asalariados que el modelo predice. Réplica de e08k (§3), e12c (l. 237) y e13a.
#
# hibrida_regla(condicion_formalidad, periodo_id, tipo_estimacion_pea,
#               formalidad_valida, clase_vigente, clase_ocup, regla)
#   Devuelve list(clase, origen), dos vectores de carácter del largo de la entrada:
#   clase  "Formal" | "Informal" | NA
#   origen "observado_dual" | "medida_vieja" | "modelo" | NA
#   Por fila, en este orden de prioridad:
#   (1) Solo con la regla "A": en TRIMESTRES_OBSERVADOS y con tipo_estimacion_pea
#       "Observado", la clasificación oficial con la regla dual,
#       oficial_a_binario(formalidad_valida). Origen "observado_dual". Si da NA, el
#       origen igual queda "observado_dual": lo frena F-HIBRIDA-REDISENO en el productor.
#   (2) Si no, la medida vieja donde condicion_formalidad está en NIVELES_CF_OBSERVADA
#       ("No formal" pasa a "Informal"). Origen "medida_vieja".
#   (3) Si no, la clase del modelo: clase_ocup para los desocupados potenciales
#       (tipo_estimacion_pea "Potencial_desocupado", que no tienen clasificación
#       observada y se clasifican con el τ de todos los ocupados, DD-3) y clase_vigente
#       para el resto (los ocupados del bloque). Origen "modelo". NA si la fila no
#       tiene clase (fuera de la unión de e08a/b/c, por ejemplo "Sin_theta").
#   Con la regla "B" la rama (1) no existe y, como clase_vigente y clase_ocup llevan el
#   mismo τ, el resultado es el de la reconstrucción de e08k hasta D-099 (V4 lo prueba
#   fila por fila). Quien arme la serie B con regla = "B" pasa en clase_vigente la clase
#   con el τ de todos los ocupados (la columna `_ocup`), como e13d.
#   Los ocupados del rediseño que no son "Observado" (0,1 a 0,2 % del peso) siguen la
#   rama (2) o (3), como en e13a (l. 142-149).
# ==============================================================================

HIBRIDA_ORIGENES       <- c("observado_dual", "medida_vieja", "modelo")   # niveles de origen, en orden de prioridad
HIBRIDA_TIPO_OBSERVADO <- "Observado"              # tipo_estimacion_pea de e08a/b/c §3: ocupado con formalidad_valida
HIBRIDA_TIPO_DESOCUP   <- "Potencial_desocupado"   # tipo_estimacion_pea de e08a/b/c §3: desocupado

bloque_predicho <- function(cf) {
  if (!exists("NIVELES_CF_OBSERVADA", inherits = TRUE))
    stop("bloque_predicho(): falta NIVELES_CF_OBSERVADA (config/parametros.R, D-100)", call. = FALSE)
  !(as.character(cf) %in% NIVELES_CF_OBSERVADA)
}

hibrida_regla <- function(condicion_formalidad, periodo_id, tipo_estimacion_pea, formalidad_valida,
                          clase_vigente, clase_ocup, regla = REGLA_NIVEL) {
  n <- length(periodo_id)
  largos <- c(length(condicion_formalidad), length(tipo_estimacion_pea), length(formalidad_valida),
              length(clase_vigente), length(clase_ocup))
  if (any(largos != n))
    stop("hibrida_regla(): los vectores de entrada no tienen el mismo largo (", paste(c(n, largos), collapse = ", "),
         ")", call. = FALSE)
  if (!identical(regla, "A") && !identical(regla, "B"))
    stop("hibrida_regla(): regla tiene que ser \"A\" o \"B\"", call. = FALSE)
  # La rama (2) traduce con condform_a_binario(), que conoce exactamente estos dos niveles
  if (!setequal(NIVELES_CF_OBSERVADA, c("Formal", "No formal")))
    stop("hibrida_regla(): NIVELES_CF_OBSERVADA dejó de ser {Formal, No formal} y condform_a_binario() no lo sabe",
         call. = FALSE)

  cf  <- as.character(condicion_formalidad)
  tip <- as.character(tipo_estimacion_pea)
  cm  <- ifelse(tip %in% HIBRIDA_TIPO_DESOCUP, as.character(clase_ocup), as.character(clase_vigente))

  clase  <- rep(NA_character_, n)
  origen <- rep(NA_character_, n)

  # (3) modelo
  ok <- cm %in% c("Formal", "Informal")
  clase[ok]  <- cm[ok]
  origen[ok] <- "modelo"
  # (2) medida vieja: prioridad sobre el modelo
  ok <- cf %in% NIVELES_CF_OBSERVADA
  clase[ok]  <- condform_a_binario(cf[ok])
  origen[ok] <- "medida_vieja"
  # (1) observado con la regla dual: prioridad sobre todo, solo con la regla A
  if (identical(regla, "A")) {
    ok <- as.character(periodo_id) %in% TRIMESTRES_OBSERVADOS & tip %in% HIBRIDA_TIPO_OBSERVADO
    clase[ok]  <- oficial_a_binario(as.character(formalidad_valida[ok]))
    origen[ok] <- "observado_dual"
  }
  list(clase = clase, origen = origen)
}
