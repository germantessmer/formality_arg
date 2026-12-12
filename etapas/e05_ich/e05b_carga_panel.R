# 🌟 e05b_carga_panel.R 🌟 ####

# OBJETIVO: Cargar panel histórico completo (2016T4–2025T4) con IDs consistentes
#           y limpieza básica de edad y antigüedad.
#           NO hace taxonomía (eso va a e05c).
# INPUTS:   insumos/capa2/ (RUTA_BASES) EPH*.RData  (crudos EPH, solo lectura)
# OUTPUTS:  rdos/datos/01_panel_historico_raw.rds
# NOTA:     La preselección de variables está guiada por dos fuentes:
#           (1) LEGACY_03a vars_core — lista final usada después de limpieza
#           (2) LEGACY_09a — requiere condicion_formalidad en panel_con_taxonomia
#           e05d hace la reducción definitiva; acá cargamos todo lo necesario.

# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(tidyverse)
  library(data.table)
  library(tictoc)
})

# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e05b [Carga Panel Histórico]")
start_time <- Sys.time()
cat("═══════════════════════════════════════════════════════\n")
cat("🚀 e05b iniciado:", as.character(start_time), "\n")
cat("═══════════════════════════════════════════════════════\n\n")


# 🪫 1. Identificar archivos a cargar ------------------------------------------
cat("📂 Identificando archivos EPH en rango configurado...\n")

archivos_all <- list.files(RUTA_BASES,
                           pattern = "^EPH\\d{4}_T[1-4]\\.RData$",
                           full.names = TRUE)

hard_stop(length(archivos_all) > 0,
          paste0("No se encontraron archivos .RData en: ", RUTA_BASES),
          id = "F-INSUMOS", valor = length(archivos_all), metrica = "archivos .RData en insumos/capa2", universo = "insumos")

df_arch <- parse_anio_trim_from_filename(archivos_all) %>%
  filter(!is.na(periodo_num),
         periodo_num >= PERIODO_INI,
         periodo_num <= PERIODO_FIN) %>%
  arrange(periodo_num)

hard_stop(nrow(df_arch) > 0,
          paste0("No hay archivos en el rango configurado (",
                 ANIO_INI, "T", TRIM_INI, " – ", ANIO_FIN, "T", TRIM_FIN, ")"),
          id = "F-INSUMOS", valor = nrow(df_arch), metrica = "archivos en el rango ANIO/TRIM", universo = "insumos")

cat("✅ Archivos detectados:", nrow(df_arch), "\n")
cat("   Cobertura:", min(df_arch$periodo_num), "→", max(df_arch$periodo_num), "\n\n")


# 🪫 2. Definir variables a conservar ------------------------------------------
cat("🔍 Definiendo variables a conservar...\n")

# Lista guiada por LEGACY_03a (vars_core) + LEGACY_09a (join panel_taxonomia)
# Principio: cargar todo lo que el pipeline usa, nada más.
# e05d hace la reducción definitiva (elimina vivienda raw tras calcular ICH).
# any_of() ignora silenciosamente columnas ausentes en trimestres anteriores.

vars_a_conservar <- c(

  # ── IDs de panel ──────────────────────────────────────────────────────────
  # Necesarios para construir id_individuo, id_hogar
  "codusu", "nro_hogar", "componente", "anio", "trimestre",
  "mas_500",                              # flag aglomerado grande (fuera del modelo desde D-101, criterio C6; sigue en el panel)

  # ── Demográficas ──────────────────────────────────────────────────────────
  "edad", "sexo", "aglomerado", "region", "pondera",
  "parentesco", "estado_civil", "alfabetizacion", "lugar_nacimiento",

  # ── Educación ─────────────────────────────────────────────────────────────
  "nivel_educ_obtenido2", "asistencia_escuela", "tipo_escuela",
  "nivel_educ_cursado", "anio_aprobado",

  # ── Condición de actividad y laborales ────────────────────────────────────
  "condicion_actividad",
  "seccion_ocupado", "seccion_desocupado",           # coalesce en e05c
  "calificacion_ocupado", "calificacion_desocupado", # coalesce en e05c
  "categoria_ocupacional",
  "nbi",
  "condicion_formalidad",                 # requerido por e07p (join panel_taxonomia)

  # ── Antigüedad (nombres alternativos según trimestre EPH) ─────────────────
  "antiguedad_ocup_principal", "antiguedad_ocup_indep", "antiguedad_ocup_anterior",

  # ── Hogar ─────────────────────────────────────────────────────────────────
  "miembros_hogar", "menores10", "mayores10",
  "principal_tareas_hogar", "otros_tareas_hogar",

  # ── Ingresos (ingreso_real_final se genera en e05d, no existe en raw) ─
  "ingreso_real_total_individual", "ingreso_total_individual",
  "ingreso_real_capita_familiar",

  # ── Vivienda RAW (necesarias para e05e ICH — e05d las elimina) ─
  "tipo_vivienda", "nro_ambientes_vivienda", "tipo_piso", "tipo_techo",
  "revestimiento_techo", "suministro_agua", "acceso_agua", "banio",
  "lugar_banio", "caract_banio", "tipo_desague", "combustible_cocina",
  "regimen_tenencia", "garage", "lavadero",

  # ── Formalidad oficial (TRIMESTRES_OBSERVADOS — NA en el resto; F-OBSERVADOS) ─
  "formalidad_empleo",

  # ── Fuentes de vida (nombres exactos de LEGACY_03a vars_core) ─────────────
  "vive_alquiler", "vive_ganancias_negocio", "vive_renta_financiera",
  "vive_beca", "vive_cuota_alimenticia", "vive_ayuda_personas", "vive_ahorros",
  "vive_prestamos_personas", "vive_prestamos_financieros",
  "vive_financiamiento", "vive_venta_bienes", "vive_otro_ingreso"

  # busca_trabajo_* se agrega dinámicamente en la sección 3 (nombres varían entre trimestres)
)

cat("✅ Variables estáticas definidas:", length(vars_a_conservar), "\n\n")


# 🪫 3. Cargar y combinar todos los trimestres ---------------------------------
cat("📥 Cargando y combinando trimestres...\n")

lista_datos <- lapply(seq_len(nrow(df_arch)), function(i) {
  ruta <- df_arch$archivo[i]

  load(ruta)

  hard_stop(exists("datos"),
            paste0("Archivo no contiene objeto `datos`: ", basename(ruta)))

  # Normalizar nombres a minúsculas
  names(datos) <- tolower(names(datos))

  # busca_trabajo_* es dinámica: detectar todas las variantes presentes
  vars_busca <- names(datos)[stringr::str_detect(names(datos), "^busca_trabajo")]

  # Seleccionar variables estáticas + busca_trabajo_* (reduce memoria dramáticamente)
  datos <- datos %>%
    select(any_of(c(vars_a_conservar, vars_busca)))

  # Normalizar clases entre camadas de capa2 (regeneración eph_full 2026-05):
  # los ingresos alternan haven_labelled/numeric/logical (logical = trimestre
  # todo NA) y region es factor solo en 2016_T4 — rbindlist exige clases idénticas.
  vars_ingreso_fix <- c("ingreso_capita_familiar", "ingreso_familiar",
                        "ingreso_real_capita_familiar", "ingreso_real_familiar",
                        "ingreso_menores", "ingreso_real_menores")
  datos <- datos %>%
    mutate(across(any_of(vars_ingreso_fix), as.numeric),
           across(any_of("region"), as.character))

  # D-045: no respuesta del ingreso per cápita familiar -> NA. Desde el commit
  # ca4e899 de eph_full (22/05/2026) la capa 2 conserva el 0 en los ingresos
  # familiares y per cápita de los hogares con respuesta parcial (DECCFR = 12),
  # que para la pobreza quedan afuera por PONDIH = 0. Este pipeline no usa
  # PONDIH: con el 0, e06a tomaba a esos hogares (~21% del panel) como de
  # ingreso cero en la purga del ICH (R² 0,160 en vez de 0,230) y el residuo
  # de vivienda quedaba casi igual al ICH (0,911), que step_corr retiraba del
  # LASSO. Se restituye la regla previa al 22/05: ingreso <= 0 -> NA.
  # Ver docs/INVESTIGACION_ICH_2026-09-21.md.
  datos <- datos %>%
    mutate(across(any_of(c("ingreso_real_capita_familiar",
                           "ingreso_capita_familiar")),
                  ~ if_else(.x <= 0, NA_real_, .x)))

  if (i %% 5 == 0) cat("   ... procesados", i, "/", nrow(df_arch), "archivos\n")

  return(datos)
})

# rbindlist: más eficiente en memoria que bind_rows; fill=TRUE maneja columnas
# ausentes entre trimestres (ej. vivienda raw no siempre está)
datos <- data.table::rbindlist(lista_datos, fill = TRUE, use.names = TRUE)
data.table::setDF(datos)
rm(lista_datos)
gc()

cat("✅ Datos combinados. Dimensiones:", format(nrow(datos), big.mark = ".", decimal.mark = ","),
    "x", ncol(datos), "\n\n")


# 🪪 4. Crear IDs consistentes -------------------------------------------------
cat("🏗️  Generando IDs únicos...\n")

datos <- datos %>%
  mutate(
    # Periodo legible
    periodo = paste0("T", as.character(trimestre), "_", anio),

    # Zapping de IDs (crítico para evitar mismatch en joins entre trimestres)
    codusu_clean   = zap_chr(codusu),
    nro_hogar_num  = as.integer(zap_num(nro_hogar)),
    componente_num = as.integer(zap_num(componente)),
    anio_clean     = as.integer(zap_num(anio)),
    trim_clean     = as.integer(zap_num(trimestre)),

    # IDs finales
    id_individuo_hist = paste(codusu_clean, nro_hogar_num, componente_num,
                              sep = "_"),
    id_individuo      = paste(codusu_clean, nro_hogar_num, componente_num,
                              anio_clean, trim_clean, sep = "-"),
    id_hogar          = paste(codusu_clean, nro_hogar_num,
                              anio_clean, trim_clean, sep = "-"),
    periodo_id        = paste0(anio_clean, "_T", trim_clean),
    periodo_num       = periodo_num(anio_clean, trim_clean)
  ) %>%
  select(-codusu_clean, -nro_hogar_num, -componente_num, -anio_clean, -trim_clean)

cat("✅ IDs generados (id_individuo, id_individuo_hist, id_hogar)\n\n")


# 🧹 5. Limpieza básica (edad, antigüedad) -------------------------------------
cat("🧹 Limpieza básica de variables...\n")

datos <- datos %>%
  mutate(
    edad       = limpiar_edad(edad),
    antiguedad = armar_antiguedad(.)
  )

cat("✅ Variables limpias: edad, antigüedad\n\n")


# 🔎 6. Validaciones de integridad ---------------------------------------------
cat("🔎 Ejecutando validaciones...\n\n")

validate_ids_unique(datos, "id_individuo")
validate_cobertura_temporal(datos, PERIODO_INI, PERIODO_FIN)

vars_criticas_01 <- c(
  "id_individuo", "id_individuo_hist", "id_hogar",
  "periodo_id", "periodo_num",
  "edad", "sexo", "condicion_actividad",
  "nivel_educ_obtenido2", "asistencia_escuela",
  "aglomerado", "region", "pondera"
)
validate_completitud(datos, vars_criticas_01, umbral_warn = 5)


# 🔎 6b. Trimestres con formalidad oficial observada (D-098, F-OBSERVADOS) ------
# El vintage de capa 2 fija qué trimestres traen formalidad_empleo; el parámetro
# TRIMESTRES_OBSERVADOS (config §2, desde PRIMER_TRIMESTRE_REDISENO) tiene que decir lo
# mismo. Freno donde se produce el dato: e08a/b/c y el resto consumen sin repetirlo.
# Solo lee columnas: `datos` no cambia (md5 del panel igual).
e05b_ocup  <- as.character(datos$condicion_actividad) %in% "Ocupado"
e05b_valid <- as.character(datos$formalidad_empleo) %in% c("Formal oficial", "Informal oficial")
e05b_obs   <- sort(unique(datos$periodo_id[e05b_ocup & e05b_valid]))
hard_stop(identical(e05b_obs, TRIMESTRES_OBSERVADOS),
          paste0("e05b: los trimestres con formalidad_empleo válida (", paste(e05b_obs, collapse = ", "),
                 ") no son TRIMESTRES_OBSERVADOS (desde ", PRIMER_TRIMESTRE_REDISENO, ": ",
                 paste(TRIMESTRES_OBSERVADOS, collapse = ", "), "): vintage y parámetro no coinciden"),
          id = "F-OBSERVADOS", valor = length(e05b_obs), umbral = length(TRIMESTRES_OBSERVADOS),
          metrica = "trimestres con formalidad_empleo válida entre ocupados = TRIMESTRES_OBSERVADOS",
          universo = "panel cargado de capa 2")

# n por trimestre × universo (lo revisa el humo de la Fase 3.5) y cobertura mínima
e05b_n <- data.frame(
  periodo_id        = TRIMESTRES_OBSERVADOS,
  ocupados          = vapply(TRIMESTRES_OBSERVADOS, function(p) sum(e05b_ocup & datos$periodo_id == p), integer(1)),
  ocupados_form_val = vapply(TRIMESTRES_OBSERVADOS, function(p) sum(e05b_ocup & e05b_valid & datos$periodo_id == p), integer(1)),
  stringsAsFactors = FALSE)
e05b_n$pct_valida <- 100 * e05b_n$ocupados_form_val / e05b_n$ocupados
cat("\n   n por trimestre observado (ocupados; ocupados con formalidad_empleo válida):\n")
print(e05b_n, row.names = FALSE, digits = 4)
cat("\n")
informe("I-OBSERVADOS-COBERTURA", min(e05b_n$pct_valida),
        metrica = "mínimo entre los observados del % de ocupados con formalidad_empleo válida",
        universo = "ocupados en TRIMESTRES_OBSERVADOS", n = sum(e05b_n$ocupados))
rm(e05b_ocup, e05b_valid, e05b_obs, e05b_n)


# 💾 7. Guardado ---------------------------------------------------------------
cat("\n💾 Guardando resultados...\n")

saveRDS(datos, PATH_01_PANEL_RAW)

cat("✅ Guardado:", PATH_01_PANEL_RAW, "\n")
cat("   Dimensiones:", format(nrow(datos), big.mark = ".", decimal.mark = ","), "x", ncol(datos), "\n")
cat("   Tamaño en memoria:", format(object.size(datos), units = "MB"), "\n\n")


# 🧹 Limpieza de objetos intermedios -------------------------------------------
rm(list = c("archivos_all", "df_arch", "vars_a_conservar", "vars_criticas_01"))
gc()


# 📑 Checklist de salida -------------------------------------------------------
cat("═══════════════════════════════════════════════════════\n")
cat("📑 CHECKLIST SCRIPT 01:\n")
cat("═══════════════════════════════════════════════════════\n")
cat("   [✅] Panel histórico cargado (",
    ANIO_INI, "T", TRIM_INI, " – ", ANIO_FIN, "T", TRIM_FIN, ")\n", sep = "")
cat("   [✅] N observaciones:", format(nrow(datos), big.mark = ".", decimal.mark = ","), "\n")
cat("   [✅] IDs generados (id_individuo, id_individuo_hist, id_hogar)\n")
cat("   [✅] Variables limpias (edad, antigüedad)\n")
cat("   [✅] Vivienda RAW incluida (para ICH en e05e)\n")
cat("   [✅] condicion_formalidad incluida (para join en e07p)\n")
cat("   [✅] busca_trabajo_* incluida (dinámica)\n")
cat("   [✅] Validaciones OK\n")
cat("   [", if (file.exists(PATH_01_PANEL_RAW)) "✅" else "❌",
    "] Output: ", basename(PATH_01_PANEL_RAW), "\n", sep = "")
cat("═══════════════════════════════════════════════════════\n\n")

cat("🎯 SIGUIENTE PASO: Ejecutar e05c_taxonomia.R\n\n")


# ⌛ Tiempo final ---------------------------------------------------------------
end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "secs"))
cat("═══════════════════════════════════════════════════════\n")
cat("✅ e05b finalizado:", as.character(end_time), "\n")
cat("⏱️  Tiempo total:", round(elapsed, 1), "segundos\n")
cat("═══════════════════════════════════════════════════════\n")
toc()
