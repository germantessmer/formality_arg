# 🌟 e05d_ingresos_limpieza.R 🌟 ####

# OBJETIVO: Imputar ingresos faltantes (RF, checkpoint/resume) + transformaciones
#           auxiliares + limpieza de columnas irrelevantes.
# INPUTS:   PATH_02_PANEL_TAXONOMIA → rdos/datos/02_panel_con_taxonomia.rds
# OUTPUTS:  PATH_03A_PANEL_INGRESOS → rdos/datos/03a_panel_ingresos_limpio.rds
# NOTA:     e05e calculará ICH sobre este output (variables vivienda RAW
#           se conservan hasta 03b, que las elimina tras calcular el índice).
#
# OPTIMIZACIONES (heredadas de LEGACY v2.0):
#   [1] Checkpoint/Resume: detecta cache de imputación, saltea RF si ya corrió
#   [2] RAM adaptativa: reduce num.trees si memoria disponible < umbrales
#   [3] missRanger 1 iteración implícita: suficiente para predictores auxiliares
#   [4] merge por match() in-place: evita duplicar datos en RAM (Windows)
#   [5] gc() pre-emptivo antes de cada paso pesado

# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyverse)
  library(tictoc)
  library(missRanger)
  library(ranger)
  library(data.table)
})

# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e05d [Ingresos + Limpieza]")
start_time <- Sys.time()
cat("═══════════════════════════════════════════════════════\n")
cat("🚀 e05d iniciado:", as.character(start_time), "\n")
cat("═══════════════════════════════════════════════════════\n\n")


# 🪫 0. Diagnóstico de RAM disponible ------------------------------------------
.get_ram_libre_gb <- function() {
  tryCatch({
    if (requireNamespace("ps", quietly = TRUE)) {
      mem <- ps::ps_system_memory()
      return(mem$avail / (1024^3))  # bytes → GB
    }
    NA_real_
  }, error = function(e) NA_real_)
}

ram_libre <- .get_ram_libre_gb()

# D-049: si la RAM no se puede medir, el pipeline se detiene; nunca se asume un valor
# (antes se suponían 4,5 GB "modo MEDIO", un parámetro inventado por la máquina del día).
hard_stop(!is.na(ram_libre),
          "No se pudo medir la RAM libre (ps::ps_system_memory): no se asume ningún valor (D-049); verificar el paquete ps y relanzar")
cat(sprintf("🖥️  RAM disponible: %.1f GB\n", ram_libre))

# D-049 (2026-10-23): los árboles de los bosques de imputación son CONSTANTES
# (config/parametros.R), no una función de la RAM libre. La versión anterior
# ("RAM adaptativa": 10/30, 15/40 o 20/50 según la memoria del momento) hacía
# que la imputación de ingresos, y todo lo que sigue, dependiera de la máquina
# del día: la corrida del 23/10 (5,1 GB libres → 15/40) no reprodujo a la del
# 22/10 (3,7 GB → 10/30). Los valores fijos son los de todas las corridas
# citadas (10/30). Si la RAM no alcanza, el pipeline se detiene: nunca degrada.
hard_stop(ram_libre >= RAM_MINIMA_GB,
          sprintf("RAM libre %.1f GB < %.1f GB (RAM_MINIMA_GB): liberar memoria y relanzar; no se reducen los árboles (D-049)",
                  ram_libre, RAM_MINIMA_GB),
          id = "F-RAM", valor = ram_libre, umbral = RAM_MINIMA_GB, metrica = "RAM libre (GB)", universo = "máquina")
.rf_params <- list(trees_missranger = RF_TREES_MISSRANGER_INGRESOS,
                   trees_ranger     = RF_TREES_RANGER_INGRESOS,
                   label            = sprintf("fijos (D-049): %d / %d", RF_TREES_MISSRANGER_INGRESOS, RF_TREES_RANGER_INGRESOS))

cat(sprintf("⚙️  Árboles de imputación %s → missRanger trees: %d | ranger trees: %d\n\n",
            .rf_params$label, .rf_params$trees_missranger, .rf_params$trees_ranger))


# 🪫 1. Carga de datos ---------------------------------------------------------
cat("📂 Cargando panel con taxonomía...\n")

hard_stop(file.exists(PATH_02_PANEL_TAXONOMIA),
          "No existe 02_panel_con_taxonomia.rds. Ejecutar e05c primero.")

datos <- readRDS(PATH_02_PANEL_TAXONOMIA)

cat("✅ Panel cargado:", format(nrow(datos), big.mark = ","), "observaciones x",
    ncol(datos), "variables\n\n")


# 🪫 2. Imputación de ingresos -------------------------------------------------
cat("💰 Imputando ingresos faltantes...\n")

# Limpiar códigos especiales
datos <- datos %>%
  mutate(
    ingreso_total_individual      = limpiar_ingresos(ingreso_total_individual),
    ingreso_real_total_individual = limpiar_ingresos(ingreso_real_total_individual)
  )

# Path del checkpoint (mismo directorio que los datos)
.cache_imp_path <- file.path(DIR_DATOS, "cache_03a_imputacion_ingresos.rds")

# Preparar subset para imputación (solo ocupados con sección válida)
cat("   Preparando subset ocupados...\n")
ocupados <- datos %>%
  filter(pea_flag,
         !is.na(seccion),
         seccion != "No aplica (No PEA)",
         seccion != "Sin Experiencia Previa") %>%
  transmute(
    id_individuo,
    ingreso_target = ingreso_real_total_individual,
    edad           = zap_num(edad),
    sexo           = as.factor(zap_chr(sexo)),
    nivel_educ     = as.factor(zap_chr(nivel_educ_obtenido2)),
    aglomerado     = as.factor(zap_chr(aglomerado)),
    seccion        = as.factor(as.character(seccion)),
    calificacion   = as.factor(as.character(calificacion)),
    antiguedad     = zap_num(antiguedad)
  )

n_nas_ingreso <- sum(is.na(ocupados$ingreso_target))

if (n_nas_ingreso > 0) {
  cat("   Imputando", format(n_nas_ingreso, big.mark = ","), "ingresos faltantes...\n")

  # ── Checkpoint: intentar cargar imputación previa ──────────────────────────
  if (file.exists(.cache_imp_path)) {
    cat("   📦 Checkpoint detectado. Validando compatibilidad...\n")
    cached_imp <- tryCatch(readRDS(.cache_imp_path), error = function(e) NULL)

    .cache_valid <- !is.null(cached_imp) &&
      is.data.frame(cached_imp) &&
      "id_individuo"         %in% names(cached_imp) &&
      "ingreso_real_imputado" %in% names(cached_imp) &&
      nrow(cached_imp) == nrow(ocupados)

    if (.cache_valid) {
      cat("   ✅ Checkpoint válido. Saltando RF (ya fue calculado).\n")
      df_ing_resultado <- cached_imp
      rm(cached_imp, ocupados); gc(verbose = FALSE)
    } else {
      cat("   ⚠️  Checkpoint inválido o incompatible. Recalculando...\n")
      rm(cached_imp); gc(verbose = FALSE)
      .cache_valid <- FALSE
    }
  } else {
    .cache_valid <- FALSE
  }

  # ── Calcular si no hay checkpoint válido ───────────────────────────────────
  if (!.cache_valid) {

    gc(verbose = FALSE)

    # Imputar predictores (1 iteración: suficiente para auxiliares)
    cat("   Imputando predictores auxiliares (missRanger, iter=1)...\n")
    x_imp <- ocupados %>%
      select(-id_individuo, -ingreso_target) %>%
      missRanger(
        pmm.k       = PMM_K,
        num.trees   = .rf_params$trees_missranger,
        seed        = SEED_GLOBAL,
        verbose     = 0,
        num.threads = N_CORES
      )

    df_ing <- bind_cols(
      ocupados %>% select(id_individuo, ingreso_target),
      x_imp
    )

    rm(x_imp, ocupados); gc(verbose = FALSE)

    # Entrenar RF sobre casos con ingreso observado
    train_idx  <- which(!is.na(df_ing$ingreso_target) & df_ing$ingreso_target > 0)
    target_idx <- which(is.na(df_ing$ingreso_target) | df_ing$ingreso_target <= 0)

    if (length(target_idx) > 0 && length(train_idx) > IMPUTACION_N_MIN_TRAIN) {
      cat(sprintf("   Entrenando RF (%s casos, %d trees)...\n",
                  format(length(train_idx), big.mark = ","), .rf_params$trees_ranger))

      gc(verbose = FALSE)

      rf_ing <- ranger(
        ingreso_target ~ .,
        data          = df_ing %>% select(-id_individuo) %>% slice(train_idx),
        num.trees     = .rf_params$trees_ranger,
        mtry          = RF_ING_MTRY,
        importance    = "none",
        min.node.size = RF_ING_MIN_NODE,
        seed          = SEED_GLOBAL,
        num.threads   = N_CORES
      )

      cat("   Prediciendo...\n")
      pred_ing <- predict(
        rf_ing,
        data = df_ing %>% select(-id_individuo, -ingreso_target) %>% slice(target_idx)
      )$predictions

      df_ing$ingreso_target[target_idx] <- pmax(pred_ing, 0)

      rm(rf_ing, pred_ing); gc(verbose = FALSE)
    }

    # Preparar resultado para checkpoint y merge
    df_ing_resultado <- df_ing %>%
      select(id_individuo, ingreso_real_imputado = ingreso_target)

    # Guardar checkpoint
    cat("   💾 Guardando checkpoint de imputación...\n")
    tryCatch(
      saveRDS(df_ing_resultado, .cache_imp_path, compress = FALSE),
      error = function(e) cat("   ⚠️  No se pudo guardar checkpoint:", conditionMessage(e), "\n")
    )

    rm(df_ing, train_idx, target_idx); gc(verbose = FALSE)
  }

  # ── Merge por match() in-place (evita fragmentación de RAM en Windows) ──────
  cat("   Mergeando (match in-place)...\n")

  idx <- match(datos$id_individuo, df_ing_resultado$id_individuo)
  datos$ingreso_real_final <- coalesce(
    df_ing_resultado$ingreso_real_imputado[idx],
    datos$ingreso_real_total_individual
  )

  rm(df_ing_resultado, idx); gc(verbose = FALSE)

  # Limpiar checkpoint tras merge exitoso
  if (file.exists(.cache_imp_path)) {
    file.remove(.cache_imp_path)
    cat("   🗑️  Checkpoint limpiado\n")
  }

  cat("   ✅ Ingresos imputados\n\n")

} else {
  datos <- datos %>%
    mutate(ingreso_real_final = ingreso_real_total_individual)
  cat("   ✅ Sin NAs en ingresos (skip RF)\n\n")
}


# 🪫 3. Transformaciones finales -----------------------------------------------
cat("🔎 Creando transformaciones finales...\n")

# Transformación 1: edad al cuadrado
datos <- datos %>%
  mutate(edad_cuadrado = edad^2)

cat("✅ edad_cuadrado creada\n")

# Transformación 2: lugar_nacimiento (recodificación a 3 categorías)
datos <- datos %>%
  mutate(
    lugar_nacimiento = case_when(
      lugar_nacimiento %in% c("Localidad", "Provincia", "Otra provincia") ~ "Argentina",
      lugar_nacimiento == "País limítrofe" ~ "Pais_Limitrofe",
      lugar_nacimiento == "Otro país"      ~ "Otro_Pais",
      TRUE                                 ~ NA_character_
    )
  )

cat("✅ lugar_nacimiento recodificado (Argentina, Pais_Limitrofe, Otro_Pais)\n\n")


# 🪫 4. Limpieza de columnas irrelevantes --------------------------------------
cat("🧹 Limpiando columnas irrelevantes...\n")

n_cols_antes <- ncol(datos)

# Variables a mantener (núcleo estratégico + variables LASSO + proxies)
vars_core <- c(

  # IDs (12)
  "id_individuo", "id_individuo_hist", "id_hogar",
  "periodo_id", "periodo_num", "periodo", "anio", "trimestre",
  "codusu", "nro_hogar", "componente", "mas_500",

  # Demográficas (10)
  "edad", "edad_cuadrado", "sexo", "aglomerado", "region", "pondera",
  "parentesco", "estado_civil", "alfabetizacion", "lugar_nacimiento",

  # Educación (5)
  "nivel_educ_obtenido2", "asistencia_escuela", "tipo_escuela",
  "nivel_educ_cursado", "anio_aprobado",

  # Laborales (7)
  "seccion", "calificacion", "antiguedad",
  "condicion_actividad", "pea_flag",
  "categoria_ocupacional", "nbi",

  # Hogar y Estructura (5)
  "miembros_hogar", "menores10", "mayores10",
  "principal_tareas_hogar", "otros_tareas_hogar",

  # Económicas (4)
  "ingreso_real_final", "ingreso_real_total_individual",
  "ingreso_total_individual", "ingreso_real_capita_familiar",

  # Vivienda RAW — conservar para e05e (ICH), se eliminan allí
  "tipo_vivienda", "nro_ambientes_vivienda", "tipo_piso", "tipo_techo",
  "revestimiento_techo", "suministro_agua", "acceso_agua", "banio",
  "lugar_banio", "caract_banio", "tipo_desague", "combustible_cocina",
  "regimen_tenencia", "garage", "lavadero",

  # Formalidad oficial (1)
  "formalidad_empleo",

  # Fuentes de vida (11)
  "vive_alquiler", "vive_ganancias_negocio", "vive_renta_financiera",
  "vive_beca", "vive_cuota_alimenticia", "vive_ayuda_personas", "vive_ahorros",
  "vive_prestamos_personas", "vive_prestamos_financieros",
  "vive_financiamiento", "vive_venta_bienes", "vive_otro_ingreso"
)

# CRÍTICO: agregar TODAS las variables busca_trabajo_* dinámicamente
vars_busca <- names(datos)[str_detect(names(datos), "^busca_trabajo")]
vars_core  <- union(vars_core, vars_busca)

# Seleccionar solo columnas relevantes
datos <- datos %>%
  select(any_of(vars_core))

n_cols_despues <- ncol(datos)
pct_reduccion  <- round(100 * (n_cols_antes - n_cols_despues) / n_cols_antes, 1)

cat("✅ Columnas reducidas:", n_cols_antes, "→", n_cols_despues,
    "(reducción:", pct_reduccion, "%)\n")
cat("   Incluye variables vivienda RAW para e05e\n\n")


# 🪫 5. Guardado ---------------------------------------------------------------
cat("💾 Guardando resultado...\n")

gc(verbose = FALSE)

saveRDS(datos, PATH_03A_PANEL_INGRESOS)

cat("✅ Guardado:", PATH_03A_PANEL_INGRESOS, "\n")
cat("   Dimensiones:", format(nrow(datos), big.mark = ","), "x", ncol(datos), "\n")
cat("   Tamaño en memoria:", format(object.size(datos), units = "MB"), "\n\n")


# 📑 CHECKLIST SCRIPT 03a ------------------------------------------------------
cat("═══════════════════════════════════════════════════════\n")
cat("📑 CHECKLIST SCRIPT 03a:\n")
cat("═══════════════════════════════════════════════════════\n")
cat("   [✅] Árboles de imputación", .rf_params$label, "\n")
cat("   [✅] Ingresos imputados (RF ocupados, checkpoint/resume)\n")
cat("   [✅] edad_cuadrado creada\n")
cat("   [✅] lugar_nacimiento recodificado (3 categorías)\n")
cat("   [✅] Columnas reducidas:", n_cols_antes, "→", n_cols_despues, "\n")
cat("   [✅] Variables vivienda RAW conservadas (para ICH en 03b)\n")
cat("   [✅] busca_trabajo_* incluidas dinámicamente\n")
cat("   [", if (file.exists(PATH_03A_PANEL_INGRESOS)) "✅" else "❌",
    "] Output: ", basename(PATH_03A_PANEL_INGRESOS), "\n", sep = "")
cat("═══════════════════════════════════════════════════════\n\n")

cat("🎯 SIGUIENTE PASO: Ejecutar e05e_ich.R\n\n")


# ⌛ Tiempo final ---------------------------------------------------------------
end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "secs"))
cat("═══════════════════════════════════════════════════════\n")
cat("✅ e05d finalizado:", as.character(end_time), "\n")
cat("⏱️  Tiempo total:", round(elapsed / 60, 1), "minutos\n")
cat("═══════════════════════════════════════════════════════\n")

toc()
