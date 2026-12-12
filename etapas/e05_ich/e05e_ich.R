# 🌟 e05e_ich.R 🌟 ####
#
# OBJETIVO:  Calcular ICH (Índice de Calidad Habitacional) para todo el panel
#            histórico mediante MCA sobre 10 indicadores de vivienda.
#            Mergear ich_score al panel, eliminar variables RAW y generar contrato.
#
# INPUTS:    PATH_03A_PANEL_INGRESOS → rdos/datos/03a_panel_ingresos_limpio.rds
#
# OUTPUTS:   PATH_03B_PANEL_ICH     → rdos/datos/03b_panel_base_completo.rds
#            PATH_CONTRATO_03B      → rdos/contratos/e05e_contrato_ich.rds
#
# NOTA:      Requiere haber ejecutado e05d_ingresos_limpieza.R primero.
#            OpenBLAS activo → MCA usa múltiples núcleos automáticamente.
#            Checkpoint/Resume: saltea SVD si cache válido ya existe.


# 📚 Librerías -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyverse)
  library(tictoc)
  library(missRanger)
  library(FactoMineR)
})


# 🔧 Cargar configuración y funciones ------------------------------------------
source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))


# ⌛ Inicio contador de tiempo -------------------------------------------------
tic("e05e [ICH]")
start_time <- Sys.time()
cat("═══════════════════════════════════════════════════════\n")
cat("🚀 e05e iniciado:", as.character(start_time), "\n")
cat("═══════════════════════════════════════════════════════\n\n")


# 🪫 0. Verificación entorno de cómputo ---------------------------------------
cat("🖥️  Verificando entorno de cómputo...\n")

# OpenBLAS: si está activo, MCA() usa múltiples núcleos automáticamente
blas_info      <- tryCatch(sessionInfo()$BLAS, error = function(e) "")
openblas_activo <- grepl("openblas|libopenblas", tolower(blas_info))

cat(sprintf("   BLAS detectado: %s\n",
            if (nchar(blas_info) > 0) blas_info else "(no detectado)"))
informe("I-MAQUINA", if (openblas_activo) "OpenBLAS activo (MCA multihilo)" else "OpenBLAS inactivo (MCA en 1 hilo)",
        "BLAS de la máquina", "máquina")

# RAM disponible (sin wmic)
ram_libre <- tryCatch({
  if (requireNamespace("ps", quietly = TRUE)) {
    ps::ps_system_memory()$avail / (1024^3)
  } else NA_real_
}, error = function(e) NA_real_)

# D-049: si la RAM no se puede medir, el pipeline se detiene; nunca se asume un valor
# (antes se suponían 4,5 GB "modo MEDIO", un parámetro inventado por la máquina del día).
hard_stop(!is.na(ram_libre),
          "No se pudo medir la RAM libre (ps::ps_system_memory): no se asume ningún valor (D-049); verificar el paquete ps y relanzar")
cat(sprintf("   RAM disponible: %.1f GB\n", ram_libre))

# D-049 (2026-10-23): árboles CONSTANTES (config/parametros.R), no una función de
# la RAM libre. La "RAM adaptativa" (10, 15 o 20 árboles según la memoria del
# momento) cambiaba la imputación de los indicadores de vivienda y con ella los
# autovalores de la MCA y el ICH (4.º decimal): la corrida del 23/10 no reprodujo
# a la del 22/10. El valor fijo es el de todas las corridas citadas (10). Si la
# RAM no alcanza, el pipeline se detiene: nunca degrada.
hard_stop(ram_libre >= RAM_MINIMA_GB,
          sprintf("RAM libre %.1f GB < %.1f GB (RAM_MINIMA_GB): liberar memoria y relanzar; no se reducen los árboles (D-049)",
                  ram_libre, RAM_MINIMA_GB),
          id = "F-RAM", valor = ram_libre, umbral = RAM_MINIMA_GB, metrica = "RAM libre (GB)", universo = "máquina")
.rf_params <- list(trees = RF_TREES_MISSRANGER_ICH,
                   label = sprintf("fijos (D-049): %d", RF_TREES_MISSRANGER_ICH))

cat(sprintf("   Árboles de imputación %s → missRanger trees: %d\n\n",
            .rf_params$label, .rf_params$trees))


# 🪫 1. Carga de datos ---------------------------------------------------------
cat("📂 Cargando panel con ingresos...\n")

hard_stop(file.exists(PATH_03A_PANEL_INGRESOS),
          "No existe 03a_panel_ingresos_limpio.rds. Ejecutar e05d primero.")

datos <- readRDS(PATH_03A_PANEL_INGRESOS)

cat("✅ Panel cargado:", format(nrow(datos), big.mark = ","), "observaciones\n\n")


# 🪫 2. Construcción ICH -------------------------------------------------------
cat("🏠 Construyendo ICH (índice calidad habitacional)...\n\n")

.cache_ich_path <- file.path(DIR_DATOS, "03b_cache_ich_scores.rds")

vars_ind <- c("ind_tipo_vivienda", "ind_nro_ambientes", "ind_tipo_piso",
              "ind_calidad_techo", "ind_agua", "ind_saneamiento",
              "ind_combustible", "ind_tenencia", "ind_tiene_garage",
              "ind_tiene_lavadero")

# ── Checkpoint: intentar cargar ICH ya calculado ──────────────────────────────
if (file.exists(.cache_ich_path)) {
  cat("   📦 Checkpoint ICH detectado. Validando...\n")
  cached_ich <- tryCatch(readRDS(.cache_ich_path), error = function(e) NULL)

  n_hogares_esperados <- datos %>%
    distinct(id_hogar, periodo_id) %>%
    nrow()

  .cache_valid <- !is.null(cached_ich) &&
    is.data.frame(cached_ich) &&
    all(c("id_hogar", "periodo_id", "ich_score") %in% names(cached_ich)) &&
    nrow(cached_ich) == n_hogares_esperados

  if (.cache_valid) {
    cat("   ✅ Checkpoint válido. Saltando MCA (ya fue calculado).\n")
    hogar_ich <- cached_ich
    rm(cached_ich); gc(verbose = FALSE)
  } else {
    cat("   ⚠️  Checkpoint inválido. Recalculando...\n")
    rm(cached_ich); gc(verbose = FALSE)
    .cache_valid <- FALSE
  }
} else {
  .cache_valid <- FALSE
}

# ── Calcular ICH si no hay checkpoint válido ──────────────────────────────────
if (!.cache_valid) {

  # 2.1. Dataset a nivel hogar
  cat("   📊 Agregando a nivel hogar...\n")

  hogar_base <- datos %>%
    group_by(id_hogar, periodo_id) %>%
    slice(1) %>%
    ungroup() %>%
    transmute(
      id_hogar,
      periodo_id,
      pondera                = zap_num(pondera),
      tipo_vivienda          = zap_chr(tipo_vivienda),
      nro_ambientes_vivienda = zap_num(nro_ambientes_vivienda),
      tipo_piso              = zap_chr(tipo_piso),
      tipo_techo             = zap_chr(tipo_techo),
      revestimiento_techo    = zap_chr(revestimiento_techo),
      suministro_agua        = zap_chr(suministro_agua),
      acceso_agua            = zap_chr(acceso_agua),
      banio                  = zap_chr(banio),
      lugar_banio            = zap_chr(lugar_banio),
      caract_banio           = zap_chr(caract_banio),
      tipo_desague           = zap_chr(tipo_desague),
      combustible_cocina     = zap_chr(combustible_cocina),
      regimen_tenencia       = zap_chr(regimen_tenencia),
      garage                 = zap_chr(garage),
      lavadero               = zap_chr(lavadero)
    )

  cat("   ✅ Dataset hogar:", format(nrow(hogar_base), big.mark = ","), "hogares\n\n")

  # 2.2. Indicadores binarios
  cat("   🔨 Creando indicadores de vivienda...\n")

  # D-113 (n.º 44, «Los cinco»): lista cerrada de valores crudos, tabulada por el ensayo E1
  # (docs/evidencia/D113/E1_valores_crudos.csv). Un valor fuera de la lista frena: nada cae por defecto.
  # «N/S - Dpto. horizontal» de tipo_techo no es no respuesta: es la categoría de INDEC para el departamento en
  # propiedad horizontal; sigue como hoy, por revestimiento_techo (respondido en esas filas, ver E1).
  e05e_nr <- c("Ns/Nr", "No corresponde")
  e05e_valores <- list(
    tipo_piso           = c("Terminado", "Sin terminación", "Suelto", "Otro", e05e_nr),
    tipo_techo          = c("Baldosa", "Membrana", "Teja", "Chapa metal", "Chapa plástica", "Chapa cartón",
                            "Material endeble", "N/S - Dpto. horizontal", "No corresponde"),
    revestimiento_techo = c("Si", "No", e05e_nr),
    combustible_cocina  = c("Red", "Tubo", "Combustión", "Otro", e05e_nr),
    regimen_tenencia    = c("Propietario todo", "Propietario vivienda", "Inquilino", "Ocupante de hecho",
                            "Ocupante dependencia", "Ocupante gratuito", "Ocupante servicios", "Sucesión", "Otro",
                            "No corresponde"))  # HC documentado: lista cerrada de D-113, salida de E1 (4/12/2026)
  for (e05e_v in names(e05e_valores)) {
    e05e_fuera <- setdiff(unique(stats::na.omit(hogar_base[[e05e_v]])), e05e_valores[[e05e_v]])
    hard_stop(length(e05e_fuera) == 0,
              paste0("D-113: valor crudo fuera de la lista cerrada en ", e05e_v, ": ",
                     paste(e05e_fuera, collapse = ", ")))
  }
  e05e_amb <- hogar_base$nro_ambientes_vivienda
  hard_stop(all(is.na(e05e_amb) | (e05e_amb >= 0 & e05e_amb == round(e05e_amb))),
            "D-113: nro_ambientes_vivienda con valores que no son enteros no negativos")
  rm(e05e_v, e05e_fuera, e05e_amb)

  hogar_ind <- hogar_base %>%
    mutate(
      ind_tipo_vivienda = case_when(
        tipo_vivienda %in% c("Ns/Nr", "No corresponde") ~ NA_character_,
        tipo_vivienda == "Casa"                          ~ "casa",
        tipo_vivienda == "Departamento"                  ~ "departamento",
        TRUE                                             ~ "otro_tipo_vivienda"
      ),
      # D-113: el 0, el 99 y el faltante son no respuesta (NA, los imputa missRanger)
      ind_nro_ambientes = case_when(
        is.na(nro_ambientes_vivienda) | nro_ambientes_vivienda %in% c(0, 99) ~ NA_character_,
        nro_ambientes_vivienda >= 5                                          ~ "5_mas_ambientes",
        nro_ambientes_vivienda %in% 1:4                                      ~ paste0(nro_ambientes_vivienda, "_ambientes")
      ),
      ind_tipo_piso = case_when(
        tipo_piso == "Terminado"                 ~ "piso_alta_calidad",
        tipo_piso == "Sin terminación"           ~ "piso_mediana_calidad",
        tipo_piso %in% c("Suelto", "Otro")       ~ "piso_precario",
        is.na(tipo_piso) | tipo_piso %in% e05e_nr ~ NA_character_
      ),
      ind_calidad_techo = case_when(
        is.na(tipo_techo) | tipo_techo == "No corresponde"    ~ NA_character_,
        tipo_techo %in% c("Baldosa", "Membrana", "Teja")      ~ "techo_alta_solidez",
        revestimiento_techo == "Si"                           ~ "techo_calidad_media",
        revestimiento_techo == "No"                           ~ "techo_precario",
        is.na(revestimiento_techo) | revestimiento_techo %in% e05e_nr ~ NA_character_
      ),
      ind_agua = ifelse(
        suministro_agua == "Red" & acceso_agua == "En vivienda",
        "agua_red_interior", "agua_exterior"
      ),
      ind_saneamiento = ifelse(
        banio == "Si" & lugar_banio == "En vivienda" &
          caract_banio == "Con botón" &
          stringr::str_detect(tipo_desague, "Cloaca"),
        "saneamiento_optimo", "saneamiento_deficitario"
      ),
      ind_combustible = case_when(
        combustible_cocina == "Red"                                 ~ "gas_red",
        combustible_cocina == "Tubo"                                ~ "gas_tubo_garrafa",
        combustible_cocina %in% c("Combustión", "Otro")             ~ "combustible_precario",
        is.na(combustible_cocina) | combustible_cocina %in% e05e_nr ~ NA_character_
      ),
      ind_tenencia = case_when(
        regimen_tenencia %in% c("Propietario todo", "Propietario vivienda") ~ "propietario",
        regimen_tenencia == "Inquilino"                                     ~ "inquilino",
        regimen_tenencia %in% c("Ocupante de hecho", "Ocupante dependencia", "Ocupante gratuito",
                                "Ocupante servicios", "Sucesión", "Otro")   ~ "ocupante_precario",
        is.na(regimen_tenencia) | regimen_tenencia == "No corresponde"      ~ NA_character_
      ),
      ind_tiene_garage   = ifelse(garage   == "Si", "si_garage",   "no_garage"),
      ind_tiene_lavadero = ifelse(lavadero == "Si", "si_lavadero", "no_lavadero")
    ) %>%
    mutate(across(starts_with("ind_"), as.factor))

  # D-113 (n.º 44): los valores crudos de ambientes que no son una cantidad, contados aparte
  e05e_ambientes_crudo <- c(n_99 = sum(hogar_base$nro_ambientes_vivienda %in% 99),
                            n_0  = sum(hogar_base$nro_ambientes_vivienda %in% 0),
                            n_na = sum(is.na(hogar_base$nro_ambientes_vivienda)))
  rm(hogar_base); gc(verbose = FALSE)
  cat("   ✅ 10 indicadores creados\n\n")

  # 2.3. Imputación RF (solo si hay NAs)
  cat("   🤖 Imputando indicadores faltantes...\n")
  na_count <- sapply(hogar_ind[vars_ind], function(x) sum(is.na(x)))
  # D-113 (n.º 44, pedido de Paper 19): no respuesta por indicador, en registros hogar-período, antes de
  # imputar. missRanger imputa todos los NA de vars_ind, así que imputados = no respuesta.
  e05e_no_respuesta <- data.frame(
    indicador         = vars_ind,
    n_no_respuesta    = unname(na_count),
    n_imputados       = unname(na_count),
    n_total           = nrow(hogar_ind),
    peso_no_respuesta = vapply(vars_ind, function(v) sum(hogar_ind$pondera[is.na(hogar_ind[[v]])]), numeric(1),
                               USE.NAMES = FALSE),
    peso_total        = sum(hogar_ind$pondera),
    stringsAsFactors  = FALSE)

  if (any(na_count > 0)) {
    cat("   Variables con NAs:\n")
    print(na_count[na_count > 0])

    hogar_ind_imp <- hogar_ind %>%
      select(all_of(vars_ind)) %>%
      missRanger(
        pmm.k       = PMM_K,
        num.trees   = .rf_params$trees,
        seed        = SEED_GLOBAL,
        verbose     = 0,
        num.threads = N_CORES
      )

    hogar_ind <- bind_cols(
      hogar_ind %>% select(-all_of(vars_ind)),
      hogar_ind_imp
    )
    rm(hogar_ind_imp); gc(verbose = FALSE)
    cat("   ✅ Indicadores imputados\n\n")
  } else {
    cat("   ✅ Sin NAs (skip RF)\n\n")
  }

  # 2.4. MCA — OpenBLAS paralela automáticamente si está configurado
  cat(sprintf("   📐 Ejecutando MCA (ncp = %d)...\n", MCA_NCP))
  cat("   ⚠️  Esto puede tardar varios minutos\n")

  gc(verbose = FALSE)  # Pre-emptivo: memoria contigua para matrices SVD

  mca_data <- hogar_ind %>% select(all_of(vars_ind))
  # D-113 (n.º 44, pedido de Paper 19): K categorías y J indicadores de la MCA (el paper escribe 1/(K−J)),
  # la lista de categorías con su frecuencia ponderada y la suma de pesos (freno de los momentos, n.º 43)
  e05e_K <- sum(vapply(mca_data, nlevels, integer(1)))
  e05e_J <- ncol(mca_data)
  # Freno de D-113: con la lista cerrada solo desaparecen «0_ambientes» y «NA_ambientes» (E1: K vigente 30)
  hard_stop(e05e_K == 28L && e05e_J == 10L,
            paste0("D-113: la MCA debería tener K = 28 categorías y J = 10 indicadores (ensayo E1); tiene K = ",
                   e05e_K, " y J = ", e05e_J))  # HC documentado: K y J que fija el ensayo E1 de D-113
  e05e_categorias_mca <- bind_rows(lapply(names(mca_data), function(v) {
    data.frame(indicador = v, categoria = levels(mca_data[[v]]),
               frecuencia_ponderada = as.vector(tapply(hogar_ind$pondera, mca_data[[v]], sum)),
               n = as.vector(table(mca_data[[v]])), stringsAsFactors = FALSE)
  }))
  e05e_suma_pesos_mca <- sum(hogar_ind$pondera)
  cat(sprintf("   MCA: K = %d categorías, J = %d indicadores\n", e05e_K, e05e_J))

  mca_fit <- MCA(
    mca_data,
    ncp   = MCA_NCP,
    graph = FALSE,
    row.w = hogar_ind$pondera
  )

  # Decisión (f) de Germán, 8/12/2026 (Tesis 33): coordenadas y cos² de las categorías sobre la dimensión 1 en el
  # contrato, para que el orden de calidad que afirman el cap. 5 (l. 77 y nota de l. 85) y el paper (l. 2070) salga
  # de un campo y no de la figura. Las filas de var$coord siguen el orden de categorias_mca (indicador, nivel).
  e05e_coord_dim1 <- data.frame(
    indicador = rep(names(mca_data), vapply(mca_data, nlevels, integer(1))),
    categoria = unlist(lapply(mca_data, levels), use.names = FALSE),
    etiqueta  = rownames(mca_fit$var$coord),
    coord     = unname(mca_fit$var$coord[, 1]),
    cos2      = unname(mca_fit$var$cos2[, 1]),
    stringsAsFactors = FALSE)
  hard_stop(nrow(e05e_coord_dim1) == e05e_K,
            "e05e: las coordenadas de la MCA no tienen una fila por categoría")

  dim1_scores <- mca_fit$ind$coord[, 1]
  ich_min     <- min(dim1_scores)
  ich_max     <- max(dim1_scores)
  ich_score   <- 100 - ((dim1_scores - ich_min) / (ich_max - ich_min)) * 100

  hogar_ind$ich_score <- ich_score

  cat("   ✅ MCA completado\n")
  cat("   Varianza explicada (dim1):", round(mca_fit$eig[1, 2], 1), "%\n\n")

  rm(mca_data, dim1_scores, ich_min, ich_max, ich_score); gc(verbose = FALSE)

  # Preparar tabla para checkpoint y merge
  hogar_ich <- hogar_ind %>% select(id_hogar, periodo_id, ich_score)

  # Guardar checkpoint
  cat("   💾 Guardando checkpoint ICH...\n")
  tryCatch(
    saveRDS(hogar_ich, .cache_ich_path, compress = FALSE),
    error = function(e) cat("   ⚠️  No se pudo guardar checkpoint:", conditionMessage(e), "\n")
  )

  rm(hogar_ind); gc(verbose = FALSE)
}

# Guardar var_explicada para contrato (necesaria fuera del bloque)
var_explicada_dim1 <- if (exists("mca_fit")) {
  mca_fit$eig[1, 2]
} else {
  NA_real_
}
control("A-MCA-DIM1", var_explicada_dim1, DIAG_MCA_DIM1_MIN, ">=",
        "varianza explicada por la dimensión 1 de la MCA (%)", "hogares del panel")

# Persistir mca_fit para diagnósticos en 03c (se elimina después)
if (exists("mca_fit")) {
  .path_mca_fit <- file.path(DIR_MODELOS, "e05e_mca_fit.rds")
  saveRDS(mca_fit, .path_mca_fit)
  cat("   💾 mca_fit guardado:", basename(.path_mca_fit), "\n")
  rm(mca_fit)
}


# 🪫 3. Merge ICH → panel completo --------------------------------------------
cat("   🔗 Mergeando ICH al panel completo...\n")

# match() en lugar de left_join: evita duplicar datos en memoria
.key_panel <- paste0(datos$id_hogar,     "_", datos$periodo_id)
.key_hogar <- paste0(hogar_ich$id_hogar, "_", hogar_ich$periodo_id)
idx <- match(.key_panel, .key_hogar)

datos$ich_score <- hogar_ich$ich_score[idx]

rm(hogar_ich, idx, .key_panel, .key_hogar); gc(verbose = FALSE)

# Limpiar checkpoint tras merge exitoso
if (file.exists(.cache_ich_path)) {
  file.remove(.cache_ich_path)
  cat("   🗑️  Checkpoint limpiado\n")
}

cat("   ✅ ICH agregado al panel\n\n")


# 🪫 4. Validaciones -----------------------------------------------------------
cat("🔎 Validaciones finales...\n\n")

na_ich     <- sum(is.na(datos$ich_score))
pct_ich_ok <- round(100 * (1 - na_ich / nrow(datos)), 1)
cat("📊 ICH completitud:", pct_ich_ok, "% (", format(na_ich, big.mark = ","), "NAs)\n")
control("A-ICH-COMPLET", pct_ich_ok, DIAG_ICH_COMPLETITUD_MIN, ">=", "completitud del ICH (%)", "panel entero",
        n = nrow(datos))

cor_subset <- datos %>%
  filter(!is.na(ich_score), !is.na(ingreso_real_final), ingreso_real_final > 0) %>%
  sample_n(min(50000, n()))

cor_ich_ingreso <- cor(cor_subset$ich_score,
                       log(cor_subset$ingreso_real_final + 1),
                       use = "complete.obs")

cat("📊 Correlación ICH-log(ingreso):", round(cor_ich_ingreso, 3), "\n")
control("A-ICH-COR", cor_ich_ingreso, DIAG_COR_ICH_INGRESO, "entre", "cor(ICH, log ingreso)",
        "submuestra de hasta 50.000 con ingreso > 0", n = nrow(cor_subset))

rm(cor_subset); gc(verbose = FALSE)
cat("\n")

# D-113 (n.º 43): momentos del ICH sobre todos los hogar-período, ponderados con el pondera del hogar
# (la unidad y el peso de la MCA, row.w). Hasta D-113 los calculaba e05f sobre hasta 50.000 personas
# al azar sin ponderar. Mismos nombres y redondeo de antes (los leen generar_variables.R y el paper).
hard_stop(exists("e05e_K"),
          "e05e (D-113): el ICH salió del checkpoint (03b_cache_ich_scores.rds): K, J y la no respuesta no se calcularon; borrar el checkpoint y relanzar")
e05e_hp <- datos %>%
  group_by(id_hogar, periodo_id) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(ich_score, pondera = zap_num(pondera))
hard_stop(abs(sum(e05e_hp$pondera) - e05e_suma_pesos_mca) < 1e-6 * e05e_suma_pesos_mca,
          "e05e (D-113): la suma de pesos de los hogar-período no reproduce la de la MCA")
e05e_hp <- e05e_hp %>% filter(!is.na(ich_score))
e05e_mu <- sum(e05e_hp$ich_score * e05e_hp$pondera) / sum(e05e_hp$pondera)
e05e_q  <- cuantil_ponderado(e05e_hp$ich_score, e05e_hp$pondera, c(0.10, 0.25, 0.50, 0.75, 0.90))
ich_distribution <- list(
  mean   = round(e05e_mu, 1),
  median = round(unname(e05e_q["p50"]), 1),
  sd     = round(sqrt(sum(e05e_hp$pondera * (e05e_hp$ich_score - e05e_mu)^2) / sum(e05e_hp$pondera)), 1),
  p10    = round(unname(e05e_q["p10"]), 1),
  p25    = round(unname(e05e_q["p25"]), 1),
  p75    = round(unname(e05e_q["p75"]), 1),
  p90    = round(unname(e05e_q["p90"]), 1),
  n           = nrow(e05e_hp),
  unidad      = "hogar_periodo",
  ponderacion = "pondera del hogar (row.w de la MCA)"
)
cat(sprintf("📊 ICH (hogar-período, ponderado): media %.1f | mediana %.1f | sd %.1f | n %d\n",
            ich_distribution$mean, ich_distribution$median, ich_distribution$sd, ich_distribution$n))
rm(e05e_hp)


# 🪫 5. Limpieza variables vivienda RAW ----------------------------------------
cat("🧹 Eliminando variables vivienda RAW (ya calculado ICH)...\n")

vars_vivienda_raw <- c(
  "tipo_vivienda", "nro_ambientes_vivienda", "tipo_piso", "tipo_techo",
  "revestimiento_techo", "suministro_agua", "acceso_agua", "banio",
  "lugar_banio", "caract_banio", "tipo_desague", "combustible_cocina",
  "regimen_tenencia", "garage", "lavadero"
)

datos <- datos %>% select(-any_of(vars_vivienda_raw))

cat("✅ Variables vivienda RAW eliminadas\n")
cat("   Dataset final:", format(ncol(datos), big.mark = ","), "columnas\n\n")


# 🪫 6. Guardado ---------------------------------------------------------------
cat("💾 Guardando resultados...\n")

gc(verbose = FALSE)

saveRDS(datos, PATH_03B_PANEL_ICH)
cat("✅ Panel guardado:", PATH_03B_PANEL_ICH, "\n")
cat("   Dimensiones:", format(nrow(datos), big.mark = ","), "×", ncol(datos), "\n")
cat("   Tamaño:", format(object.size(datos), units = "MB"), "\n\n")

contrato_03b <- list(
  timestamp              = Sys.time(),
  script                 = "e05e_ich.R",
  anio_ini               = ANIO_INI,
  trim_ini               = TRIM_INI,
  anio_fin               = ANIO_FIN,
  trim_fin               = TRIM_FIN,
  periodo_ini            = PERIODO_INI,
  periodo_fin            = PERIODO_FIN,
  N_total                = nrow(datos),
  N_pea                  = sum(datos$pea_flag),
  levels_seccion         = levels(datos$seccion),
  levels_calificacion    = levels(datos$calificacion),
  var_explicada_dim1_mca = var_explicada_dim1,
  cor_ich_ingreso        = cor_ich_ingreso,
  pct_ich_completo       = pct_ich_ok,
  openblas_activo        = openblas_activo,
  path_diccionarios      = PATH_00_DICCIONARIOS,
  path_output            = PATH_03B_PANEL_ICH,
  # D-113 (n.º 43 y 44)
  ich_distribution       = ich_distribution,
  K_categorias           = e05e_K,
  J_indicadores          = e05e_J,
  categorias_mca         = e05e_categorias_mca,
  no_respuesta           = e05e_no_respuesta,
  ambientes_crudo        = e05e_ambientes_crudo,
  # Decisión (f), 8/12/2026: coordenada y cos² de cada categoría sobre la dimensión 1 (orden de calidad del cap. 5)
  coord_dim1             = e05e_coord_dim1
)

saveRDS(contrato_03b, PATH_CONTRATO_03B)
cat("✅ Contrato guardado:", PATH_CONTRATO_03B, "\n\n")


# 📑 7. Checklist de salida ----------------------------------------------------
cat("═══════════════════════════════════════════════════════\n")
cat("📑 CHECKLIST SCRIPT 03b:\n")
cat("═══════════════════════════════════════════════════════\n")
cat("   [✅] OpenBLAS:", if (openblas_activo) "activo (MCA multihilo)" else "no detectado", "\n")
cat("   [✅] ICH calculado para TODO el panel histórico\n")
cat("   [✅] ICH completitud:", pct_ich_ok, "%\n")
cat("   [✅] Correlación ICH-ingreso:", round(cor_ich_ingreso, 3), "\n")
cat("   [✅] Variables vivienda RAW eliminadas\n")
cat("   [✅] Contrato generado (downstream)\n")
cat("   [✅] Output:", basename(PATH_03B_PANEL_ICH), "\n")
cat("═══════════════════════════════════════════════════════\n\n")

cat("🎯 SIGUIENTE PASO: Ejecutar e05f_reporte_base.R (opcional)\n")
cat("   O continuar con Capa 2: e06a_proxies.R\n\n")


# ⌛ Mensaje final -------------------------------------------------------------
end_time <- Sys.time()
elapsed  <- as.numeric(difftime(end_time, start_time, units = "secs"))

cat("═══════════════════════════════════════════════════════\n")
cat("✅ e05e finalizado:", as.character(end_time), "\n")
cat("⏱️  Tiempo total:", round(elapsed / 60, 1), "minutos\n")
cat("═══════════════════════════════════════════════════════\n")

toc()
