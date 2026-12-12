# =============================================================================
# [EN] derivar_capa2.R -- Reproducibility shim: turn a public capa1 EPH quarter into the capa2 form the
#      pipeline reads (vintage D-098, the inputs of the final run D-124), replicating eph_full script 24
# INPUTS:  a per-quarter EPH data.frame with capa1 columns (lowercase names)
# OUTPUTS: the same data.frame with the capa2 derivations and normalizations applied
# =============================================================================
# 🌟 derivar_capa2.R 🌟 ####
#
# OBJETIVO:
#   El paquete público usa las bases EPH de CAPA 1 (formato Dataverse UNR,
#   DOI 10.57715/UNR/BL85Z8). El pipeline consume CAPA 2, que agrega variables
#   derivadas que no se publican y transforma algunas que sí existen. Este módulo
#   lleva capa 1 a la forma capa 2 que leyó la corrida final (D-124):
#
#   (A) DERIVA las dos variables de capa 2 ausentes en capa 1 que usa el pipeline:
#     · nivel_educ_obtenido2  — nivel educativo con evaluación de consistencia
#     · condicion_formalidad  — condición de formalidad/informalidad de ocupados
#   (B) NORMALIZA variables existentes que capa 2 transforma:
#     · sexo — "Hombre/Mujer" -> "Varones/Mujeres"
#     · ingreso_* — <= 0 -> NA salvo las cuatro familiares; las de ocupación principal
#       solo para ocupados; las de dueño sin/con socio según tiene_socios
#     · region, aglomerado — factor -> character
#
#   Réplica de eph_full script/new/24.variables_capa2.R (commit 44783bb, 2026-11-02);
#   las etiquetas de nombre vienen de 25.etiqueta_capa2.R. (C) replica comun/01b.ids.R,
#   (D) las variables de 24 que lee la etapa e11 y (E) comun/34.pobreza_indigencia.R
#   con las canastas regionales del INDEC (insumos/canastas/).
#   Verificado el 2026-12-12: capa 1 + este módulo == capa 2 vintage D-098 en los 37
#   trimestres del panel (mismas filas; mismos valores, clases y niveles en todas las
#   columnas comunes).
#
# COMPORTAMIENTO:
#   Idempotente: sobre datos que ya son capa 2 no cambia nada. Solo deriva una
#   variable si no está y sus dependencias sí. Asume nombres en minúscula.

derivar_vars_capa2 <- function(datos, dir_canastas = here::here("insumos", "canastas")) {

  `%>%` <- dplyr::`%>%`
  tiene <- function(v) all(v %in% names(datos))

  # ── nivel_educ_obtenido2 ────────────────────────────────────────────────────
  # Réplica verbatim de eph_full 24.variables_capa2.R (líneas 50-80)
  if (!"nivel_educ_obtenido2" %in% names(datos) &&
      tiene(c("nivel_educ_obtenido", "nivel_educ_cursado",
              "finalizo_educacion", "anio_aprobado"))) {

    datos <- dplyr::mutate(datos,
      nivel_educ_obtenido = haven::as_factor(nivel_educ_obtenido),
      nivel_educ_cursado  = haven::as_factor(nivel_educ_cursado),

      nivel_educ_obtenido2 = dplyr::case_when(
        # Condiciones originales de 'aux'
        nivel_educ_cursado == "Universitario" & finalizo_educacion == "Si" | nivel_educ_cursado == "Posgrado" ~ "Universitaria Completa",
        nivel_educ_cursado == "Universitario" & finalizo_educacion == "No" ~ "Universitaria Incompleta",
        nivel_educ_cursado == "Terciario" & finalizo_educacion == "Si" ~ "Terciario Completo",
        nivel_educ_cursado == "Terciario" & finalizo_educacion == "No" ~ "Terciario Incompleto",
        nivel_educ_obtenido == "Secundaria Completa" & finalizo_educacion == "Si" ~ "Secundaria Completa",
        nivel_educ_obtenido == "Secundaria Incompleta" & finalizo_educacion == "No" ~ "Secundaria Incompleta",
        nivel_educ_obtenido == "Secundaria Incompleta" & nivel_educ_cursado == "EGB" & finalizo_educacion == "Si" ~ "Secundaria Incompleta",
        nivel_educ_obtenido == "Primaria Completa" & finalizo_educacion == "Si" ~ "Primaria Completa",
        nivel_educ_obtenido == "Primaria Incompleta" & finalizo_educacion == "No" ~ "Primaria Incompleta",
        nivel_educ_obtenido == "Sin instrucción" & nivel_educ_cursado != "Especial" | anio_aprobado == 98 ~ "Sin instrucción",

        # Condiciones originales de 'aux2' (que se aplicaban a los NA de 'aux')
        nivel_educ_cursado %in% c("Primario", "EGB") & anio_aprobado < 7 ~ "Primaria Incompleta",
        nivel_educ_cursado %in% c("Primario", "EGB") & anio_aprobado == 7 ~ "Primaria Completa",
        nivel_educ_obtenido == "Secundaria Incompleta" & nivel_educ_cursado == "EGB" & anio_aprobado %in% 8:9 ~ "Secundaria Incompleta",
        nivel_educ_cursado == "Polimodal" & anio_aprobado < 3 ~ "Secundaria Incompleta",
        nivel_educ_cursado == "Polimodal" & anio_aprobado == 3 ~ "Secundaria Completa",
        nivel_educ_cursado == "Secundario" & anio_aprobado < 5 ~ "Secundaria Incompleta",
        nivel_educ_cursado == "Secundario" & anio_aprobado >= 5 ~ "Secundaria Completa",
        nivel_educ_obtenido == "Secundaria Completa" & nivel_educ_cursado == "EGB" & anio_aprobado %in% 8:9 ~ "Secundaria Incompleta",
        nivel_educ_obtenido == "Secundaria Completa" & nivel_educ_cursado == "Polimodal" & anio_aprobado < 3 ~ "Secundaria Incompleta",
        nivel_educ_obtenido == "Secundaria Completa" & nivel_educ_cursado == "Polimodal" & anio_aprobado == 3 ~ "Secundaria Completa",
        nivel_educ_obtenido == "Secundaria Completa" & nivel_educ_cursado == "Secundario" & anio_aprobado < 5 ~ "Secundaria Incompleta",
        nivel_educ_obtenido == "Secundaria Completa" & nivel_educ_cursado == "Secundario" & anio_aprobado >= 5 ~ "Secundaria Completa",
        TRUE ~ NA_character_ # Mantener como NA si ninguna condición se cumple
      )
    )
    attr(datos$nivel_educ_obtenido2, "label") <- "Nivel educativo con evaluación de consistencia"
  }

  # ── condicion_formalidad ────────────────────────────────────────────────────
  # Réplica verbatim de eph_full 24.variables_capa2.R (líneas 88-93)
  if (!"condicion_formalidad" %in% names(datos) &&
      tiene(c("condicion_actividad", "desc_jubilatorio_asalariado",
              "categoria_ocupacional"))) {

    datos <- dplyr::mutate(datos,
      condicion_formalidad = dplyr::case_when(
        condicion_actividad == "Ocupado" & desc_jubilatorio_asalariado == "Si" &
          categoria_ocupacional %in% c("Empleado") ~ "Formal",
        condicion_actividad == "Ocupado" & desc_jubilatorio_asalariado == "No" ~ "No formal",
        condicion_actividad == "Ocupado" & desc_jubilatorio_asalariado == "No corresponde" ~ "No corresponde"
      )
    )
    attr(datos$condicion_formalidad, "label") <- "Condición de formalidad o informalidad de ocupados"
  }

  # ── sexo: relabel a forma capa2 ─────────────────────────────────────────────
  # eph_full 24.variables_capa2.R L13: recode(sexo, "Mujer"="Mujeres", "Hombre"="Varones")
  # Guard idempotente: solo actúa si están las etiquetas de capa1 (Hombre/Mujer).
  if (is.factor(datos$sexo)) {
    if ("Hombre" %in% levels(datos$sexo)) levels(datos$sexo)[levels(datos$sexo) == "Hombre"] <- "Varones"
    if ("Mujer"  %in% levels(datos$sexo)) levels(datos$sexo)[levels(datos$sexo) == "Mujer"]  <- "Mujeres"
  } else if (is.character(datos$sexo)) {
    datos$sexo[datos$sexo == "Hombre"] <- "Varones"
    datos$sexo[datos$sexo == "Mujer"]  <- "Mujeres"
  }

  # ── ingresos: regla capa2 vigente (vintage D-098) ───────────────────────────
  # Réplica de eph_full script/new/24.variables_capa2.R, sección 2 (l. 180-188,
  # commit 44783bb, 2026-11-02): todo ingreso_* <= 0 -> NA salvo las cuatro variables
  # familiares, que preservan el 0 (excepción desde 2026-05-22); las de ocupación
  # principal solo para ocupados; las de dueño sin/con socio según tiene_socios.
  # Idempotente: sobre datos capa2 no cambia nada.
  datos <- dplyr::mutate(datos,
    dplyr::across(dplyr::matches("ingreso_") &
                    !dplyr::matches("ingreso_familiar|ingreso_real_familiar|ingreso_capita_familiar|ingreso_real_capita_familiar"),
                  ~ as.numeric(ifelse(.x <= 0, NA, .x))),
    dplyr::across(dplyr::matches("ocupacion_principal"), ~ ifelse(condicion_actividad == "Ocupado", .x, NA)),
    dplyr::across(dplyr::matches("duenio_sin_socio"), ~ ifelse(tiene_socios == "No", .x, NA)),
    dplyr::across(dplyr::matches("duenio_con_socio"), ~ ifelse(tiene_socios == "Si", .x, NA))
  )

  # ── (C) identificadores: réplica de eph_full script/comun/01b.ids.R (l. 37-45) ──
  if (!"id_individuo" %in% names(datos) &&
      tiene(c("codusu", "nro_hogar", "componente", "anio", "trimestre"))) {
    datos <- dplyr::mutate(datos,
      id_individuo      = paste(codusu, nro_hogar, componente, anio, trimestre, sep = "-"),
      id_individuo_hist = paste(codusu, nro_hogar, componente, sep = "_"),
      id_hogar_trim     = paste(codusu, nro_hogar, anio, trimestre, sep = "-"))
  }

  # ── (D) variables de capa 2 que lee la etapa e11 (VARS_CAPA2_RELEVANTES) ──────
  # Réplica de eph_full script/new/24.variables_capa2.R (edad_categoria,
  # edad_categoria_intervalo, nivel_educ_obtenido3, fit_formalidad, tipo_empleo,
  # categoria_ocupacional2) y de su sección 3 (las dos de edad pasan a factor).
  if (!"edad_categoria" %in% names(datos) && tiene("edad")) {
    datos <- dplyr::mutate(datos,
      edad_categoria = dplyr::case_when(
        edad < 10 ~ "No corresponde",
        edad < 14 ~ "Menor",
        edad < 19 ~ "Joven",
        edad < 26 ~ "Junior",
        edad < 36 ~ "Semi senior",
        edad < 46 ~ "Senior",
        edad < 56 ~ "Especialista I",
        edad < 66 ~ "Especialista II",
        edad >= 66 ~ "En edad jubilatoria"),
      edad_categoria_intervalo = dplyr::case_when(
        edad < 10 ~ "0-9",
        edad < 14 ~ "10-13",
        edad < 19 ~ "14-18",
        edad < 26 ~ "19-25",
        edad < 36 ~ "26-35",
        edad < 46 ~ "36-45",
        edad < 56 ~ "46-55",
        edad < 66 ~ "56-65",
        edad >= 66 ~ "66+"),
      edad_categoria = as.factor(edad_categoria),
      edad_categoria_intervalo = as.factor(edad_categoria_intervalo))
  }
  if (!"nivel_educ_obtenido3" %in% names(datos) && tiene("nivel_educ_obtenido2")) {
    datos <- dplyr::mutate(datos,
      nivel_educ_obtenido3 = ifelse(nivel_educ_obtenido2 %in% c("Sin instrucción", "Primaria Incompleta", "Primaria Completa", "Secundaria Incompleta"),
                                    "Bajo nivel educativo", nivel_educ_obtenido2))
  }
  if (!"fit_formalidad" %in% names(datos) && tiene(c("formalidad_empleo", "sector_formalidad"))) {
    datos <- dplyr::mutate(datos,
      fit_formalidad = dplyr::case_when(
        ((formalidad_empleo == "Formal oficial") & (sector_formalidad == "Formal oficial")) ~ "Formal en formal",
        ((formalidad_empleo == "Formal oficial") & (sector_formalidad == "Informal oficial")) ~ "Formal en informal",
        ((formalidad_empleo == "Formal oficial") & (sector_formalidad == "Hogares")) ~ "Formal en hogares",
        ((formalidad_empleo == "Formal oficial") & (sector_formalidad == "Ns/Nr")) ~ "Formal en no sabe",
        ((formalidad_empleo == "Informal oficial") & (sector_formalidad == "Formal oficial")) ~ "Informal en formal",
        ((formalidad_empleo == "Informal oficial") & (sector_formalidad == "Informal oficial")) ~ "Informal en informal",
        ((formalidad_empleo == "Informal oficial") & (sector_formalidad == "Hogares")) ~ "Informal en hogares",
        ((formalidad_empleo == "Informal oficial") & (sector_formalidad == "Ns/Nr")) ~ "Informal en no sabe",
        TRUE ~ NA_character_))
  }
  if (!"tipo_empleo" %in% names(datos) && tiene(c("condicion_actividad", "tipo_empresa"))) {
    datos <- dplyr::mutate(datos,
      tipo_empleo = dplyr::case_when(
        condicion_actividad == "Ocupado" & tipo_empresa == "Estatal" ~ "Público",
        condicion_actividad == "Ocupado" & tipo_empresa == "Privada" ~ "Privado",
        condicion_actividad == "Ocupado" & tipo_empresa == "Otro tipo" ~ "Otro tipo"))
  }
  if (!"categoria_ocupacional2" %in% names(datos) && tiene(c("condicion_actividad", "categoria_ocupacional"))) {
    datos <- dplyr::mutate(datos,
      categoria_ocupacional2 = dplyr::case_when(
        condicion_actividad == "Ocupado" & categoria_ocupacional %in% c("Patrón", "Cuenta Propia", "Empleado", "Familiar") ~ as.character(categoria_ocupacional),
        TRUE ~ NA_character_))
  }

  # ── (E) pobreza e indigencia oficial del hogar (la lee la etapa e11f) ──────────
  # Réplica de eph_full script/comun/34.pobreza_indigencia.R (metodología INDEC
  # n.º 22, canastas regionales): adulto equivalente por edad y sexo, suma por
  # hogar y comparación del ingreso total familiar con la CBA y la CBT de la región
  # en el trimestre. Insumos (series públicas del INDEC, copiadas de eph_full
  # otro/canastas/): insumos/canastas/{cba_cbt_trim, tabla_adulto_equivalente}.RData.
  if (!"es_pobre_hogar" %in% names(datos) &&
      tiene(c("edad", "sexo", "id_hogar", "region", "ingreso_familiar", "anio", "trimestre"))) {
    ec <- new.env(parent = emptyenv())
    load(file.path(dir_canastas, "cba_cbt_trim.RData"), envir = ec)
    load(file.path(dir_canastas, "tabla_adulto_equivalente.RData"), envir = ec)
    anio_actual <- unique(as.integer(datos$anio)); trim_actual <- unique(as.integer(datos$trimestre))
    if (length(anio_actual) != 1 || length(trim_actual) != 1)
      stop("derivar_vars_capa2: la pobreza se calcula de a un trimestre", call. = FALSE)
    canasta_trim <- ec$cba_cbt_trim %>%
      dplyr::filter(anio == anio_actual, trimestre == trim_actual) %>%
      dplyr::select(region, cba, cbt)
    if (nrow(canasta_trim) == 0)
      warning(sprintf("No hay CBA/CBT regional para %d-T%d: pobreza e indigencia quedan NA.",
                      anio_actual, trim_actual), call. = FALSE)
    datos <- datos %>%
      dplyr::mutate(
        edad_categoria_ae = dplyr::case_when(
          is.na(edad)                  ~ NA_character_,
          edad == -1 | edad == 0       ~ "Menor de 1 año",
          edad < 0                     ~ NA_character_,
          edad == 1                    ~ "1año",
          edad >= 2  & edad <= 17      ~ paste0(edad, " años"),
          edad >= 18 & edad <= 29      ~ "18 a 29 años",
          edad >= 30 & edad <= 45      ~ "30 a 45 años",
          edad >= 46 & edad <= 60      ~ "46 a 60 años",
          edad >= 61 & edad <= 75      ~ "61 a 75 años",
          edad > 75                    ~ "más de 75 años",
          TRUE                          ~ NA_character_),
        sexo_ae = dplyr::case_when(
          as.character(sexo) %in% c("Varones", "Varon", "Hombre") ~ "Varon",
          as.character(sexo) %in% c("Mujeres", "Mujer")           ~ "Mujer",
          TRUE                                                    ~ NA_character_)) %>%
      dplyr::left_join(ec$tabla_adulto_equivalente,
                       by = c("edad_categoria_ae" = "edad_categoria", "sexo_ae" = "sexo_indec")) %>%
      dplyr::select(-edad_categoria_ae, -sexo_ae)
    ae_por_hogar <- datos %>%
      dplyr::group_by(id_hogar) %>%
      dplyr::summarise(adulto_equivalente_hogar = sum(adulto_equivalente, na.rm = TRUE), .groups = "drop")
    datos <- datos %>%
      dplyr::left_join(ae_por_hogar, by = "id_hogar") %>%
      dplyr::mutate(region = as.character(region)) %>%
      dplyr::left_join(canasta_trim, by = "region") %>%
      dplyr::mutate(
        cba_hogar = adulto_equivalente_hogar * cba,
        cbt_hogar = adulto_equivalente_hogar * cbt,
        es_indigente_hogar = factor(
          dplyr::if_else(is.na(ingreso_familiar) | is.na(cba_hogar), NA_character_,
                         dplyr::if_else(ingreso_familiar < cba_hogar, "Indigente", "No indigente")),
          levels = c("No indigente", "Indigente")),
        es_pobre_hogar = factor(
          dplyr::if_else(is.na(ingreso_familiar) | is.na(cbt_hogar), NA_character_,
                         dplyr::if_else(ingreso_familiar < cbt_hogar, "Pobre", "No pobre")),
          levels = c("No pobre", "Pobre")),
        brecha_indigencia_hogar = dplyr::if_else(is.na(ingreso_familiar) | is.na(cba_hogar), NA_real_,
                                                 pmax(0, (cba_hogar - ingreso_familiar) / cba_hogar)),
        brecha_pobreza_hogar = dplyr::if_else(is.na(ingreso_familiar) | is.na(cbt_hogar), NA_real_,
                                              pmax(0, (cbt_hogar - ingreso_familiar) / cbt_hogar))) %>%
      dplyr::select(-cba, -cbt)
  }

  # ── region y aglomerado: clase de capa2 ─────────────────────────────────────
  # capa1 las trae como factor y la capa2 del vintage D-098 como character (mismos
  # valores; comprobado en los 37 trimestres del panel el 2026-12-12).
  for (v in c("region", "aglomerado")) {
    if (is.factor(datos[[v]])) {
      lab <- attr(datos[[v]], "label")
      datos[[v]] <- as.character(datos[[v]])
      if (!is.null(lab)) attr(datos[[v]], "label") <- lab
    }
  }

  datos
}
