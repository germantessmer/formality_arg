# ==============================================================================
# e11g_mapas_aglomerados.R — formality_doc, etapa e11 (descriptivo cap. 11)
# Mapa institucional de cada aglomerado EPH (encabezado de carilla).
#
# Composición de dos planos (pedido de Germán, 2026-07-02):
#   1er plano: zoom de las localidades que conforman el aglomerado (entidades
#              EPH-INDEC pintadas en el acento institucional, con etiquetas).
#   2do plano: silueta de la Argentina con la ubicación del aglomerado marcada
#              en el acento (localizador).
#
# Fuentes (insumos estáticos congelados en insumos/geo/, ver MANIFEST.md):
#   - aglos_envolventes.geojson / entidades_eph.geojson: cartografía de
#     aglomerados EPH de INDEC, via data warehouse de geoAr (PoliticaArgentina).
#   - argentina_ne.rds / provincias_ne.rds: silueta y límites interprovinciales
#     ya derivados de Natural Earth (rnaturalearth medium / NE 10m simplificado).
#
# Output: rdos/figuras/e11g_mapas_aglomerados/mapa_<eph_codagl>.png
#         (32 archivos, 300 dpi; los nombres de archivo se conservan)
#         + rdos/datos/e11g_aglo_cod_mapa.rds (diccionario aglomerado -> código)
# ==============================================================================

suppressPackageStartupMessages({
  library(sf); library(ggplot2); library(dplyr); library(cowplot)
})
sf_use_s2(FALSE)
source(here::here("config", "parametros.R"))
source(here::here("lib", "estilo_informe.R"))

DIR_GEO <- DIR_GEO_E11
DIR_OUT <- DIR_FIGURAS_E11G
dir.create(DIR_OUT, showWarnings = FALSE, recursive = TRUE)

env <- read_sf(file.path(DIR_GEO, "aglos_envolventes.geojson")) |> st_make_valid()
ent <- read_sf(file.path(DIR_GEO, "entidades_eph.geojson"))     |> st_make_valid()
arg <- readRDS(file.path(DIR_GEO, "argentina_ne.rds"))
arg_cont <- suppressWarnings(st_crop(st_make_valid(arg),
                                     xmin = -74, xmax = -53, ymin = -55.5, ymax = -21))
# límites interprovinciales (Natural Earth 10m, simplificados) para el localizador
prov <- readRDS(file.path(DIR_GEO, "provincias_ne.rds"))
prov_cont <- suppressWarnings(st_crop(st_make_valid(prov),
                                      xmin = -74, xmax = -53, ymin = -55.5, ymax = -21))

# Colores validados por Germán (2026-07-02): zoom en celeste institucional claro
# (#9BADB7) para que las etiquetas negras se lean; país en gris #5B6274 con
# límites provinciales blancos; la ubicación del aglomerado en el acento (OBS$magenta).
COL_ZOOM  <- "#9BADB7"
COL_PAIS  <- "#5B6274"

# Diccionario aglomerado capa3 -> codigo EPH del geojson
AGLO_COD <- c(
  "Bahía Blanca - Cerri"="03", "Cdro. Rivadavia - R.Tilly"="09", "Ciudad de BsAs"="32",
  "Concordia"="14", "Corrientes"="12", "Formosa"="15", "Gran Catamarca"="22",
  "Gran Córdoba"="13", "Gran La Plata"="02", "Gran Mendoza"="10", "Gran Paraná"="06",
  "Gran Resistencia"="08", "Gran Rosario"="04", "Gran San Juan"="27", "Gran Santa Fé"="05",
  "Gran Tucumán - T. Viejo"="29", "Jujuy - Palpalá"="19", "La Rioja"="25",
  "Mar del Plata - Batán"="34", "Neuquén - Plottier"="17", "Partidos del GBA"="33",
  "Posadas"="07", "Rawson - Trelew"="91", "Río Cuarto"="36", "Río Gallegos"="20",
  "S.del Estero - La Banda"="18", "Salta"="23", "San Luis - El Chorrillo"="26",
  "San Nicolás - Villa Constitución"="38", "Santa Rosa"="30", "Ushuaia - Río Grande"="31",
  "Viedma - Carmen de Patagones"="93")

MAX_ETIQUETAS <- 7   # techo de etiquetas por mapa (legibilidad a tamaño encabezado)

mapa_aglomerado <- function(cod, archivo) {
  e_agl <- env |> filter(eph_codagl == cod)
  # Limpieza de nombres: hay códigos "(NNN)" embebidos en el medio (entidades
  # compuestas, ej. Salta "Cerrillos, (66035040) Villa Los Álamos - ...") y
  # nombres kilométricos que desbordan el mapa: se quitan TODOS los códigos,
  # se corta en la primera coma y, si sigue largo, en el primer " - ".
  l_agl <- ent |> filter(eph_codagl == cod) |>
    mutate(nombre = trimws(gsub("\\([0-9]+\\)\\s*", "", localidade)),
           nombre = trimws(sub(",.*$", "", nombre)),
           nombre = ifelse(nchar(nombre) > 28, trimws(sub("\\s+-\\s.*$", "", nombre)), nombre),
           es_urbana = !is.na(nombre) & nombre != "" &
                       !grepl("zona rural", nombre, ignore.case = TRUE))
  urb <- l_agl |> filter(es_urbana)
  if (nrow(urb) == 0) urb <- l_agl          # CABA u otros sin flag urbano
  base_zoom <- if (nrow(e_agl) > 0) e_agl else urb
  centro <- st_centroid(st_union(base_zoom))

  labs <- urb |> mutate(area = as.numeric(st_area(geometry))) |>
    group_by(nombre) |> slice_max(area, n = 1, with_ties = FALSE) |> ungroup() |>
    slice_max(area, n = MAX_ETIQUETAS, with_ties = FALSE)
  labs_xy <- cbind(st_drop_geometry(labs["nombre"]),
                   suppressWarnings(st_coordinates(st_centroid(labs$geometry))))

  p_zoom <- ggplot() +
    { if (nrow(e_agl) > 0)
        geom_sf(data = e_agl, fill = alpha(COL_ZOOM, 0.20),
                colour = alpha(COL_ZOOM, 0.60), linewidth = 0.25, linetype = "22") } +
    geom_sf(data = urb, fill = alpha(COL_ZOOM, 0.85), colour = "white", linewidth = 0.25) +
    ggrepel::geom_text_repel(data = labs_xy, aes(X, Y, label = nombre),
                             size = 3.4, colour = OBS$tinta,
                             segment.colour = OBS$gris, segment.size = 0.25,
                             min.segment.length = 0.2, box.padding = 0.3, seed = 42) +
    coord_sf(expand = TRUE) +
    theme_void()

  # las envolventes vienen en proyección métrica: llevar el centroide a WGS84
  pto <- st_sf(geometry = st_transform(centro, st_crs(arg_cont)))
  p_arg <- ggplot() +
    geom_sf(data = arg_cont, fill = COL_PAIS, colour = COL_PAIS, linewidth = 0.25) +
    geom_sf(data = prov_cont, fill = NA, colour = "white", linewidth = 0.16) +
    geom_sf(data = pto, colour = OBS$magenta, size = 2.6) +
    coord_sf(xlim = c(-74, -53), ylim = c(-55.5, -21), expand = FALSE) +
    theme_void()

  comp <- ggdraw() +
    draw_plot(p_zoom, x = 0,    y = 0,    width = 0.74, height = 1) +
    draw_plot(p_arg,  x = 0.72, y = 0.03, width = 0.28, height = 0.80)
  ggsave(archivo, comp, width = 5.0, height = 4.2, dpi = 300, bg = "transparent")
}

for (a in names(AGLO_COD)) {
  cod <- AGLO_COD[[a]]
  f <- file.path(DIR_OUT, sprintf("mapa_%s.png", cod))
  ok <- tryCatch({ mapa_aglomerado(cod, f); TRUE },
                 error = function(e) { cat("ERROR", a, ":", conditionMessage(e), "\n"); FALSE })
  cat(sprintf("[e11g] %-34s -> %s %s\n", a, basename(f), ifelse(ok, "ok", "FALLO")))
}
saveRDS(AGLO_COD, PATH_AGLO_COD_MAPA)
cat("[e11g] listo:", length(list.files(DIR_OUT, pattern = "^mapa_.*png$")), "mapas\n")
