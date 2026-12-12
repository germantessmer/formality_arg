# ==============================================================================
# e11i_figuras_tesis.R — formality_doc, etapa e11 (descriptivo "Argentina").
#
# Pre-genera las figuras del capítulo (PDF a rdos/figuras/e11i_figuras_tesis/,
# CONSERVANDO los nombres de archivo fig10_* que la tesis referencia) y un
# CONTRATO con los números citables (rdos/contratos/
# e11i_contrato_capitulo_argentina.rds), para que el render del libro Quarto NO
# dependa del pipeline descriptivo: el capítulo consume figuras y números
# estáticos (regla del plan, F17).
#
# Replica el setup de informe_formalidad.qmd (Parte I, líneas ~53-332) sobre los
# mismos insumos: capa3/capa2 estimadas (e11d/e11c), anatomía (e11e), pobreza
# (e11f) y el análisis de aglomerados (e11h, D-006).
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse); library(seasonal); library(survey)
})

source(here::here("config", "parametros.R"))
source(here::here("lib", "validaciones.R"))   # hard_stop(), campo_contrato()
source(here::here("lib", "estilo_informe.R"))
theme_set(theme_obs())

# D-100 (DD-4, DD-11): regla con que se armó la serie y τ del bloque, desde el contrato de e08b
# (el productor del panel que leen e11a y e11c). La regla del contrato tiene que ser la vigente:
# si no, la capa 3 vendría de un panel armado con la otra regla. Va antes de guardar cualquier
# figura, para que un desacuerdo no pise las fig10_* con datos de la otra regla.
hard_stop(file.exists(PATH_08_CONTRATO_GLM),
          paste0("e11i: falta el contrato de e08b (", basename(PATH_08_CONTRATO_GLM), ")"))
e11i_c08 <- readRDS(PATH_08_CONTRATO_GLM)
e11i_regla_c08 <- campo_contrato(e11i_c08, "regla_nivel", "e08b")
hard_stop(identical(e11i_regla_c08, REGLA_NIVEL),
          paste0("e11i: el contrato de e08b trae regla_nivel = '", e11i_regla_c08,
                 "' y la regla vigente es '", REGLA_NIVEL, "'"))
e11i_tau_bloque <- campo_contrato(e11i_c08, "umbral_calibracion_regla_A", "e08b")
e11i_regla_serie <- if (REGLA_NIVEL == "A") "regla_A_D093" else "hibrida_canonica_D092"   # mismos valores que e09d
rm(e11i_c08, e11i_regla_c08)

# E9 (nota 20-25 del PDF, Germán): leyenda más chica en las figuras de
# categorías/cruces del capítulo (10.3/10.4/10.6/10.9/10.11/10.12)
leyenda_chica <- theme(legend.text = element_text(size = rel(0.72)))

DIR_FIG_TESIS <- DIR_FIGURAS_E11I
dir.create(DIR_FIG_TESIS, showWarnings = FALSE, recursive = TRUE)
PATH_CONTRATO <- PATH_CONTRATO_E11

ANCHO <- 6.6  # ancho PDF del informe (formato pdf del qmd)
guarda <- function(p, nombre, alto) {
  ggsave(file.path(DIR_FIG_TESIS, nombre), plot = p, device = cairo_pdf,
         width = ANCHO, height = alto, units = "in")
  cat("   [OK]", nombre, "\n")
}

# ── 1. Datos (idéntico al setup del informe) ──────────────────────────────────
capa3 <- readRDS(PATH_CAPA3_EST)
anat  <- readRDS(PATH_CAPA3_ANATOMIA)
capa2 <- readRDS(PATH_CAPA2_EST)

fix_aglo <- function(x) ifelse(x == "Gran Santa Fé", "Gran Santa Fe", x)
capa3 <- capa3 |> mutate(aglomerado = fix_aglo(aglomerado))
if ("aglomerado" %in% names(anat)) anat <- anat |> mutate(aglomerado = fix_aglo(aglomerado))

ULT <- max(capa3$periodo_id)
INI <- min(capa3$periodo_id)
ULT_SERIE <- capa3 |> filter(serie == "estimada_pura", !is.na(tasa_formalidad)) |>
  pull(periodo_id) |> max()
N_TRIM_SERIE <- sum(unique(capa3$periodo_id) <= ULT_SERIE)
N_AGLO <- length(setdiff(unique(capa3$aglomerado), "Argentina"))

tf <- function(serie_, dim_ = "total", cat_ = "Total", aglo = "Argentina", per = ULT) {
  v <- capa3 |> filter(serie == serie_, dimension == dim_, categoria == cat_,
                       aglomerado == aglo, periodo_id == per) |> pull(tasa_formalidad)
  if (length(v) == 0) NA_real_ else v[1]
}
inf <- function(...) 1 - tf(...)

desest <- function(x, periodos) {
  n <- length(x)
  if (n < 13 || anyNA(x)) return(rep(NA_real_, n))
  yr <- as.integer(substr(periodos, 1, 4)); qt <- as.integer(substr(periodos, 7, 7))
  if (any(diff(yr * 4 + (qt - 1)) != 1)) return(rep(NA_real_, n))
  tsx <- ts(x, start = c(yr[1], qt[1]), frequency = 4)
  m <- tryCatch(suppressWarnings(suppressMessages(seasonal::seas(tsx, x11 = ""))),
                error = function(e) NULL)
  if (is.null(m)) return(rep(NA_real_, n))
  out <- tryCatch(as.numeric(window(seasonal::series(m, "d12"),
                                    start = start(tsx), end = end(tsx))),
                  error = function(e) rep(NA_real_, n))
  if (length(out) != n) rep(NA_real_, n) else out
}
serie_dim <- function(dim_, cats = NULL, serie_ = "estimada_hibrida", aglo = "Argentina") {
  d <- capa3 |> filter(aglomerado == aglo, dimension == dim_, serie == serie_, !is.na(tasa_formalidad))
  if (serie_ == "estimada_hibrida") d <- d |> filter(periodo_id <= ULT_SERIE)
  if (!is.null(cats)) d <- d |> filter(categoria %in% cats)
  d |> arrange(categoria, periodo_id) |> group_by(categoria) |>
    mutate(fecha = periodo_a_fecha(periodo_id), informalidad = 1 - tasa_formalidad,
           tasa_sa = desest(tasa_formalidad, periodo_id), inf_sa = desest(informalidad, periodo_id)) |> ungroup()
}

ORD_EDUC <- c("Sin instrucción","Primaria Incompleta","Primaria Completa","Secundaria Incompleta",
              "Secundaria Completa","Terciario Incompleto","Terciario Completo",
              "Universitaria Incompleta","Universitaria Completa")
ORD_CATOCUP <- c("Empleado","Patrón","Cuenta Propia","Familiar")
EDU_BUCKET <- c("Sin instrucción"="Baja","Primaria Incompleta"="Baja","Primaria Completa"="Baja",
  "Secundaria Incompleta"="Baja","Secundaria Completa"="Media","Terciario Incompleto"="Media",
  "Universitaria Incompleta"="Media","Terciario Completo"="Alta","Universitaria Completa"="Alta")
ETQ_EDU_BUCKET <- c(Baja="Hasta secundaria incompleta", Media="Secundaria completa o superior incompleto",
                    Alta="Superior completo")
ORD_EDU_BUCKET <- c("Baja","Media","Alta")

# ── 2. Cálculos del capítulo (espejo del setup del informe) ───────────────────
cat("-- Cálculos ---------------------------------------------------------\n")

# Serie nacional: hitos (sin 2020)
.nac_t <- capa3 |> filter(aglomerado=="Argentina", dimension=="total", serie=="estimada_hibrida",
                          periodo_id <= ULT_SERIE) |> arrange(periodo_id)
.nac_cmp <- .nac_t |> filter(substr(periodo_id, 1, 4) != "2020")
per_max_nac <- .nac_cmp$periodo_id[which.max(.nac_cmp$tasa_formalidad)]
v_max_nac   <- max(.nac_cmp$tasa_formalidad, na.rm=TRUE)
per_min_nac <- .nac_cmp$periodo_id[which.min(.nac_cmp$tasa_formalidad)]
v_min_nac   <- min(.nac_cmp$tasa_formalidad, na.rm=TRUE)
f_hib_ser <- tf("estimada_hibrida", per=ULT_SERIE); i_hib_ser <- 1 - f_hib_ser
f_off_nac <- tf("oficial_empleo");                  i_off_nac <- 1 - f_off_nac

# Diferencia de método (oficial nueva vs híbrida) en el solapamiento del modelo.
# D-100 (DD-14): con la regla A da casi cero por construcción (la híbrida del rediseño es la
# clasificación observada); se conserva por la equivalencia con B y como control de coherencia.
.dm <- capa3 |> filter(aglomerado=="Argentina", dimension=="total",
                       serie %in% c("estimada_hibrida","oficial_empleo"),
                       periodo_id >= PRIMER_TRIMESTRE_REDISENO, periodo_id <= ULT_SERIE) |>  # D-098: desde el rediseño
  select(periodo_id, serie, tasa_formalidad) |>
  pivot_wider(names_from=serie, values_from=tasa_formalidad)
dif_metodo_pp <- 100 * mean(.dm$oficial_empleo - .dm$estimada_hibrida, na.rm=TRUE)

# Brecha proxy de aportes vs híbrida
brecha <- capa3 |> filter(aglomerado=="Argentina", dimension=="total",
                          serie %in% c("oficial_condform","estimada_hibrida"),
                          periodo_id <= ULT_SERIE) |>
  select(periodo_id, serie, tasa_formalidad) |>
  pivot_wider(names_from=serie, values_from=tasa_formalidad) |>
  mutate(brecha_pp = 100*(oficial_condform - estimada_hibrida))
brecha_min <- min(brecha$brecha_pp, na.rm=TRUE); brecha_max <- max(brecha$brecha_pp, na.rm=TRUE)
per_br_max <- brecha$periodo_id[which.max(brecha$brecha_pp)]
per_br_min <- brecha$periodo_id[which.min(brecha$brecha_pp)]
brecha_obs_ult <- 100*(tf("oficial_condform") - tf("oficial_empleo"))

# Estructura ocupacional y shift-share
estructura_t <- capa3 |>
  filter(aglomerado=="Argentina", dimension=="categoria_ocup", serie=="estimada_hibrida") |>
  group_by(periodo_id) |> mutate(share = n_pond/sum(n_pond)) |> ungroup() |>
  mutate(fecha = periodo_a_fecha(periodo_id))
P0 <- "2017_T3"; P1 <- ULT_SERIE
shr <- function(per, cat) estructura_t$share[estructura_t$periodo_id==per & estructura_t$categoria==cat]
sh_cta_p0 <- shr(P0,"Cuenta Propia"); sh_cta_p1 <- shr(P1,"Cuenta Propia")
sh_emp_p0 <- shr(P0,"Empleado");      sh_emp_p1 <- shr(P1,"Empleado")
.sb <- capa3 |> filter(aglomerado=="Argentina", dimension=="categoria_ocup", serie=="estimada_hibrida",
                       periodo_id %in% c(P0,P1)) |>
  group_by(periodo_id) |> mutate(share=n_pond/sum(n_pond), informalidad=1-tasa_formalidad) |>
  ungroup() |> select(periodo_id, categoria, share, informalidad)
.w0 <- .sb |> filter(periodo_id==P0) |> select(categoria, s0=share, i0=informalidad)
.w1 <- .sb |> filter(periodo_id==P1) |> select(categoria, s1=share, i1=informalidad)
.ss <- full_join(.w0, .w1, by="categoria")
efecto_comp_pp <- 100*(sum(.ss$s1*.ss$i1) - sum(.ss$s0*.ss$i1))

# Foto por categoría en ULT (último trimestre de la capa 3) y serie en ULT_SERIE (último con
# estimada_pura). Desde D-098 el modelo cubre el panel entero: sin extensión oficial ULT_SERIE
# coincide con ULT y los i_*_ser duplican a los i_* (se conservan, D-100 DD-14). Con la regla A,
# desde PRIMER_TRIMESTRE_REDISENO la híbrida es la clasificación observada con la regla dual, así
# que la foto es un dato observado, no una predicción.
i_emple <- inf("estimada_hibrida","categoria_ocup","Empleado")
i_cta   <- inf("estimada_hibrida","categoria_ocup","Cuenta Propia")
i_emple_ser <- inf("estimada_hibrida","categoria_ocup","Empleado",      per=ULT_SERIE)
i_cta_ser   <- inf("estimada_hibrida","categoria_ocup","Cuenta Propia", per=ULT_SERIE)
f_var <- tf("estimada_hibrida","sexo","Varones"); f_muj <- tf("estimada_hibrida","sexo","Mujeres")
f_pub <- tf("estimada_hibrida","tipo_empleo","Público"); f_priv <- tf("estimada_hibrida","tipo_empleo","Privado")
f_univ <- tf("estimada_hibrida","educacion","Universitaria Completa")
f_prim <- tf("estimada_hibrida","educacion","Primaria Incompleta")

# Zona gris
zg_nac <- anat |> filter(aglomerado=="Argentina", dimension=="total", variable=="fit_zona", periodo_id==ULT)
zg_disc <- zg_nac$share[zg_nac$nivel=="Zona gris (discordante)"]
zg_asal <- anat |> filter(aglomerado=="Argentina", dimension=="categoria_ocup", categoria=="Empleado",
                          variable=="fit_zona", nivel=="Zona gris (discordante)", periodo_id==ULT) |> pull(share)

# Ramas: foto + punta a punta
inf_rama <- function(cat_, per=ULT_SERIE) inf("estimada_hibrida","rama",cat_, per=per)
inf_constr_ult  <- inf_rama("Construcción", ULT)
inf_domest_ult  <- inf_rama("Act. de los Hogares", ULT)
inf_indu_ini    <- inf_rama("Industria Manufacturera", INI)
inf_indu_ult    <- inf_rama("Industria Manufacturera")
inf_comercio_ini <- inf_rama("Comercio al por Mayor y al por Menor; Rep. de Vehículos", INI)
inf_comercio_ult <- inf_rama("Comercio al por Mayor y al por Menor; Rep. de Vehículos")

# Cuentapropismo IT / profesional (pooled desde el rediseño, PRIMER_TRIMESTRE_REDISENO, a fin de serie)
.cta_it <- capa2 |> filter(categoria_ocupacional2=="Cuenta Propia", periodo_id >= PRIMER_TRIMESTRE_REDISENO,
                           periodo_id <= ULT_SERIE,
                           !is.na(formalidad_hibrida), !is.na(seccion_ocupado)) |>
  mutate(g = case_when(grepl("Informaci", seccion_ocupado) ~ "IT",
                       grepl("Profesionales", seccion_ocupado) ~ "Prof",
                       TRUE ~ "Resto")) |>
  group_by(g) |> summarise(n = n(), inf = sum(pondera*(formalidad_hibrida=="Informal"))/sum(pondera),
                           .groups="drop")
i_cta_it   <- .cta_it$inf[.cta_it$g=="IT"];   n_cta_it   <- .cta_it$n[.cta_it$g=="IT"]
i_cta_prof <- .cta_it$inf[.cta_it$g=="Prof"]; n_cta_prof <- .cta_it$n[.cta_it$g=="Prof"]
i_cta_resto <- .cta_it$inf[.cta_it$g=="Resto"]

# Feminización del cuentapropismo
cta_fem_t <- capa2 |> filter(categoria_ocupacional2=="Cuenta Propia", !is.na(sexo)) |>
  group_by(periodo_id, sexo) |> summarise(w=sum(pondera, na.rm=TRUE), .groups="drop") |>
  group_by(periodo_id) |> mutate(share=w/sum(w)) |> ungroup() |>
  filter(sexo=="Mujeres") |> arrange(periodo_id) |>
  mutate(fecha=periodo_a_fecha(periodo_id), share_sa=desest(share, periodo_id))
sh_fem_ini <- first(cta_fem_t$share); sh_fem_ult <- last(cta_fem_t$share)
.cis <- capa2 |> filter(categoria_ocupacional2=="Cuenta Propia", !is.na(sexo),
                        !is.na(formalidad_hibrida), periodo_id %in% c(INI, ULT_SERIE)) |>
  group_by(periodo_id, sexo) |>
  summarise(inf=sum(pondera*(formalidad_hibrida=="Informal"), na.rm=TRUE)/sum(pondera, na.rm=TRUE),
            .groups="drop")
i_cta_muj_ini <- .cis$inf[.cis$periodo_id==INI & .cis$sexo=="Mujeres"]
i_cta_var_ini <- .cis$inf[.cis$periodo_id==INI & .cis$sexo=="Varones"]
i_cta_muj_ult <- .cis$inf[.cis$periodo_id==ULT_SERIE & .cis$sexo=="Mujeres"]
i_cta_var_ult <- .cis$inf[.cis$periodo_id==ULT_SERIE & .cis$sexo=="Varones"]

# Edad: punta a punta + IC (diseño muestral, PSU hogar)
f_jov_ini <- tf("estimada_hibrida","edad","19-25", per=INI); f_jov_ult <- tf("estimada_hibrida","edad","19-25", per=ULT_SERIE)
f_med_ini <- tf("estimada_hibrida","edad","36-45", per=INI); f_med_ult <- tf("estimada_hibrida","edad","36-45", per=ULT_SERIE)
ic_prop <- function(d) {
  des <- survey::svydesign(ids = ~id_hogar, weights = ~pondera, data = d)
  est <- survey::svyciprop(~ib, des, method = "logit")
  ci <- stats::confint(est)
  c(est = as.numeric(coef(est)), lo = ci[1], hi = ci[2])
}
.mk <- function(per, expr_filtro, expr_bin) {
  capa2 |> filter(periodo_id == per, !!expr_filtro) |>
    transmute(id_hogar = sub("^([^-]+-[^-]+)-.*$", "\\1", id_individuo),
              pondera, ib = as.numeric(!!expr_bin))
}
ic_jov_ini <- ic_prop(.mk(INI, quo(edad>=19 & edad<=25 & !is.na(formalidad_hibrida)), quo(formalidad_hibrida=="Formal")))
ic_jov_ult <- ic_prop(.mk(ULT_SERIE, quo(edad>=19 & edad<=25 & !is.na(formalidad_hibrida)), quo(formalidad_hibrida=="Formal")))
.jov <- capa2 |> filter(edad >= 19, edad <= 25, !is.na(formalidad_hibrida), periodo_id %in% c(INI, ULT_SERIE))
sh_jov_cta <- .jov |> group_by(periodo_id) |>
  summarise(s = sum(pondera*(categoria_ocupacional2=="Cuenta Propia"))/sum(pondera), .groups="drop")
f_jov_asal <- .jov |> filter(categoria_ocupacional2=="Empleado") |> group_by(periodo_id) |>
  summarise(f = sum(pondera*(formalidad_hibrida=="Formal"))/sum(pondera), .groups="drop")
sh_jov_cta_ini <- sh_jov_cta$s[sh_jov_cta$periodo_id==INI]; sh_jov_cta_ult <- sh_jov_cta$s[sh_jov_cta$periodo_id==ULT_SERIE]
f_jov_asal_ini <- f_jov_asal$f[f_jov_asal$periodo_id==INI]; f_jov_asal_ult <- f_jov_asal$f[f_jov_asal$periodo_id==ULT_SERIE]

# Pobreza x formalidad
pobreza_full <- readRDS(PATH_POBREZA_FORM) |>
  mutate(aglomerado = fix_aglo(aglomerado))
pobreza <- pobreza_full |> filter(aglomerado == "Argentina")
pob_t <- pobreza |> filter(formalidad_hibrida %in% c("Formal","Informal"),
                           periodo_id <= ULT_SERIE) |>
  arrange(formalidad_hibrida, periodo_id) |> group_by(formalidad_hibrida) |>
  mutate(fecha = periodo_a_fecha(periodo_id), pobreza_sa = desest(tasa_pobreza, periodo_id)) |> ungroup()
pob_for_ult <- pobreza |> filter(periodo_id==ULT, formalidad_hibrida=="Formal")   |> pull(tasa_pobreza)
pob_inf_ult <- pobreza |> filter(periodo_id==ULT, formalidad_hibrida=="Informal") |> pull(tasa_pobreza)
pob_ratio_t <- pobreza |> filter(formalidad_hibrida %in% c("Formal","Informal"),
                                 periodo_id <= ULT_SERIE) |>
  select(periodo_id, formalidad_hibrida, tasa_pobreza) |>
  pivot_wider(names_from=formalidad_hibrida, values_from=tasa_pobreza) |>
  mutate(ratio = Informal/Formal)
pob_ratio_min <- min(pob_ratio_t$ratio); pob_ratio_max <- max(pob_ratio_t$ratio)
ind_inf_ult <- pobreza |> filter(periodo_id==ULT, formalidad_hibrida=="Informal") |> pull(tasa_indigencia)
ind_for_ult <- pobreza |> filter(periodo_id==ULT, formalidad_hibrida=="Formal")   |> pull(tasa_indigencia)

# Aglomerados destacados (D-006)
AGLOS_D006 <- c("Partidos del GBA", "Ciudad de BsAs", "Gran Tucumán - T. Viejo",
                "Jujuy - Palpalá", "Ushuaia - Río Grande", "Gran Rosario")
tab_aglos <- read.csv(PATH_ANALISIS_AGLOS,
                      check.names = FALSE, encoding = "UTF-8") |>
  mutate(aglomerado = fix_aglo(aglomerado)) |>
  filter(aglomerado %in% AGLOS_D006) |>
  mutate(region = region_de(aglomerado)) |>
  arrange(match(aglomerado, AGLOS_D006))

cat("   Hitos nac.:", per_max_nac, round(100*v_max_nac,1), "|", per_min_nac, round(100*v_min_nac,1), "\n")

# ── 3. Figuras (PDF, estética del informe, "peladas") ─────────────────────────
cat("-- Figuras ----------------------------------------------------------\n")

# fig10_serie: las tres mediciones
ORD_SER <- c("estimada_hibrida","oficial_condform","oficial_empleo")
# D-100 (DD-7): con la regla A, desde PRIMER_TRIMESTRE_REDISENO la línea oficial cae sobre la
# híbrida (son la misma clasificación observada). La figura se conserva y la híbrida se dibuja
# encima (al final): solo cambia el orden de dibujo, no colores, leyenda ni datos. Con la regla B
# el orden de dibujo es el de hasta D-099 (el de ORD_SER).
e11i_ord_dibujo <- if (SERIE_OBSERVADA_REDISENO) c(setdiff(ORD_SER, "estimada_hibrida"), "estimada_hibrida") else ORD_SER
ser <- capa3 |>
  filter(aglomerado=="Argentina", dimension=="total", serie %in% ORD_SER,
         !(serie == "estimada_hibrida" & periodo_id > ULT_SERIE)) |>
  arrange(match(serie, e11i_ord_dibujo), periodo_id) |> group_by(serie) |>
  mutate(fecha=periodo_a_fecha(periodo_id), tasa_sa=desest(tasa_formalidad, periodo_id)) |> ungroup() |>
  mutate(Serie = factor(ETQ_SERIE[serie], levels=ETQ_SERIE[ORD_SER]))
p <- ggplot(ser, aes(fecha, colour=Serie, group=factor(serie, levels=e11i_ord_dibujo))) +
  annot_pandemia() +
  geom_line(aes(y=tasa_formalidad), linewidth=0.45, alpha=0.55) +
  geom_point(aes(y=tasa_formalidad), size=0.9, alpha=0.6) +
  geom_line(aes(y=coalesce(tasa_sa, tasa_formalidad)), linewidth=0.9) +
  scale_colour_manual(values=setNames(COLOR_SERIE[ORD_SER], ETQ_SERIE[ORD_SER])) +
  scale_y_continuous(labels=pct_es()) +
  coord_cartesian(ylim=c(0.40,0.78)) +
  scale_x_continuous(breaks=2016:2025) +
  labs(x=NULL, y="Tasa de formalidad") +
  guides(colour=guide_legend(nrow=2))
guarda(p, "fig10_serie.pdf", 4.4)

# fig10_brecha
p <- ggplot(brecha, aes(periodo_a_fecha(periodo_id), brecha_pp)) +
  annot_pandemia() +
  geom_area(fill=OBS$magenta, alpha=0.12) +
  geom_line(colour=OBS$magenta, linewidth=1.1) +
  geom_point(colour=OBS$magenta, size=1) +
  scale_x_continuous(breaks=2016:2025) +
  scale_y_continuous(labels=~paste0(formatC(., format="f", digits=0)," p.p."), limits=c(0,NA)) +
  labs(x=NULL, y="Sobrestimación del proxy")
guarda(p, "fig10_brecha.pdf", 3.8)

# fig10_estructura
d_est <- estructura_t |> mutate(categoria = factor(categoria, levels=rev(ORD_CATOCUP)))
p <- ggplot(d_est, aes(fecha, share, fill=categoria)) +
  geom_area(colour="white", linewidth=0.15) +
  scale_fill_manual(values=COLOR_CATOCUP, breaks=ORD_CATOCUP) +
  scale_y_continuous(labels=pct_es(1), expand=expansion(mult=c(0,0))) +
  scale_x_continuous(breaks=2016:2025, expand=expansion(mult=c(0,0))) +
  labs(x=NULL, y="Composición de los ocupados") +
  guides(fill=guide_legend(nrow=1))
guarda(p + leyenda_chica, "fig10_estructura.pdf", 4.2)

# fig10_inf_categoria_t
d_ict <- serie_dim("categoria_ocup", cats=c("Empleado","Cuenta Propia","Patrón")) |>
  mutate(categoria = factor(categoria, levels=c("Cuenta Propia","Empleado","Patrón")))
p <- ggplot(d_ict, aes(fecha, colour=categoria)) +
  annot_pandemia() +
  geom_line(aes(y=informalidad), linewidth=0.45, alpha=0.55) +
  geom_line(aes(y=inf_sa), linewidth=0.9) +
  scale_colour_manual(values=COLOR_CATOCUP) +
  scale_y_continuous(labels=pct_es(), limits=c(0,NA)) +
  scale_x_continuous(breaks=2016:2025) +
  labs(x=NULL, y="Tasa de informalidad") +
  guides(colour=guide_legend(nrow=1))
guarda(p + leyenda_chica, "fig10_inf_categoria_t.pdf", 4.4)

# fig10_categoria (foto 4T2025)
d_cat <- capa3 |> filter(aglomerado=="Argentina", dimension=="categoria_ocup", serie=="estimada_hibrida",
                         periodo_id==ULT, !is.na(tasa_formalidad)) |>
  mutate(informalidad = 1-tasa_formalidad, categoria = factor(categoria, levels=rev(ORD_CATOCUP)))
p <- ggplot(d_cat, aes(informalidad, categoria, fill=categoria)) +
  geom_col(width=0.68) +
  geom_text(aes(label=pct_es()(informalidad)), hjust=-0.12, size=4, colour=OBS$tinta) +
  scale_fill_manual(values=COLOR_CATOCUP, guide="none") +
  scale_x_continuous(labels=pct_es(), limits=c(0,1.16), expand=expansion(mult=c(0,0))) +
  labs(x="Tasa de informalidad", y=NULL)
guarda(p, "fig10_categoria.pdf", 3.6)

# fig10_zonagris
ord_zona <- c("Concordante formal","Zona gris (discordante)","Concordante informal",
              "Hogares (serv. doméstico)","Sector no determinado")
d_zg <- anat |> filter(aglomerado=="Argentina", variable=="fit_zona", periodo_id==ULT,
                       (dimension=="total") | (dimension=="categoria_ocup" & categoria=="Empleado")) |>
  mutate(grupo = if_else(dimension=="total","Todos los ocupados","Asalariados"),
         grupo = factor(grupo, levels=c("Todos los ocupados","Asalariados")),
         nivel = factor(nivel, levels=rev(ord_zona)))
p <- ggplot(d_zg, aes(share, grupo, fill=nivel)) +
  geom_col(width=0.62) +
  geom_text(aes(label=ifelse(share>=0.04, pct_es(1)(share), "")),
            position=position_stack(vjust=0.5), size=3.4, colour="white") +
  scale_fill_manual(values=COLOR_FITZONA, breaks=ord_zona,
                    labels=c("Concordante formal","Zona gris (discordante)","Concordante informal",
                             "Hogares","No determinado")) +
  scale_x_continuous(labels=pct_es(1), expand=expansion(mult=c(0,0))) +
  labs(x=NULL, y=NULL) +
  guides(fill=guide_legend(nrow=2))
guarda(p + leyenda_chica, "fig10_zonagris.pdf", 3.4)

# fig10_rama (foto)
RAMA_CORTA <- c(
  "Comercio al por Mayor y al por Menor; Rep. de Vehículos"="Comercio",
  "Alojamiento y Serv. de Comidas"="Gastronomía y alojamiento","Act. de los Hogares"="Servicio doméstico",
  "Transporte y Almacenamiento"="Transporte","Agricultura, Ganadería, Caza, Silvicultura y Pesca"="Agro y pesca",
  "Adm. Pública y Defensa; Planes de Seguro Social Oblig."="Adm. pública",
  "Suministro de Agua; Alcantarillado, Gestión de Desechos y Act. de Saneamiento"="Agua y saneamiento",
  "Suministro de Electricidad, Gas, Vapor y Aire Acondicionado"="Electricidad y gas",
  "Act. Administrativas y Serv. de Apoyo"="Serv. administrativos",
  "Act. Profesionales, Científicas y Técnicas"="Serv. profesionales",
  "Act. Financieras y de Seguros"="Finanzas y seguros","Industria Manufacturera"="Industria",
  "Información y Comunicación"="Información y comunic.","Salud Humana y Serv. Sociales"="Salud",
  "Explotación de Minas y Canteras"="Minería","Artes, Entretenimiento y Recreación"="Artes y entretenimiento",
  "Otras Act. de Servicios"="Otros servicios")
d_rama <- capa3 |> filter(aglomerado=="Argentina", dimension=="rama", serie=="estimada_hibrida",
                          periodo_id==ULT, n_obs>=50, categoria!="Ns/Nr", !is.na(tasa_formalidad)) |>
  mutate(informalidad=1-tasa_formalidad, categoria=coalesce(RAMA_CORTA[categoria], categoria))
p <- ggplot(d_rama, aes(informalidad, reorder(categoria, informalidad))) +
  geom_col(aes(fill=informalidad), width=0.72) +
  geom_text(aes(label=pct_es()(informalidad)), hjust=-0.14, size=3.2, colour=OBS$tinta) +
  scale_fill_gradient(low=OBS$celeste, high=OBS$magenta, guide="none") +
  scale_x_continuous(labels=pct_es(), limits=c(0,1.12), expand=expansion(mult=c(0,0))) +
  labs(x="Tasa de informalidad", y=NULL)
guarda(p, "fig10_rama.pdf", 6.2)

# fig10_rama_t (seis ramas seleccionadas)
RAMAS_SEL <- c("Construcción","Act. de los Hogares",
               "Comercio al por Mayor y al por Menor; Rep. de Vehículos",
               "Industria Manufacturera","Enseñanza",
               "Adm. Pública y Defensa; Planes de Seguro Social Oblig.")
d_rama_t <- serie_dim("rama", cats=RAMAS_SEL) |>
  mutate(rama_c = coalesce(RAMA_CORTA[categoria], categoria))
ord_rt <- d_rama_t |> filter(periodo_id==ULT_SERIE) |> arrange(desc(informalidad)) |> pull(rama_c)
d_rama_t <- d_rama_t |> mutate(rama_c = factor(rama_c, levels=ord_rt))
p <- ggplot(d_rama_t, aes(fecha)) +
  annot_pandemia() +
  geom_line(aes(y=informalidad), linewidth=0.4, alpha=0.5, colour=OBS$azul) +
  geom_line(aes(y=inf_sa), linewidth=0.9, colour=OBS$azul_osc) +
  facet_wrap(~rama_c, ncol=2) +
  scale_y_continuous(labels=pct_es(), limits=c(0,1)) +
  scale_x_continuous(breaks=seq(2017,2025,2)) +
  labs(x=NULL, y="Tasa de informalidad")
guarda(p, "fig10_rama_t.pdf", 5.6)

# fig10_genero_t (feminización del cuentapropismo)
p <- ggplot(cta_fem_t, aes(fecha)) +
  annot_pandemia() +
  geom_hline(yintercept=0.5, linetype="dashed", colour=OBS$gris, linewidth=0.4) +
  geom_line(aes(y=share), linewidth=0.45, alpha=0.55, colour=OBS$magenta) +
  geom_line(aes(y=share_sa), linewidth=0.9, colour=OBS$magenta) +
  scale_y_continuous(labels=pct_es(), limits=c(0.30,0.52)) +
  scale_x_continuous(breaks=2016:2025) +
  labs(x=NULL, y="Participación femenina")
guarda(p, "fig10_genero_t.pdf", 3.6)

# fig10_educacion_t (tres franjas educativas)
d_edu_t <- capa3 |> filter(aglomerado=="Argentina", dimension=="educacion", serie=="estimada_hibrida",
                           periodo_id <= ULT_SERIE, !is.na(tasa_formalidad)) |>
  mutate(bucket=factor(ETQ_EDU_BUCKET[EDU_BUCKET[categoria]], levels=ETQ_EDU_BUCKET[ORD_EDU_BUCKET])) |>
  group_by(periodo_id, bucket) |> summarise(tasa=sum(tasa_formalidad*n_pond)/sum(n_pond), .groups="drop") |>
  arrange(bucket, periodo_id) |> group_by(bucket) |>
  mutate(fecha=periodo_a_fecha(periodo_id), tasa_sa=desest(tasa, periodo_id)) |> ungroup()
p <- ggplot(d_edu_t, aes(fecha, colour=bucket)) +
  annot_pandemia() +
  geom_line(aes(y=tasa), linewidth=0.45, alpha=0.55) +
  geom_line(aes(y=tasa_sa), linewidth=0.9) +
  scale_colour_manual(values=setNames(c(OBS$magenta,OBS$celeste,OBS$azul_osc), ETQ_EDU_BUCKET[ORD_EDU_BUCKET])) +
  scale_y_continuous(labels=pct_es()) +
  scale_x_continuous(breaks=2016:2025) +
  labs(x=NULL, y="Tasa de formalidad") +
  guides(colour=guide_legend(nrow=2))
guarda(p + leyenda_chica, "fig10_educacion_t.pdf", 4.4)

# fig10_edad_t (cuatro grupos etarios)
d_edad_t <- serie_dim("edad", cats=c("19-25","26-35","36-45","46-55")) |>
  mutate(categoria=factor(categoria, levels=c("46-55","36-45","26-35","19-25")))
p <- ggplot(d_edad_t, aes(fecha, colour=categoria)) +
  annot_pandemia() +
  geom_line(aes(y=tasa_formalidad), linewidth=0.45, alpha=0.55) +
  geom_line(aes(y=tasa_sa), linewidth=0.9) +
  scale_colour_manual(values=c("46-55"=OBS$azul_osc,"36-45"=OBS$azul,
                               "26-35"=OBS$celeste,"19-25"=OBS$magenta)) +
  scale_y_continuous(labels=pct_es()) +
  scale_x_continuous(breaks=2016:2025) +
  labs(x=NULL, y="Tasa de formalidad") +
  guides(colour=guide_legend(nrow=1))
guarda(p + leyenda_chica, "fig10_edad_t.pdf", 4.4)

# fig10_pobreza (pobreza x formalidad)
d_pob <- pob_t |>
  mutate(grupo = factor(if_else(formalidad_hibrida=="Informal","Ocupados informales","Ocupados formales"),
                        levels=c("Ocupados informales","Ocupados formales")))
p <- ggplot(d_pob, aes(fecha, colour=grupo)) +
  annot_pandemia() +
  geom_line(aes(y=tasa_pobreza), linewidth=0.45, alpha=0.55) +
  geom_line(aes(y=pobreza_sa), linewidth=0.9) +
  scale_colour_manual(values=c("Ocupados informales"=OBS$magenta,"Ocupados formales"=OBS$azul_osc)) +
  scale_y_continuous(labels=pct_es(), limits=c(0,NA)) +
  scale_x_continuous(breaks=2016:2025) +
  labs(x=NULL, y="Tasa de pobreza") +
  guides(colour=guide_legend(nrow=1))
guarda(p + leyenda_chica, "fig10_pobreza.pdf", 4.2)

# fig10_aglomerados (los 6 casos de D-006, con la serie nacional de referencia)
d_ag <- capa3 |> filter(dimension=="total", serie=="estimada_hibrida",
                        aglomerado %in% AGLOS_D006, periodo_id <= ULT_SERIE) |>
  arrange(aglomerado, periodo_id) |> group_by(aglomerado) |>
  mutate(fecha=periodo_a_fecha(periodo_id), tasa_sa=desest(tasa_formalidad, periodo_id)) |> ungroup() |>
  mutate(aglomerado = factor(aglomerado, levels=AGLOS_D006))
d_nac_ref <- .nac_t |> mutate(fecha=periodo_a_fecha(periodo_id))
p <- ggplot(d_ag, aes(fecha)) +
  annot_pandemia() +
  geom_line(data=d_nac_ref |> select(-any_of("aglomerado")),
            aes(y=tasa_formalidad), colour=OBS$gris, linewidth=0.5, alpha=0.6) +
  geom_line(aes(y=tasa_formalidad), linewidth=0.4, alpha=0.5, colour=OBS$azul) +
  geom_line(aes(y=coalesce(tasa_sa, tasa_formalidad)), linewidth=0.9, colour=OBS$azul_osc) +
  facet_wrap(~aglomerado, ncol=2) +
  scale_y_continuous(labels=pct_es()) +
  scale_x_continuous(breaks=seq(2017,2025,2)) +
  labs(x=NULL, y="Tasa de formalidad")
guarda(p, "fig10_aglomerados.pdf", 5.6)

# ── 4. Contrato ───────────────────────────────────────────────────────────────
cat("-- Contrato ---------------------------------------------------------\n")

# (regla_serie y tau_bloque se leen del contrato de e08b al comienzo del script, antes de guardar figuras)
contrato <- list(
  script        = "e11i_figuras_tesis.R",
  fecha         = Sys.time(),
  sufijo_modelo = SUFIJO_MODELO_GLM,
  # períodos
  per_ini = INI, per_ult = ULT, per_ult_serie = ULT_SERIE,
  n_trim_serie = N_TRIM_SERIE, n_aglos = N_AGLO,
  # serie nacional (hitos sin 2020) y foto oficial
  v_max_nac = v_max_nac, per_max_nac = per_max_nac,
  v_min_nac = v_min_nac, per_min_nac = per_min_nac,
  f_hib_ser = f_hib_ser, i_hib_ser = i_hib_ser,
  f_off_nac = f_off_nac, i_off_nac = i_off_nac,
  dif_metodo_pp = dif_metodo_pp,
  # brecha proxy vs híbrida
  brecha_min = brecha_min, brecha_max = brecha_max,
  per_br_min = per_br_min, per_br_max = per_br_max,
  brecha_obs_ult = brecha_obs_ult,
  # serie trimestral nacional sobre ocupados (D-010: re-anclaje de caps. 1/8):
  # híbrida + proxy legado (oficial_condform) + brecha, por trimestre. D-100: con la regla A
  # la híbrida es la serie de la regla del bloque (regla_serie), la que e13d compara en F-13D-SERIE
  serie_nacional = as.data.frame(brecha),
  # estructura y shift-share
  sh_emp_p0 = sh_emp_p0, sh_emp_p1 = sh_emp_p1,
  sh_cta_p0 = sh_cta_p0, sh_cta_p1 = sh_cta_p1,
  efecto_comp_pp = efecto_comp_pp, p0 = P0, p1 = P1,
  # categorías, cruces (foto = ULT; ser = ULT_SERIE; iguales sin extensión oficial, D-100 DD-14;
  # con la regla A los dos son la clasificación observada con la regla dual)
  i_emple = i_emple, i_cta = i_cta,
  i_emple_ser = i_emple_ser, i_cta_ser = i_cta_ser,
  f_var = f_var, f_muj = f_muj, f_pub = f_pub, f_priv = f_priv,
  f_univ = f_univ, f_prim = f_prim,
  # zona gris
  zg_disc = zg_disc, zg_asal = zg_asal,
  # ramas
  inf_constr_ult = inf_constr_ult, inf_domest_ult = inf_domest_ult,
  inf_indu_ini = inf_indu_ini, inf_indu_ult = inf_indu_ult,
  inf_comercio_ini = inf_comercio_ini, inf_comercio_ult = inf_comercio_ult,
  i_cta_it = i_cta_it, n_cta_it = n_cta_it,
  i_cta_prof = i_cta_prof, n_cta_prof = n_cta_prof, i_cta_resto = i_cta_resto,
  # género
  sh_fem_ini = sh_fem_ini, sh_fem_ult = sh_fem_ult,
  i_cta_muj_ini = i_cta_muj_ini, i_cta_var_ini = i_cta_var_ini,
  i_cta_muj_ult = i_cta_muj_ult, i_cta_var_ult = i_cta_var_ult,
  # edad
  f_jov_ini = f_jov_ini, f_jov_ult = f_jov_ult,
  f_med_ini = f_med_ini, f_med_ult = f_med_ult,
  ic_jov_ini = ic_jov_ini, ic_jov_ult = ic_jov_ult,
  sh_jov_cta_ini = sh_jov_cta_ini, sh_jov_cta_ult = sh_jov_cta_ult,
  f_jov_asal_ini = f_jov_asal_ini, f_jov_asal_ult = f_jov_asal_ult,
  # pobreza
  pob_inf_ult = pob_inf_ult, pob_for_ult = pob_for_ult,
  ind_inf_ult = ind_inf_ult, ind_for_ult = ind_for_ult,
  pob_ratio_min = pob_ratio_min, pob_ratio_max = pob_ratio_max,
  # aglomerados (D-006)
  tab_aglos = as.data.frame(tab_aglos),
  # (D-098, campo nuevo) frontera del rediseño: desde ahí se miden dif_metodo y el pooled IT
  primer_trimestre_rediseno = PRIMER_TRIMESTRE_REDISENO,
  # (D-100, campos nuevos) regla con que se armó serie_nacional y τ del bloque no asalariado
  # (umbral_calibracion_regla_A de e08b, calculado con las dos reglas)
  regla_serie = e11i_regla_serie,
  tau_bloque  = e11i_tau_bloque
)
saveRDS(contrato, PATH_CONTRATO)
cat("   [OK]", basename(PATH_CONTRATO), "\n")
cat("\nListo:", length(list.files(DIR_FIG_TESIS, pattern = "^fig10_.*\\.pdf$")),
    "figuras en", DIR_FIG_TESIS, "\n")
