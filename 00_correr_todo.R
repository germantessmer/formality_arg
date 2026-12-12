# ==============================================================================
# 00_correr_todo.R — runner maestro de formality_doc
#
# Corre la escalera completa (etapas e02…e13) en orden, con:
#   - condición previa (D-054): una corrida desde cero frena si rdos/{contratos,
#     datos,modelos,inputs,reportes,figuras,cache,controles} tienen archivos; los
#     archiva el lanzador 00_lanzar_corrida.ps1;
#   - checkpoint por etapa, solo al reanudar (REPRO_REANUDAR=1): si TODOS sus
#     contratos existen y son legibles, se saltea;
#   - log por etapa en rdos/logs/;
#   - detención ante error en etapas críticas;
#   - ciclo de controles (D-068): cada aviso de R queda en rdos/logs/avisos_<stamp>.log
#     con el script que lo emitió (antes se diferían y se perdían); los controles de
#     los scripts (control() / informe() / hard_stop() con id) escriben
#     rdos/controles/controles.csv y el cierre resume cuántos quedaron fuera de rango.
#
# ESTADO (R6): migradas TODAS las etapas (e02, e05, e06, e07, e08, e09, e10,
# e11) + la etapa t5_ventana (sub-corrida de robustez T5 vía 01_subcorrida_ventana.R,
# proceso hijo con REPRO_VENTANA_T=5). Código compartido en lib/
# (funciones_comunes + módulos + theme_paper + diccionario_presentacion +
# formato_es). Corrida completa medida (R4): ~10,5 h de pared (heterofactor
# ~2,6 h, e09a ~3,3 h, sub-corrida T5 ~52 min; tabla completa en
# docs/R4_RESULTADOS.md; desde D-090 e06c y e09a estiman por la verosimilitud
# exacta sobre base_core entero, y sus tiempos están a medir). En Windows, lanzar
# con 00_lanzar_corrida.ps1 (archiva rdos, espera la ventana y la RAM, y lanza
# desacoplado con prioridad BelowNormal y el Rscript.exe de R 4.6.1 por ruta absoluta).
#
# D-098/D-099 (fase 1, 24/11/2026): REPRO_ETAPAS = "id1,id2,..." corre solo esas etapas, en el
# orden de ETAPAS (la noche de prueba de ventanas corre e05_ich y e06_heterofactor en
# rdos_prueba_D099/). Freno F-AJUSTES-CANONICOS: si la salida es rdos/ (la canónica), la corrida
# frena cuando las bases, el diccionario, el primer trimestre del rediseño o la ventana se
# apartan de su valor por defecto, o cuando REPRO_ETAPAS está fijada (una canónica corre
# entera). D-100 (27/11/2026): la decisión del umbral está tomada (regla del bloque de D-093,
# ventana V24 de D-099), así que el freno cubre también el universo de τ y la regla del nivel
# (REPRO_TAU_UNIVERSO, REPRO_REGLA_NIVEL): una corrida con la regla B o con 'observados' escribe
# en otra carpeta.
#
# Etapa final OPCIONAL "tesis" (REPRO_TESIS=1): sincroniza figuras a
# tesis/figuras, regenera _variables.yml + includes desde los contratos y
# renderiza el PDF del libro. Requiere Quarto+TinyTeX y pdftoppm (README).
# ==============================================================================

suppressPackageStartupMessages(library(here))
source(file.path(here::here(), "config", "parametros.R"))
source(file.path(here::here(), "lib", "comparar_contratos.R"))   # leer_controles() para el resumen (D-068)

# ── Declaración de etapas ─────────────────────────────────────────────────────
# scripts: en orden de ejecución DENTRO de la etapa (rutas relativas a etapas/).
# contratos: los que la etapa debe producir (checkpoint), con la convención de
# nombres D-022 (prefijo eNN+letra del script creador; datasets exentos).
# 99_verificar.R mapea estos nombres contra los contratos de referencia del
# proyecto actual (ver docs/MAPEO_NOMBRES.md).
ETAPAS <- list(

  list(
    id       = "e02_reglas",
    capitulo = "cap. 2 — sensibilidad de reglas de formalidad",
    critica  = FALSE,   # independiente: solo lee capa2
    scripts  = c("e02_reglas/e02a_sensibilidad_reglas_formalidad.R"),
    contratos = c("e02a_contrato_sensibilidad_reglas.rds")
  ),

  list(
    id       = "e05_ich",
    capitulo = "cap. 5 — panel base + MCA + ICH",
    critica  = TRUE,
    scripts  = c("e05_ich/e05a_diccionarios.R",
                 "e05_ich/e05b_carga_panel.R",
                 "e05_ich/e05c_taxonomia.R",
                 "e05_ich/e05d_ingresos_limpieza.R",
                 "e05_ich/e05e_ich.R",
                 "e05_ich/e05f_reporte_base.R"),
    contratos = c("e05e_contrato_ich.rds")
  ),

  list(
    id       = "e06_heterofactor",
    capitulo = "cap. 6 — proxies + FIML + theta (Modelo A default, D-007)",
    critica  = TRUE,
    scripts  = c("e06_heterofactor/e06a_proxies.R",
                 "e06_heterofactor/e06b_reporte_proxies.R",
                 "e06_heterofactor/e06c_heterofactor_estimacion.R",  # tiempo a medir (D-090)
                 "e06_heterofactor/e06d_diagnostico_theta.R",
                 "e06_heterofactor/e06e_diagnostico_comparativo.R",
                 "e06_heterofactor/e06f_reporte_heterofactor.R"),
    contratos = c("e06b_contrato_proxies.rds",
                  "e06c_contrato_heterofactor.rds",
                  "e06d_contrato_diagnostico_theta.rds",
                  "e06e_contrato_comparativo.rds")
  ),

  list(
    id       = "e07_modelos",
    capitulo = "cap. 7 — LASSO + post-LASSO x3 familias + comparativo",
    critica  = TRUE,
    scripts  = c("e07_modelos/e07a_lasso_LPM.R",  "e07_modelos/e07b_postlasso_LPM.R",
                 "e07_modelos/e07c_lasso_tiempo_LPM.R", "e07_modelos/e07d_lasso_interacciones_LPM.R",
                 "e07_modelos/e07e_lasso_reporte_LPM.R",
                 "e07_modelos/e07f_lasso_GLM.R",  "e07_modelos/e07g_postlasso_GLM.R",
                 "e07_modelos/e07h_lasso_tiempo_GLM.R", "e07_modelos/e07i_lasso_interacciones_GLM.R",
                 "e07_modelos/e07j_lasso_reporte_GLM.R",
                 "e07_modelos/e07k_lasso_SLS.R",  "e07_modelos/e07l_postlasso_SLS.R",
                 "e07_modelos/e07m_lasso_tiempo_SLS.R", "e07_modelos/e07n_lasso_interacciones_SLS.R",
                 "e07_modelos/e07o_lasso_reporte_SLS.R"),
    # e07p (comparativo del modelado) corre al FINAL de e08: lee los umbrales
    # de calibración de los contratos 08 (orden del pipeline original, capa 6).
    contratos = c(paste0(c("e07a", "e07f", "e07k"), "_contrato_lasso_",         c(SUFIJO_MODELO_LPM, SUFIJO_MODELO_GLM, SUFIJO_MODELO_SLS), ".rds"),
                  paste0(c("e07b", "e07g", "e07l"), "_contrato_postlasso_",     c(SUFIJO_MODELO_LPM, SUFIJO_MODELO_GLM, SUFIJO_MODELO_SLS), ".rds"),
                  paste0(c("e07c", "e07h", "e07m"), "_contrato_tiempo_",        c(SUFIJO_MODELO_LPM, SUFIJO_MODELO_GLM, SUFIJO_MODELO_SLS), ".rds"),
                  paste0(c("e07d", "e07i", "e07n"), "_contrato_interacciones_", c(SUFIJO_MODELO_LPM, SUFIJO_MODELO_GLM, SUFIJO_MODELO_SLS), ".rds"))
  ),

  list(
    id       = "e07q_recorrido",
    capitulo = "caps. 4 a 7 — recorrido de variables previo al LASSO y motivos de exclusión (D-043)",
    critica  = FALSE,   # solo lee: diccionarios, paneles, recetas de e07 y las reglas de config/
    # Etapa propia (no dentro de e07_modelos) para que su checkpoint no dispare
    # la re-corrida del modelado: corre en ~1-3 min.
    scripts  = c("e07_modelos/e07q_recorrido_variables.R"),
    contratos = c("e07q_contrato_recorrido.rds")
  ),

  list(
    id       = "e08_backcasting",
    capitulo = "cap. 8 — backcasting + hibrida x3 + comparativos",
    critica  = TRUE,
    scripts  = c("e08_backcasting/e08a_backcasting_LPM.R",
                 "e08_backcasting/e08b_backcasting_GLM.R",
                 "e08_backcasting/e08c_backcasting_SLS.R",
                 "e08_backcasting/e08d_reporte_backcasting_LPM.R",
                 "e08_backcasting/e08e_reporte_backcasting_GLM.R",
                 "e08_backcasting/e08f_reporte_backcasting_SLS.R",
                 "e08_backcasting/e08g_reporte_hibrido_LPM.R",
                 "e08_backcasting/e08h_reporte_hibrido_GLM.R",
                 "e08_backcasting/e08i_reporte_hibrido_SLS.R",
                 "e08_backcasting/e08j_comp_retropredictivo.R",
                 "e08_backcasting/e08k_comp_hibrido.R",
                 "e07_modelos/e07p_comp_modelado.R"),  # comparativo del modelado (cap. 7): necesita los contratos 08
    contratos = c(paste0(c("e08a", "e08b", "e08c"), "_contrato_backcasting_", c(SUFIJO_MODELO_LPM, SUFIJO_MODELO_GLM, SUFIJO_MODELO_SLS), ".rds"),
                  "e08j_contrato_comp_retropredictivo.rds",
                  "e08k_contrato_comp_hibrido.rds")
  ),

  list(
    id       = "b_modelo",
    capitulo = "cap. 6 — comparación A/B dentro del pipeline (D-046): e07a/f/k + e07b/g/l + e08a/b/c con los θ del Modelo B",
    critica  = FALSE,
    # Proceso hijo aislado (Rscript 01_subcorrida_B.R con REPRO_MODELO_HETERO=B):
    # el override del modelo jamás toca la corrida canónica de este proceso.
    # Reemplaza al insumo congelado insumos/archivo_thetaB.
    subcorrida = "01_subcorrida_B.R",
    scripts  = character(0),
    contratos = c(
      paste0(c("e07a", "e07f", "e07k"), "_contrato_lasso_",       c("LPM", "GLM", "SLS"), "4TB.rds"),
      paste0(c("e07b", "e07g", "e07l"), "_contrato_postlasso_",   c("LPM", "GLM", "SLS"), "4TB.rds"),
      paste0(c("e08a", "e08b", "e08c"), "_contrato_backcasting_", c("LPM", "GLM", "SLS"), "4TB.rds")
    )
  ),

  list(
    id       = "e07r_theta",
    capitulo = "cap. 6 — elección del modelo de θ por retropredicción (D-052): GLM con los θ de A y de B sobre la misma muestra de prueba",
    # Crítica: si el criterio elige un modelo distinto del canónico (MODELO_HETEROFACTOR),
    # la etapa frena sin escribir su contrato y la corrida se detiene para decidir.
    # Necesita los artefactos de partición de e07f (GLM4T) y de la subcorrida B (GLM4TB).
    critica  = TRUE,
    scripts  = c("e07_modelos/e07r_seleccion_theta.R"),
    contratos = c("e07r_contrato_seleccion_theta.rds")
  ),

  list(
    id       = "h_particion",
    capitulo = "cap. 7 — test prerregistrado de partición por hogar (D-082): e07a/b/f/g/k/l con hogares enteros fuera del entrenamiento, y e07f con los θ de B",
    # Proceso hijo aislado (Rscript 01_subcorrida_H.R con REPRO_PARTICION=hogar): la
    # partición por hogar jamás toca la corrida canónica (sufijos 4TH / 4TBH). No crítica:
    # el test nunca frena la corrida canónica.
    critica  = FALSE,
    subcorrida = "01_subcorrida_H.R",
    scripts  = character(0),
    contratos = unname(CONTRATOS_PARTICION_H)
  ),

  list(
    id       = "e07s_particion",
    capitulo = "cap. 7 — lectura del test de partición por hogar (D-082): frenos, D-052 con hogares enteros, Δ AUC pareado y veredicto",
    critica  = FALSE,   # si un freno falla, escribe «TEST INVÁLIDO» en su reporte y la corrida sigue
    scripts  = c("e07_modelos/e07s_particion_hogar.R"),
    contratos = c(basename(PATH_07S_CONTRATO))
  ),

  # D-097 (pregunta 7 de los referís): el GLM sin la entropía de estabilidad entre las candidatas. La
  # subcorrida re-estima e07f y e07g con REPRO_CANDIDATAS=sin_entropia (sufijo GLM4TSE) en un proceso hijo,
  # y e13k compara, en el proceso principal, los efectos marginales de θ con y sin la entropía (como e07r
  # después de b_modelo). Ninguna de las dos cambia nada de lo que consumen las etapas siguientes.
  list(
    id       = "se_candidatas",
    capitulo = "cap. 7 — GLM sin la entropía de estabilidad entre las candidatas (D-097): e07f y e07g con sufijo GLM4TSE",
    critica  = FALSE,
    subcorrida = "01_subcorrida_SE.R",
    scripts  = character(0),
    contratos = unname(CONTRATOS_SIN_ENTROPIA)
  ),

  list(
    id       = "e13k_sin_entropia",
    capitulo = "caps. 6 y 7 — efectos marginales de θ con y sin la entropía de estabilidad, con errores agrupados por hogar, y correlación θ_B–entropía (D-097)",
    critica  = FALSE,   # terminal: lee las particiones de e07f y los CSV de e07g de las dos variantes
    scripts  = c("e13_ronda_referis/e13k_sin_entropia.R"),
    contratos = c("e13k_contrato_sin_entropia.rds")
  ),

  list(
    id       = "t5_ventana",
    capitulo = "cap. 9 — sub-corrida de robustez T5 (D-002/D-005): e07+e08 con 5 trimestres",
    critica  = FALSE,
    # Proceso hijo aislado (Rscript 01_subcorrida_ventana.R, caso T5, con REPRO_VENTANA_T=5):
    # el override de ventana jamas toca la corrida 4T de este proceso. Desde Tesis 41 (12/12/2026)
    # el caso T5 vive en el script de ventana (regla 4 de D-123); τ y la regla del nivel, los canónicos.
    subcorrida = "01_subcorrida_ventana.R",
    scripts  = character(0),
    entorno  = c(REPRO_VENTANA_T    = "5",
                 REPRO_TAU_UNIVERSO = TAU_UNIVERSO,
                 REPRO_REGLA_NIVEL  = REGLA_NIVEL),
    contratos = c(
      paste0(c("e07a", "e07f", "e07k"), "_contrato_lasso_",         c("LPM", "GLM", "SLS"), "5T.rds"),
      paste0(c("e07b", "e07g", "e07l"), "_contrato_postlasso_",     c("LPM", "GLM", "SLS"), "5T.rds"),
      paste0(c("e07c", "e07h", "e07m"), "_contrato_tiempo_",        c("LPM", "GLM", "SLS"), "5T.rds"),
      paste0(c("e07d", "e07i", "e07n"), "_contrato_interacciones_", c("LPM", "GLM", "SLS"), "5T.rds"),
      paste0(c("e08a", "e08b", "e08c"), "_contrato_backcasting_",   c("LPM", "GLM", "SLS"), "5T.rds")
    )
  ),

  # D-094: benchmark sin factores latentes (referí 3, c. 3). Proceso hijo aislado (Rscript 01_subcorrida_N.R
  # con REPRO_SIN_FACTORES=1): la lista de candidatas sin θ jamás toca la corrida canónica (sufijo 4TN).
  # No crítica: es un benchmark; la lee solo e13h, en la etapa e13_sin_factores.
  list(
    id       = "n_sin_factores",
    capitulo = "cap. 9 — benchmark sin factores latentes (D-094): e07a/f/k + e07b/g/l + e08a/b/c sin θ entre las candidatas",
    critica  = FALSE,
    subcorrida = "01_subcorrida_N.R",
    scripts  = character(0),
    contratos = unname(CONTRATOS_SIN_FACTORES)
  ),

  list(
    id       = "e09_validacion",
    capitulo = "cap. 9 — ventanas T4/T5 + bateria de robustez 10a-10o",
    critica  = FALSE,   # como la capa 7 del master original: sigue ante error
    # Orden interno respeta dependencias (nombres originales entre paréntesis):
    # e09a(10a) -> (e09b(10b), e09c(10i)); e09d(10c) -> e09e(10d).
    # D-112 (orden corregido el 5/12/2026): e09f, e09m y e09p leen el contrato de e11i y corren
    # en la etapa e09_serie_publicada, después de e11_argentina.
    scripts  = c("e09_validacion/e09a_robustness_heterofactor.R",   # tiempo a medir (D-090)
                 "e09_validacion/e09b_robustness_comparacion_modeloA.R",
                 "e09_validacion/e09c_backcast_factores_restringidos.R",
                 "e09_validacion/e09d_bandas_incertidumbre_GLM.R",
                 "e09_validacion/e09e_calibracion_bootstrap.R",
                 "e09_validacion/e09g_loco_quarter_GLM.R",
                 "e09_validacion/e09h_desc_jubilatorio_sensitivity.R",
                 "e09_validacion/e09i_descomposicion_gap.R",
                 "e09_validacion/e09j_loco_aglomerado_GLM.R",
                 "e09_validacion/e09k_coef_stability_GLM.R",
                 "e09_validacion/e09l_measurement_invariance_proxies.R",
                 "e09_validacion/e09n_subgroup_stability_GLM.R",
                 "e09_validacion/e09o_ml_benchmark_confusion.R"),
    # Nombres derivados de los contratos de referencia reales (pipeline/rdos/contratos)
    # con el prefijo D-022 del script creador. e02a_contrato_sensibilidad_reglas lo
    # produce e02a pero integra la bateria del cap. 9, por eso figura en el checkpoint.
    contratos = c("e09a_contrato_robustness_hetero.rds",
                  "e09b_contrato_comparacion_modeloA.rds",
                  "e09c_contrato_backcast_restr.rds",
                  "e09d_contrato_ci_bootstrap.rds",
                  "e09e_contrato_calibracion.rds",
                  "e09g_contrato_loco_quarter.rds",
                  "e09h_contrato_pp07h_missingness.rds",
                  "e02a_contrato_sensibilidad_reglas.rds",
                  "e09i_contrato_descomposicion_gap.rds",
                  "e09j_contrato_loco_geo.rds",
                  "e09k_contrato_coef_stability.rds",
                  "e09l_contrato_invariance.rds",
                  "e09n_contrato_subgroup.rds",
                  "e09o_contrato_benchmark.rds")
  ),

  list(
    id       = "e10_error",
    capitulo = "cap. 10 — anatomia de los casos mal clasificados (D-015)",
    critica  = FALSE,
    scripts  = c("e10_error/e10a_perfiles_malclasificados.R"),
    contratos = c("e10a_contrato_perfiles_error.rds")
  ),

  list(
    id       = "e11_argentina",
    capitulo = "cap. 11 — descriptivo Argentina (consume e08; universo ocupados, D-010)",
    critica  = FALSE,
    scripts  = c("e11_argentina/e11a_extrae_formalidad_rev.R",
                 "e11_argentina/e11b_trae_base_eph.R",
                 "e11_argentina/e11c_genera_capa2_estimada.R",
                 "e11_argentina/e11d_genera_capa3_estimada.R",
                 "e11_argentina/e11e_genera_capa3_anatomia.R",
                 "e11_argentina/e11f_pobreza_formalidad.R",
                 "e11_argentina/e11g_mapas_aglomerados.R",
                 "e11_argentina/e11h_analisis_aglomerados.R",
                 "e11_argentina/e11i_figuras_tesis.R"),
    contratos = c("e11i_contrato_capitulo_argentina.rds")
  ),

  # D-112 (orden corregido el 5/12/2026): e09f, e09m y e09p comparan contra la serie publicada y
  # frenan si su base difiere de serie_nacional del contrato de e11i. Hasta el 5/12 corrían dentro de
  # e09_validacion, antes de e11, y en una corrida desde cero (noche 1 de R 4.6.1) e09f falló porque ese
  # contrato todavía no existía. Van acá, después de e11_argentina. e09p necesita, además, t5_ventana.
  # Nada de la escalera consume sus contratos.
  list(
    id       = "e09_serie_publicada",
    capitulo = "cap. 9 — validación externa con el SIPA, sensibilidad a la escasez y ventanas T4/T5, sobre la serie publicada (D-112)",
    critica  = FALSE,
    scripts  = c("e09_validacion/e09f_validacion_sipa.R",
                 "e09_validacion/e09m_sparsity_sensitivity_GLM.R",
                 "e09_validacion/e09p_comp_ventanas.R"),
    contratos = c("e09f_contrato_sipa_validation.rds",
                  "e09m_contrato_sparsity.rds",
                  "e09p_contrato_ventanas.rds")
  ),

  list(
    id       = "e12_placebo",
    capitulo = "cap. 9 — validacion placebo por pseudo-retroprediccion (D-071): mismo procedimiento, mismo X, otro Y",
    critica  = FALSE,   # robustez: lee lo consolidado (e05c, e06c, e07f/g, e08b) y escribe solo sus objetos e12x
    # Protocolo pre-registrado del paper, copiado intacto: docs/placebo/PROTOCOLO.md.
    # e12b y e12c recorren "fidelidad" (condicion previa: el arnes reproduce e07f y e08b)
    # y los tres targets; ~25 min con cv.glmnet en paralelo (REPRO_PLACEBO_SECUENCIAL=1: ~35).
    scripts  = c("e12_placebo/e12a_placebo_targets.R",
                 "e12_placebo/e12b_placebo_lasso.R",
                 "e12_placebo/e12c_placebo_backcast.R",
                 "e12_placebo/e12d_placebo_reporte.R"),
    contratos = c("e12a_contrato_targets.rds",
                  paste0("e12b_contrato_lasso_",    c("fidelidad", "cobertura_paga", "subocupacion", "empleo_estatal"), "_", SUFIJO_MODELO_GLM, ".rds"),
                  paste0("e12c_contrato_backcast_", c("fidelidad", "cobertura_paga", "subocupacion", "empleo_estatal"), "_", SUFIJO_MODELO_GLM, ".rds"),
                  paste0("e12d_contrato_reporte_", SUFIJO_MODELO_GLM, ".rds"))
  ),

  # D-090: diagnóstico de la MLE canónica de e06c, que desde D-090 estima por la verosimilitud
  # exacta. Lee solo el panel de e06a y el modelo de e06c (ya no el restringido de e09a ni el
  # contrato de e09b), así que podría correr apenas termina e06_heterofactor; va al final para
  # no demorar lo canónico, y como etapa propia para que su checkpoint no haga correr de nuevo
  # e06c al reanudar (desde D-100 la sigue solo e13_regla_umbral). No crítica: es un diagnóstico, no cambia nada de lo que consumen e07-e12.
  # (Hasta D-090 la seguían las dos etapas de la robustez exacta de D-083, retiradas en D-090.)
  list(
    id       = "e06g_exacta",
    capitulo = "cap. 6 — diagnóstico de la MLE canónica del heterofactor (D-090): fidelidad de la verosimilitud exacta, error de la cuadratura por bloques y precisión del puntaje",
    critica  = FALSE,
    scripts  = c("e06_heterofactor/e06g_verosimilitud_exacta.R"),
    contratos = c(basename(PATH_06G_CONTRATO))
  ),

  # D-100 (DD-11): robustez de la regla del umbral y campos de D-093 sobre la serie nueva. Lee lo
  # consolidado de e07a/f/k, e08a/b/c (columnas _ocup e híbrida, τ de las dos reglas), la capa 3 y el
  # contrato de e11i y las predicciones de e12c, así que va después de e12_placebo; DD-11 la pone
  # última de la escalera (e06g_exacta no lee nada de ella). Corre solo con la
  # regla A: su primer control es el freno de entrada F-13D-REGLA, y con REPRO_REGLA_NIVEL=B (que
  # F-AJUSTES-CANONICOS manda fuera de rdos/) frena por diseño y, como no es crítica, la corrida sigue.
  # La primera pasada de V8 la ensaya por el runner con REPRO_ETAPAS=e13_regla_umbral.
  list(
    id       = "e13_regla_umbral",
    capitulo = "caps. 9 a 11 — regla del umbral (D-093, D-100): τ del bloque y de todos los ocupados, serie con cada regla, placebo y campos de D-093 sobre la serie nueva",
    critica  = FALSE,   # robustez: no cambia nada de lo que consumen las demás etapas
    # D-109: e13g dibuja la descomposición de la brecha de la serie publicada desde el contrato de e13d
    scripts  = c("e13_ronda_referis/e13d_regla_umbral.R",
                 "e13_ronda_referis/e13g_figura_descomposicion.R"),
    contratos = c("e13d_contrato_regla_umbral.rds", "e13g_contrato_figura_descomposicion.rds")
  ),

  # D-096: disponibilidad histórica de las 319 variables de la EPH (e13b), sobre la capa 2 congelada, el
  # diccionario de capa 1 e insumos/indec/ (SHA-256 en MANIFEST.md), más el contrato y el inventario de e07q de
  # rdos/ (e07q_recorrido corre mucho antes en la escalera). D-103 y D-104: no respuesta de PP07H y EMPLEO entre
  # los asalariados (e13e) y la regla del paper frente a EMPLEO (e13f), sobre los conteos del microdato del INDEC
  # congelados en insumos/indec/; leen solo esos CSV y, e13f, el contrato de e02a de referencia/ (fidelidad).
  # e13e y e13f tenían que entrar acá antes de V9 y no entraron (omisión vista por Paper 15 el 1/12); se corrieron
  # sobre la salida de V9 con la corrida corta de docs/evidencia/V9/ (Germán, 1/12: «Corrida corta»). e13b entró
  # el 1/12 (reprogramado para el vintage D-098) y corre sobre V9 con docs/evidencia/D-096/corrida_corta_e13b.ps1.
  list(
    id       = "e13_ronda_referis",
    capitulo = "caps. 2, 7 y 9 — disponibilidad histórica de las variables (D-096), no respuesta de PP07H y EMPLEO (D-103) y regla del paper frente a EMPLEO (D-104), en el microdato del INDEC",
    critica  = FALSE,   # terminal: nada la consume dentro de la escalera
    scripts  = c("e13_ronda_referis/e13b_disponibilidad_variables.R",
                 "e13_ronda_referis/e13e_no_respuesta_asalariados.R",
                 "e13_ronda_referis/e13f_regla_vs_empleo.R"),
    contratos = c("e13b_contrato_disponibilidad.rds", "e13e_contrato_no_respuesta.rds", "e13f_contrato_regla_vs_empleo.rds")
  ),

  # D-094: lectura del benchmark sin factores. Lee los *4T y los *4TN de la subcorrida N (etapa n_sin_factores),
  # la serie de e11a y el contrato de e11i, y, como referencia cruzada, e09c y el placebo (e12b, e12c): va
  # después de todas ellas. Terminal: nada la consume dentro de la escalera.
  list(
    id       = "e13_sin_factores",
    capitulo = "cap. 9 — benchmark sin factores latentes (D-094): serie, selección y ajuste fuera de muestra con y sin θ",
    critica  = FALSE,
    scripts  = c("e13_ronda_referis/e13h_sin_factores.R"),
    contratos = c(basename(PATH_13H_CONTRATO))
  ),

  # D-095 (referí 2, comentario 3; desvío n.º 3 del protocolo del placebo, aprobado el 1/12/2026): combinación de
  # familias. e13i regenera las réplicas del posterior del LPM y del SLS (fidelidad contra boot_summary de e07a/e07k,
  # sin tocarlos) y la varianza de la tasa del bloque de las tres familias; e12b y e12c corren el placebo con el LPM y
  # el SLS (REPRO_FAMILIAS_PLACEBO, fijada solo mientras corre esta etapa: el GLM ya corrió en e12_placebo y sus
  # salidas no se tocan); e13j compara las reglas R0 a R7 en la formalidad y en el placebo. Lee lo consolidado de
  # e07, e08, e09d y e12: va después de e12_placebo y de e13_regla_umbral. Terminal: nada la consume.
  list(
    id       = "e13_combinacion",
    capitulo = "caps. 9 y 10 — combinación de familias (D-095): réplicas del LPM y del SLS, placebo con las tres familias y reglas R0 a R7",
    critica  = FALSE,   # terminal: nada la consume dentro de la escalera
    entorno  = c(REPRO_FAMILIAS_PLACEBO = "LPM,SLS"),
    scripts  = c("e13_ronda_referis/e13i_replicas_familias.R",
                 "e12_placebo/e12b_placebo_lasso.R",
                 "e12_placebo/e12c_placebo_backcast.R",
                 "e13_ronda_referis/e13j_combinacion.R"),
    contratos = c("e13i_contrato_replicas.rds",
                  unlist(lapply(c(SUFIJO_MODELO_LPM, SUFIJO_MODELO_SLS), function(s) c(
                    paste0("e12b_contrato_lasso_",    c("fidelidad", "cobertura_paga", "subocupacion", "empleo_estatal"), "_", s, ".rds"),
                    paste0("e12c_contrato_backcast_", c("fidelidad", "cobertura_paga", "subocupacion", "empleo_estatal"), "_", s, ".rds")))),
                  "e13j_contrato_combinacion.rds")
  ),

  # D-114, D-119 y D-121: la serie de los independientes contra el proxy de Maurizio y Monsalvo (2021, Box 1). e13l
  # lee el panel 08 del GLM, el panel 02, la serie de e11a, el contrato de e13d (F-13L-SERIE) y la capa 2; e13m dibuja
  # la figura del cap. 11 desde el contrato de e13l. Va después de e13_regla_umbral. Se corrieron sueltos sobre la
  # salida de D-113 (7/12 y 9/12) y entran a la escalera el 10/12 (pedido de Germán, pendiente desde Tesis 34).
  list(
    id       = "e13_proxy_maurizio",
    capitulo = "cap. 11 — los independientes contra el criterio productivo de Maurizio y Monsalvo (D-114, D-119, D-121)",
    critica  = FALSE,   # terminal: nada la consume dentro de la escalera
    scripts  = c("e13_ronda_referis/e13l_proxy_maurizio.R",
                 "e13_ronda_referis/e13m_figura_proxy_maurizio.R"),
    contratos = c(basename(PATH_E13L_CONTRATO), basename(PATH_E13M_CONTRATO))
  ),

  # D-111: cuestionario o distancia. e13n lee los contratos y las predicciones canónicas de e12b/e12c (cobertura
  # paga, GLM), e12a y el panel 08, y corre e12b y e12c con la ventana inversa (E13N_VENTANA) y salidas de sufijo
  # propio (E13N_SUFIJO), sin tocar las canónicas; desvía las filas de controles de esa corrida a DIR_E13N_CONTROLES.
  # Va después de e12_placebo. Pico de RAM ~4,8 GB (e12c con las bandas). Entra a la escalera el 10/12.
  list(
    id       = "e13_placebo_inverso",
    capitulo = "cap. 9 — placebo inverso, panel rotante y descriptivos de la frontera del rediseño (D-111)",
    critica  = FALSE,   # terminal: nada la consume dentro de la escalera
    scripts  = c("e13_ronda_referis/e13n_placebo_inverso.R"),
    contratos = c(basename(PATH_E13N_CONTRATO),
                  paste0("e12b_contrato_lasso_",    E13N_TARGET, "_", SUFIJO_MODELO_GLM, E13N_SUFIJO, ".rds"),
                  paste0("e12c_contrato_backcast_", E13N_TARGET, "_", SUFIJO_MODELO_GLM, E13N_SUFIJO, ".rds"))
  )
)

# D-124 (10/12/2026): la prueba de ventanas de año completo de D-099 entra a la escalera, para que e13a y e13c
# salgan de la corrida canónica (antes salían de rdos_prueba_D099, borrada el 9/12). Las ventanas registradas que no
# son la base (E13C_VENTANAS_SUBCORRIDA: V23 y V2324) corren su subcorrida en un proceso hijo, con su etiqueta en el
# sufijo y con el τ y la regla del nivel de este proceso, que son los canónicos (F-AJUSTES-CANONICOS); V24 es la
# corrida canónica (E13C_ETIQUETA_ARCHIVO). Sin `contratos`: la subcorrida se saltea sola si tiene todos los suyos
# (01_subcorrida_ventana.R, «Salto»), y así la lista no se repite acá. Pico de RAM ~10 GB (V23, noche del 7/12);
# ~68 min V23 y ~130 min V2324. Terminales: solo las lee la etapa e13_prueba_ventanas.
ETAPAS <- c(ETAPAS, lapply(E13C_VENTANAS_SUBCORRIDA, function(et) list(
  id         = paste0("ventana_", et),
  capitulo   = paste0("cap. 9 — subcorrida de la ventana ", et, " (D-099, D-124): e07a/b/f/g/k/l, e08a/b/c y e12a/b/c con ",
                      paste(range(E13C_VENTANAS_REGISTRADAS[[et]]), collapse = " a ")),
  critica    = FALSE,
  subcorrida = "01_subcorrida_ventana.R",
  scripts    = character(0),
  contratos  = character(0),
  entorno    = c(REPRO_VENTANA          = paste(E13C_VENTANAS_REGISTRADAS[[et]], collapse = ","),
                 REPRO_VENTANA_ETIQUETA = et,
                 REPRO_TAU_UNIVERSO     = TAU_UNIVERSO,
                 REPRO_REGLA_NIVEL      = REGLA_NIVEL))),
  list(list(
    id       = "e13_prueba_ventanas",
    capitulo = "cap. 9 — prueba de ventanas de año completo (D-099, D-113) y regla del umbral del bloque no asalariado (D-093) sobre las tres ventanas",
    critica  = FALSE,   # terminal: nada la consume dentro de la escalera
    scripts  = c("e13_ronda_referis/e13a_umbral_bloque.R",
                 "e13_ronda_referis/e13c_prueba_ventanas.R"),
    entorno  = c(REPRO_E13C_BOOTSTRAP = "1"),   # D-124 (Tesis 40, 12/12/2026): e13c con el bootstrap de la diferencia V24 − V23
    contratos = c(basename(PATH_13A_CONTRATO), basename(PATH_13C_CONTRATO)))))

# ── Selección de etapas (D-099): REPRO_ETAPAS = "id1,id2,..." ─────────────────
# Corre solo esas etapas, en el orden de ETAPAS (no en el de la variable). Un id que no existe
# frena antes de tocar nada. En la salida canónica (rdos/) la frena F-AJUSTES-CANONICOS, más abajo.
ETAPAS_PEDIDAS <- trimws(strsplit(Sys.getenv("REPRO_ETAPAS", ""), ",", fixed = TRUE)[[1]])
ETAPAS_PEDIDAS <- ETAPAS_PEDIDAS[nzchar(ETAPAS_PEDIDAS)]
if (length(ETAPAS_PEDIDAS)) {
  ids_etapas   <- vapply(ETAPAS, `[[`, "", "id")
  desconocidas <- setdiff(ETAPAS_PEDIDAS, ids_etapas)
  if (length(desconocidas))
    stop("REPRO_ETAPAS trae etapas que no existen: ", paste(desconocidas, collapse = ", "),
         " (las del runner: ", paste(ids_etapas, collapse = ", "), ")", call. = FALSE)
  ETAPAS <- ETAPAS[ids_etapas %in% ETAPAS_PEDIDAS]
}

# ── Infraestructura ───────────────────────────────────────────────────────────

.ts <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

stamp      <- format(Sys.time(), "%Y%m%d_%H%M%S")
log_master <- file.path(DIR_LOGS, paste0("correr_todo_", stamp, ".log"))
# D-068: todo aviso de R queda escrito, con su script, en este archivo (antes el runner
# los difería y R cerraba con "Hubo 50 o más avisos"). Los procesos hijos (B, T5)
# escriben al mismo archivo: lo reciben en REPRO_LOG_AVISOS.
log_avisos <- file.path(DIR_LOGS, paste0("avisos_", stamp, ".log"))
Sys.setenv(REPRO_LOG_AVISOS = log_avisos, REPRO_PROCESO = "principal")
registrar_aviso <- function(s) function(w) {
  cat(sprintf("[%s] %s: %s\n", .ts(), s, conditionMessage(w)), file = log_avisos, append = TRUE)
  tryCatch(invokeRestart("muffleWarning"), error = function(e) NULL)
}
logline <- function(...) {
  msg <- paste0("[", .ts(), "] ", ...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_master, append = TRUE)
}

# D-105 (DP-4): un contrato de un productor de CONTRATOS_AJUSTE hecho con otro ajuste no cuenta como hecho
ajuste_ok <- function(p, r) {
  if (!sub("^(e[0-9]{2}[a-z]).*$", "\\1", basename(p)) %in% CONTRATOS_AJUSTE) return(TRUE)
  identical(if (is.null(r$ajuste_proyeccion)) "penalizado" else r$ajuste_proyeccion, AJUSTE_PROYECCION)
}
contratos_ok <- function(etapa) {
  paths <- file.path(DIR_CONTRATOS, etapa$contratos)
  # e11 escribe su contrato en rdos/contratos tambien (unificado en el repro)
  if (!length(paths)) return(FALSE)
  all(vapply(paths, function(p) {
    if (!file.exists(p)) return(FALSE)
    r <- try(readRDS(p), silent = TRUE)
    !inherits(r, "try-error") && ajuste_ok(p, r)
  }, logical(1)))
}

RSCRIPT_HIJO <- file.path(R.home("bin"), "Rscript")

correr_etapa <- function(etapa) {
  log_etapa <- file.path(DIR_LOGS, paste0(etapa$id, ".log"))

  # D-054: el checkpoint solo vale al reanudar; una corrida desde cero corre todo
  if (REANUDAR && contratos_ok(etapa)) {
    logline("SKIP  ", etapa$id, " — contratos presentes y legibles (checkpoint)")
    return(invisible("skip"))
  }

  # D-095: variables de entorno propias de la etapa (campo `entorno`): se fijan solo mientras corre la etapa y al
  # terminar vuelven a su valor anterior (o se borran). Cada script vuelve a cargar config/parametros.R y las lee ahí.
  # D-124: se fijan antes de las sub-corridas, para que el proceso hijo las herede (ventana_V23, ventana_V2324).
  if (length(etapa$entorno)) {
    entorno_antes <- Sys.getenv(names(etapa$entorno), unset = NA, names = TRUE)
    on.exit({
      for (k in names(entorno_antes))
        if (is.na(entorno_antes[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, setNames(list(entorno_antes[[k]]), k))
    }, add = TRUE)
    do.call(Sys.setenv, as.list(etapa$entorno))
    logline("  entorno de la etapa ", etapa$id, ": ", paste(names(etapa$entorno), etapa$entorno, sep = " = ", collapse = " | "))
  }

  # Sub-corridas (t5_ventana): proceso hijo aislado, no source() en este proceso
  if (!is.null(etapa$subcorrida)) {
    logline("INICIO ", etapa$id, " — proceso hijo: Rscript ", etapa$subcorrida)
    t0 <- Sys.time()
    # D-049: el hijo corre con el Rscript de este mismo R, no con el que encuentre el
    # PATH (en esta máquina, C:\Program Files\R\bin\Rscript.bat elige la versión)
    Sys.setenv(OPENBLAS_NUM_THREADS = BLAS_HILOS)   # D-074: el hijo hereda el entorno de cómputo fijo
    Sys.setenv(REPRO_AJUSTE_PROYECCION = AJUSTE_PROYECCION)   # D-105 (DP-4): el hijo proyecta con el mismo ajuste
    status <- system2(RSCRIPT_HIJO, args = etapa$subcorrida,
                      stdout = log_etapa, stderr = log_etapa)
    if (status != 0) {
      logline("  ERROR en ", etapa$subcorrida, " (exit ", status, ") — ver ", log_etapa)
      if (isTRUE(etapa$critica)) stop("Sub-corrida fallida: ", etapa$id)
      return(invisible("error"))
    }
    logline("FIN    ", etapa$id, " — ",
            round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
    return(invisible("ok"))
  }

  faltantes <- etapa$scripts[!file.exists(file.path(RUTA_SCRIPTS, etapa$scripts))]
  if (length(faltantes)) {
    logline("VACIA ", etapa$id, " — scripts aun no migrados (R3 pendiente): ",
            paste(basename(faltantes), collapse = ", "))
    return(invisible("pendiente"))
  }

  logline("INICIO ", etapa$id, " — ", etapa$capitulo)
  t0 <- Sys.time()
  for (s in etapa$scripts) {
    logline("  corre ", s)
    cat("[", .ts(), "] ", s, "\n", file = log_etapa, append = TRUE)
    Sys.setenv(REPRO_SCRIPT = s)   # D-068: lo lee .registrar_control() para la tabla de controles
    ok <- tryCatch({
      withCallingHandlers(
        source(file.path(RUTA_SCRIPTS, s), local = new.env(parent = globalenv()),
               encoding = "UTF-8"),
        warning = registrar_aviso(s))
      TRUE
    }, error = function(e) {
      logline("  ERROR en ", s, ": ", conditionMessage(e))
      cat("ERROR: ", conditionMessage(e), "\n", file = log_etapa, append = TRUE)
      FALSE
    })
    gc()
    if (!ok) {
      if (isTRUE(etapa$critica)) stop("Etapa critica fallida: ", etapa$id, " (", s, ")")
      logline("  (etapa no critica: continua con el siguiente script)")
    }
  }
  logline("FIN    ", etapa$id, " — ",
          round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
  invisible("ok")
}

# ── Condición previa: corrida desde cero (D-054) ─────────────────────────────
# Una corrida desde cero arranca sin nada de una corrida anterior: hay cachés que se
# reusan si coincide algo superficial (las imputaciones guardan una en rdos/datos;
# los diccionarios, otra en rdos/inputs). El lanzador 00_lanzar_corrida.ps1 archiva
# estas carpetas y el runner frena si encuentra algún archivo en ellas. Para reanudar
# una corrida interrumpida, con los checkpoints por contrato: REPRO_REANUDAR=1.
REANUDAR <- identical(Sys.getenv("REPRO_REANUDAR", "0"), "1")
DIRS_DESDE_CERO <- c(DIR_CONTRATOS, DIR_DATOS, DIR_MODELOS, DIR_INPUTS,
                     DIR_REPORTES, DIR_FIGURAS, DIR_CACHE, DIR_CONTROLES)
if (!REANUDAR) {
  restos <- unlist(lapply(DIRS_DESDE_CERO, list.files, recursive = TRUE, full.names = TRUE))
  restos <- restos[basename(restos) != ".gitkeep"]
  if (length(restos) > 0)
    stop("Corrida desde cero con restos de una corrida anterior (", length(restos), " archivos; ",
         "por ejemplo ", paste(head(restos, 3), collapse = ", "), "). Archivarlos con ",
         "00_lanzar_corrida.ps1, o reanudar con REPRO_REANUDAR=1.", call. = FALSE)
}

# D-074: entorno de cómputo. OpenBLAS fijó sus hilos al cargarse con OPENBLAS_NUM_THREADS (la
# pone el lanzador; el .Renviron del proyecto la repite); tiene que valer BLAS_HILOS (§12) y la
# heredan los hijos. Si falta o difiere, o la máquina no tiene esos procesadores, no se corre.
# D-077: va DESPUÉS de la condición previa de corrida desde cero, porque hard_stop() con id
# escribe su veredicto en rdos/controles/controles.csv, una de las carpetas que esa condición
# exige vacías (el 29/10 a las 20:40 la corrida 5 frenó por su propia fila de F-ENTORNO).
source(file.path(here::here(), "lib", "validaciones.R"))   # hard_stop() con id (D-068)
Sys.setenv(REPRO_SCRIPT = "00_correr_todo.R")
hard_stop(identical(Sys.getenv("OPENBLAS_NUM_THREADS"), as.character(BLAS_HILOS)) &&
            parallel::detectCores() >= BLAS_HILOS,
          "OPENBLAS_NUM_THREADS no vale BLAS_HILOS o la máquina tiene menos procesadores lógicos: lanzar con 00_lanzar_corrida.ps1 (D-074)",
          id = "F-ENTORNO", valor = paste0(Sys.getenv("OPENBLAS_NUM_THREADS", "(sin fijar)"), " / ", parallel::detectCores()),
          metrica = "OPENBLAS_NUM_THREADS heredado y procesadores lógicos de la máquina", universo = "entorno de cómputo")

# D-098/D-099 (fase 1): la salida canónica (rdos/) solo se escribe con los ajustes por defecto y la
# escalera entera. AJUSTES_NO_CANONICOS lo arma config/parametros.R (bases, diccionario, salida,
# rediseño, ventana explícita, τ, regla del nivel y, desde D-105, el ajuste que proyecta: el penalizado
# desde que el defecto es el posterior); acá se descuenta la salida (es la condición del
# freno) y se suman la ventana T5 en el proceso principal y REPRO_ETAPAS. Hasta D-100 se descontaba
# también τ, porque la decisión del umbral no estaba tomada.
AJUSTES_RUNNER <- c(
  AJUSTES_NO_CANONICOS[setdiff(names(AJUSTES_NO_CANONICOS), "RUTA_OUTPUTS")],
  ventana_T    = if (!nzchar(VENTANA_EXPLICITA) && ETIQUETA_VENTANA != "4T")
                   paste0(ETIQUETA_VENTANA, " = ", paste(TRIMESTRES_FORMALIDAD, collapse = ",")),
  REPRO_ETAPAS = if (length(ETAPAS_PEDIDAS)) paste(ETAPAS_PEDIDAS, collapse = ","),
  # D-095: las familias del placebo las fija solo la etapa e13_combinacion (campo `entorno`); fijadas para toda la
  # corrida, e12_placebo correría otra familia que la canónica
  REPRO_FAMILIAS_PLACEBO = if (nzchar(Sys.getenv("REPRO_FAMILIAS_PLACEBO", ""))) Sys.getenv("REPRO_FAMILIAS_PLACEBO"))
if (RUTA_OUTPUTS == RUTA_OUTPUTS_DEFAULT) {
  hard_stop(length(AJUSTES_RUNNER) == 0,
            paste0("La salida es rdos/ (la canónica) y hay ajustes no canónicos: ",
                   paste(names(AJUSTES_RUNNER), AJUSTES_RUNNER, sep = " = ", collapse = " | "),
                   ". Una corrida con otros ajustes escribe en otra carpeta (REPRO_RUTA_OUTPUTS)"),
            id = "F-AJUSTES-CANONICOS", valor = length(AJUSTES_RUNNER), umbral = 0L,
            metrica = "ajustes que se apartan del valor por defecto (bases, diccionario, rediseño, ventana, universo de τ, regla del nivel, REPRO_ETAPAS) con salida en rdos/",
            universo = "configuración del proceso principal")
}

# ── Ejecución ────────────────────────────────────────────────────────────────
logline("formality_doc — corrida maestra (ventana ", ETIQUETA_VENTANA, " = ",
        paste(TRIMESTRES_FORMALIDAD, collapse = ", "),
        ", heterofactor Modelo ", MODELO_HETEROFACTOR, ", seed ", SEED_GLOBAL, ", ",
        if (REANUDAR) "REANUDA con checkpoints" else "desde cero", ")")
logline("  observados: ", length(TRIMESTRES_OBSERVADOS), " (", TRIMESTRES_OBSERVADOS[1], " a ",
        max(TRIMESTRES_OBSERVADOS), "; rediseño desde ", PRIMER_TRIMESTRE_REDISENO, "; previos ",
        length(TRIMESTRES_PREVIOS), ", posteriores ", length(TRIMESTRES_POSTERIORES), ")",
        " | umbral τ calibrado sobre '", TAU_UNIVERSO, "' (", length(TRIMESTRES_TAU), " trimestres, población '",
        TAU_POBLACION, "')", " | regla del nivel ", REGLA_NIVEL,
        if (SERIE_OBSERVADA_REDISENO) " (serie observada desde el rediseño)" else " (híbrida en todo el panel)",
        " | salida ", RUTA_OUTPUTS, " | etiqueta ", Sys.getenv("REPRO_ETIQUETA", "(sin fijar)"))
if (length(ETAPAS_PEDIDAS))
  logline("  REPRO_ETAPAS: corren solo ", paste(vapply(ETAPAS, `[[`, "", "id"), collapse = ", "))
if (length(AJUSTES_NO_CANONICOS))
  logline("  AJUSTES NO CANÓNICOS: ", paste(names(AJUSTES_NO_CANONICOS), AJUSTES_NO_CANONICOS, sep = " = ", collapse = " | "))

resultado <- lapply(ETAPAS, correr_etapa)
names(resultado) <- vapply(ETAPAS, `[[`, "", "id")

logline("Resumen: ", paste(names(resultado), unlist(resultado), sep = "=", collapse = " | "))

# ── Etapa final OPCIONAL: tesis (sync figuras + variables + render) ───────────
# Se activa con REPRO_TESIS=1 (mismo patrón que REPRO_VENTANA_T). Integra los
# tres pasos post-corrida que hasta R5 eran manuales. Requisitos adicionales:
# Quarto + TinyTeX (render) y pdftoppm (gemelos PNG; ver 02_sync_figuras_tesis.ps1).
# Si quarto no está en el PATH del proceso, indicar el binario con QUARTO_BIN.
if (identical(Sys.getenv("REPRO_TESIS", "0"), "1")) {
  dir_tesis <- file.path(RUTA_PROYECTO, "tesis")

  paso_tesis <- function(id, nombre, cmd, args, wd = RUTA_PROYECTO) {
    log_paso <- file.path(DIR_LOGS, paste0("tesis_", id, ".log"))
    logline("TESIS  ", nombre, " — log: ", basename(log_paso))
    old <- setwd(wd); on.exit(setwd(old), add = TRUE)
    status <- system2(cmd, args, stdout = log_paso, stderr = log_paso)
    if (status != 0) stop("Paso de tesis fallido: ", nombre,
                          " (exit ", status, ") — ver ", log_paso)
  }

  # 1. rdos/figuras -> tesis/figuras (nombres que el qmd espera + gemelo PNG 150 dpi)
  paso_tesis("sync", "sincronizacion de figuras (02_sync_figuras_tesis.ps1)",
             "powershell",
             c("-NoProfile", "-ExecutionPolicy", "Bypass",
               "-File", "02_sync_figuras_tesis.ps1"))

  # 2. _variables.yml + includes _tab_*.md desde referencia/contratos (Tesis 41: lo de esta corrida entra al congelarlo)
  paso_tesis("variables", "generar_variables.R (contratos -> variables citables)",
             RSCRIPT_HIJO, "generar_variables.R", wd = dir_tesis)

  # 3. Render del libro a PDF (tesis/_book/)
  quarto_bin <- Sys.getenv("QUARTO_BIN", unname(Sys.which("quarto")))
  if (!nzchar(quarto_bin))
    stop("quarto no esta en el PATH de este proceso: setear QUARTO_BIN con la ruta al binario")
  paso_tesis("render", "quarto render (PDF)", quarto_bin,
             c("render", "--to", "pdf"), wd = dir_tesis)

  logline("TESIS  completa — PDF en tesis/_book/")
} else {
  logline("Etapa tesis omitida (activarla: REPRO_TESIS=1 -> sync figuras + variables + render)")
}

# ── Resumen de controles (D-068): la lectura de la mañana es esta línea y la tabla ──
tabla_ctl  <- leer_controles(file.path(DIR_CONTROLES, "controles.csv"))
n_avisos_r <- if (file.exists(log_avisos)) length(readLines(log_avisos, warn = FALSE)) else 0L
if (is.null(tabla_ctl)) {
  logline("Controles: sin tabla (ningún control registrado) | avisos de R: ", n_avisos_r,
          " (", basename(log_avisos), ")")
} else {
  fuera <- tabla_ctl[tabla_ctl$tipo == "aviso" & tabla_ctl$veredicto != "OK", , drop = FALSE]
  logline("Controles: ", nrow(tabla_ctl), " evaluados | avisos fuera de rango: ", nrow(fuera),
          if (nrow(fuera)) paste0(" (", paste(unique(paste0(fuera$id, " en ", basename(fuera$script),
                                                            " [", fuera$proceso, "]")), collapse = "; "), ")") else "",
          " | frenos registrados: ", sum(tabla_ctl$tipo == "freno"),
          " | informes: ", sum(tabla_ctl$tipo == "informe"),
          " | avisos de R: ", n_avisos_r, " (", basename(log_avisos), ")",
          " | tabla: ", file.path(DIR_CONTROLES, "controles.csv"))
}

logline("Corrida terminada. Verificar equivalencia con: source('99_verificar.R')")
