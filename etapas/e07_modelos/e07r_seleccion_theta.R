# 🌟 e07r_seleccion_theta.R 🌟 ####
# Elección del modelo de θ (A o B) por retropredicción — cap. 6 (D-052)
#
# OBJETIVO: aplicar el criterio de D-052, fijado antes de ver las corridas: el
#   modelo de factores que usan la tesis y el paper es el que mejor retropredice;
#   la razón de verosimilitud de e06c y el Modelo B quedan como diagnóstico.
#   Decide el GLM, y el θ elegido se usa en las tres familias.
#
# CRITERIO (criterio_theta() de lib/criterio_theta.R, la misma en el paper):
#   - Medida: error medio absoluto, en puntos, entre la tasa predicha (probabilidad
#     media ponderada por pondera) y la tasa observada, en cada uno de los cuatro
#     trimestres del solapamiento, sobre la muestra de prueba del GLM.
#   - A y B se comparan sobre exactamente las mismas observaciones de prueba (la
#     etapa frena si no).
#   - Gana B solo si su error es menor y el intervalo del 95% de la diferencia
#     B − A (bootstrap pareado por hogar, percentiles) excluye el cero; si no, A.
#   - El 4T2025 y el placebo no se usan para elegir: quedan como validación.
#   Si gana un modelo distinto del canónico (MODELO_HETEROFACTOR de parametros.R),
#   la etapa frena antes de escribir el contrato y se decide antes de seguir.
#
# INPUTS:
#   rdos/modelos/e07f_particion_GLM4T.rds   — GLM con los θ de A (corrida canónica)
#   rdos/modelos/e07f_particion_GLM4TB.rds  — GLM con los θ de B (subcorrida B)
#   rdos/contratos/e07f_contrato_lasso_GLM4T{,B}.rds — control de fidelidad
#
# OUTPUTS:
#   rdos/contratos/e07r_contrato_seleccion_theta.rds
#   rdos/reportes/e07r_seleccion_theta.txt  — el reporte, también si la etapa frena
#
# Prueba sintética del criterio: docs/evidencia/test_criterio_theta_D052.R
#
# TIEMPO ESTIMADO: ~1 minuto (2.000 réplicas sobre ~12.000 observaciones).

# 🔧 Configuración -------------------------------------------------------------

source(here::here("config", "parametros.R"))
source(here::here("lib", "funciones_comunes.R"))

t_inicio <- proc.time()
cat("===================================================================\n")
cat("e07r — SELECCIÓN DEL MODELO DE θ POR RETROPREDICCIÓN (D-052)\n")
cat("Inicio:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("===================================================================\n\n")


# 🪫 1. Criterio de D-052 (común con el paper) ----------------------------------

# La función criterio_theta() vive en lib/criterio_theta.R (la carga
# funciones_comunes.R): la usan esta etapa y el contraste con random forest (e09o),
# y el paper copia ese archivo igual.

# 🪫 2. Artefactos de partición del GLM (A y B) ---------------------------------

cat("── 2. Artefactos de partición del GLM ──────────────────────────────\n")

leer_particion <- function(path, modelo) {
  hard_stop(file.exists(path),
            paste0("No existe ", basename(path), " (lo escribe e07f",
                   if (modelo == "B") " en la subcorrida B" else "", ")"))
  part <- readRDS(path)
  hard_stop(identical(part$modelo_theta, modelo),
            paste0(basename(path), ": modelo_theta = '", part$modelo_theta, "', se esperaba '", modelo, "'"))
  hard_stop(identical(part$semilla, SEED_GLOBAL),
            paste0(basename(path), ": la semilla no es SEED_GLOBAL"))
  hard_stop(all(part$periodo_test %in% TRIMESTRES_FORMALIDAD) &&
              setequal(unique(part$periodo_test), TRIMESTRES_FORMALIDAD),
            paste0(basename(path), ": la muestra de prueba no cubre exactamente TRIMESTRES_FORMALIDAD"))
  # Fidelidad: el artefacto es el de la misma corrida que el contrato del GLM
  path_contrato <- file.path(DIR_CONTRATOS, paste0("e07f_contrato_lasso_", part$sufijo_modelo, ".rds"))
  hard_stop(file.exists(path_contrato), paste0("No existe ", basename(path_contrato)))
  contrato <- readRDS(path_contrato)
  hard_stop(identical(contrato$auc_test, part$auc_test) && identical(contrato$n_test, length(part$y_test)),
            paste0(basename(path), " no coincide con ", basename(path_contrato),
                   " (AUC o n de prueba): ¿artefacto de otra corrida?"))
  cat(sprintf("   %s: modelo %s | prueba %s obs | AUC %.4f\n", basename(path), modelo,
              format(length(part$y_test), big.mark = ","), part$auc_test))
  data.frame(part$claves_test, y = part$y_test, pondera = part$pondera_test,
             pred = part$pred_test, stringsAsFactors = FALSE)
}

prueba_A <- leer_particion(PATH_07_PARTICION_GLM_A, "A")
prueba_B <- leer_particion(PATH_07_PARTICION_GLM_B, "B")


# 🪫 3. Criterio ---------------------------------------------------------------

cat("\n── 3. Criterio de D-052 ────────────────────────────────────────────\n")

res <- criterio_theta(prueba_A, prueba_B, n_boot = N_BOOT_THETA, semilla = SEED_GLOBAL)

reporte <- c(
  "e07r — Selección del modelo de θ por retropredicción (D-052)",
  sprintf("Familia decisora: GLM | muestra de prueba: %s obs, %s hogares",
          format(res$n_test, big.mark = ","), format(res$n_hogares_test, big.mark = ",")),
  "",
  "Trimestre | n prueba | tasa observada | predicha A | predicha B | error A | error B",
  sprintf("%-9s | %8s | %14.2f | %10.2f | %10.2f | %7.2f | %7.2f",
          res$por_trimestre$periodo, format(res$por_trimestre$n_test, big.mark = ","),
          res$por_trimestre$tasa_obs, res$por_trimestre$tasa_pred_A, res$por_trimestre$tasa_pred_B,
          res$por_trimestre$tasa_pred_A - res$por_trimestre$tasa_obs,
          res$por_trimestre$tasa_pred_B - res$por_trimestre$tasa_obs),
  "",
  sprintf("Error medio absoluto: A = %.3f puntos | B = %.3f puntos", res$mae_A, res$mae_B),
  sprintf("Diferencia B − A: %.3f puntos | IC 95%% (bootstrap pareado por hogar, %d réplicas): [%.3f, %.3f]",
          res$dif_B_menos_A, res$n_boot, res$ic95_dif[1], res$ic95_dif[2]),
  sprintf("Modelo elegido: %s | canónico (parametros.R): %s", res$modelo_elegido, MODELO_HETEROFACTOR)
)
cat(paste0("   ", reporte, collapse = "\n"), "\n")
path_reporte <- file.path(DIR_REPORTES, "e07r_seleccion_theta.txt")
writeLines(reporte, path_reporte, useBytes = FALSE)

# Si gana un modelo distinto del canónico, la etapa frena ANTES de escribir el
# contrato: un checkpoint no puede dar por hecha una elección que nadie aceptó.
hard_stop(identical(res$modelo_elegido, MODELO_HETEROFACTOR),
          sprintf(paste0("e07r: el criterio de D-052 elige el Modelo %s y la corrida usa el %s ",
                         "(MODELO_HETEROFACTOR). Se decide antes de seguir; ver %s"),
                  res$modelo_elegido, MODELO_HETEROFACTOR, path_reporte))


# 💾 4. Contrato ---------------------------------------------------------------

contrato_07r <- c(
  list(
    script           = "e07r_seleccion_theta.R",
    fecha            = Sys.time(),
    inputs           = c(basename(PATH_07_PARTICION_GLM_A), basename(PATH_07_PARTICION_GLM_B)),
    familia_decisora = "GLM",
    modelo_canonico  = MODELO_HETEROFACTOR,
    criterio         = paste("Error medio absoluto de la tasa por probabilidad media, en puntos,",
                             "en los trimestres del solapamiento sobre la muestra de prueba;",
                             "gana B solo si su error es menor y el IC 95% de B - A",
                             "(bootstrap pareado por hogar) excluye el cero (D-052)")
  ),
  res
)
saveRDS(contrato_07r, PATH_07R_CONTRATO)
cat(sprintf("\n   [✅] %s\n", basename(PATH_07R_CONTRATO)))
cat(sprintf("   [✅] %s\n", basename(path_reporte)))

cat(sprintf("\n✅ e07r completado en %.1f s — modelo de θ: %s\n",
            (proc.time() - t_inicio)[["elapsed"]], res$modelo_elegido))
