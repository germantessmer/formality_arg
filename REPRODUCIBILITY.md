# Reproducibility note: from the public capa 1 files to the inputs of the pipeline

This note documents the one place where the public input differs from the data the pipeline reads, how the package closes that gap, and how the result was verified. Coverage throughout is 37 quarters, 2016Q4 to 2025Q4.

## The gap

The pipeline reads the EPH in its "capa 2" form. Capa 2 is a derived layer of the authors' EPH processing project (`eph_full`). It is not published.

The public input is "capa 1", distributed on the Dataverse of Universidad Nacional de Rosario ([DOI 10.57715/UNR/BL85Z8](https://doi.org/10.57715/UNR/BL85Z8)). Capa 1 lacks a set of derived variables and recodes that the pipeline needs.

## The fix: `00_prepara_capa2.R` and `lib/derivar_capa2.R`

`00_prepara_capa2.R` is run once, before the runner. It reads the 37 capa 1 files `EPH{YYYY}_T{Q}.RData` from `insumos/capa1/` (or from the folder given by the environment variable `EPH_CAPA1`), applies `lib/derivar_capa2.R` to each quarter and writes the result to `insumos/capa2/`. It takes about 2 minutes. The rest of the pipeline is unchanged.

`lib/derivar_capa2.R` replicates the following components of `eph_full`:

- **(A) Derived variables.** `nivel_educ_obtenido2` and `condicion_formalidad`.
- **(B) Normalization of existing variables.**
  - `sexo`: the labels `Hombre` / `Mujer` become `Varones` / `Mujeres`.
  - Income variables: every `ingreso_*` variable with a value of zero or less becomes `NA`, except the four household-level ones, which keep 0. Main-job incomes are kept only for the employed. Owner incomes are split by partners / no partners.
  - `region` and `aglomerado` become character.
- **(C) Identifiers.** `id_individuo`, `id_individuo_hist` and `id_hogar_trim`.
- **(D) The capa 2 variables that stage `e11` reads.** `edad_categoria`, `edad_categoria_intervalo`, `nivel_educ_obtenido3`, `fit_formalidad`, `tipo_empleo` and `categoria_ocupacional2`.
- **(E) Official household poverty and indigence.** INDEC methodology no. 22 with regional baskets: adult equivalents, household thresholds, `es_pobre_hogar`, `es_indigente_hogar` and the gaps.

## Verification

The verification was done on 2026-12-12. For each of the 37 quarters, 2016Q4 to 2025Q4, the files written by `00_prepara_capa2.R` were compared with the capa 2 files that the final run read.

- The number of rows is the same in every quarter.
- The two sets of files share between 339 and 432 columns per quarter. In every shared column the values, the classes and the factor levels are identical: 0 differing cells.
- Capa 2 has between 1,075 and 1,513 further columns per quarter. They are dummies and cross-tabulation helpers. A search by name over all stages, `lib/` and `config/` found that the pipeline reads none of them, with one exception: `informal_nsnc`. Stage `e09h` prints this variable only when it is present. That stage is a diagnostic that feeds the authors' thesis, not the paper.

## The June 2026 shim is superseded

The version of this package published in June 2026 included an earlier shim. It covered only component (A), the `sexo` relabel and three income variables. It no longer matched the current capa 2. The present `lib/derivar_capa2.R` replaces it.

## Pending capa 1 release

The verification above used capa 1 as reprocessed by the authors on 2026-11-23, after INDEC republished the quarters 2023Q4 to 2024Q3 with the redesigned questionnaire. That release has not yet been uploaded to the Dataverse; the upload is pending and is the authors' task. Earlier Dataverse releases are not guaranteed to reproduce the final results.
