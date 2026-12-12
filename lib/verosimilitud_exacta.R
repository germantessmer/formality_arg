# ==============================================================================
# verosimilitud_exacta.R
# La verosimilitud del heterofactor sin cuadratura (D-081, precisión del 31/10, 19:20; D-083)
# ==============================================================================
# 📌 OBJETIVO:
#    El modelo de e06c es factorial lineal-gaussiano. Cada proxy j cumple
#      m_ij = mhat_ij + a_Aj θ_A + a_Bj θ_B + ε_ij,   con ε_ij ~ N(0, σ_j²), θ ~ N(0, I)
#    (D-053: el prior está en los pesos de Gauss-Hermite), y cada proxy carga en un solo
#    factor (las cuatro cognitivas en θ_A y las tres socioemocionales en θ_B). Así, las
#    proxies observadas de una persona son normales con covarianza Λ Λ' + Σ, y la
#    integral sobre θ que e06c aproxima con la cuadratura de Gauss-Hermite tiene forma
#    cerrada. Además se separa en dos bloques, uno por factor, porque θ_A y θ_B son
#    independientes y ninguna proxy carga en los dos.
#
#    En un bloque con cargas a, varianzas s2 = σ² y residuos observados r = m − mhat
#    (FIML: las proxies NA no entran), sean S = Σ_obs a²/s2, b = Σ_obs a·r/s2, la
#    varianza posterior v = 1/(1 + S) y la media posterior μ = b·v. Entonces
#      log L_i = −½ [ n_obs·log 2π + Σ_obs log s2 + log(1 + S) + Q ],
#      Q = Σ_obs (r − a·μ)²/s2 + μ²
#    (la cuadrática r'Σ⁻¹r escrita como el mínimo en θ de Σ (r − aθ)²/s2 + θ², que no
#    cancela números grandes). θ | m ~ N(μ, v): la media posterior es el puntaje exacto
#    que e06c aproxima con HF_K_NODES_PUNTAJE nodos.
#    El gradiente sale de la identidad de Fisher (∇ log p(m) = E_posterior[∇ log p(m, θ)]):
#      ∂/∂mhat_j = (r_j − a_j μ)/s2_j
#      ∂/∂a_j    = [μ (r_j − a_j μ) − a_j v]/s2_j
#      ∂/∂log σ_j = −1 + [(r_j − a_j μ)² + a_j² v]/s2_j
#
#    Los parámetros van en el mismo vector que ll_bifactor() de e06c: alpha_m [n_M],
#    cargas libres de θ_A, cargas libres de θ_B, beta_m por columnas [n_X × n_M] y
#    log σ [n_M]. Fuera de [HF_SIGMA_MIN, HF_SIGMA_MAX], o con algo no finito, vale
#    HF_LL_PENAL, como en e06c.
#    Para validar, ll_gh_bloques() hace la cuadratura de e06c (nodos √2·x y pesos
#    w/√π) por bloques: con K nodos por dimensión es la misma cuenta que la grilla de
#    K² de e06c, porque el integrando se separa.
#
#    Porteo literal de docs/evidencia/medicion_nodos_D081/verosimilitud_exacta_D081.R
#    (el original queda ahí intacto: lo leen los scripts de la evidencia). Las seis
#    funciones son las mismas, con el mismo cuerpo.
#    Pruebas: docs/evidencia/medicion_nodos_D081/test_verosimilitud_exacta_D081.R
#    (sintética, 6 de 6) y verificar_exacta_D081.R (datos reales, |Δ| < 1e-9 con e06c).
#
# 📤 FUNCIONES EXPORTADAS:
#    · desarmar_par()   — vector de parámetros de e06c → lista con cargas completas y beta_m
#    · armar_par()      — $params de un modelo de e06c → vector, en el orden de par_start
#    · bloque_exacto()  — un bloque (un factor): log L_i, posterior y piezas del gradiente
#    · ll_exacta()      — verosimilitud exacta y su gradiente analítico
#    · puntaje_exacto() — medias y desvíos posteriores exactos de θ_A y θ_B
#    · ll_gh_bloques()  — la cuadratura de e06c por bloques, con K nodos por dimensión
#
#    D-090 (4/11/2026): la exacta pasa a ser el estimador canónico de e06c y e09a, sobre
#    base_core entero. Se agregan cinco funciones para la estimación, que usan e06c, e09a y
#    e06g (las seis de arriba no cambian):
#    · objetivo_exacto() — fn y gr para optim(), una evaluación por punto (caché)
#    · ajustar_exacta()  — BFGS con reinicios hasta que el gradiente por observación baje
#                          del umbral (HF_EXACTA_GRAD_OBS)
#    · orientar_thetaB() — el signo de θ_B: carga de HF_ORIENTACION_PROXY_B ≥ 0
#    · ll_sin_thetaB()   — la verosimilitud con las cargas de θ_B en cero y el resto en su
#                          óptimo (forma cerrada: MCO por proxy)
#    · ee_exacta()       — errores estándar de la Hessiana numérica del gradiente analítico
#    Ninguna llama a hard_stop()/control()/informe(): devuelven los valores y el freno lo
#    escribe la etapa (así la fila va a la tabla de controles que la etapa tiene a la vista,
#    también en el ensayo de equivalencia, que la redirige en el entorno del script).
#    Prueba: docs/evidencia/identificacion_thetaB_D090/test_lib_D090.R (parte 2)
#
# 📦 DEPENDENCIAS: HF_LL_PENAL, HF_SIGMA_MIN y HF_SIGMA_MAX (config/parametros.R §12);
#    fastGHQuad (solo ll_gh_bloques). ajustar_exacta() recibe sus constantes (HF_EXACTA_*)
#    como argumentos: la etapa las lee en su entorno
# ==============================================================================

# Vector de parámetros de e06c <-> lista con cargas completas (n_M) y la matriz beta
desarmar_par <- function(par, n_M, n_X, carga_A, carga_B) {
  idx <- 1
  am  <- par[idx:(idx + n_M - 1)]; idx <- idx + n_M
  aAf <- par[idx:(idx + sum(carga_A) - 1)]; idx <- idx + sum(carga_A)
  aBf <- par[idx:(idx + sum(carga_B) - 1)]; idx <- idx + sum(carga_B)
  bv  <- par[idx:(idx + n_X * n_M - 1)]; idx <- idx + n_X * n_M
  ls  <- par[idx:(idx + n_M - 1)]
  aA <- numeric(n_M); aA[carga_A] <- aAf
  aB <- numeric(n_M); aB[carga_B] <- aBf
  list(alpha_m = am, alpha_A = aA, alpha_B = aB, beta_m = matrix(bv, nrow = n_X, ncol = n_M), log_sigma = ls)
}
# Desde el objeto de un modelo de e06c ($params), en el orden de par_start de e06c (arranque D-060). Con
# cols (las columnas de X), las filas de beta_m se ordenan por nombre, como hace el arranque de e06c.
armar_par <- function(params, carga_A, carga_B, cols = NULL) {
  b <- params$beta_m
  if (!is.null(cols)) {
    if (is.null(rownames(b)) || !setequal(rownames(b), cols)) stop("beta_m no tiene las covariables de X")
    b <- b[cols, , drop = FALSE]
  }
  c(params$alpha_m, params$alpha_A[carga_A], params$alpha_B[carga_B], as.numeric(b), log(params$sigma_eps))
}

# Un bloque (un factor): log L_i, media y varianza posteriores y las piezas del gradiente
bloque_exacto <- function(R, O, a, s2) {
  # R: residuos [N × nb] con 0 donde la proxy es NA; O: 1 si observada, 0 si no; a, s2: [nb]
  S  <- drop(O %*% (a^2 / s2))
  b  <- drop(R %*% (a / s2))
  v  <- 1 / (1 + S)
  mu <- b * v
  E  <- (R - outer(mu, a)) * O                       # r − a·μ en las observadas, 0 en las NA
  inv_s2 <- matrix(1 / s2, nrow(R), length(s2), byrow = TRUE)
  Q  <- rowSums(E^2 * inv_s2) + mu^2
  ll_i <- -0.5 * (rowSums(O) * log(2 * pi) + drop(O %*% log(s2)) + log1p(S) + Q)
  list(ll_i = ll_i, mu = mu, v = v,
       g_mhat = E * inv_s2,
       g_a    = colSums(mu * E * inv_s2) - a * colSums(v * O) / s2,
       g_logs = colSums(O * (-1 + (E^2 + outer(v, a^2) * O) * inv_s2)))
}

# Verosimilitud exacta (y su gradiente) sobre M [N × n_M, con NA] y X [N × n_X]
ll_exacta <- function(par, X, M, carga_A, carga_B, gradiente = FALSE) {
  n_M <- ncol(M); n_X <- ncol(X)
  if (any(!is.finite(par))) return(if (gradiente) list(ll = HF_LL_PENAL, gr = rep(0, length(par))) else HF_LL_PENAL)
  p <- desarmar_par(par, n_M, n_X, carga_A, carga_B)
  sg <- exp(p$log_sigma)
  if (any(sg < HF_SIGMA_MIN) || any(sg > HF_SIGMA_MAX))
    return(if (gradiente) list(ll = HF_LL_PENAL, gr = rep(0, length(par))) else HF_LL_PENAL)
  mhat <- matrix(p$alpha_m, nrow(M), n_M, byrow = TRUE) + X %*% p$beta_m
  O <- !is.na(M); R <- M - mhat; R[!O] <- 0; O <- O * 1
  ll <- 0
  g_mhat <- matrix(0, nrow(M), n_M); g_a <- numeric(n_M); g_logs <- numeric(n_M)
  for (blq in list(list(J = which(carga_A), a = p$alpha_A), list(J = which(carga_B), a = p$alpha_B))) {
    r <- bloque_exacto(R[, blq$J, drop = FALSE], O[, blq$J, drop = FALSE], blq$a[blq$J], sg[blq$J]^2)
    ll <- ll + sum(r$ll_i)
    g_mhat[, blq$J] <- r$g_mhat; g_a[blq$J] <- r$g_a; g_logs[blq$J] <- r$g_logs
  }
  if (!gradiente) return(ll)
  gr <- c(colSums(g_mhat), g_a[carga_A], g_a[carga_B], as.numeric(crossprod(X, g_mhat)), g_logs)
  list(ll = ll, gr = gr)
}

# Medias posteriores exactas (el puntaje) de θ_A y θ_B, con los parámetros del vector de e06c
puntaje_exacto <- function(par, X, M, carga_A, carga_B) {
  n_M <- ncol(M)
  p <- desarmar_par(par, n_M, ncol(X), carga_A, carga_B)
  sg <- exp(p$log_sigma)
  mhat <- matrix(p$alpha_m, nrow(M), n_M, byrow = TRUE) + X %*% p$beta_m
  O <- !is.na(M); R <- M - mhat; R[!O] <- 0; O <- O * 1
  pt <- function(J, a) bloque_exacto(R[, J, drop = FALSE], O[, J, drop = FALSE], a[J], sg[J]^2)
  rA <- pt(which(carga_A), p$alpha_A); rB <- pt(which(carga_B), p$alpha_B)
  list(theta_A = rA$mu, theta_B = rB$mu, sd_A = sqrt(rA$v), sd_B = sqrt(rB$v))
}

# La cuadratura de Gauss-Hermite de e06c por bloques, con K nodos por dimensión (para validar)
ll_gh_bloques <- function(par, X, M, carga_A, carga_B, K) {
  n_M <- ncol(M)
  p <- desarmar_par(par, n_M, ncol(X), carga_A, carga_B)
  sg <- exp(p$log_sigma)
  gh <- fastGHQuad::gaussHermiteData(K)
  x  <- sqrt(2) * gh$x; lw <- log(gh$w / sqrt(pi))
  mhat <- matrix(p$alpha_m, nrow(M), n_M, byrow = TRUE) + X %*% p$beta_m
  ll <- 0
  for (blq in list(list(J = which(carga_A), a = p$alpha_A), list(J = which(carga_B), a = p$alpha_B))) {
    L <- matrix(lw, nrow(M), K, byrow = TRUE)
    for (j in blq$J) {
      o <- !is.na(M[, j])
      z <- (M[o, j] - mhat[o, j] - outer(rep(1, sum(o)), blq$a[j] * x)) / sg[j]
      L[o, ] <- L[o, ] - 0.918938533204673 - log(sg[j]) - 0.5 * z^2
    }
    mx <- apply(L, 1, max)
    ll <- ll + sum(mx + log(rowSums(exp(L - mx))))
  }
  ll
}


# ── D-090: la estimación canónica por la exacta (e06c, e09a, e06g) ─────────────────────────

# Posiciones de las cargas libres de θ_B y de log σ en el vector de parámetros de e06c
pos_cargas_B <- function(n_M, carga_A, carga_B) n_M + sum(carga_A) + seq_len(sum(carga_B))
pos_log_sigma <- function(n_par, n_M) n_par - n_M + seq_len(n_M)

# fn y gr (de −logLik) para optim(). optim() pide fn y gr por separado, y BFGS evalúa gr en el último
# punto que aceptó, donde ya evaluó fn: cada punto se evalúa una sola vez, con el gradiente (cuesta lo
# mismo que sin él, ~1,1 s en 1,48 M filas), y se guarda. El resultado es el mismo que sin caché.
objetivo_exacto <- function(X, M, carga_A, carga_B) {
  ult_par <- NULL; ult <- NULL; n_eval <- 0L
  evaluar <- function(p) {
    if (!identical(p, ult_par)) {
      ult <<- ll_exacta(p, X, M, carga_A, carga_B, gradiente = TRUE)
      ult_par <<- p
      n_eval <<- n_eval + 1L
    }
    ult
  }
  list(fn = function(p) -evaluar(p)$ll, gr = function(p) -evaluar(p)$gr, n_eval = function() n_eval)
}

# BFGS con el gradiente analítico y, mientras el máximo del gradiente por observación no baje del
# umbral, nuevos BFGS desde donde paró (cada uno rehace la aproximación de la Hessiana; con cientos de
# parámetros, uno solo puede parar antes), hasta un máximo de reinicios o hasta que uno no mejore. Es el
# ajuste de e06g (D-083) con el umbral por observación: el gradiente es una suma sobre las filas y el
# punto donde BFGS para por reltol lo deja proporcional a N.
# Argumentos: reltol y maxit de cada BFGS (HF_EXACTA_RELTOL, HF_EXACTA_MAXIT), el umbral del gradiente
# por observación (HF_EXACTA_GRAD_OBS) y el máximo de reinicios (HF_EXACTA_REINICIOS); la etapa los pasa
# desde su entorno (el ensayo de humo los achica ahí).
# Devuelve el resultado de optim() con: ll (logLik), grad (máx |∇|), grad_obs (máx |∇| / n_obs),
# reinicios, counts acumulados y la traza de cada BFGS (logLik y gradiente por observación al terminar).
ajustar_exacta <- function(inicio, obj, n_obs, reltol, maxit, grad_obs_ok, reinicios) {
  ctl <- list(maxit = maxit, reltol = reltol)
  grad_obs <- function(p) max(abs(obj$gr(p))) / n_obs
  f <- optim(inicio, fn = obj$fn, gr = obj$gr, method = "BFGS", control = ctl)
  f$reinicios <- 0L
  f$traza <- data.frame(bfgs = 0L, loglik = -f$value, grad_obs = grad_obs(f$par), n_fn = f$counts[[1]], n_gr = f$counts[[2]])
  while (f$convergence == 0 && f$traza$grad_obs[nrow(f$traza)] > grad_obs_ok && f$reinicios < reinicios) {
    g <- optim(f$par, fn = obj$fn, gr = obj$gr, method = "BFGS", control = ctl)
    if (!(g$value < f$value)) { f$counts <- f$counts + g$counts; break }   # no mejoró: queda donde estaba (sus evaluaciones cuentan)
    g$counts <- g$counts + f$counts
    g$reinicios <- f$reinicios + 1L
    g$traza <- rbind(f$traza, data.frame(bfgs = g$reinicios, loglik = -g$value, grad_obs = grad_obs(g$par),
                                         n_fn = g$counts[[1]], n_gr = g$counts[[2]]))
    f <- g
  }
  f$ll <- -f$value
  f$grad <- max(abs(obj$gr(f$par)))
  f$grad_obs <- f$grad / n_obs
  f
}

# El signo de θ_B (D-090). El de cada bloque no está identificado: invertir las cargas de un factor y el
# factor deja la verosimilitud igual. Se fija con la carga de proxy_ref ≥ 0 (HF_ORIENTACION_PROXY_B): si
# es negativa se invierten las cargas de θ_B, y con ellas θ_B, que el puntaje calcula después. Devuelve
# el vector orientado, si se invirtió y |logLik con el bloque invertido − logLik| (se calcula siempre,
# se invierta o no: es la invariancia que justifica la regla; la etapa la frena con F-ORIENTACION-B).
orientar_thetaB <- function(par, X, M, carga_A, carga_B, proxies, proxy_ref) {
  if (!proxy_ref %in% proxies[carga_B]) stop("orientar_thetaB: ", proxy_ref, " no es una proxy de θ_B")
  pos_B <- pos_cargas_B(ncol(M), carga_A, carga_B)
  k <- pos_B[proxies[carga_B] == proxy_ref]
  espejo <- par; espejo[pos_B] <- -par[pos_B]
  dif_ll <- abs(ll_exacta(espejo, X, M, carga_A, carga_B) - ll_exacta(par, X, M, carga_A, carga_B))
  invertido <- par[k] < 0
  list(par = if (invertido) espejo else par, invertido = invertido, dif_ll = dif_ll, proxy_ref = proxy_ref)
}

# La verosimilitud del modelo sin θ_B (sus cargas en cero) con el resto en su óptimo, en forma cerrada.
# Con las cargas en cero, cada proxy de θ_B es una regresión normal sobre X en sus filas observadas
# (FIML), cuyo óptimo es MCO con σ² = SCR/n. El bloque de θ_A no comparte parámetros con el de θ_B (cada
# proxy carga en un solo factor) y queda donde está. Devuelve el logLik y el vector restringido.
ll_sin_thetaB <- function(par, X, M, carga_A, carga_B) {
  n_M <- ncol(M); n_X <- ncol(X)
  p <- desarmar_par(par, n_M, n_X, carga_A, carga_B)
  sg <- exp(p$log_sigma)
  JA <- which(carga_A)
  mhat_A <- matrix(p$alpha_m[JA], nrow(M), length(JA), byrow = TRUE) + X %*% p$beta_m[, JA, drop = FALSE]
  OA <- !is.na(M[, JA, drop = FALSE]); RA <- M[, JA, drop = FALSE] - mhat_A; RA[!OA] <- 0
  ll <- sum(bloque_exacto(RA, OA * 1, p$alpha_A[JA], sg[JA]^2)$ll_i)
  for (j in which(carga_B)) {
    o <- !is.na(M[, j])
    fit <- lm.fit(cbind(1, X[o, , drop = FALSE]), M[o, j])
    cf <- fit$coefficients; cf[is.na(cf)] <- 0
    n_o <- sum(o); s2 <- sum(fit$residuals^2) / n_o
    ll <- ll - 0.5 * n_o * (log(2 * pi) + log(s2) + 1)
    p$alpha_m[j] <- cf[1]; p$beta_m[, j] <- cf[-1]; p$log_sigma[j] <- 0.5 * log(s2)
  }
  p$alpha_B[carga_B] <- 0
  list(ll = ll, par = c(p$alpha_m, p$alpha_A[carga_A], p$alpha_B[carga_B], as.numeric(p$beta_m), p$log_sigma))
}

# Errores estándar de las cargas y de σ: Hessiana numérica del gradiente analítico (optimHess, como e06g en
# D-083), invertida por su descomposición espectral sobre las direcciones con curvatura. Con X de rango
# completo es la inversa. Con X colineal (el Modelo B hasta D-090 llevaba las dummies de región y las de
# aglomerado, y cada aglomerado está en una sola región) β no está identificado en algunas direcciones, la
# verosimilitud es plana ahí y la Hessiana es singular (solve() fallaba: D-083, B); las cargas y los σ siguen
# identificados (las direcciones planas solo mueven β) y su varianza es la misma con cualquier inversa
# generalizada. Las direcciones planas se cuentan y se devuelven. Se descartan los autovalores menores que
# sqrt(eps) × el mayor (la tolerancia de MASS::ginv: el ruido de la Hessiana por diferencias finitas queda
# varios órdenes por debajo y la menor curvatura real, la de las cargas de θ_B, varios por encima). Un
# parámetro con componente en las direcciones descartadas (más de sqrt(eps)) no tiene error estándar: NA.
# Con un autovalor negativo por encima de la tolerancia el punto no es un máximo: todos NA.
# σ por el método delta desde log σ. Devuelve además las direcciones planas y si el punto es un máximo.
ee_exacta <- function(par, obj, n_M, carga_A, carga_B) {
  H <- optimHess(par, obj$fn, obj$gr)            # Hessiana de −logLik
  H <- (H + t(H)) / 2
  e <- eigen(H, symmetric = TRUE)
  tol <- sqrt(.Machine$double.eps) * max(abs(e$values))
  con_curvatura <- e$values > tol
  es_maximo <- !any(e$values < -tol)
  U <- e$vectors[, con_curvatura, drop = FALSE]
  V <- U %*% (t(U) / e$values[con_curvatura])     # inversa generalizada (Moore-Penrose) de H
  plano <- if (any(!con_curvatura)) rowSums(e$vectors[, !con_curvatura, drop = FALSE]^2) else rep(0, length(par))
  ee <- sqrt(pmax(diag(V), 0))
  ee[plano > sqrt(.Machine$double.eps) | !es_maximo] <- NA_real_
  ee_aA <- numeric(n_M); ee_aA[carga_A] <- ee[n_M + seq_len(sum(carga_A))]
  ee_aB <- numeric(n_M); ee_aB[carga_B] <- ee[pos_cargas_B(n_M, carga_A, carga_B)]
  i_ls <- pos_log_sigma(length(par), n_M)
  list(alpha_A = ee_aA, alpha_B = ee_aB, sigma_eps = exp(par[i_ls]) * ee[i_ls],
       direcciones_planas = sum(!con_curvatura), es_maximo = es_maximo)
}
