# ============================================================
# 04-modelos.R
# Estimacion y comparacion de modelos ARIMA
# Equipo ST5NEW
# ============================================================

# Este modulo conserva las funciones originales del equipo e incorpora
# las funciones exigidas por el contrato del proyecto:
# ajustar_modelo() y criterios().

# ------------------------------------------------------------
# Validaciones internas
# ------------------------------------------------------------

.validar_serie_modelos <- function(z, minimo = 10L) {
  if (!is.numeric(z) || is.matrix(z) || is.data.frame(z)) {
    stop("z debe ser un vector numerico.")
  }

  z <- as.numeric(z)

  if (length(z) < minimo) {
    stop("La serie debe contener al menos ", minimo, " observaciones.")
  }

  if (anyNA(z) || any(!is.finite(z))) {
    stop("La serie contiene valores faltantes o no finitos.")
  }

  if (stats::var(z) <= 0) {
    stop("La serie debe tener variabilidad positiva.")
  }

  z
}

.validar_orden_arima <- function(orden) {
  if (!is.numeric(orden) || length(orden) != 3L ||
      anyNA(orden) || any(!is.finite(orden)) ||
      any(orden < 0) || any(orden != as.integer(orden))) {
    stop("orden debe ser un vector de tres enteros no negativos: c(p,d,q).")
  }

  as.integer(orden)
}

# ------------------------------------------------------------
# 1. Estimar un modelo ARIMA (interfaz original)
# ------------------------------------------------------------

estimar_arima <- function(z, p = 0, d = 1, q = 0,
                          drift = FALSE, metodo = "ML") {
  z <- .validar_serie_modelos(z)

  orden <- c(p, d, q)
  orden <- .validar_orden_arima(orden)

  if (!is.logical(drift) || length(drift) != 1L || is.na(drift)) {
    stop("drift debe ser TRUE o FALSE.")
  }

  metodo <- match.arg(metodo, c("ML", "CSS"))

  if (drift && d != 1) {
    stop("La deriva de esta funcion se implementa para modelos con d = 1.")
  }

  if (drift) {
    tiempo <- seq_along(z)
    modelo <- stats::arima(
      z,
      order = orden,
      xreg = tiempo,
      include.mean = FALSE,
      method = metodo
    )
  } else {
    modelo <- stats::arima(
      z,
      order = orden,
      include.mean = (d == 0),
      method = metodo
    )
  }

  modelo
}

# ------------------------------------------------------------
# 2. Extraer criterios de informacion (interfaz original)
# ------------------------------------------------------------

criterios_arima <- function(modelo) {
  list(
    AIC = stats::AIC(modelo),
    BIC = stats::BIC(modelo)
  )
}

# ------------------------------------------------------------
# 3. Comparar modelos ARIMA candidatos (interfaz original)
# ------------------------------------------------------------

comparar_arima <- function(z, candidatos, d = 1,
                           incluir_drift = TRUE) {
  z <- .validar_serie_modelos(z)

  if (!is.data.frame(candidatos) ||
      !all(c("p", "q") %in% names(candidatos))) {
    stop("candidatos debe ser un data.frame con columnas p y q.")
  }

  if (!is.logical(incluir_drift) || length(incluir_drift) != 1L ||
      is.na(incluir_drift)) {
    stop("incluir_drift debe ser TRUE o FALSE.")
  }

  combinaciones <- candidatos

  if (incluir_drift && d == 1) {
    combinaciones <- merge(
      candidatos,
      data.frame(drift = c(FALSE, TRUE)),
      by = NULL
    )
  } else {
    combinaciones$drift <- FALSE
  }

  resultados <- vector("list", nrow(combinaciones))

  for (i in seq_len(nrow(combinaciones))) {
    p <- combinaciones$p[i]
    q <- combinaciones$q[i]
    drift <- combinaciones$drift[i]

    modelo <- estimar_arima(
      z,
      p = p,
      d = d,
      q = q,
      drift = drift
    )

    resultados[[i]] <- data.frame(
      p = p,
      d = d,
      q = q,
      drift = drift,
      AIC = stats::AIC(modelo),
      BIC = stats::BIC(modelo)
    )
  }

  tabla <- do.call(rbind, resultados)
  tabla <- tabla[order(tabla$BIC), ]
  rownames(tabla) <- NULL
  tabla
}

# ------------------------------------------------------------
# 4. Generar candidatos ARMA de orden bajo (interfaz original)
# ------------------------------------------------------------

generar_candidatos <- function(max_p = 3, max_q = 3) {
  if (length(max_p) != 1L || !is.finite(max_p) ||
      max_p < 0 || max_p != as.integer(max_p) ||
      length(max_q) != 1L || !is.finite(max_q) ||
      max_q < 0 || max_q != as.integer(max_q)) {
    stop("max_p y max_q deben ser enteros no negativos.")
  }

  expand.grid(
    p = 0:as.integer(max_p),
    q = 0:as.integer(max_q)
  )
}

# ------------------------------------------------------------
# 5. Obtener residuos de un modelo (interfaz original)
# ------------------------------------------------------------

residuos_arima <- function(modelo) {
  as.numeric(stats::residuals(modelo))
}

# ------------------------------------------------------------
# 6. Ajustar y comparar candidatos (interfaz original)
# ------------------------------------------------------------

ajustar_candidatos <- function(z, d = 1,
                               max_p = 3,
                               max_q = 3,
                               incluir_drift = TRUE) {
  candidatos <- generar_candidatos(
    max_p = max_p,
    max_q = max_q
  )

  comparar_arima(
    z,
    candidatos = candidatos,
    d = d,
    incluir_drift = incluir_drift
  )
}

# ============================================================
# FUNCIONES EXIGIDAS POR EL CONTRATO DEL PROYECTO
# ============================================================

# ------------------------------------------------------------
# 7. Ajustar un modelo ARIMA con transformacion Box-Cox opcional
# ------------------------------------------------------------
#
# Contrato:
# ajustar_modelo(z, orden, lambda, constante,
#                tendencia = FALSE, metodo = "ML")
#
# z: serie en escala original.
# orden: vector c(p,d,q).
# lambda: parametro Box-Cox.
# constante: incluye media cuando d = 0.
# tendencia: agrega una tendencia lineal mediante regresor temporal.
# metodo: "ML" o "CSS".
#
# Nota: Box-Cox requiere valores positivos. Para lambda = 1 se usa
# la escala original (identidad), lo que permite trabajar con series
# que contienen ceros o negativos. En modelos con d = 1, la diferencia
# entre z y la transformacion Box-Cox de lambda = 1 es una constante,
# que desaparece al diferenciar.

ajustar_modelo <- function(z, orden, lambda, constante,
                           tendencia = FALSE, metodo = "ML") {
  z <- .validar_serie_modelos(z)
  orden <- .validar_orden_arima(orden)

  if (!is.numeric(lambda) || length(lambda) != 1L ||
      is.na(lambda) || !is.finite(lambda)) {
    stop("lambda debe ser un numero finito.")
  }

  if (!is.logical(constante) || length(constante) != 1L ||
      is.na(constante)) {
    stop("constante debe ser TRUE o FALSE.")
  }

  if (!is.logical(tendencia) || length(tendencia) != 1L ||
      is.na(tendencia)) {
    stop("tendencia debe ser TRUE o FALSE.")
  }

  metodo <- match.arg(metodo, c("ML", "CSS"))

  # Aplicar Box-Cox cuando sea posible.
  if (abs(lambda - 1) < 1e-8) {
    z_modelo <- z
    transformacion <- "Identidad (lambda = 1)"
  } else {
    if (any(z <= 0)) {
      stop(
        "Box-Cox con lambda distinto de 1 requiere valores positivos. ",
        "No se aplica un desplazamiento automatico."
      )
    }

    if (!exists("boxcox_tr", mode = "function")) {
      stop("No se encuentra boxcox_tr(). Ejecute source('R/01-transformacion.R').")
    }

    z_modelo <- boxcox_tr(z, lambda)
    transformacion <- paste0("Box-Cox (lambda = ", lambda, ")")
  }

  p <- orden[1]
  d <- orden[2]
  q <- orden[3]

  # Una constante/mean se estima como media solo para d = 0.
  # Para d > 0, stats::arima no estima include.mean.
  incluir_media <- constante && d == 0

  # Una tendencia lineal se incorpora mediante un regresor temporal.
  # Con d = 1, este regresor representa una deriva en la ecuacion
  # diferenciada; con d = 0, representa una tendencia determinista.
  xreg <- NULL
  if (tendencia) {
    xreg <- matrix(
      seq_along(z_modelo),
      ncol = 1,
      dimnames = list(NULL, "tendencia")
    )
  }

  modelo <- stats::arima(
    x = z_modelo,
    order = c(p, d, q),
    xreg = xreg,
    include.mean = incluir_media,
    method = metodo
  )

  coeficientes <- stats::coef(modelo)
  matriz_covarianzas <- modelo$var.coef

  if (length(coeficientes) > 0L) {
    errores_estandar <- sqrt(pmax(diag(matriz_covarianzas), 0))
    tabla_coeficientes <- data.frame(
      termino = names(coeficientes),
      estimacion = as.numeric(coeficientes),
      error_estandar = as.numeric(errores_estandar),
      estadistico = as.numeric(coeficientes) /
        ifelse(errores_estandar > 0, errores_estandar, NA_real_),
      row.names = NULL
    )
  } else {
    tabla_coeficientes <- data.frame(
      termino = character(),
      estimacion = numeric(),
      error_estandar = numeric(),
      estadistico = numeric()
    )
  }

  list(
    modelo = modelo,
    orden = c(p = p, d = d, q = q),
    lambda = lambda,
    transformacion = transformacion,
    constante = constante,
    tendencia = tendencia,
    metodo = metodo,
    coeficientes = tabla_coeficientes,
    sigma2 = modelo$sigma2,
    matriz_covarianzas = matriz_covarianzas,
    residuos = as.numeric(stats::residuals(modelo)),
    AIC = stats::AIC(modelo),
    BIC = stats::BIC(modelo)
  )
}

# ------------------------------------------------------------
# 8. Criterios de informacion (nombre exigido por el proyecto)
# ------------------------------------------------------------

criterios <- function(modelo) {
  # Acepta tanto el objeto "arima" como la lista devuelta por
  # ajustar_modelo().
  if (is.list(modelo) && !is.null(modelo$modelo)) {
    modelo <- modelo$modelo
  }

  if (!inherits(modelo, "Arima")) {
    stop("modelo debe ser un objeto ARIMA o la lista devuelta por ajustar_modelo().")
  }

  data.frame(
    AIC = stats::AIC(modelo),
    BIC = stats::BIC(modelo)
  )
}

# ============================================================
# FIN DEL ARCHIVO 04-modelos.R
# ============================================================
