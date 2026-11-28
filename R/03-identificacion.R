# ============================================================
# 03-identificacion.R
# Identificacion de modelos ARMA mediante ACF, PACF y EACF
# Equipo ST5NEW
#
# IMPORTANTE:
# Las funciones reciben una serie que ya debe ser estacionaria.
# Si la serie original es I(1), se debe pasar diff(serie), no
# la serie original en niveles.
# ============================================================


# ------------------------------------------------------------
# 1. VALIDACIONES INTERNAS
# ------------------------------------------------------------

.validar_serie_identificacion <- function(z, nombre = "z",
                                          minimo = 10L) {
  if (!is.numeric(z) || !is.vector(z)) {
    stop(sprintf("'%s' debe ser un vector numerico.", nombre))
  }

  z <- as.numeric(z)

  if (length(z) < minimo) {
    stop(sprintf("'%s' debe tener al menos %s observaciones.",
                 nombre, minimo))
  }

  if (anyNA(z) || any(!is.finite(z))) {
    stop(sprintf("'%s' contiene valores faltantes o no finitos.",
                 nombre))
  }

  if (stats::var(z) <= .Machine$double.eps) {
    stop(sprintf("'%s' no presenta variabilidad suficiente.", nombre))
  }

  z
}


.validar_lag_max <- function(lag_max, n) {
  if (length(lag_max) != 1L || !is.numeric(lag_max) ||
      is.na(lag_max) || !is.finite(lag_max) ||
      lag_max < 1 || lag_max != as.integer(lag_max)) {
    stop("'lag_max' debe ser un entero positivo.")
  }

  lag_max <- as.integer(lag_max)

  if (lag_max >= n) {
    stop("'lag_max' debe ser menor que la longitud de la serie.")
  }

  lag_max
}


# ------------------------------------------------------------
# 2. ACF MUESTRAL
# ------------------------------------------------------------

acf_muestral <- function(z, lag_max = 20) {

  z <- .validar_serie_identificacion(z)
  lag_max <- .validar_lag_max(lag_max, length(z))

  resultado <- stats::acf(
    z,
    lag.max = lag_max,
    plot = FALSE,
    demean = TRUE
  )

  list(
    valores = as.numeric(resultado$acf)[-1L],
    rezagos = as.numeric(resultado$lag)[-1L],
    limite = 1.96 / sqrt(length(z)),
    n = length(z)
  )
}


# ------------------------------------------------------------
# 3. PACF MUESTRAL
# ------------------------------------------------------------

pacf_muestral <- function(z, lag_max = 20) {

  z <- .validar_serie_identificacion(z)
  lag_max <- .validar_lag_max(lag_max, length(z))

  resultado <- stats::pacf(
    z,
    lag.max = lag_max,
    plot = FALSE
  )

  list(
    valores = as.numeric(resultado$acf),
    rezagos = as.numeric(resultado$lag),
    limite = 1.96 / sqrt(length(z)),
    n = length(z)
  )
}


# ------------------------------------------------------------
# 4. GRAFICO ACF
# ------------------------------------------------------------

graficar_acf <- function(z, lag_max = 20,
                         titulo = "ACF") {

  z <- .validar_serie_identificacion(z)
  lag_max <- .validar_lag_max(lag_max, length(z))

  stats::acf(
    z,
    lag.max = lag_max,
    plot = TRUE,
    demean = TRUE,
    main = titulo
  )
}


# ------------------------------------------------------------
# 5. GRAFICO PACF
# ------------------------------------------------------------

graficar_pacf <- function(z, lag_max = 20,
                          titulo = "PACF") {

  z <- .validar_serie_identificacion(z)
  lag_max <- .validar_lag_max(lag_max, length(z))

  stats::pacf(
    z,
    lag.max = lag_max,
    plot = TRUE,
    main = titulo
  )
}


# ------------------------------------------------------------
# 6. EACF
# Exploracion mediante el paquete TSA
# ------------------------------------------------------------

eacf_muestral <- function(z) {

  z <- .validar_serie_identificacion(z)

  if (!requireNamespace("TSA", quietly = TRUE)) {
    stop("Se requiere instalar el paquete TSA para calcular la EACF.")
  }

  TSA::eacf(z)
}


# ------------------------------------------------------------
# 7. RESUMEN NUMERICO DE ACF Y PACF
# ------------------------------------------------------------

resumen_identificacion <- function(z, lag_max = 20) {

  z <- .validar_serie_identificacion(z)
  lag_max <- .validar_lag_max(lag_max, length(z))

  resultado_acf <- acf_muestral(z, lag_max)
  resultado_pacf <- pacf_muestral(z, lag_max)

  tabla_acf <- data.frame(
    rezago = resultado_acf$rezagos,
    ACF = resultado_acf$valores,
    significativo =
      abs(resultado_acf$valores) > resultado_acf$limite,
    row.names = NULL
  )

  tabla_pacf <- data.frame(
    rezago = resultado_pacf$rezagos,
    PACF = resultado_pacf$valores,
    significativo =
      abs(resultado_pacf$valores) > resultado_pacf$limite,
    row.names = NULL
  )

  list(
    acf = tabla_acf,
    pacf = tabla_pacf,
    limite = resultado_acf$limite,
    n = resultado_acf$n
  )
}


# ------------------------------------------------------------
# 8. IDENTIFICACION GENERAL
# ------------------------------------------------------------

identificar_modelos <- function(z, lag_max = 20,
                                calcular_eacf = TRUE) {

  z <- .validar_serie_identificacion(z)
  lag_max <- .validar_lag_max(lag_max, length(z))

  if (length(calcular_eacf) != 1L ||
      is.na(calcular_eacf) ||
      !is.logical(calcular_eacf)) {
    stop("'calcular_eacf' debe ser TRUE o FALSE.")
  }

  resumen <- resumen_identificacion(z, lag_max)

  resultado_eacf <- NULL

  if (calcular_eacf) {
    if (requireNamespace("TSA", quietly = TRUE)) {
      resultado_eacf <- eacf_muestral(z)
    } else {
      warning(
        "No se calculo EACF porque el paquete TSA no esta instalado.",
        call. = FALSE
      )
    }
  }

  list(
    resumen = resumen,
    eacf = resultado_eacf,
    n = length(z),
    lag_max = lag_max
  )
}
