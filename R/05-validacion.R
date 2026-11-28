# ============================================================
# 05-VALIDACION.R
# Validacion y diagnostico de modelos ARIMA
# ============================================================


# ------------------------------------------------------------
# 1. Verificacion de raices AR y MA
# ------------------------------------------------------------

raices_modelo <- function(modelo, tolerancia = 1e-8) {

  if (is.null(modelo)) {
    stop("Debe proporcionar un modelo ARIMA ajustado.")
  }

  if (!is.numeric(tolerancia) || length(tolerancia) != 1 ||
      !is.finite(tolerancia) || tolerancia < 0) {
    stop("La tolerancia debe ser un numero finito no negativo.")
  }

  coeficientes <- stats::coef(modelo)

  ar <- coeficientes[grepl("^ar[0-9]+$", names(coeficientes))]
  ma <- coeficientes[grepl("^ma[0-9]+$", names(coeficientes))]

  raices_ar <- if (length(ar) > 0) {
    polyroot(c(1, -as.numeric(ar)))
  } else {
    complex()
  }

  raices_ma <- if (length(ma) > 0) {
    polyroot(c(1, as.numeric(ma)))
  } else {
    complex()
  }

  modulos_ar <- Mod(raices_ar)
  modulos_ma <- Mod(raices_ma)

  estacionario <- if (length(modulos_ar) > 0) {
    all(is.finite(modulos_ar) & modulos_ar > 1 + tolerancia)
  } else {
    TRUE
  }

  invertible <- if (length(modulos_ma) > 0) {
    all(is.finite(modulos_ma) & modulos_ma > 1 + tolerancia)
  } else {
    TRUE
  }

  list(
    raices_ar = raices_ar,
    raices_ma = raices_ma,
    modulos_ar = modulos_ar,
    modulos_ma = modulos_ma,
    estacionario = estacionario,
    invertible = invertible,
    cumple = estacionario && invertible
  )
}


# ------------------------------------------------------------
# 2. Prueba de Ljung-Box
# ------------------------------------------------------------

ljung_box <- function(modelo, lag = 10, ajustar_grados = TRUE) {

  if (is.null(modelo)) {
    stop("Debe proporcionar un modelo ARIMA ajustado.")
  }

  if (!is.numeric(lag) || length(lag) != 1 ||
      !is.finite(lag) || lag < 1 || lag != as.integer(lag)) {
    stop("lag debe ser un entero positivo.")
  }

  if (!is.logical(ajustar_grados) || length(ajustar_grados) != 1 ||
      is.na(ajustar_grados)) {
    stop("ajustar_grados debe ser TRUE o FALSE.")
  }

  residuos <- as.numeric(stats::residuals(modelo))
  residuos <- residuos[is.finite(residuos)]

  if (length(residuos) <= lag) {
    stop("La cantidad de residuos debe ser mayor que el rezago.")
  }

  orden <- modelo$arma

  if (is.null(orden) || length(orden) < 2) {
    stop("No fue posible obtener los órdenes AR y MA del modelo.")
  }

  p <- orden[1]
  q <- orden[2]

  fitdf <- if (ajustar_grados) p + q else 0

  if (lag <= fitdf) {
    stop("El rezago debe ser mayor que los grados de libertad ajustados.")
  }

  prueba <- stats::Box.test(
    residuos,
    lag = as.integer(lag),
    type = "Ljung-Box",
    fitdf = fitdf
  )

  list(
    estadistico = unname(prueba$statistic),
    grados_libertad = unname(prueba$parameter),
    p_valor = prueba$p.value,
    lag = as.integer(lag),
    fitdf = fitdf,
    conclusion = if (prueba$p.value > 0.05) {
      "No se encuentra evidencia de autocorrelacion residual."
    } else {
      "Existe evidencia de autocorrelacion residual."
    }
  )
}


# ------------------------------------------------------------
# 3. Prueba de normalidad Jarque-Bera
# ------------------------------------------------------------

normalidad_residuos <- function(modelo) {

  if (is.null(modelo)) {
    stop("Debe proporcionar un modelo ARIMA ajustado.")
  }

  residuos <- as.numeric(stats::residuals(modelo))
  residuos <- residuos[is.finite(residuos)]

  n <- length(residuos)

  if (n < 3) {
    stop("Se necesitan al menos tres residuos validos.")
  }

  residuos_centrados <- residuos - mean(residuos)

  # Momentos muestrales calculados con divisor n.
  m2 <- mean(residuos_centrados^2)
  m3 <- mean(residuos_centrados^3)
  m4 <- mean(residuos_centrados^4)

  if (!is.finite(m2) || m2 <= 0) {
    stop("No se puede calcular Jarque-Bera: los residuos no tienen variabilidad.")
  }

  asimetria <- m3 / m2^(3 / 2)
  curtosis <- m4 / m2^2

  jb <- n / 6 * (
    asimetria^2 +
      (curtosis - 3)^2 / 4
  )

  p_valor <- stats::pchisq(jb, df = 2, lower.tail = FALSE)

  list(
    estadistico = jb,
    grados_libertad = 2,
    p_valor = p_valor,
    asimetria = asimetria,
    curtosis = curtosis,
    conclusion = if (p_valor > 0.05) {
      "No se rechaza la hipotesis de normalidad."
    } else {
      "Se rechaza la hipotesis de normalidad."
    }
  )
}


# ------------------------------------------------------------
# 4. Evaluacion de significancia de parametros
# ------------------------------------------------------------

sobreajuste <- function(modelo, nivel = 0.05) {

  if (is.null(modelo)) {
    stop("Debe proporcionar un modelo ARIMA ajustado.")
  }

  if (!is.numeric(nivel) || length(nivel) != 1 ||
      !is.finite(nivel) || nivel <= 0 || nivel >= 1) {
    stop("El nivel de significancia debe estar entre 0 y 1.")
  }

  coeficientes <- stats::coef(modelo)

  if (length(coeficientes) == 0) {
    return(list(
      tabla = data.frame(),
      parametros_no_significativos = character(),
      posible_sobreajuste = FALSE,
      conclusion = "El modelo no contiene parametros estimados para evaluar."
    ))
  }

  matriz_cov <- modelo$var.coef

  if (is.null(matriz_cov)) {
    stop("El modelo no contiene matriz de covarianzas.")
  }

  matriz_cov <- as.matrix(matriz_cov)

  if (is.null(rownames(matriz_cov)) ||
      !all(names(coeficientes) %in% rownames(matriz_cov)) ||
      !all(names(coeficientes) %in% colnames(matriz_cov))) {
    stop("La matriz de covarianzas no coincide con los coeficientes del modelo.")
  }

  errores <- sqrt(diag(matriz_cov)[names(coeficientes)])

  if (any(!is.finite(errores)) || any(errores <= 0)) {
    stop("Hay errores estandar no validos para uno o mas parametros.")
  }

  estadisticos <- coeficientes / errores

  # Aproximacion normal asintotica (estadisticos tipo z).
  p_valores <- 2 * stats::pnorm(
    abs(estadisticos),
    lower.tail = FALSE
  )

  tabla <- data.frame(
    parametro = names(coeficientes),
    estimacion = as.numeric(coeficientes),
    error_estandar = as.numeric(errores),
    estadistico = as.numeric(estadisticos),
    p_valor = as.numeric(p_valores),
    significativo = p_valores < nivel
  )

  no_significativos <- tabla$parametro[
    !tabla$significativo
  ]

  list(
    tabla = tabla,
    parametros_no_significativos = no_significativos,
    posible_sobreajuste = length(no_significativos) > 0,
    conclusion = if (length(no_significativos) > 0) {
      paste(
        "Hay parametros no significativos;",
        "revisar la complejidad del modelo."
      )
    } else {
      "Todos los parametros estimados son significativos."
    }
  )
}


# ------------------------------------------------------------
# 5. Validacion integral del modelo
# ------------------------------------------------------------

validar_modelo <- function(modelo, lag = 10, nivel = 0.05) {

  if (!is.numeric(nivel) || length(nivel) != 1 ||
      !is.finite(nivel) || nivel <= 0 || nivel >= 1) {
    stop("El nivel de significancia debe estar entre 0 y 1.")
  }

  raices <- raices_modelo(modelo)

  autocorrelacion <- ljung_box(
    modelo,
    lag = lag,
    ajustar_grados = TRUE
  )

  normalidad <- normalidad_residuos(modelo)

  parametros <- sobreajuste(
    modelo,
    nivel = nivel
  )

  list(
    raices = raices,
    ljung_box = autocorrelacion,
    normalidad = normalidad,
    sobreajuste = parametros
  )
}
