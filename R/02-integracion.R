# ============================================================
# TRABAJO 2 - EQUIPO ST5NEW
# Archivo: 02-integracion.R
# Seccion 4: Orden de integracion
#
# Las funciones reciben la serie transformada g(Zt), no objetos
# globales. Para ADF se usa:
#   Δy_t = deterministas + gamma*y_(t-1)
#           + sum(delta_i*Δy_(t-i)) + error_t
#
# Especificaciones:
#   none  : sin constante ni tendencia
#   drift : con constante
#   trend : con constante y tendencia lineal
#
# Los valores criticos ADF se obtienen de urca::ur.df().
# El estadistico ADF NO se compara con los cuantiles t usuales.
# ============================================================


# ------------------------------------------------------------
# 1. VALIDACIONES INTERNAS
# ------------------------------------------------------------

.validar_serie_integracion <- function(z, nombre = "z",
                                       minimo = 4L) {
  if (!is.numeric(z) || !is.vector(z)) {
    stop(sprintf("'%s' debe ser un vector numerico.", nombre))
  }

  z <- as.numeric(z)

  if (length(z) < minimo) {
    stop(sprintf("'%s' debe tener al menos %s observaciones.",
                 nombre, minimo))
  }

  if (anyNA(z) || any(!is.finite(z))) {
    stop(sprintf("'%s' contiene valores faltantes o no finitos.", nombre))
  }

  z
}


.validar_rezagos_adf <- function(rezagos, n) {
  if (length(rezagos) != 1L || !is.numeric(rezagos) ||
      is.na(rezagos) || !is.finite(rezagos) ||
      rezagos < 0 || rezagos != as.integer(rezagos)) {
    stop("'rezagos' debe ser un entero no negativo.")
  }

  rezagos <- as.integer(rezagos)

  if (rezagos + 5L >= n) {
    stop("Hay demasiados rezagos para el tamano de la serie.")
  }

  rezagos
}


# ------------------------------------------------------------
# 2. CONSTRUIR NIVELES Y DIFERENCIAS
# ------------------------------------------------------------

diferencias_serie <- function(z) {

  z <- .validar_serie_integracion(z, "z", minimo = 4L)

  list(
    d0 = z,
    d1 = as.numeric(diff(z, differences = 1L)),
    d2 = as.numeric(diff(z, differences = 2L))
  )
}


# ------------------------------------------------------------
# 3. VARIANZA, r1 Y ACF DE NIVELES Y DIFERENCIAS
# ------------------------------------------------------------

resumen_diferencias <- function(z, lag_max = NULL) {

  diferencias <- diferencias_serie(z)

  if (is.null(lag_max)) {
    lag_max <- min(24L, floor(length(z) / 4L))
  }

  if (length(lag_max) != 1L || !is.numeric(lag_max) ||
      is.na(lag_max) || !is.finite(lag_max) ||
      lag_max < 1 || lag_max != as.integer(lag_max)) {
    stop("'lag_max' debe ser un entero positivo.")
  }

  series <- diferencias

  resumen <- do.call(
    rbind,
    lapply(names(series), function(nombre) {
      x <- series[[nombre]]

      acf_1 <- as.numeric(
        stats::acf(x, lag.max = 1L, plot = FALSE,
                   demean = TRUE)$acf[2L]
      )

      data.frame(
        serie = nombre,
        T = length(x),
        varianza = stats::var(x),
        r1 = acf_1,
        row.names = NULL
      )
    })
  )

  acf_lista <- lapply(names(series), function(nombre) {
    x <- series[[nombre]]
    maximo <- min(as.integer(lag_max), length(x) - 1L)

    resultado <- stats::acf(
      x,
      lag.max = maximo,
      plot = FALSE,
      demean = TRUE
    )

    data.frame(
      serie = nombre,
      rezago = as.numeric(resultado$lag),
      acf = as.numeric(resultado$acf),
      row.names = NULL
    )
  })

  names(acf_lista) <- names(series)

  list(
    resumen = resumen,
    acf = acf_lista,
    diferencias = series
  )
}


# ------------------------------------------------------------
# 4. CONSTRUIR LA REGRESION ADF
# ------------------------------------------------------------

construir_regresion_adf <- function(y,
                                    tipo = c("none", "drift", "trend"),
                                    rezagos = 0L,
                                    muestra_comun = FALSE,
                                    max_rezagos = rezagos) {

  tipo <- match.arg(tipo)
  y <- .validar_serie_integracion(y, "y", minimo = 6L)

  rezagos <- .validar_rezagos_adf(rezagos, length(y))

  if (length(muestra_comun) != 1L || is.na(muestra_comun) ||
      !is.logical(muestra_comun)) {
    stop("'muestra_comun' debe ser TRUE o FALSE.")
  }

  if (length(max_rezagos) != 1L || is.na(max_rezagos) ||
      max_rezagos < rezagos ||
      max_rezagos != as.integer(max_rezagos)) {
    stop("'max_rezagos' debe ser entero y no menor que 'rezagos'.")
  }

  n <- length(y)
  dy <- diff(y)

  # t identifica la observacion de nivel y_t.
  # Δy_t ocupa la posicion t-1 dentro del vector diff(y).
  inicio <- if (muestra_comun) {
    as.integer(max_rezagos) + 2L
  } else {
    rezagos + 2L
  }

  if (inicio > n) {
    stop("No hay suficientes observaciones para la regresion ADF.")
  }

  t <- seq.int(inicio, n)

  datos <- data.frame(
    dy = dy[t - 1L],
    nivel_rezagado = y[t - 1L]
  )

  if (tipo %in% c("drift", "trend")) {
    datos$constante <- 1
  }

  if (tipo == "trend") {
    datos$tendencia <- t
  }

  if (rezagos > 0L) {
    for (j in seq_len(rezagos)) {
      # Δy_(t-j): posicion t-j-1 dentro de diff(y).
      datos[[paste0("dif_rezagada_", j)]] <- dy[t - j - 1L]
    }
  }

  regresores <- "nivel_rezagado"

  if (tipo %in% c("drift", "trend")) {
    regresores <- c("constante", regresores)
  }

  if (tipo == "trend") {
    regresores <- c(regresores, "tendencia")
  }

  if (rezagos > 0L) {
    regresores <- c(
      regresores,
      paste0("dif_rezagada_", seq_len(rezagos))
    )
  }

  formula_adf <- stats::reformulate(
    regresores,
    response = "dy",
    intercept = FALSE
  )

  ajuste <- stats::lm(formula_adf, data = datos)

  list(
    modelo = ajuste,
    datos = datos,
    formula = formula_adf,
    tipo = tipo,
    rezagos = rezagos,
    n = nrow(datos),
    inicio_t = inicio,
    fin_t = n
  )
}


# ------------------------------------------------------------
# 5. SELECCION DE REZAGOS ADF POR AIC O BIC
#    Los candidatos se estiman sobre una muestra comun.
# ------------------------------------------------------------

seleccionar_rezagos_adf <- function(y,
                                    tipo = c("none", "drift", "trend"),
                                    max_rezagos = 8L,
                                    criterio = c("BIC", "AIC")) {

  tipo <- match.arg(tipo)
  criterio <- match.arg(criterio)
  y <- .validar_serie_integracion(y, "y", minimo = 8L)

  if (length(max_rezagos) != 1L || !is.numeric(max_rezagos) ||
      is.na(max_rezagos) || !is.finite(max_rezagos) ||
      max_rezagos < 0 || max_rezagos != as.integer(max_rezagos)) {
    stop("'max_rezagos' debe ser un entero no negativo.")
  }

  max_rezagos <- as.integer(max_rezagos)

  # Mantener suficientes grados de libertad y evitar sobreparametrizacion.
  maximo_admisible <- min(
    max_rezagos,
    max(0L, floor(length(y) / 5L) - 1L),
    length(y) - 6L
  )

  if (maximo_admisible < 0L) {
    stop("La serie es demasiado corta para seleccionar rezagos ADF.")
  }

  resultados <- vector("list", maximo_admisible + 1L)

  for (k in 0:maximo_admisible) {

    ajuste <- construir_regresion_adf(
      y = y,
      tipo = tipo,
      rezagos = k,
      muestra_comun = TRUE,
      max_rezagos = maximo_admisible
    )

    rss <- sum(stats::residuals(ajuste$modelo)^2)
    n_eff <- ajuste$n
    parametros <- length(stats::coef(ajuste$modelo))

    if (!is.finite(rss) || rss <= 0 || n_eff <= parametros) {
      stop("No fue posible calcular AIC/BIC para los rezagos candidatos.")
    }

    # Criterios gaussianos comparables: misma muestra para todo k.
    aic <- n_eff * log(rss / n_eff) + 2 * parametros
    bic <- n_eff * log(rss / n_eff) + log(n_eff) * parametros

    resultados[[k + 1L]] <- data.frame(
      rezagos = k,
      n = n_eff,
      parametros = parametros,
      RSS = rss,
      AIC = aic,
      BIC = bic
    )
  }

  tabla <- do.call(rbind, resultados)
  columna <- if (criterio == "AIC") "AIC" else "BIC"
  elegido <- tabla$rezagos[which.min(tabla[[columna]])]

  list(
    tabla = tabla,
    rezagos = as.integer(elegido),
    criterio = criterio,
    tipo = tipo,
    max_rezagos_evaluados = maximo_admisible
  )
}


# ------------------------------------------------------------
# 6. PRUEBA ADF PROPIA
#    El estadistico es el t de gamma, pero sus valores criticos
#    NO son los de Student: son valores criticos Dickey-Fuller.
# ------------------------------------------------------------

adf_propio <- function(y,
                       tipo = c("none", "drift", "trend"),
                       rezagos = 0L) {

  tipo <- match.arg(tipo)

  ajuste <- construir_regresion_adf(
    y = y,
    tipo = tipo,
    rezagos = rezagos,
    muestra_comun = FALSE
  )

  coeficientes <- summary(ajuste$modelo)$coefficients
  fila <- match("nivel_rezagado", rownames(coeficientes))

  if (is.na(fila)) {
    stop("No se pudo identificar el coeficiente del nivel rezagado.")
  }

  list(
    tipo = tipo,
    rezagos = as.integer(rezagos),
    n = ajuste$n,
    modelo = ajuste$modelo,
    coeficientes = coeficientes,
    coeficiente_nivel = unname(coeficientes[fila, "Estimate"]),
    error_estandar = unname(coeficientes[fila, "Std. Error"]),
    estadistico = unname(coeficientes[fila, "t value"]),
    p_value = NA_real_,
    hipotesis_nula = "La serie tiene raiz unitaria (gamma = 0).",
    hipotesis_alternativa = "La serie es estacionaria bajo la especificacion determinista elegida (gamma < 0).",
    advertencia = paste(
      "El estadistico ADF no sigue una distribucion t de Student.",
      "No use el p-value de lm(); compare con los valores criticos",
      "ADF de la especificacion determinista correspondiente."
    )
  )
}


# ------------------------------------------------------------
# 7. EXTRAER ESTADISTICO Y VALORES CRITICOS DE URCA
# ------------------------------------------------------------

.extraer_resultado_urdf <- function(objeto, tipo) {

  teststat <- as.matrix(objeto@teststat)
  cval <- as.matrix(objeto@cval)

  # En urca las filas de tau se denominan tau1, tau2 o tau3.
  # Se elige tau, no los estadisticos phi auxiliares.
  rn <- rownames(teststat)

  if (!is.null(rn)) {
    fila_tau <- grep("^tau", rn, ignore.case = TRUE)
  } else {
    fila_tau <- integer(0)
  }

  if (length(fila_tau) >= 1L) {
    estadistico <- as.numeric(teststat[fila_tau[1L], 1L])
  } else {
    # Compatibilidad con versiones donde solo se expone tau en primera fila.
    estadistico <- as.numeric(teststat[1L, 1L])
  }

  # La matriz cval de ur.df tiene una columna por estadistico.
  # Se toma la columna correspondiente al estadistico tau.
  cn <- colnames(cval)

  if (!is.null(cn) && length(fila_tau) >= 1L &&
      !is.null(rn)) {
    nombre_tau <- rn[fila_tau[1L]]
    columna_tau <- match(nombre_tau, cn)
  } else {
    columna_tau <- NA_integer_
  }

  if (is.na(columna_tau) || columna_tau < 1L) {
    columna_tau <- 1L
  }

  criticos <- cval[, columna_tau]
  names(criticos) <- rownames(cval)

  list(
    estadistico = estadistico,
    criticos = criticos,
    teststat = teststat,
    cval = cval
  )
}


# ------------------------------------------------------------
# 8. VERIFICACION CONTRA URCA::UR.DF
# ------------------------------------------------------------

verificar_adf_urca <- function(y,
                               tipo = c("none", "drift", "trend"),
                               rezagos = 0L,
                               tolerancia = 1e-6) {

  tipo <- match.arg(tipo)
  y <- .validar_serie_integracion(y, "y", minimo = 6L)
  rezagos <- .validar_rezagos_adf(rezagos, length(y))

  if (!requireNamespace("urca", quietly = TRUE)) {
    stop(
      "Se requiere el paquete 'urca'. Instale con ",
      "install.packages('urca')."
    )
  }

  propio <- adf_propio(y = y, tipo = tipo, rezagos = rezagos)

  paquete <- urca::ur.df(
    y = y,
    type = tipo,
    lags = rezagos,
    selectlags = "Fixed"
  )

  extraido <- .extraer_resultado_urdf(paquete, tipo)

  diferencia <- abs(propio$estadistico - extraido$estadistico)

  comparacion <- data.frame(
    implementacion = c("R base propia", "urca::ur.df"),
    estadistico = c(propio$estadistico, extraido$estadistico)
  )

  list(
    comparacion = comparacion,
    diferencia_absoluta = diferencia,
    coincide = is.finite(diferencia) && diferencia < tolerancia,
    estadistico_adf = extraido$estadistico,
    valores_criticos = extraido$criticos,
    objeto_urca = paquete,
    especificacion = tipo,
    rezagos = rezagos,
    n = propio$n
  )
}


# ------------------------------------------------------------
# 9. REPORTE DE LOS SEIS ELEMENTOS DE LA PRUEBA ADF
# ------------------------------------------------------------

reporte_adf <- function(y,
                        tipo = c("none", "drift", "trend"),
                        rezagos = 0L,
                        nivel = 0.05) {

  tipo <- match.arg(tipo)

  if (length(nivel) != 1L || is.na(nivel) ||
      !nivel %in% c(0.01, 0.05, 0.10)) {
    stop("'nivel' debe ser 0.01, 0.05 o 0.10.")
  }

  prueba <- verificar_adf_urca(
    y = y,
    tipo = tipo,
    rezagos = rezagos
  )

  criticos <- prueba$valores_criticos

  # urca suele nombrar los niveles "1pct", "5pct", "10pct".
  objetivo <- paste0(as.integer(nivel * 100), "pct")
  posicion <- match(objetivo, names(criticos))

  if (is.na(posicion)) {
    stop("No se encontró el valor crítico solicitado en urca.")
  }

  critico <- as.numeric(criticos[posicion])
  estadistico <- prueba$estadistico_adf
  rechaza <- estadistico < critico

  hipotesis <- switch(
    tipo,
    none = "Sin constante ni tendencia.",
    drift = "Con constante, sin tendencia lineal.",
    trend = "Con constante y tendencia lineal."
  )

  tabla <- data.frame(
    elemento = c(
      "1. Hipotesis nula",
      "2. Hipotesis alternativa",
      "3. Especificacion determinista",
      "4. Rezagos y criterio",
      "5. Estadistico y valor critico",
      "6. Decision al nivel elegido"
    ),
    resultado = c(
      "La serie tiene raiz unitaria (gamma = 0).",
      "La serie es estacionaria bajo la especificacion elegida (gamma < 0).",
      hipotesis,
      paste0(rezagos, " rezago(s); seleccion por criterio externo indicado en el analisis."),
      paste0(
        "ADF = ", round(estadistico, 4),
        "; critico ", objetivo, " = ", round(critico, 4)
      ),
      if (rechaza) {
        "Se rechaza H0: evidencia de estacionariedad bajo esta especificacion."
      } else {
        "No se rechaza H0: no hay evidencia suficiente de estacionariedad."
      }
    ),
    stringsAsFactors = FALSE
  )

  list(
    tabla = tabla,
    estadistico = estadistico,
    critico = critico,
    nivel = nivel,
    rechaza = rechaza,
    valores_criticos = criticos,
    rezagos = rezagos,
    tipo = tipo,
    comparacion = prueba$comparacion,
    coincide_implementacion = prueba$coincide,
    objeto_urca = prueba$objeto_urca
  )
}


# ------------------------------------------------------------
# 10. ANALISIS ADF SECUENCIAL
#
# y debe ser la serie transformada g(Zt) seleccionada en
# la seccion 3. Se prueban niveles, primera y segunda diferencia.
# Los tipos deterministas deben justificarse con los graficos.
# ------------------------------------------------------------

adf_secuencial <- function(y,
                           tipos = c("drift", "drift", "drift"),
                           max_rezagos = 8L,
                           criterio = "BIC",
                           nivel = 0.05) {

  y <- .validar_serie_integracion(y, "y", minimo = 10L)

  if (length(tipos) != 3L) {
    stop(
      "Indique tres especificaciones: niveles, primera y segunda diferencia."
    )
  }

  tipos <- vapply(
    tipos,
    function(x) match.arg(x, c("none", "drift", "trend")),
    character(1)
  )

  criterio <- match.arg(criterio, c("AIC", "BIC"))

  diferencias <- diferencias_serie(y)

  series <- list(
    niveles = diferencias$d0,
    primera_diferencia = diferencias$d1,
    segunda_diferencia = diferencias$d2
  )

  resultados <- vector("list", length(series))
  names(resultados) <- names(series)

  for (i in seq_along(series)) {

    x <- series[[i]]

    max_k <- min(
      as.integer(max_rezagos),
      max(0L, floor(length(x) / 5L) - 1L),
      length(x) - 6L
    )

    if (max_k < 0L) {
      stop("No hay suficientes observaciones para la prueba secuencial.")
    }

    seleccion <- seleccionar_rezagos_adf(
      y = x,
      tipo = tipos[i],
      max_rezagos = max_k,
      criterio = criterio
    )

    reporte <- reporte_adf(
      y = x,
      tipo = tipos[i],
      rezagos = seleccion$rezagos,
      nivel = nivel
    )

    resultados[[i]] <- list(
      serie = names(series)[i],
      tipo = tipos[i],
      seleccion = seleccion,
      prueba = reporte,
      estacionaria = reporte$rechaza
    )
  }

  tabla_decisiones <- do.call(
    rbind,
    lapply(resultados, function(x) {
      data.frame(
        serie = x$serie,
        especificacion = x$tipo,
        rezagos = x$seleccion$rezagos,
        criterio_rezagos = x$seleccion$criterio,
        estadistico = x$prueba$estadistico,
        valor_critico = x$prueba$critico,
        nivel = x$prueba$nivel,
        rechaza_raiz_unitaria = x$estacionaria,
        row.names = NULL
      )
    })
  )

  list(
    resultados = resultados,
    tabla_decisiones = tabla_decisiones,
    criterio_rezagos = criterio,
    nivel = nivel
  )
}


# ------------------------------------------------------------
# 11. VERIFICACION DE LA IMPLEMENTACION PROPIA
# ------------------------------------------------------------

verificar_integracion <- function(y,
                                  tipo = "drift",
                                  max_rezagos = 8L,
                                  criterio = "BIC") {

  tipo <- match.arg(tipo, c("none", "drift", "trend"))

  seleccion <- seleccionar_rezagos_adf(
    y = y,
    tipo = tipo,
    max_rezagos = max_rezagos,
    criterio = criterio
  )

  contraste <- verificar_adf_urca(
    y = y,
    tipo = tipo,
    rezagos = seleccion$rezagos
  )

  list(
    seleccion_rezagos = seleccion,
    contraste_urca = contraste
  )
}


# ============================================================
# FIN DEL ARCHIVO 02-integracion.R
# ============================================================
