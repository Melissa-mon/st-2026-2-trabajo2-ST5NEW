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


# ------------------------------------------------------------
# 5. Pruebas t de los últimos coeficientes AR y MA (A7.2)
# ------------------------------------------------------------

pruebas_ultimo_coeficiente <- function(modelo, nivel = 0.05) {
  co <- stats::coef(modelo)
  vc <- modelo$var.coef
  if (is.null(vc) || !length(co)) return(data.frame())
  ar <- co[grepl("^ar[0-9]+$", names(co))]
  ma <- co[grepl("^ma[0-9]+$", names(co))]
  seleccion <- c(
    if (length(ar)) tail(names(ar), 1L),
    if (length(ma)) tail(names(ma), 1L)
  )
  if (!length(seleccion)) return(data.frame())
  vc <- as.matrix(vc)
  if (is.null(rownames(vc))) rownames(vc) <- names(co)
  if (is.null(colnames(vc))) colnames(vc) <- names(co)
  dvc <- diag(vc)
  names(dvc) <- rownames(vc)
  ee <- sqrt(dvc[seleccion])
  estimacion <- co[seleccion]
  t_obs <- estimacion / ee
  t_obs[!is.finite(t_obs)] <- NA_real_
  p <- 2 * stats::pnorm(-abs(t_obs))
  data.frame(
    parametro = seleccion,
    estimacion = as.numeric(estimacion),
    error_estandar = as.numeric(ee),
    t = as.numeric(t_obs),
    critico = stats::qnorm(1 - nivel / 2),
    p_valor = as.numeric(p),
    significativo = abs(t_obs) > stats::qnorm(1 - nivel / 2),
    decision = ifelse(abs(t_obs) > stats::qnorm(1 - nivel / 2), "Rechazar H0", "No rechazar H0"),
    row.names = NULL
  )
}

# ------------------------------------------------------------
# 6. Sobreajuste: agregar un AR y un MA, por separado (A7.6)
# ------------------------------------------------------------

sobreajuste_extendido <- function(w, modelo, constante = FALSE) {
  orden <- modelo$arma
  p <- as.integer(orden[1])
  q <- as.integer(orden[2])
  ajustar_extra <- function(orden_nueva, parametro) {
    ajuste <- tryCatch(
      ajustar_arma_estacionaria(
        w, orden_nueva, constante = constante, metodo = "CSS-ML"
      ),
      error = function(e) e
    )
    if (inherits(ajuste, "error")) {
      return(data.frame(
        ampliacion = parametro, estimacion = NA_real_,
        error_estandar = NA_real_, t = NA_real_, p_valor = NA_real_,
        critico = 1.96, significativo = NA, decision = "No calculable",
        estado = paste("No convergió:", conditionMessage(ajuste))
      ))
    }
    co <- stats::coef(ajuste)
    vc <- ajuste$var.coef
    if (!parametro %in% names(co) || is.null(vc) ||
        !parametro %in% rownames(vc) || !is.finite(vc[parametro, parametro]) ||
        vc[parametro, parametro] <= 0) {
      return(data.frame(
        ampliacion = parametro, estimacion = NA_real_,
        error_estandar = NA_real_, t = NA_real_, p_valor = NA_real_,
        critico = 1.96, significativo = NA, decision = "No calculable",
        estado = "No se pudo estimar el coeficiente nuevo"
      ))
    }
    ee <- sqrt(vc[parametro, parametro])
    t_obs <- co[parametro] / ee
    p_valor <- 2 * stats::pnorm(-abs(t_obs))
    data.frame(
      ampliacion = parametro, estimacion = unname(co[parametro]),
      error_estandar = ee, t = unname(t_obs), p_valor = p_valor,
      critico = 1.96, significativo = abs(t_obs) > 1.96,
      decision = if (abs(t_obs) > 1.96) "Rechazar H0" else "No rechazar H0",
      estado = if (abs(t_obs) > 1.96) "Coeficiente nuevo significativo" else "Coeficiente nuevo no significativo"
    )
  }
  rbind(
    ajustar_extra(c(p + 1L, q), paste0("ar", p + 1L)),
    ajustar_extra(c(p, q + 1L), paste0("ma", q + 1L))
  )
}


# ============================================================
# A6-A7: flujo integrado de estimacion y validacion
# ============================================================

# ============================================================
# TRABAJO 2 - ST5NEW
# Script: A6-A7.R
# Estimación exacta/condicional y validación de modelos ARMA
# Requiere que A1-A5 ya haya creado series_W, candidatos y
# la decisión sobre la constante. No vuelve a ejecutar A1-A5.
# Solo utiliza R base/stats y las funciones propias de R/04 y R/05.
# ============================================================

# ------------------------------------------------------------
# Función principal
# ------------------------------------------------------------
ejecutar_A6_A7 <- function(series_W, candidatos, constantes,
                           nombres = paste("Serie", seq_along(series_W)),
                           parametros_extra = rep(0L, length(series_W)),
                           nivel = 0.05) {
  if (!is.list(series_W) || length(series_W) != 3L) {
    stop("series_W debe contener las tres series estacionarias de A4.")
  }
  if (!is.list(candidatos) || length(candidatos) != 3L) {
    stop("candidatos debe contener los candidatos de A5 para las tres series.")
  }
  if (length(constantes) != 3L || anyNA(constantes)) {
    stop("constantes debe contener tres decisiones TRUE/FALSE.")
  }
  if (length(parametros_extra) != 3L || anyNA(parametros_extra) ||
      any(parametros_extra < 0) || any(parametros_extra != as.integer(parametros_extra))) {
    stop("parametros_extra debe contener tres enteros no negativos.")
  }

  # Evalúa un modelo ajustado y devuelve los chequeos de A7.
  evaluar_modelo <- function(w, ajuste, constante) {
    raices <- raices_modelo(ajuste)
    prueba_t <- pruebas_ultimo_coeficiente(ajuste, nivel = nivel)
    lb_momentos <- as.numeric(ajuste$arma[1] + ajuste$arma[2])
    e <- as.numeric(stats::residuals(ajuste))
    e <- e[is.finite(e)]
    K_candidatos <- c(6L, 10L, 12L, 20L, 24L)
    K_validos <- K_candidatos[K_candidatos > lb_momentos & K_candidatos < length(e)]
    K <- if (length(K_validos)) max(K_validos) else NA_integer_
    lb <- if (is.finite(K)) {
      tryCatch(ljung_box(ajuste, lag = K), error = function(e) e)
    } else {
      simpleError("No hay un rezago K válido mayor que p+q y menor que n.")
    }
    jb <- tryCatch(normalidad_residuos(ajuste), error = function(e) e)
    sobre <- tryCatch(
      sobreajuste_extendido(w, ajuste, constante = constante),
      error = function(e) e
    )

    lb_ok <- !inherits(lb, "error") && is.finite(lb$p_valor) && lb$p_valor >= nivel
    t_ok <- nrow(prueba_t) == 0L || all(prueba_t$significativo %in% TRUE)
    sobre_ok <- !inherits(sobre, "error") &&
      !anyNA(sobre$significativo) &&
      !any(sobre$significativo %in% TRUE)
    estructura_ok <- isTRUE(raices$cumple) && lb_ok && t_ok && sobre_ok

    list(
      raices = raices,
      prueba_t = prueba_t,
      matriz_correlaciones = if (is.null(ajuste$var.coef)) NULL else
        tryCatch(stats::cov2cor(ajuste$var.coef), error = function(e) NULL),
      K = K,
      ljung_box = lb,
      normalidad = jb,
      sobreajuste = sobre,
      raices_ok = isTRUE(raices$cumple),
      ljung_box_ok = lb_ok,
      coeficientes_ok = t_ok,
      sobreajuste_ok = sobre_ok,
      estructura_ok = estructura_ok
    )
  }

  resultado <- vector("list", 3L)
  names(resultado) <- nombres

  for (i in seq_along(series_W)) {
    w <- as.numeric(series_W[[i]])
    if (anyNA(w) || any(!is.finite(w))) {
      stop("La serie estacionaria de ", nombres[i], " contiene valores no finitos.")
    }

    cand <- as.data.frame(candidatos[[i]])
    if (!all(c("p", "q") %in% names(cand))) {
      stop("Los candidatos de ", nombres[i], " deben tener columnas p y q.")
    }
    cand <- unique(cand[, c("p", "q"), drop = FALSE])
    cand <- cand[cand$p + cand$q > 0, , drop = FALSE]
    if (!nrow(cand)) stop("No hay candidatos ARMA no triviales para ", nombres[i], ".")

    cand_list <- lapply(seq_len(nrow(cand)), function(j) {
      as.integer(c(cand$p[j], cand$q[j]))
    })
    cand_names <- vapply(cand_list, function(o) paste0("ARMA(", o[1], ",", o[2], ")"), character(1))
    names(cand_list) <- cand_names

    # A6.1: máxima verosimilitud exacta con inicialización CSS.
    exactos <- lapply(cand_list, function(o) {
      tryCatch(
        ajustar_arma_estacionaria(w, o, constantes[i], metodo = "CSS-ML"),
        error = function(e) e
      )
    })

    estado_exacta <- data.frame(
      modelo = names(cand_list),
      convergencia = vapply(exactos, function(f) {
        if (inherits(f, "error")) return(paste("Error:", conditionMessage(f)))
        codigo <- f$code
        if (is.null(codigo)) return("Ajuste devuelto; código no expuesto")
        if (identical(as.integer(codigo), 0L)) "Convergió (código 0)" else paste("Revisar convergencia (código", codigo, ")")
      }, character(1)),
      sigma2 = vapply(exactos, function(f) {
        if (inherits(f, "error")) NA_real_ else f$sigma2
      }, numeric(1)),
      stringsAsFactors = FALSE
    )

    # A6.2: coeficientes, errores estándar e intervalos del 95 %.
    coef_exactos <- do.call(rbind, lapply(seq_along(exactos), function(j) {
      f <- exactos[[j]]
      if (inherits(f, "error")) return(NULL)
      tab <- tabla_coeficientes_arima(f)
      if (!nrow(tab)) return(NULL)
      cbind(Serie = nombres[i], Modelo = names(cand_list)[j], tab, row.names = NULL)
    }))
    if (is.null(coef_exactos)) coef_exactos <- data.frame(
      Serie = character(), Modelo = character(), parametro = character(),
      estimacion = numeric(), error_estandar = numeric(), t = numeric(),
      p_valor = numeric(), significativo_5 = logical(), LI_95 = numeric(), LS_95 = numeric()
    )

    # A6.3: comparación CSS frente a CSS-ML para cada candidato.
    condicionales <- lapply(cand_list, function(o) {
      tryCatch(
        ajustar_arma_estacionaria(w, o, constantes[i], metodo = "CSS"),
        error = function(e) e
      )
    })
    comparacion <- do.call(rbind, lapply(seq_along(cand_list), function(j) {
      fc <- condicionales[[j]]
      fe <- exactos[[j]]
      if (inherits(fc, "error") || inherits(fe, "error")) return(NULL)
      nombres_coef <- union(names(stats::coef(fc)), names(stats::coef(fe)))
      # Errores estándar alineados por nombre para comparar ambos métodos.
      ee_por_nombre <- function(ajuste, parametros) {
        salida <- rep(NA_real_, length(parametros))
        names(salida) <- parametros
        vc <- ajuste$var.coef
        if (!is.null(vc)) {
          dvc <- diag(vc)
          names(dvc) <- rownames(vc)
          comunes <- intersect(parametros, names(dvc))
          salida[comunes] <- sqrt(pmax(dvc[comunes], 0))
        }
        salida
      }
      ee_css <- ee_por_nombre(fc, nombres_coef)
      ee_exacta <- ee_por_nombre(fe, nombres_coef)
      data.frame(
        Serie = nombres[i], Modelo = names(cand_list)[j],
        parametro = nombres_coef,
        CSS = as.numeric(stats::coef(fc)[nombres_coef]),
        ee_CSS = as.numeric(ee_css[nombres_coef]),
        Exacta = as.numeric(stats::coef(fe)[nombres_coef]),
        ee_Exacta = as.numeric(ee_exacta[nombres_coef]),
        Diferencia = as.numeric(stats::coef(fe)[nombres_coef] - stats::coef(fc)[nombres_coef]),
        stringsAsFactors = FALSE
      )
    }))
    if (is.null(comparacion)) comparacion <- data.frame(
      Serie = character(), Modelo = character(), parametro = character(),
      CSS = numeric(), ee_CSS = numeric(), Exacta = numeric(),
      ee_Exacta = numeric(), Diferencia = numeric()
    )
    varianzas_metodo <- do.call(rbind, lapply(seq_along(cand_list), function(j) {
      fc <- condicionales[[j]]; fe <- exactos[[j]]
      if (inherits(fc, "error") || inherits(fe, "error")) return(NULL)
      data.frame(
        Serie = nombres[i], Modelo = names(cand_list)[j],
        sigma2_CSS = fc$sigma2, sigma2_exacta = fe$sigma2,
        diferencia_sigma2 = fe$sigma2 - fc$sigma2
      )
    }))
    if (is.null(varianzas_metodo)) varianzas_metodo <- data.frame(
      Serie = character(), Modelo = character(), sigma2_CSS = numeric(),
      sigma2_exacta = numeric(), diferencia_sigma2 = numeric()
    )

    # A6.4: CSS con el mismo n.cond y la misma muestra de residuos.
    ncond <- max(cand$p)
    criterios <- do.call(rbind, lapply(seq_along(cand_list), function(j) {
      tryCatch({
        tab <- criterios_css_muestra_comun(
          w, cand_list[[j]], constantes[i], n.cond = ncond,
          parametros_extra = parametros_extra[i]
        )
        cbind(Serie = nombres[i], Modelo = names(cand_list)[j], tab, row.names = NULL)
      }, error = function(e) {
        data.frame(
          Serie = nombres[i], Modelo = names(cand_list)[j],
          p = cand_list[[j]][1], q = cand_list[[j]][2],
          constante = constantes[i], M = NA_integer_, N = NA_integer_,
          sigma2 = NA_real_, AIC = NA_real_, SBC = NA_real_,
          error = conditionMessage(e)
        )
      })
    }))

    # A7.1-A7.6: diagnóstico de todos los candidatos para permitir
    # pasar al siguiente modelo cuando uno no satisface los chequeos.
    diagnosticos <- lapply(seq_along(exactos), function(j) {
      f <- exactos[[j]]
      if (inherits(f, "error")) return(list(error = conditionMessage(f), estructura_ok = FALSE))
      evaluar_modelo(w, f, constantes[i])
    })
    names(diagnosticos) <- names(cand_list)

    tabla_diag <- do.call(rbind, lapply(seq_along(diagnosticos), function(j) {
      dg <- diagnosticos[[j]]
      if (!is.null(dg$error)) {
        return(data.frame(
          Serie = nombres[i], Modelo = names(diagnosticos)[j],
          raices_ok = FALSE, K = NA_integer_, Ljung_Box_p = NA_real_,
          ultimos_coeficientes_significativos = FALSE,
          sobreajuste_sin_termino_significativo = FALSE,
          JB = NA_real_, JB_p = NA_real_,
          estructura_ok = FALSE, razones_falla = "No se pudo ajustar el candidato",
          observacion = dg$error
        ))
      }
      lb <- dg$ljung_box; jb <- dg$normalidad
      fallas <- c(
        if (!dg$raices_ok) "raíces AR/MA",
        if (!dg$ljung_box_ok) "Ljung-Box",
        if (!dg$coeficientes_ok) "último coeficiente no significativo",
        if (!dg$sobreajuste_ok) "sobreajuste significativo o no calculable"
      )
      data.frame(
        Serie = nombres[i], Modelo = names(diagnosticos)[j],
        raices_ok = dg$raices_ok, K = dg$K,
        Ljung_Box_p = if (inherits(lb, "error")) NA_real_ else lb$p_valor,
        ultimos_coeficientes_significativos = dg$coeficientes_ok,
        sobreajuste_sin_termino_significativo = dg$sobreajuste_ok,
        JB = if (inherits(jb, "error")) NA_real_ else jb$estadistico,
        JB_p = if (inherits(jb, "error")) NA_real_ else jb$p_valor,
        estructura_ok = dg$estructura_ok,
        razones_falla = if (length(fallas)) paste(fallas, collapse = "; ") else "Ninguna en chequeos estructurales",
        observacion = if (inherits(jb, "error")) conditionMessage(jb) else
          if (jb$p_valor < nivel) "No normalidad: afecta intervalos, no el pronóstico puntual" else "Sin rechazo de normalidad"
      )
    }))

    # Selección: SBC entre candidatos que superan los chequeos estructurales.
    # Si ninguno los supera, se elige menor SBC solo como opción provisional.
    tabla_diag <- merge(tabla_diag, criterios[, c("Modelo", "M", "AIC", "SBC")],
                        by = "Modelo", all.x = TRUE, sort = FALSE)
    aceptados <- which(tabla_diag$estructura_ok %in% TRUE & is.finite(tabla_diag$SBC))
    disponibles <- which(is.finite(tabla_diag$SBC))
    conjunto <- if (length(aceptados)) aceptados else disponibles
    if (!length(conjunto)) {
      elegido <- NA_integer_
      es_provisional <- TRUE
    } else {
      orden_seleccion <- order(
        tabla_diag$SBC[conjunto], tabla_diag$M[conjunto], tabla_diag$AIC[conjunto]
      )
      elegido <- conjunto[orden_seleccion[1]]
      es_provisional <- !length(aceptados)
    }
    nombre_elegido <- if (is.na(elegido)) NA_character_ else tabla_diag$Modelo[elegido]
    indice_elegido <- if (is.na(elegido)) NA_integer_ else match(nombre_elegido, names(exactos))
    final <- if (is.na(indice_elegido)) NULL else exactos[[indice_elegido]]

    resultado[[i]] <- list(
      candidatos = cand_list,
      exactos = exactos,
      condicionales = condicionales,
      estado_exacta = estado_exacta,
      coef_exactos = coef_exactos,
      comparacion = comparacion,
      varianzas_metodo = varianzas_metodo,
      criterios = criterios,
      diagnosticos = diagnosticos,
      tabla_diagnosticos = tabla_diag,
      indice_elegido = indice_elegido,
      nombre_elegido = nombre_elegido,
      final = final,
      provisional = es_provisional,
      constante = constantes[i],
      parametros_extra = parametros_extra[i],
      ncond = ncond
    )
  }

  list(
    por_serie = resultado,
    tabla_coef_exactos = do.call(rbind, lapply(resultado, `[[`, "coef_exactos")),
    tabla_comparacion = do.call(rbind, lapply(resultado, `[[`, "comparacion")),
    tabla_varianzas_metodo = do.call(rbind, lapply(resultado, `[[`, "varianzas_metodo")),
    tabla_criterios = do.call(rbind, lapply(resultado, `[[`, "criterios")),
    tabla_diagnosticos = do.call(rbind, lapply(resultado, `[[`, "tabla_diagnosticos"))
  )
}
