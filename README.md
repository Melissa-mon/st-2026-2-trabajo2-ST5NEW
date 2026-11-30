\[ENLACE DEL REPOSITORIO EN GITHUB\] --- Equipo ST5NEW

# Trabajo 2 --- Series de Tiempo

## Tres series: escala, orden de integración, identificación, estimación y validación de modelos ARIMA

**Universidad Nacional de Colombia --- Sede Medellín**\
**Asignatura:** Series de Tiempo (3009297)\
**Semestre:** 2026-II\
**Equipo:** ST5NEW

### Integrantes

-   **Juan Manuel Díaz Larrea**
-   **Sofía Valentina López Ramírez**
-   **Angie Melissa Montoya Urrego**

------------------------------------------------------------------------

# 1. Descripción del proyecto

Este repositorio contiene el desarrollo del Trabajo 2 de la asignatura
Series de Tiempo. Se estudian tres series univariadas simuladas
asignadas al equipo ST5NEW.

El análisis sigue las etapas de Box--Jenkins: descripción de las series,
estudio de la escala y estabilización de la varianza, determinación del
orden de integración, identificación de modelos candidatos, estimación
de parámetros, selección mediante criterios de información y validación
de los modelos.

Las tres series se trabajan con todas las observaciones originales
entregadas. No se modifican, eliminan ni imputan datos.

## 1.1. Series analizadas

  ------------------------------------------------------------------------------------
  Serie         Nombre        Frecuencia    Periodo                      Observaciones
  ------------- ------------- ------------- ------------------------ -----------------
  1             Anomalía de   Semanal       11/07/2022--29/06/2026                 208
                la                                                   
                temperatura                                          
                del agua                                             
                cruda en la                                          
                bocatoma                                             

  2             Nivel medio   Anual         1938--2025                              88
                anual de la                                          
                laguna de                                            
                Celeste                                              

  3             Reclamos por  Mensual       07/2014--06/2026                       144
                facturación                                          
                recibidos en                                         
                el mes                                               
  ------------------------------------------------------------------------------------

Los archivos originales se encuentran en `datos/`.

# 2. Estructura del repositorio

``` text
st-2026-2-trabajo2-ST5NEW/
|
|-- README.md
|-- .gitignore
|
|-- datos/
|   |-- ST5NEW-serie-1.csv
|   |-- ST5NEW-serie-2.csv
|   |-- ST5NEW-serie-3.csv
|
|-- R/
|   |-- 00-lectura.R
|   |-- 01-transformacion.R
|   |-- 02-integracion.R
|   |-- 03-identificacion.R
|   |-- 04-modelos.R
|   |-- 05-validacion.R
|
|-- analisis/
|   |-- correr-todo.R
|
|-- informe/
|   |-- informe.qmd
|   |-- informe.html
|
|-- exposicion/
|   |-- ST5NEW.pptx
|   |-- ST5NEW.pdf
|   |-- Archivos auxiliares de diagnóstico y figuras
|
|-- figs/
|   |-- Figuras generadas durante el análisis
|
|-- sesion-info.txt
```

## 2.1. Descripción de archivos

  -----------------------------------------------------------------------
  Archivo o carpeta                   Contenido
  ----------------------------------- -----------------------------------
  `datos/`                            Archivos CSV originales de las tres
                                      series.

  `R/00-lectura.R`                    Lectura y organización de las
                                      series.

  `R/01-transformacion.R`             Transformaciones Box--Cox y perfil
                                      de verosimilitud de λ.

  `R/02-integracion.R`                Diferencias, análisis de
                                      estacionariedad y pruebas de
                                      Dickey--Fuller.

  `R/03-identificacion.R`             ACF, PACF y EACF muestrales;
                                      identificación de modelos
                                      candidatos.

  `R/04-modelos.R`                    Estimación de modelos y comparación
                                      mediante AIC y SBC.

  `R/05-validacion.R`                 Raíces, pruebas de Ljung--Box,
                                      normalidad y sobreajuste.

  `analisis/correr-todo.R`            Ejecución ordenada del análisis
                                      completo y generación de
                                      resultados.

  `informe/informe.qmd`               Documento fuente del informe.

  `informe/informe.html`              Informe renderizado en HTML.

  `exposicion/ST5NEW.pptx`            Presentación editable de la
                                      exposición.

  `exposicion/ST5NEW.pdf`             Presentación en PDF.

  `figs/`                             Gráficas generadas durante el
                                      análisis.

  `sesion-info.txt`                   Información de la sesión de R
                                      utilizada.
  -----------------------------------------------------------------------

# 3. Requisitos e instalación

Para ejecutar el proyecto se requiere:

-   R versión 4.3 o posterior.
-   Quarto instalado.
-   Los paquetes de R utilizados por los scripts y el informe.

Las funciones estadísticas de R base utilizadas incluyen herramientas de
`stats`, `graphics`, `grDevices` y `utils`. Las versiones de R y de los
paquetes instalados pueden consultarse en `sesion-info.txt`.

Para consultar la información de la sesión:

``` r
sessionInfo()
```

# 4. Cómo ejecutar el proyecto

Todos los comandos deben ejecutarse desde la raíz del repositorio.

## 4.1. Ejecutar el análisis completo

``` r
source("analisis/correr-todo.R")
```

Este script carga los módulos de `R/`, procesa las tres series en orden
y genera los resultados y las figuras correspondientes.

## 4.2. Renderizar el informe

Desde una terminal ubicada en la raíz del repositorio:

``` bash
quarto render informe/informe.qmd
```

El resultado se guarda en `informe/informe.html`.

## 4.3. Registrar la sesión de R

Para guardar la información de la sesión utilizada:

``` r
writeLines(
  capture.output(sessionInfo()),
  "sesion-info.txt"
)
```

# 5. Resumen de resultados

El análisis de integración determinó una diferencia para las tres
series. La selección final corresponde a un modelo ARIMA(0,1,1) en cada
caso.

  ---------------------------------------------------------------------------------------------------------
  Serie         λ elegido        d Constante / Modelo               σ̂²         AIC         SBC p Ljung--Box
                                   deriva                       exacta                         
  ------------- --------- -------- ----------- -------------- -------- ----------- ----------- ------------
  1\.           No aplica        1 Sin deriva  ARIMA(0,1,1)     0,0153   -859,0604   -855,7325       0,2597
  Temperatura                                                                                  

  2\. Nivel de          1        1 Sin deriva  ARIMA(0,1,1)     0,5844    -43,8141    -41,3597       0,4356
  laguna                                                                                       

  3\. Reclamos       0,69        1 Con deriva  ARIMA(0,1,1)     4,7586    226,0340    231,9457       0,6063
  ---------------------------------------------------------------------------------------------------------

**Nota:** En la serie 1 no se aplica Box--Cox porque la serie contiene
valores nulos y negativos. En la serie 2 se conserva la escala original.
En la serie 3 se utiliza la transformación correspondiente a λ = 0,69.

Los tres modelos presentan valores p de Ljung--Box superiores al nivel
de significancia del 5 %, por lo que no se rechaza la hipótesis nula de
ausencia de autocorrelación residual conjunta en los rezagos evaluados.

Los criterios AIC y SBC se calcularon con una muestra común dentro de
cada serie y sobre los candidatos comparables. Las varianzas reportadas
corresponden a las estimaciones exactas.

# 6. Herramientas estadísticas utilizadas

Las funciones de paquetes externos que intervienen en decisiones
estadísticas deben documentarse indicando qué calculan, los argumentos
fijados, los valores por defecto relevantes, la alternativa descartada y
cómo se verificó su resultado.

  -----------------------------------------------------------------------
  Función                 Paquete                 Uso en el análisis
  ----------------------- ----------------------- -----------------------
  `arima()`               `stats`                 Estimación y contraste
                                                  de modelos ARIMA.

  `acf()`                 `stats`                 Cálculo de la función
                                                  de autocorrelación
                                                  muestral.

  `pacf()`                `stats`                 Cálculo de la función
                                                  de autocorrelación
                                                  parcial muestral.

  `Box.test()`            `stats`                 Contraste de
                                                  autocorrelación
                                                  residual mediante
                                                  Ljung--Box.
  -----------------------------------------------------------------------

Los argumentos y las especificaciones efectivamente utilizados se
encuentran en los scripts de `R/`. La documentación de cada función
puede consultarse desde R mediante `?nombre_funcion`.

# 7. Implementación propia

El equipo desarrolló funciones propias en R para realizar los
procedimientos principales del análisis y contrastar sus resultados con
herramientas de paquetes cuando corresponde.

  -------------------------------------------------------------------------
  Procedimiento           Archivo                   Verificación
  ----------------------- ------------------------- -----------------------
  Regresión aumentada de  `R/02-integracion.R`      Contraste con una
  Dickey--Fuller con                                implementación de
  selección de rezagos.                             referencia bajo la
                                                    misma especificación.

  Perfil de               `R/01-transformacion.R`   Contraste de la
  log-verosimilitud de λ                            log-verosimilitud
  con jacobiano.                                    transformada y el
                                                    jacobiano.

  Estimación por mínimos  `R/04-modelos.R`          Contraste con la
  cuadrados condicionales                           estimación condicional
  mediante optimización.                            de una función de
                                                    referencia.

  Tabla EACF mediante     `R/03-identificacion.R`   Contraste con una
  regresiones iteradas.                             implementación de
                                                    referencia, si
                                                    corresponde.

  Prueba de Ljung--Box    `R/05-validacion.R`       Contraste con
  con grados de libertad                            `stats::Box.test()`
  ajustados por los                                 usando el mismo rezago
  parámetros AR y MA.                               y grados de libertad.
  -------------------------------------------------------------------------

Las verificaciones deben realizarse con las mismas especificaciones y
muestras para que la comparación sea válida. Las funciones propias y sus
resultados se desarrollan en el informe.

# 8. Informe y exposición

El informe completo se encuentra en:

-   `informe/informe.qmd`: documento fuente.
-   `informe/informe.html`: versión renderizada.

La presentación de la exposición se encuentra en:

-   `exposicion/ST5NEW.pptx`: archivo editable.
-   `exposicion/ST5NEW.pdf`: versión en PDF.

La presentación contiene una portada y dos diapositivas por cada serie,
con la escala y el orden de integración, el modelo elegido y su
validación.

# 9. Declaración de uso de inteligencia artificial

Durante el desarrollo del trabajo se utilizaron asistentes de
inteligencia artificial como apoyo en tareas de revisión, depuración,
explicación y presentación de resultados.

  -----------------------------------------------------------------------
  Solicitud realizada     Resultado recibido      Verificación realizada
                                                  por el equipo
  ----------------------- ----------------------- -----------------------
  Apoyo para revisar      Explicaciones de        Se revisaron y
  errores de código R y   errores y propuestas de ejecutaron los cambios
  problemas de ejecución  corrección.             en el entorno local.
  del informe Quarto.                             

  Apoyo para revisar la   Explicaciones y         Se contrastaron las
  notación de los modelos propuestas de           expresiones y cifras
  ARIMA y la              redacción.              con las salidas del
  interpretación de los                           código y el informe.
  resultados                                      
  estadísticos.                                   

  Apoyo para organizar y  Propuestas de           El equipo revisó el
  redactar partes del     estructura y redacción. contenido y conservó
  informe.                                        las decisiones
                                                  estadísticas
                                                  respaldadas por el
                                                  análisis.

  Apoyo para diseñar la   Propuesta de estructura Se revisaron las
  presentación de la      y composición de las    gráficas y los
  exposición.             diapositivas.           resultados incluidos
                                                  frente al informe.

  Apoyo para redactar y   Propuesta de            El equipo revisó el
  organizar este README.  documentación del       contenido antes de
                          repositorio.            incorporarlo al
                                                  repositorio.
  -----------------------------------------------------------------------

La inteligencia artificial se utilizó como herramienta de apoyo. Las
decisiones estadísticas, la ejecución del código, la revisión de
resultados y la responsabilidad sobre la entrega corresponden al equipo
ST5NEW.

------------------------------------------------------------------------

**Equipo ST5NEW**\
Universidad Nacional de Colombia --- Sede Medellín\
Semestre 2026-II
