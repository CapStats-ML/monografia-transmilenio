# Evaluación contrafactual de la eliminación de rutas en la red troncal de TransMilenio

Monografía de grado — Programa de Estadística, Universidad Nacional de Colombia, sede Bogotá.

- **Autor:** Cesar Augusto Prieto Sarmiento
- **Director:** Juan Camilo Sosa Martínez, Profesor Asociado, Departamento de Estadística

¿Cuánto empeoran los viajes en la red troncal de TransMilenio cuando se elimina una ruta, una vez
que los pasajeros se reasignan a los caminos que quedan? El trabajo combina tres piezas:

1. una **red de estados estación-ruta**, construida con el GTFS, en la que los transbordos tienen
   costo explícito;
2. un **modelo bayesiano de la matriz origen-destino** entre las 143 estaciones, que combina los conteos
   de entradas y salidas de 2026 con la encuesta de interceptación y la matriz de tarjeta de 2023, y
   estima cuánto se aparta cada fuente;
3. una **asignación por estrategias óptimas** (Spiess y Florian, 1989), con la que se elimina cada uno
   de los 86 códigos comerciales de la punta de la mañana y se mide el efecto en horas-pasajero,
   viajes sin servicio, transbordos y capacidad, con la incertidumbre de la matriz propagada.

> **Estado:** versión final (capítulos 1 a 8 y anexos A a E), diciembre de 2026.

## Contenido

```
monografia/            Documento en LaTeX
  main.tex             Archivo principal
  config/              Datos de portada, paquetes y siglas
  preliminares/        Portada, declaración, resumen, abstract
  capitulos/           Un archivo por capítulo
  anexos/              Un archivo por anexo (retirados/: anexos de versiones anteriores, fuera del documento)
  bib/                 Bibliografía (referencias.bib y propias.bib)
  figuras/             Figuras generadas por los scripts de analisis/
analisis/              Scripts de R que producen las cifras y figuras del documento
  stan/                Modelos origen-destino en Stan (el del documento es od_am_mod.stan)
  estrategias.cpp      Asignación por estrategias óptimas en C++ (se carga desde R con Rcpp)
```

## Compilar el documento

La bibliografía usa `biblatex` con el estilo APA 7 (`biblatex-apa`), así que se compila con `biber`:

```
cd monografia
pdflatex main && biber main && pdflatex main && pdflatex main
```

En Overleaf o con `latexmk -pdf main.tex` se detecta solo. Las notas de trabajo (pendientes en
naranja) se ocultan cambiando `\borradortrue` por `\borradorfalse` en `monografia/config/preambulo.tex`.

## Reproducir los análisis

Requiere R 4.4 o posterior con los paquetes `data.table`, `dplyr`, `igraph`, `readxl`, `stringdist`,
`Matrix`, `Rcpp`, `posterior`, `loo` y `cmdstanr` (con CmdStan 2.40), y un compilador de C++ (en
Windows, Rtools). Los scripts se corren desde la raíz del repositorio, en orden; cada uno lee lo que
guardaron los anteriores en `analisis/resultados/` (que no se versiona), descargan los datos públicos
en `datos/` y guardan las figuras en `monografia/figuras/`. El ajuste del modelo origen-destino (09)
tarda unas catorce horas.

| Script | Qué produce |
|---|---|
| `00_configuracion.R` | Paquetes, rutas, direcciones de descarga y funciones comunes |
| `01_contexto_encuesta_2023.R` | Cifras de contexto del capítulo 1 (Encuesta de Movilidad 2023) |
| `02_gtfs_oferta.R` | Rutas, viajes por hora y tramos de la red, construida viaje por viaje |
| `03_demanda_conteos.R` | Entradas y salidas por estación, hora y cuarto de hora |
| `04_encuesta_2023.R` | Cruce de las encuestas de hogares e interceptación con las estaciones |
| `05_caracterizacion_red.R` | Propiedades de la red en espacio L |
| `06_diagnostico_od.R` | Diagnóstico de la encuesta de interceptación: factores y aforos |
| `07_insumos_od.R` | Insumos del modelo origen-destino |
| `08_simulacion_od.R` | Simulación de recuperación previa |
| `09_ajuste_od.R` | Ajuste a los datos reales: cadenas, resumen, matriz, chequeos y PSIS-LOO |
| `10_consistencia_od.R` | Consistencia entre las fuentes de destinos |
| `11_resultados_od.R` | Cifras y figura de la matriz estimada |
| `12_validacion_cruzada_od.R` | Validación cruzada por zonas de la matriz de tarjeta |
| `13_replicas_od.R` | Réplicas de la simulación de recuperación |
| `14_sensibilidad_e0.R` | Sensibilidad a la evasión de referencia |
| `15_chequeos_fuente.R` | Chequeos predictivos por fuente |
| `16_validacion_eodh.R` | Validación con la encuesta de hogares y líneas base |
| `17_red_estados.R` | Red de estados estación-ruta |
| `18_asignacion.R` | Asignación por estrategias óptimas y su validación con el FOV |
| `19_contrafactuales.R` | Eliminación de cada código comercial |
| `20_figura_contrafactuales.R` | Figura de los contrafactuales, usuarios por código y transbordos |
| `21_mapas.R` | Mapas de la red y de las cargas |
| `22_oferta_2023.R` | Rutas directas en 2023 para los pares de la encuesta de interceptación |
| `23_sensibilidad_contrafactuales.R` | Umbrales de 20, 30 y 40 minutos e incertidumbre inflada de la matriz |
| `24_sensibilidad_retardo.R` | Intento de aproximar otro retardo o ventana con PSIS (el diagnóstico falla) |
| `25_reajuste_retardo.R` | Reajuste del modelo origen-destino con otro retardo o ventana de salidas |
| `26_comparar_retardo.R` | Comparación de esos reajustes con el ajuste base |

## Fuentes de datos

Públicas (los scripts las descargan):

- **GTFS de TRANSMILENIO S.A.** (versión del 30 de septiembre de 2026):
  `https://storage.googleapis.com/gtfs-estaticos/GTFS_20260930.zip`
- **Entradas y salidas por estación y torniquete**, cada 15 minutos (TMSA):
  `https://storage.googleapis.com/validaciones_tmsa/Salidas/salidasAAAAMMDD.zip`
- **Encuesta de Movilidad 2023**, Secretaría Distrital de Movilidad:
  <https://www.simur.gov.co/encuestas-de-movilidad>

No públicas: la matriz origen-destino de tarjeta de 2023, la zonificación troncal y el estudio de
frecuencia y ocupación visual (FOV) de mayo de 2026 los entregó TRANSMILENIO S.A. en respuesta a una
solicitud (radicado 2026-ER-59281) y no se incluyen en el repositorio. Sin ellos no corren los
scripts del 07 en adelante.

## Antecedentes del código

El código inicial para construir la red a partir del GTFS se desarrolló en exploraciones en equipo
durante el DataJam 2026 (repositorio `datajam3`). Los scripts de `analisis/` lo reescriben viaje por
viaje y lo amplían.
