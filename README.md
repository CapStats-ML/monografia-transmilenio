# Evaluación contrafactual de intervenciones sobre rutas en la red troncal de TransMilenio

Monografía de grado — Programa de Estadística, Universidad Nacional de Colombia, sede Bogotá.

- **Autor:** Cesar Prieto
- **Director:** Juan Camilo Sosa Martínez, Profesor Asociado, Departamento de Estadística

¿Cuánto cambia el desempeño de la red troncal de TransMilenio, y la accesibilidad de sus usuarios,
cuando se elimina una ruta existente o se agrega una nueva, una vez que los pasajeros se reasignan
a los caminos que quedan disponibles? El trabajo combina una representación de la red con rutas y
transbordos, una estimación bayesiana de la matriz origen-destino entre estaciones y un modelo de
asignación de pasajeros.

> **Estado:** borrador en curso. Capítulos 1 a 4 redactados (introducción, marco teórico, estado del
> arte y datos); capítulos 5 a 8 en preparación. Las notas en naranja del PDF marcan lo pendiente.

## Contenido

```
monografia/          Documento en LaTeX
  main.tex           Archivo principal
  config/            Datos de portada, paquetes y siglas
  preliminares/      Portada, declaración, resumen, abstract
  capitulos/         Un archivo por capítulo
  anexos/            Un archivo por anexo
  bib/               Bibliografía (referencias.bib y propias.bib)
  figuras/           Figuras generadas por los scripts de analisis/
analisis/            Scripts de R que producen las cifras y figuras del documento
```

## Compilar el documento

Con cualquier distribución de LaTeX (o en Prism / Overleaf subiendo la carpeta `monografia/`):

```
cd monografia
pdflatex main && bibtex main && pdflatex main && pdflatex main
```

Las notas de trabajo (pendientes en naranja) se ocultan cambiando `\borradortrue` por
`\borradorfalse` en `monografia/config/preambulo.tex`.

## Reproducir los análisis

Requiere R 4.2 o posterior y los paquetes `dplyr`, `data.table`, `igraph`, `readxl` y `stringdist`.
Los scripts se corren desde la raíz del repositorio, en orden; descargan los datos que necesitan en
`datos/` (que no se versiona) y guardan figuras en `monografia/figuras/`.

| Script | Qué produce |
|---|---|
| `analisis/00_configuracion.R` | Rutas, fuentes y funciones comunes (lo usan los demás) |
| `analisis/01_contexto_encuesta_2023.R` | Cifras de contexto del capítulo 1 (Encuesta de Movilidad 2023) |
| `analisis/02_gtfs_oferta.R` | Oferta troncal desde el GTFS y red de estaciones construida viaje por viaje |
| `analisis/03_demanda_conteos.R` | Entradas y salidas por estación (días hábiles de septiembre de 2026) |
| `analisis/04_encuesta_2023.R` | Cruce de las encuestas de hogares e interceptación con las estaciones |
| `analisis/05_caracterizacion_red.R` | Descriptivo de la red troncal |

## Fuentes de datos

Todas públicas:

- **GTFS de TRANSMILENIO S.A.** (versión del 30 de septiembre de 2026):
  `https://storage.googleapis.com/gtfs-estaticos/GTFS_20260930.zip`
- **Entradas y salidas por estación y torniquete**, cada 15 minutos (TMSA):
  `https://storage.googleapis.com/validaciones_tmsa/Salidas/salidasAAAAMMDD.zip`
- **Encuesta de Movilidad 2023**, Secretaría Distrital de Movilidad:
  <https://www.simur.gov.co/encuestas-de-movilidad>

## Antecedentes del código

El código inicial para construir la red a partir del GTFS se desarrolló en el marco del DataJam 2026
(repositorio `datajam3`). Los scripts de `analisis/` lo reescriben y amplían.
