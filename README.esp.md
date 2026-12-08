---
autor: Cristian Iranzo
afiliación: Universidad de Zaragoza
---
[![DOI](https://zenodo.org/badge/github/852767833.svg)](https://doi.org/10.5281/zenodo.13694180)

# Herramienta de corrección atmosférica de imágenes GEOSAT

> Herramienta no oficial, sin vinculación con GEOSAT ni respaldo por su parte.

Aplica correcciones atmosféricas a las imágenes GEOSAT. Se ha desarrollado para imágenes GEOSAT-2 con las siguientes características:

- PM4 o *Bundle*: imagen pancromática y las cuatro bandas de la imagen multiespectral.
- Nivel de procesamiento L1C (Ortho): radiancia ToA escalada, calibrada y corregida radiométricamente, ortorrectificada y remuestreada.

| Imagen | Índice de banda | Banda | Min $\lambda$ (nm) | Max $\lambda$ (nm) | GSD (m) |
| ------ | --------------- | ----- | ------------------ | ------------------ | ------- |
| PAN    | 1               | PAN   | 560                | 900                | 0.75    |
| MS4    | 1               | NIR   | 770                | 892                | 3       |
| MS4    | 2               | RED   | 640                | 697                | 3       |
| MS4    | 3               | GREEN | 532                | 599                | 3       |
| MS4    | 4               | BLUE  | 466                | 525                | 3       |

El índice de banda es la posición de la banda en el archivo de la imagen (GEOSAT-2 Imagery User Guide). Las imágenes corregidas mantienen el mismo orden de bandas.

El directorio que contiene la(s) imagen(es) **debe mantener la estructura y los nombres originales** de los archivos `tif` y `dim`:

```text
DE2_PM4_L1C_000000_20210629T102606_20210629T102608_DE2_38083_838B
|_ DE2_MS4*.dim
|_ DE2_MS4*.tif
|_ DE2_PAN*.dim
|_ DE2_PAN*.tif
```

## Instalación

Primero, descarga este repositorio con [git](https://git-scm.com/about):

```bash
git clone https://github.com/CristianICS/geosat-atmospheric-correction.git
```

También puede descargarse desde GitHub con la opción *Download ZIP* del botón `Code <>`.

Una vez descargado el repositorio, que contiene el código necesario, se recomienda crear un entorno virtual. El código se ha probado en un entorno de [conda](https://docs.conda.io/projects/conda/en/stable/user-guide/getting-started.html), instalado con [miniforge](https://github.com/conda-forge/miniforge) mediante la siguiente línea:

```bash
conda env create -f environment.yml -y
```

> La línea anterior debe ejecutarse dentro de la carpeta del repositorio.

El entorno debe activarse antes de utilizar los programas:

```bash
conda activate geosat_atmcorr
```

## Descomprimir los archivos

Las imágenes GEOSAT se descargan en archivos zip. Para descomprimirlas con la estructura requerida, ejecuta el siguiente programa:

```bash
python ./python/unzip.py --zip DE2_PM4_L1C_....zip
```

Si hay varias imágenes GEOSAT comprimidas en una carpeta, usa:

```bash
python ./python/unzip.py --folder RUTA --remove-zip
```

Cada `NOMBRE.zip` se extrae en una carpeta `NOMBRE/` junto a él. Un zip cuya carpeta ya existe se omite. Si una extracción falla, no queda ninguna carpeta a medias, así que la siguiente ejecución vuelve a intentarlo con ese zip. `--zip` y `--folder` no pueden usarse a la vez.

El código de salida es 0 si todos los zip se extrajeron u omitieron, y 1 en caso contrario.

Al terminar, ya puede aplicarse la corrección a los archivos descomprimidos.

## Aplicar la corrección

La corrección se realiza con el programa `python/geosat_atmcorrection.py`, que tiene las siguientes opciones:

- `path`

  Una carpeta de imagen, o una carpeta que contiene varias carpetas de imagen. Las carpetas de imagen se reconocen por llevar `_PM4_` en el nombre; el resto de archivos y carpetas de la carpeta principal se ignoran.

- `--atm-key`

  Método de corrección atmosférica. Elige entre `ARC`, `DOS`, `COST` y `6S`. Todos los métodos leen directamente la imagen original en ND, así que no hace falta ejecutar `ARC` antes: `DOS`, `COST` y `6S` lo aplican sobre la marcha.

  - `DOS` y `COST`: el objeto oscuro es el ND en el percentil 0,1 de los píxeles válidos de cada banda (sin contar los no-data ni el ND 0). Las bandas deben ser de tipo entero.
  - `6S`: el vapor de agua procede de NCEP (Kalnay et al., 1996), el ozono de TOMS/OMI, el espesor óptico de aerosoles de MODIS y la altitud del terreno de SRTM, todos a través de Earth Engine. Se usa un modelo de aerosoles continental. Earth Engine y Py6S solo se importan al usar `6S`.

- `--geecloud-id`

  Si se aplica la corrección `6S`, esta opción indica el ID del proyecto de Google Cloud con el que ejecutar las funciones de la API de GEE.

  *Nota*: Antes debe ejecutarse el comando `earthengine authenticate` en la consola e iniciar sesión con la cuenta de Google asociada al ID del proyecto.

Para corregir una sola carpeta de imagen:

```bash
python ./python/geosat_atmcorrection.py RUTA/DE2_PM4_L1C_... --atm-key DOS
```

Para corregir con 6S todas las carpetas de imagen de una carpeta, usando el ID de un proyecto de Google Cloud registrado en Earth Engine:

```bash
python ./python/geosat_atmcorrection.py RUTA --atm-key 6S --geecloud-id ID
```

*Nota*: El ID del proyecto de Google Cloud puede consultarse en la [consola de Google Cloud](https://console.cloud.google.com/?hl=es).

## Resultados

Cada imagen corregida se guarda junto a la original como `<imagen>_<KEY>.tif` (por ejemplo, `DE2_MS4_..._DOS.tif`), en Float32 con compresión DEFLATE. Un píxel que es no-data en alguna banda de entrada es no-data en todas las bandas de salida. Si una salida ya existe, esa imagen se omite.

Los valores aplicados a cada banda se escriben en `atm_correction.log`, dentro de cada carpeta de imagen. Cada ejecución añade sus líneas al final del log.

El código de salida es 0 si todas las imágenes se corrigieron u omitieron, y 1 en caso contrario.

## Tareas pendientes

- Ejecutar 6S con parámetros obtenidos de estaciones meteorológicas terrestres (sin necesidad de la API de Earth Engine).

## Referencias

Chavez, P. S. & others. (1996). Image-based atmospheric corrections-revisited and improved. Photogrammetric Engineering and Remote Sensing, 62(9), 1025–1035.

Fernández, C., de Castro, C., Garcı́a, L., Calleja, M. E., Niño, R., Fraile, S., & Sousa, R. (2023). Evaluación del impacto de la superresolución sobre imágenes multiespectrales GEOSAT-2. Revista de Teledetección, 61, 83–96.

Fernández, C., De Castro, C., Calleja, M. E., Sousa, R., Niño, R., García, L., Fraile, S., & Molina, I. (2023). GEOSAT 2 Atmospherically Corrected Images: Algorithm Validation. ECRS 2023, 64. <https://doi.org/10.3390/ECRS2023-16296>

GEOSAT. GEOSAT-2 Imagery User Guide. <https://earth.esa.int/eogateway/missions/geosat-2>

Kalnay, E., Kanamitsu, M., Kistler, R., Collins, W., Deaven, D., Gandin, L., Iredell, M., Saha, S., White, G., Woollen, J., Zhu, Y., Chelliah, M., Ebisuzaki, W., Higgins, W., Janowiak, J., Mo, K. C., Ropelewski, C., Wang, J., Leetmaa, A., Reynolds, R., Jenne, R., & Joseph, D. (1996). The NCEP/NCAR 40-Year Reanalysis Project. Bulletin of the American Meteorological Society, 77(3), 437–471.

Mahiny, A. S., & Turner, B. J. (2007). A comparison of four common atmospheric correction methods. Photogrammetric Engineering & Remote Sensing, 73(4), 361–368.

[Murphy, S. & Hård, J. Repositorio `gee-atmcorr-S2`](https://github.com/samsammurphy/gee-atmcorr-S2/tree/master)

Palà V. and Pons X. (1995). Incorporation of Relief in Polynomial Based Geometric Corrections. Photogrammetric Engineering and Remote Sensing, 61(7), 935–944.

Soenen, S. A., Peddle, D. R., & Coburn, C. A. (2005). SCS+C: A modified sun-canopy-sensor topographic correction in forested terrain. IEEE Transactions on Geoscience and Remote Sensing, 43(9), 2148–2159. https://doi.org/10.1109/TGRS.2005.852480

Thuillier, G., Hersé, M., Labs, D., Foujols, T., Peetermans, W., Gillotay, D., Simon, P., & Mandel, H. (2003). The solar spectral irradiance from 200 to 2400 nm as measured by the SOLSPEC spectrometer from the ATLAS and EURECA missions. Solar Physics, 214, 1–22.

Vermote, E. F., Tanré, D., Deuze, J. L., Herman, M., & Morcette, J.-J. (1997). Second simulation of the satellite signal in the solar spectrum, 6S: An overview. IEEE Transactions on Geoscience and Remote Sensing, 35(3), 675–686.

Wilson, R. T. (2013). Py6S: A Python interface to the 6S radiative transfer model. Computers & Geosciences, 51, 166–171.
