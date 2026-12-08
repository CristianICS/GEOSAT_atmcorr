---
author: Cristian Iranzo
address: Universidad de Zaragoza
---
[![DOI](https://zenodo.org/badge/github/852767833.svg)](https://doi.org/10.5281/zenodo.13694180)

# GEOSAT atmospheric correction tool

> Unofficial tool, not affiliated with or endorsed by GEOSAT.

Apply atmospheric corrections to GEOSAT images. Developed for GEOSAT-2 images with the following characteristics:

- PM4 or *Bundle*: panchromatic image, and the four bands of the multispectral image.
- Processing level L1C (Ortho): Calibrated and radiometrically corrected scaled ToA radiance, orthorectified and resampled.

| Image | Band index | Band  | Min $\lambda$ (nm) | Max $\lambda$ (nm) | GSD (m) |
| ----- | ---------- | ----- | ------------------ | ------------------ | ------- |
| PAN   | 1          | PAN   | 560                | 900                | 0.75    |
| MS4   | 1          | NIR   | 770                | 892                | 3       |
| MS4   | 2          | RED   | 640                | 697                | 3       |
| MS4   | 3          | GREEN | 532                | 599                | 3       |
| MS4   | 4          | BLUE  | 466                | 525                | 3       |

The band index is the band's position in the image file (GEOSAT-2 Imagery User Guide). The corrected images keep the same band order.

The directory containing the image(s) **must maintain the original structure** and names of the `tif` and `dim` files:

```text
DE2_PM4_L1C_000000_20210629T102606_20210629T102608_DE2_38083_838B
|_ DE2_MS4*.dim
|_ DE2_MS4*.tif
|_ DE2_PAN*.dim
|_ DE2_PAN*.tif
```

## Installation

First, download the current repository with this line using [git](https://git-scm.com/about):

```bash
git clone https://github.com/CristianICS/geosat-atmospheric-correction.git
```

Alternatively, it can be downloaded from the GitHub repo with the *Download ZIP* option inside the `Code <>` button.

After downloading the repository, which contains the required code, it is recommended to create a virtual environment. The code was tested using a [conda](https://docs.conda.io/projects/conda/en/stable/user-guide/getting-started.html) environment, installed with [miniforge](https://github.com/conda-forge/miniforge) using the following line:

```bash
conda env create -f environment.yml -y
```

> You must be inside the repository folder after running the above line.

The environment must be activated before using the following programs:

```bash
conda activate geosat_atmcorr
```

## Unzipping files

The GEOSAT images are downloaded in zip folders. To unzip them and match the required structure automatically, execute the following program:

```bash
python ./python/unzip.py --zip DE2_PM4_L1C_....zip
```

If several GEOSAT compressed images are inside one folder, use:

```bash
python ./python/unzip.py --folder PATH --remove-zip
```

Each `NAME.zip` is extracted to a `NAME/` folder next to it. A zip whose folder already exists is skipped. If an extraction fails, no partial folder is left behind, so the next run tries that zip again. `--zip` and `--folder` can't be used together.

The exit code is 0 if every zip was extracted or skipped, and 1 otherwise.

After this command ends, the correction can be applied to the uncompressed files.

## Apply the correction

The program `python/geosat_atmcorrection.py` is used to perform the correction. It has the following options:

- `path`

  An image folder, or a folder containing several image folders. Image folders are recognised by `_PM4_` in their name; other files and folders in a parent folder are ignored.

- `--atm-key`

  Atmospheric correction method. Choose from `ARC`, `DOS`, `COST` and `6S`. Every method reads the original DN image directly, so you don't need to run `ARC` first: `DOS`, `COST` and `6S` apply it on the fly.

  - `DOS` and `COST`: the dark object is the DN at the 0.1th percentile of the valid pixels of each band (no-data and DN 0 are left out). The bands must be integers.
  - `6S`: water vapour comes from NCEP (Kalnay et al., 1996), ozone from TOMS/OMI, aerosol optical thickness from MODIS and the target altitude from SRTM, all through Earth Engine. A continental aerosol model is used. Earth Engine and Py6S are only imported when `6S` is used.

- `--geecloud-id`

  If the `6S` correction is applied, this command should be used to include the Google Cloud project ID for executing GEE API functions.

  *Note*: You must previously run the `earthengine authenticate` command in the console and sign in with the Google account associated with the project ID.

To correct a single image folder:

```bash
python ./python/geosat_atmcorrection.py PATH/DE2_PM4_L1C_... --atm-key DOS
```

To correct every image folder inside a folder with 6S, using the ID of a Google Cloud project registered for Earth Engine:

```bash
python ./python/geosat_atmcorrection.py PATH --atm-key 6S --geecloud-id ID
```

*Note*: The Google Cloud project ID can be found in the [Google Cloud Console](https://console.cloud.google.com/?hl=en).

## Outputs

Each corrected image is written next to its input as `<image>_<KEY>.tif` (for example, `DE2_MS4_..._DOS.tif`), as Float32 with DEFLATE compression. A pixel that is no-data in any input band is no-data in every output band. If an output already exists, that image is skipped.

The values applied to each band are written to `atm_correction.log` in each image folder. Each run adds to the end of the log.

The exit code is 0 if every image was corrected or skipped, and 1 otherwise.

## Pending Tasks

- Functionality to execute 6S with parameters extracted from ground weather stations (without the need for Earth Engine API).

## References

Chavez, P. S. & others. (1996). Image-based atmospheric corrections-revisited and improved. Photogrammetric Engineering and Remote Sensing, 62(9), 1025–1035.

Fernández, C., de Castro, C., Garcı́a, L., Calleja, M. E., Niño, R., Fraile, S., & Sousa, R. (2023). Evaluación del impacto de la superresolución sobre imágenes multiespectrales GEOSAT-2. Revista de Teledetección, 61, 83–96.

Fernández, C., De Castro, C., Calleja, M. E., Sousa, R., Niño, R., García, L., Fraile, S., & Molina, I. (2023). GEOSAT 2 Atmospherically Corrected Images: Algorithm Validation. ECRS 2023, 64. <https://doi.org/10.3390/ECRS2023-16296>

GEOSAT. GEOSAT-2 Imagery User Guide. <https://earth.esa.int/eogateway/missions/geosat-2>

Kalnay, E., Kanamitsu, M., Kistler, R., Collins, W., Deaven, D., Gandin, L., Iredell, M., Saha, S., White, G., Woollen, J., Zhu, Y., Chelliah, M., Ebisuzaki, W., Higgins, W., Janowiak, J., Mo, K. C., Ropelewski, C., Wang, J., Leetmaa, A., Reynolds, R., Jenne, R., & Joseph, D. (1996). The NCEP/NCAR 40-Year Reanalysis Project. Bulletin of the American Meteorological Society, 77(3), 437–471.

Mahiny, A. S., & Turner, B. J. (2007). A comparison of four common atmospheric correction methods. Photogrammetric Engineering & Remote Sensing, 73(4), 361–368.

[Murphy, S. & Hård, J. `gee-atmcorr-S2` repository](https://github.com/samsammurphy/gee-atmcorr-S2/tree/master)

Palà V. and Pons X. (1995). Incorporation of Relief in Polynomial Based Geometric Corrections. Photogrammetric Engineering and Remote Sensing, 61(7), 935–944.

Soenen, S. A., Peddle, D. R., & Coburn, C. A. (2005). SCS+C: A modified sun-canopy-sensor topographic correction in forested terrain. IEEE Transactions on Geoscience and Remote Sensing, 43(9), 2148–2159. https://doi.org/10.1109/TGRS.2005.852480

Thuillier, G., Hersé, M., Labs, D., Foujols, T., Peetermans, W., Gillotay, D., Simon, P., & Mandel, H. (2003). The solar spectral irradiance from 200 to 2400 nm as measured by the SOLSPEC spectrometer from the ATLAS and EURECA missions. Solar Physics, 214, 1–22.

Vermote, E. F., Tanré, D., Deuze, J. L., Herman, M., & Morcette, J.-J. (1997). Second simulation of the satellite signal in the solar spectrum, 6S: An overview. IEEE Transactions on Geoscience and Remote Sensing, 35(3), 675–686.

Wilson, R. T. (2013). Py6S: A Python interface to the 6S radiative transfer model. Computers & Geosciences, 51, 166–171.
