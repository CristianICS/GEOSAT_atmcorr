"""Build a synthetic GEOSAT-like sample for the tests.

The real scene cannot be published, so this script invents one with the
same structure as a GEOSAT-2 product. It writes into ``tests/data``:

* a scene folder with a 4-band multispectral (MS) image, a panchromatic
  (PAN) image 4 times finer, and their ``.dim`` metadata;
* ``atmosphere.json``, made-up 6S inputs;
* ``expected/``, the outputs of the code in ``python/`` (ARC, DOS, COST
  and 6S) for this scene, with Earth Engine replaced by
  ``atmosphere.json``;
* ``README.md``, which describes the sample.

Notes
-----
Nothing comes from a real product: pixels, location, date, calibration
and angles are invented. The pixels follow a fixed random seed, so the
same GDAL and NumPy versions give the same files.

Examples
--------
Build the sample and the reference outputs::

    python tests/make_synthetic_sample.py

Build the sample without the reference outputs::

    python tests/make_synthetic_sample.py --no-references
"""

import argparse
import importlib
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
from osgeo import gdal, osr

gdal.UseExceptions()

TESTS_DIR = Path(__file__).resolve().parent
CODE_DIR = TESTS_DIR.parent / 'python'
DEFAULT_OUTPUT = TESTS_DIR / 'data'
SCENE_NAME = ('DE2_PM4_L1C_000000_20200615T103000_20200615T103003_'
              'DE2_00000_TEST')
SEED = 20200615

# Grid: ETRS89 / UTM zone 30N, a made-up place in central Spain.
EPSG = 25830
ORIGIN = (440000.0, 4480000.0)  # Top-left corner (x, y), in metres.
MS_SIZE = 128  # Pixels per side; PAN has MS_SIZE * PAN_SCALE.
MS_PIXEL = 3.0  # Metres.
PAN_SCALE = 4  # PAN pixels per MS pixel, along each side.

# Scene metadata, shared by both images.
SCENE = {
    'start': '2020-06-15T10:30:00',
    'stop': '2020-06-15T10:30:03',
    'sun_elevation': 65.0,
    'sun_azimuth': 135.0,
    'viewing_angle': 10.0,
    'satellite_azimuth': 100.0,
    'earth_sun_distance': 1.0160,
}

# Band index: (name, gain, ESUN). Bias is -gain, so DN 1 gives 0.
MS_BANDS = {
    1: ('NIR', 0.0075, 1050.0),
    2: ('RED', 0.0120, 1550.0),
    3: ('GREEN', 0.0135, 1800.0),
    4: ('BLUE', 0.0150, 1950.0),
}
PAN_BANDS = {1: ('PAN', 0.0115, 1400.0)}
# Weight of each MS band (NIR, RED, GREEN, BLUE) in the PAN band.
PAN_WEIGHTS = np.array([0.40, 0.35, 0.25, 0.0])

# Land cover: top-of-atmosphere reflectance per MS band (NIR, RED, GREEN,
# BLUE), haze included. They become digital numbers through ESUN, the sun
# geometry and the gain (see `digital_spectra`), as in a real sensor. As
# in real GEOSAT-2 scenes, the brightest DN is NIR (vegetation), but once
# ESUN is accounted for the brightest radiance is GREEN (urban roofs):
# NIR receives much less solar irradiance.
SPECTRA = {
    'water': (0.035, 0.030, 0.050, 0.080),
    'vegetation': (0.320, 0.050, 0.085, 0.075),
    'soil': (0.260, 0.190, 0.160, 0.130),
    'urban': (0.250, 0.260, 0.270, 0.230),
}

ATMOSPHERE = {
    'water': 2.0,
    'ozone': 0.3,
    'aerosol': 0.15,
    'altitude_km': 0.65,
}

NODATA = 0
LOG_NAME = 'atm_correction.log'

# Corrections run for expected/, in this order.
REFERENCE_KEYS = ('ARC', 'DOS', 'COST', '6S')
# Every correction the code knows; output names end with _<key>.tif.
OUTPUT_KEYS = ('ARC', 'DOS', 'COST', '6S')


# Pixels helpers

def land_cover(size):
    """Return a `size` x `size` map of land-cover names.

    Fields on a 6 x 6 grid, with a town, a river and a lake on top.
    The shapes are defined on the unit square, so any grid size gives the
    same picture.

    Parameters
    ----------
    size : int
        Pixels per side.

    Returns
    -------
    numpy.ndarray
        Array of names (keys of `SPECTRA`), shape ``(size, size)``.
    """
    v, u = (np.mgrid[0:size, 0:size] + 0.5) / size  # Row, column.
    names = np.array(list(SPECTRA))
    column, row = np.floor(u * 6), np.floor(v * 6)
    field = (column * 7 + row * 5 + column * row) % 3
    cover = np.where(field == 0, 'soil', 'vegetation').astype(names.dtype)
    cover[(u - 0.7) ** 2 + (v - 0.3) ** 2 < 0.12 ** 2] = 'urban'
    river = 0.2 + 0.6 * u + 0.05 * np.sin(8 * u)
    cover[np.abs(v - river) < 0.025] = 'water'
    cover[((u - 0.25) / 0.12) ** 2 + ((v - 0.75) / 0.07) ** 2 < 1] = 'water'
    return cover


def valid_mask(size):
    """Return a mask that is True where the image has data.

    The top-left and bottom-right corners are empty, as in the border of
    an orthorectified scene (about 6% of the pixels).

    Parameters
    ----------
    size : int
        Pixels per side.

    Returns
    -------
    numpy.ndarray
        Boolean array, shape ``(size, size)``.
    """
    v, u = (np.mgrid[0:size, 0:size] + 0.5) / size
    return (u + v > 0.25) & (u + v < 1.75)


def digital_spectra():
    """Return the digital numbers of each land cover in `SPECTRA`.

    Inverts the TOA reflectance and the ARC formulas:
    ``L = REF * ESUN * cos(zenith) / (pi * d**2)`` and
    ``DN = (L - BIAS) / GAIN``, with ``BIAS = -GAIN``.

    Returns
    -------
    dict of str to numpy.ndarray
        Land cover -> DN per MS band (NIR, RED, GREEN, BLUE), as floats.
    """
    zenith = np.radians(90 - SCENE['sun_elevation'])
    distance = SCENE['earth_sun_distance']
    scale = np.cos(zenith) / (np.pi * distance ** 2)
    gain = np.array([band[1] for band in MS_BANDS.values()])
    esun = np.array([band[2] for band in MS_BANDS.values()])
    return {name: np.array(reflectance) * esun * scale / gain + 1
            for name, reflectance in SPECTRA.items()}


def radiance_fields(rng):
    """Return the MS image and the PAN image as digital numbers.

    Both come from the same land cover on the PAN grid. MS is the mean of
    each 4 x 4 PAN block, so the two images agree.

    Parameters
    ----------
    rng : numpy.random.Generator
        Random generator for the noise.

    Returns
    -------
    ms : numpy.ndarray
        MS digital numbers (UInt16), shape ``(4, MS_SIZE, MS_SIZE)``.
    pan : numpy.ndarray
        PAN digital numbers (UInt16), shape
        ``(1, MS_SIZE * PAN_SCALE, MS_SIZE * PAN_SCALE)``.
    """
    size = MS_SIZE * PAN_SCALE
    cover = land_cover(size)
    v, u = (np.mgrid[0:size, 0:size] + 0.5) / size
    # Slow brightness changes, so classes are not flat.
    shading = 1 + 0.08 * np.sin(5 * u + 1) * np.cos(4 * v)

    fine = np.zeros((len(PAN_WEIGHTS), size, size))
    for name, spectrum in digital_spectra().items():
        fine[:, cover == name] = spectrum[:, None]
    fine *= shading * (1 + 0.02 * rng.standard_normal((size, size)))

    blocks = fine.reshape(len(PAN_WEIGHTS), MS_SIZE, PAN_SCALE,
                          MS_SIZE, PAN_SCALE)
    ms = blocks.mean(axis=(2, 4))
    ms *= 1 + 0.005 * rng.standard_normal(ms.shape)
    pan = (PAN_WEIGHTS[:, None, None] * fine).sum(axis=0)
    pan *= 1 + 0.01 * rng.standard_normal(pan.shape)

    ms_valid = valid_mask(MS_SIZE)
    pan_valid = np.kron(ms_valid, np.ones((PAN_SCALE, PAN_SCALE), bool))
    return to_digital(ms, ms_valid), to_digital(pan[None], pan_valid)


def to_digital(values, valid):
    """Round to UInt16, keeping valid pixels away from no-data.

    Parameters
    ----------
    values : numpy.ndarray
        Values per band, shape ``(bands, rows, columns)``.
    valid : numpy.ndarray
        Boolean mask of the valid pixels, shape ``(rows, columns)``.

    Returns
    -------
    numpy.ndarray
        UInt16 digital numbers, with `NODATA` outside `valid`.
    """
    digital = np.clip(np.rint(values), 1, 65534).astype(np.uint16)
    digital[:, ~valid] = NODATA
    return digital


def write_raster(path, pixels, pixel_size):
    """Write a (bands, rows, columns) array as a compressed GeoTIFF.

    Parameters
    ----------
    path : pathlib.Path
        Output file.
    pixels : numpy.ndarray
        UInt16 digital numbers, shape ``(bands, rows, columns)``.
    pixel_size : float
        Pixel size, in metres.
    """
    bands, rows, cols = pixels.shape
    options = ['COMPRESS=DEFLATE', 'PREDICTOR=2']
    driver = gdal.GetDriverByName('GTiff')
    dataset = driver.Create(str(path), cols, rows, bands, gdal.GDT_UInt16,
                            options=options)
    dataset.SetGeoTransform(
        (ORIGIN[0], pixel_size, 0.0, ORIGIN[1], 0.0, -pixel_size))
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(EPSG)
    dataset.SetProjection(srs.ExportToWkt())
    for index in range(bands):
        band = dataset.GetRasterBand(index + 1)
        band.SetNoDataValue(NODATA)
        band.WriteArray(pixels[index])
    dataset.Close()


# Metadata helpers

def frame_corners(rows, cols, pixel_size):
    """Return the NW, NE, SE and SW corners of the image.

    Parameters
    ----------
    rows : int
        Number of rows.
    cols : int
        Number of columns.
    pixel_size : float
        Pixel size, in metres.

    Returns
    -------
    list of tuple
        Four ``(x, y, lon, lat)`` tuples: projected and WGS84
        coordinates.
    """
    west, north = ORIGIN
    east = west + cols * pixel_size
    south = north - rows * pixel_size
    source = osr.SpatialReference()
    source.ImportFromEPSG(EPSG)
    target = osr.SpatialReference()
    target.ImportFromEPSG(4326)
    target.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    transform = osr.CoordinateTransformation(source, target)
    corners = []
    for x, y in ((west, north), (east, north), (east, south), (west, south)):
        lon, lat, _ = transform.TransformPoint(x, y)
        corners.append((x, y, lon, lat))
    return corners


def dim_document(name, pixels, bands, pixel_size):
    """Return the ``.dim`` document of an image.

    It holds every tag the code reads, plus the size, corners and band
    statistics (over valid pixels) of a real product.

    Parameters
    ----------
    name : str
        Dataset name, the stem of the image file.
    pixels : numpy.ndarray
        Digital numbers, shape ``(bands, rows, columns)``.
    bands : dict
        Band index -> ``(name, gain, ESUN)``.
    pixel_size : float
        Pixel size, in metres.

    Returns
    -------
    str
        The XML text.
    """
    _, rows, cols = pixels.shape
    spectral = ''.join(f"""
\t\t<Spectral_Band_Info>
\t\t\t<BAND_INDEX>{index}</BAND_INDEX>
\t\t\t<BAND_DESCRIPTION>{band}</BAND_DESCRIPTION>
\t\t\t<PHYSICAL_GAIN>{gain:.4f}</PHYSICAL_GAIN>
\t\t\t<PHYSICAL_BIAS>{-gain:.4f}</PHYSICAL_BIAS>
\t\t\t<PHYSICAL_UNIT>N/A</PHYSICAL_UNIT>
\t\t\t<ESUN>{esun:.1f}</ESUN>
\t\t</Spectral_Band_Info>""" for index, (band, gain, esun) in bands.items())
    valid = [band[band != NODATA].astype(float) for band in pixels]
    statistics = ''.join(f"""
\t\t<Band_Statistics>
\t\t\t<BAND_INDEX>{index}</BAND_INDEX>
\t\t\t<STX_STDV>{values.std():.2f}</STX_STDV>
\t\t\t<STX_MEAN>{values.mean():.2f}</STX_MEAN>
\t\t\t<STX_MIN>{values.min():.1f}</STX_MIN>
\t\t\t<STX_MAX>{values.max():.1f}</STX_MAX>
\t\t</Band_Statistics>""" for index, values in zip(bands, valid))
    vertex = ''.join(f"""
\t\t<Vertex>
\t\t\t<FRAME_X unit="M">{x:.1f}</FRAME_X>
\t\t\t<FRAME_Y unit="M">{y:.1f}</FRAME_Y>
\t\t\t<FRAME_LON unit="DEG">{lon:.16f}</FRAME_LON>
\t\t\t<FRAME_LAT unit="DEG">{lat:.16f}</FRAME_LAT>
\t\t</Vertex>""" for x, y, lon, lat in frame_corners(rows, cols, pixel_size))
    # Red, green and blue channels: PAN shows its only band in all three.
    display = [1, 1, 1] if len(bands) == 1 else [2, 3, 4]
    scene = SCENE
    distance = scene['earth_sun_distance']
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<Dimap_Document>
\t<Metadata_Id>
\t\t<METADATA_FORMAT version="1.1">DIMAP</METADATA_FORMAT>
\t\t<METADATA_PROFILE>SYNTHETIC</METADATA_PROFILE>
\t</Metadata_Id>
\t<Dataset_Id>
\t\t<DATASET_NAME>{name}</DATASET_NAME>
\t\t<COPYRIGHT>Synthetic test data, not a satellite product.</COPYRIGHT>
\t</Dataset_Id>
\t<Production>
\t\t<DATASET_PRODUCER_NAME>tests/make_synthetic_sample.py</DATASET_PRODUCER_NAME>
\t\t<PRODUCT_TYPE>L1C</PRODUCT_TYPE>
\t</Production>
\t<Dataset_Frame>{vertex}
\t</Dataset_Frame>
\t<Raster_Encoding>
\t\t<NBITS>16</NBITS>
\t\t<DATA_TYPE>SHORT</DATA_TYPE>
\t\t<BYTEORDER>I</BYTEORDER>
\t</Raster_Encoding>
\t<Data_Access>
\t\t<DATA_FILE_FORMAT>GEOTIFF</DATA_FILE_FORMAT>
\t\t<Data_File>
\t\t\t<DATA_FILE_PATH href="{name}.tif"/>
\t\t</Data_File>
\t</Data_Access>
\t<Raster_Dimensions>
\t\t<NCOLS>{cols}</NCOLS>
\t\t<NROWS>{rows}</NROWS>
\t\t<NBANDS>{len(bands)}</NBANDS>
\t</Raster_Dimensions>
\t<Image_Interpretation>{spectral}
\t</Image_Interpretation>
\t<Image_Display>
\t\t<Band_Display_Order>
\t\t\t<RED_CHANNEL>{display[0]}</RED_CHANNEL>
\t\t\t<GREEN_CHANNEL>{display[1]}</GREEN_CHANNEL>
\t\t\t<BLUE_CHANNEL>{display[2]}</BLUE_CHANNEL>
\t\t</Band_Display_Order>
\t\t<Special_Value>
\t\t\t<SPECIAL_VALUE_INDEX>{NODATA}</SPECIAL_VALUE_INDEX>
\t\t\t<SPECIAL_VALUE_TEXT>nodata</SPECIAL_VALUE_TEXT>
\t\t</Special_Value>{statistics}
\t</Image_Display>
\t<Dataset_Sources>
\t\t<Source_Information>
\t\t\t<Coordinate_Reference_System>
\t\t\t\t<GEO_TABLES>EPSG</GEO_TABLES>
\t\t\t\t<HORIZONTAL_CS_CODE>EPSG:{EPSG}</HORIZONTAL_CS_CODE>
\t\t\t</Coordinate_Reference_System>
\t\t\t<Scene_Source>
\t\t\t\t<MISSION>Synthetic</MISSION>
\t\t\t\t<IMAGING_DATE>{scene['start'][:10]}</IMAGING_DATE>
\t\t\t\t<START_TIME>{scene['start']}</START_TIME>
\t\t\t\t<STOP_TIME>{scene['stop']}</STOP_TIME>
\t\t\t\t<VIEWING_ANGLE unit="DEG">{scene['viewing_angle']}</VIEWING_ANGLE>
\t\t\t\t<SUN_ELEVATION unit="DEG">{scene['sun_elevation']}</SUN_ELEVATION>
\t\t\t\t<PIXEL_RESOLUTION_X unit="M">{pixel_size}</PIXEL_RESOLUTION_X>
\t\t\t\t<PIXEL_RESOLUTION_Y unit="M">{pixel_size}</PIXEL_RESOLUTION_Y>
\t\t\t\t<SUN_AZIMUTH unit="DEG">{scene['sun_azimuth']}</SUN_AZIMUTH>
\t\t\t\t<EARTH_SUN_DISTANCE unit="AU">{distance}</EARTH_SUN_DISTANCE>
\t\t\t</Scene_Source>
\t\t\t<Quality_Assessment>
\t\t\t\t<Quality_Parameter>
\t\t\t\t\t<QUALITY_PARAMETER_DESC>SATELLITE_AZIMUTH</QUALITY_PARAMETER_DESC>
\t\t\t\t\t<QUALITY_PARAMETER_VALUE>{scene['satellite_azimuth']}</QUALITY_PARAMETER_VALUE>
\t\t\t\t</Quality_Parameter>
\t\t\t</Quality_Assessment>
\t\t</Source_Information>
\t</Dataset_Sources>
</Dimap_Document>
"""


def write_dim(path, pixels, bands, pixel_size):
    """Write the ``.dim`` file of an image.

    Parameters
    ----------
    path : pathlib.Path
        Output ``.dim`` file; its stem is the dataset name.
    pixels : numpy.ndarray
        Digital numbers, shape ``(bands, rows, columns)``.
    bands : dict
        Band index -> ``(name, gain, ESUN)``.
    pixel_size : float
        Pixel size, in metres.
    """
    path.write_text(dim_document(path.stem, pixels, bands, pixel_size),
                    encoding='utf-8')


# Reference outputs

def earth_engine_value(value):
    """Stand in for an Earth Engine number.

    Parameters
    ----------
    value : float
        Value that `getInfo()` gives.

    Returns
    -------
    types.SimpleNamespace
        Object with a `getInfo` method.
    """
    return SimpleNamespace(getInfo=lambda: value)


def batch(items):
    """Stand in for `ee.List` of `ee.Dictionary`: resolve every value.

    `getInfo()` gives, for each dictionary, the `getInfo()` of each of
    its values, as Earth Engine does for a single batched request.

    Parameters
    ----------
    items : list of dict
        Dictionaries whose values have a `getInfo` method.

    Returns
    -------
    types.SimpleNamespace
        Object with a `getInfo` method.
    """
    return SimpleNamespace(getInfo=lambda: [
        {key: value.getInfo() for key, value in item.items()}
        for item in items])


def corrected_images(folder):
    """Return the corrected images in `folder`, such as ``*_6S.tif``.

    Parameters
    ----------
    folder : pathlib.Path
        Folder to search.

    Returns
    -------
    list of pathlib.Path
        Sorted paths of the corrected images.
    """
    return sorted(path for path in folder.glob('*.tif')
                  if path.stem.rsplit('_', 1)[-1] in OUTPUT_KEYS)


def run_code(scene_dir, work_dir, code_dir=CODE_DIR, atmosphere=ATMOSPHERE):
    """Run REFERENCE_KEYS on a copy of `scene_dir` in `work_dir`.

    The code writes next to its inputs, so it runs on a copy. Earth
    Engine is replaced by `atmosphere`, so no account or network is
    needed.

    Parameters
    ----------
    scene_dir : pathlib.Path
        Scene folder to copy.
    work_dir : pathlib.Path
        Folder where the copy is made.
    code_dir : pathlib.Path, optional
        Folder with the code to run.
    atmosphere : dict, optional
        6S inputs that replace Earth Engine: ``water``, ``ozone``,
        ``aerosol`` and ``altitude_km``.

    Returns
    -------
    pathlib.Path
        Folder of the copy, with the outputs and the log.

    Raises
    ------
    RuntimeError
        If a correction fails.
    """
    # conda keeps the 6S executable here; Py6S looks for it in PATH.
    conda_bin = Path(sys.prefix) / 'Library' / 'bin'
    os.environ['PATH'] = f"{conda_bin}{os.pathsep}{os.environ['PATH']}"

    # One request for several values: ee.List of ee.Dictionary
    earth_engine = mock.MagicMock()
    earth_engine.Dictionary = dict
    earth_engine.List = batch

    copy_dir = work_dir / scene_dir.name
    shutil.copytree(scene_dir, copy_dir)

    # Every "import ee", wherever it is, gets the stand-in. The code's
    # modules are imported inside, so they are forgotten afterwards.
    sys.path.insert(0, str(code_dir))
    try:
        with mock.patch.dict(sys.modules, {'ee': earth_engine}):
            geosat = importlib.import_module('geosat')
            atmospheric = importlib.import_module('atmospheric')
            with mock.patch.multiple(
                    atmospheric.Atmospheric,
                    water=lambda geom, date: earth_engine_value(
                        atmosphere['water']),
                    ozone=lambda geom, date: earth_engine_value(
                        atmosphere['ozone']),
                    aerosol=lambda geom, date: earth_engine_value(
                        atmosphere['aerosol']),
                    altitude=lambda geom: earth_engine_value(
                        atmosphere['altitude_km'] * 1000)):
                image = geosat.Geosat(str(copy_dir))
                for atm_key in REFERENCE_KEYS:
                    if not image.atm_corr(atm_key, gee_id=None):
                        raise RuntimeError(
                            f'{atm_key} failed; see {copy_dir / LOG_NAME}')
    finally:
        sys.path.remove(str(code_dir))
    return copy_dir


def write_references(scene_dir, expected_dir):
    """Replace `expected_dir` with the outputs and log of the code.

    Parameters
    ----------
    scene_dir : pathlib.Path
        Scene folder to correct.
    expected_dir : pathlib.Path
        Folder to replace with the reference outputs.
    """
    if expected_dir.exists():
        shutil.rmtree(expected_dir)
    expected_dir.mkdir()
    with tempfile.TemporaryDirectory() as temp:
        copy_dir = run_code(scene_dir, Path(temp))
        for output in corrected_images(copy_dir):
            shutil.copy2(output, expected_dir / output.name)
        shutil.copy2(copy_dir / LOG_NAME, expected_dir / LOG_NAME)


# Sample helpers

def build(output_dir, references=True):
    """Write the synthetic scene, 6S inputs, references and README.

    Parameters
    ----------
    output_dir : pathlib.Path
        Folder for the sample.
    references : bool, optional
        If True, run the current code to write ``expected/``.
    """
    scene_dir = output_dir / SCENE_NAME
    expected_dir = output_dir / 'expected'
    scene_dir.mkdir(parents=True, exist_ok=True)

    ms, pan = radiance_fields(np.random.default_rng(SEED))
    images = {
        'MS4': (ms, MS_PIXEL, MS_BANDS),
        'PAN': (pan, MS_PIXEL / PAN_SCALE, PAN_BANDS),
    }
    minimums = {}
    for kind, (pixels, pixel_size, bands) in images.items():
        stem = SCENE_NAME.replace('PM4', kind)
        image = scene_dir / f'{stem}.tif'
        write_raster(image, pixels, pixel_size)
        write_dim(scene_dir / f'{stem}.dim', pixels, bands, pixel_size)
        minimums[kind] = [int(band[band != NODATA].min()) for band in pixels]

    (output_dir / 'atmosphere.json').write_text(
        json.dumps(ATMOSPHERE, indent=4) + '\n')
    if references:
        write_references(scene_dir, expected_dir)
    (output_dir / 'README.md').write_text(readme(minimums), encoding='utf-8')


def readme(minimums):
    """Return the README text describing the sample.

    Parameters
    ----------
    minimums : dict of str to list of int
        Darkest valid DN of each band, by image kind (``MS4``, ``PAN``).

    Returns
    -------
    str
        The Markdown text.
    """
    sizes = '\n'.join(
        f'| {kind} | {size} × {size} | {pixel} m | {bands} |'
        for kind, size, pixel, bands in (
            ('MS4', MS_SIZE, MS_PIXEL, 'NIR, RED, GREEN, BLUE'),
            ('PAN', MS_SIZE * PAN_SCALE, MS_PIXEL / PAN_SCALE, 'PAN')))
    rows = '\n'.join(
        f'| {kind} | {index} | {value} |'
        for kind, values in minimums.items()
        for index, value in enumerate(values, start=1))
    return f"""# Synthetic test sample

A made-up scene, `{SCENE_NAME}`, written by
`tests/make_synthetic_sample.py`. Don't edit it by hand: run the script
again. It replaces a crop of a real scene, which can't be published.

Nothing here comes from a real product: the pixels, location, date,
calibration and angles are invented. The file names follow the real
naming pattern, because the code uses them to find the images.

| Image | Size (pixels) | Pixel | Bands |
|---|---|---|---|
{sizes}

- **Pixels:** UInt16 digital numbers, no-data 0. Fields of soil and
  vegetation, a town, a river and a lake, with mild noise. The top-left
  and bottom-right corners are empty, like the border of a real scene.
- **Spectra:** each land cover has a top-of-atmosphere reflectance per
  band, turned into DN with ESUN, the sun geometry and the gain. As in a
  real scene, NIR has the highest DN but GREEN the highest radiance.
- **Same ground area:** each MS pixel is the mean of its 4 × 4 PAN block
  (with weights for the PAN band), so the two images agree.
- **`.dim` files:** only the tags the code reads, plus the size, corners
  and band statistics.
- **`atmosphere.json`:** made-up 6S inputs (water, ozone, aerosol,
  altitude), used instead of Earth Engine.
- **`expected/`:** the outputs of the code in `python/` for ARC, DOS,
  COST and 6S, with Earth Engine replaced by `atmosphere.json`, and its
  log.

## Darkest pixel (for DOS and COST)

| Image | Band | Minimum |
|---|---|---|
{rows}
"""


def parse_args():
    """Read the command-line arguments.

    Returns
    -------
    argparse.Namespace
        The parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description='Write a synthetic GEOSAT-like test sample.')
    parser.add_argument(
        '-o', '--output', type=Path, default=DEFAULT_OUTPUT,
        help=f'folder for the sample (default: {DEFAULT_OUTPUT})')
    parser.add_argument(
        '--no-references', dest='references', action='store_false',
        help="don't run the current code to write expected/")
    return parser.parse_args()


def main():
    """Build the sample from the command-line arguments."""
    args = parse_args()
    build(args.output, args.references)


if __name__ == '__main__':
    main()
