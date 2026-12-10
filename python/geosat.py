"""Find GEOSAT images, apply the corrections, save and log."""

import logging
import os
from contextlib import contextmanager
from pathlib import Path
from typing import Callable, NamedTuple

import numpy as np
from osgeo import gdal  # type: ignore

import correction
from dim import read_scene

gdal.UseExceptions()

logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)

LOG_NAME = 'atm_correction.log'
LOG_FORMAT = logging.Formatter('%(asctime)s - %(message)s',
                               datefmt='%Y-%m-%d %H:%M:%S')


class Geosat:
    """Handle GEOSAT image correction process.

    Parameters
    ----------
    folder_path : str
        Folder of the GEOSAT product, with the MS4 and PAN images and
        their .dim files.

    Attributes
    ----------
    folder : str
        Absolute path of the folder, without a trailing separator.
    log_path : str
        Path of the log file inside the folder.
    img_names : list of str
        File names of the original images (MS4 and PAN).
    scenes : list of dim.Scene
        Metadata of each image, in the order of `img_names`.

    Raises
    ------
    ValueError
        If the folder or any expected file does not exist.
    """

    def __init__(self, folder_path):
        # Handle GEOSAT image folder. An absolute path without a trailing
        # separator, so that the image names can be built from it.
        self.folder = os.path.abspath(folder_path)
        self.test_path(self.folder)
        # The atmospheric correction's metadata will be written in it
        self.log_path = os.path.join(self.folder, LOG_NAME)

        # Get images names inside the folder
        self.img_names = self.get_original_images()
        # Read the .dim metadata of each image, once
        self.scenes = [read_scene(self.get_dim(img))
                       for img in self.img_names]

    def test_path(self, path: str):
        """Check if a path exists.

        Parameters
        ----------
        path : str
            Path to check.

        Returns
        -------
        bool
            True if the path exists.

        Raises
        ------
        ValueError
            If the path does not exist.
        """
        if os.path.exists(path):
            return True
        else:
            raise ValueError(f'{path} does not exist.')

    def get_original_images(self):
        """Return the original GEOSAT image names inside the root folder.

        Folder name:
        ``DE2_PM4_L1C_000000_20210629T102606_20210629T102608_DE2_38083_838B``

        Images names:
        ``DE2_[MS4|PAN]_L1C_000000_20210629T102606_20210629T102608_DE2_38083_838B``

        Returns
        -------
        list of str
            File names of the MS4 and PAN images, in this order.

        Raises
        ------
        ValueError
            If any of the images does not exist.
        """
        # Add extension
        mul_img = os.path.basename(self.folder).replace('PM4', 'MS4') + '.tif'
        pan_img = os.path.basename(self.folder).replace('PM4', 'PAN') + '.tif'

        # Test if images exist
        self.test_path(os.path.join(self.folder, mul_img))
        self.test_path(os.path.join(self.folder, pan_img))

        return [mul_img, pan_img]

    def get_dim(self, img_path: str):
        """Retrieve the .dim file with the metadata of an image.

        Parameters
        ----------
        img_path : str
            Image file name, such as the ones in `img_names`.

        Returns
        -------
        str
            Path to the .dim file.

        Raises
        ------
        ValueError
            If the .dim file does not exist.
        """
        dim_name = os.path.splitext(img_path)[0] + '.dim'
        dim_path = os.path.join(self.folder, dim_name)
        if self.test_path(dim_path):
            return dim_path

    @contextmanager
    def log_to_file(self):
        """Send the log messages to this folder's log file, then close it.

        Yields
        ------
        None
            Context manager; the log file is attached while it is open.
        """
        handler = logging.FileHandler(self.log_path, delay=True)
        handler.setFormatter(LOG_FORMAT)
        logger.addHandler(handler)
        try:
            yield
        finally:
            logger.removeHandler(handler)
            handler.close()

    def get_dark_dn(self, img_path, percentile=correction.DARK_PERCENTILE):
        """Return the dark object DN of each band.

        The DN below which `percentile` % of the valid pixels fall. No-data
        and DN 0 (empty borders) are left out, so they never become the
        dark object. A low percentile instead of the minimum keeps a few
        noisy pixels from setting it.

        Uses one exact GDAL histogram per band, with a bin for each DN, so
        the image is never loaded whole into memory.

        Parameters
        ----------
        img_path : str
            Path to the original (DN) image.
        percentile : float, optional
            Share of the valid pixels darker than the dark object, in
            percent.

        Returns
        -------
        dict of int to int
            Dark object DN, by band index.

        Raises
        ------
        ValueError
            If a band is not of an integer type or has no valid pixels.
        """
        dark_dn = {}
        with gdal.Open(img_path) as src:
            for index in range(1, src.RasterCount + 1):
                band = src.GetRasterBand(index)
                if band.DataType not in INTEGER_TYPES:
                    raise ValueError(
                        f'band {index}: digital numbers must be integers, '
                        f'not {gdal.GetDataTypeName(band.DataType)}.')
                # Exact maximum, skipping no-data
                top = int(band.ComputeRasterMinMax(False)[1])
                if top < 1:
                    raise ValueError(f'band {index} has no valid pixels.')
                # Bins centred on DN 1, 2, ... top
                counts = np.array(band.GetHistogram(
                    min=0.5, max=top + 0.5, buckets=top,
                    include_out_of_range=0, approx_ok=0))
                cumulative = np.cumsum(counts)
                target = cumulative[-1] * percentile / 100
                dark_dn[index] = int(np.searchsorted(cumulative, target)) + 1
        return dark_dn

    def get_coefficients(self, method, scene, **args):
        """Return the (band index, slope, offset) of each band; log them.

        The slope and offset apply to the DN image.

        Parameters
        ----------
        method : Method
            One of the values of `CORRECTIONS`.
        scene : dim.Scene
            Scene of the image, from its .dim file.
        **args
            Custom arguments to include inside the method's function.

        Returns
        -------
        list of tuple
            One ``(band index, slope, offset)`` per band.
        """
        coefficients = []
        for band in scene.bands.values():
            slope, offset, logs = method.function(band, scene, **args)
            if method.from_radiance:
                slope, offset = correction.from_dn(band, slope, offset)
                logs += [f'[slope from DN] {slope}',
                         f'[offset from DN] {offset}']
            for line in logs:
                logger.info(line)
            coefficients.append((band.index, slope, offset))
        return coefficients

    def write_corrected(self, img_path, out_path, coefficients,
                        descriptions=None):
        """Write the corrected image as Float32.

        If writing fails, the incomplete output is deleted, so that the
        next run does not take it for a finished image.

        Parameters
        ----------
        img_path : str
            Image to correct.
        out_path : str
            Output GeoTIFF.
        coefficients : list of tuple
            One ``(input band index, slope, offset)`` per output band.
        descriptions : list of str or None, optional
            Description of each output band (e.g. ``NIR``, ``RED``), in
            the order of `coefficients`.
        """
        try:
            apply_linear(img_path, out_path, coefficients, OUTPUT_TYPE,
                         descriptions)
        except Exception:
            if os.path.exists(out_path):
                os.remove(out_path)
            raise

    def atm_corr(self, atm_key: str, **args):
        """Perform the atmospheric correction.

        Look up the correction in CORRECTIONS, get the slope and offset of
        each band and write the corrected image. An image whose output
        already exists is skipped; an image that fails is reported, and
        the next image is still corrected.

        Parameters
        ----------
        atm_key : str
            Correction type, one of `CORRECTIONS`.
        **args
            Custom arguments. Currently only `gee_id`.

        Returns
        -------
        bool
            True if no image failed.

        Raises
        ------
        ValueError
            If `atm_key` is not a known correction.
        """
        if atm_key not in CORRECTIONS:
            raise ValueError(f'Unknown correction "{atm_key}". Use one of: '
                             f'{", ".join(CORRECTIONS)}.')
        with self.log_to_file():
            return self._atm_corr(atm_key, **args)

    def _atm_corr(self, atm_key: str, **args):
        """Correct each image; see `atm_corr`.

        Parameters
        ----------
        atm_key : str
            Correction type, one of `CORRECTIONS`.
        **args
            Custom arguments. Currently only `gee_id`.

        Returns
        -------
        bool
            True if no image failed.
        """
        method = CORRECTIONS[atm_key]
        # 6S inputs of every image, fetched once on first use
        atmos = None
        all_ok = True

        for i, (img, scene) in enumerate(zip(self.img_names, self.scenes)):

            # Construct the image path
            img_path = os.path.join(self.folder, img)

            logger.info(f'Init the correction of {img}')

            try:
                # Skip an image whose output already exists
                source = Path(img_path)
                img_output = str(source.with_stem(f'{source.stem}_{atm_key}'))
                if os.path.exists(img_output):
                    report(f'{os.path.basename(img_output)} already exists. '
                           'Skip this image.', logging.WARNING)
                    continue

                # Only some corrections need more than the band and scene.
                # One Earth Engine request covers all the images in the
                # folder.
                options = {}
                if atm_key == '6S':
                    if atmos is None:
                        atmos = correction.six_s_inputs(self.scenes,
                                                        args.get('gee_id'))
                    options = dict(is_pan='_PAN_' in img,
                                   atmos=atmos[i])
                elif atm_key in ('DOS', 'COST'):
                    # Dark object of the original (DN) image
                    options = dict(dark_dn=self.get_dark_dn(img_path))

                coefficients = self.get_coefficients(method, scene,
                                                     **options)
                # Band names from the .dim file (NIR, RED, ...)
                descriptions = [scene.bands[index].description
                                for index, _, _ in coefficients]
                self.write_corrected(img_path, img_output, coefficients,
                                     descriptions)
            except (ValueError, RuntimeError, OSError) as error:
                # RuntimeError: GDAL errors
                all_ok = False
                report(f'{img}: {error}', logging.ERROR)

        return all_ok


def report(message, level=logging.INFO):
    """Write a message to the log file and print it.

    Parameters
    ----------
    message : str
        Message to write.
    level : int, optional
        Logging level of the message.
    """
    logger.log(level, message)
    print(message)


class Method(NamedTuple):
    """How to run one correction.

    Attributes
    ----------
    function : callable
        Returns ``(slope, offset, logs)`` for one band.
    from_radiance : bool
        True if the slope and offset apply to radiance, not DN.
    """

    function: Callable
    from_radiance: bool


CORRECTIONS = {
    'ARC': Method(correction.arc, False),
    'DOS': Method(correction.dos, True),
    'COST': Method(correction.cost, True),
    '6S': Method(correction.six_s, True),
}

# Every output is written as Float32, so radiance and reflectance keep
# their decimals.
OUTPUT_TYPE = 'Float32'

# Data types that hold digital numbers
INTEGER_TYPES = {gdal.GDT_Byte, gdal.GDT_UInt16, gdal.GDT_Int16,
                 gdal.GDT_UInt32, gdal.GDT_Int32}

# No-data value of the output, by data type (as gdal_calc chooses it)
DEFAULT_NODATA = {
    gdal.GDT_Byte: 255,
    gdal.GDT_UInt16: 65535,
    gdal.GDT_Int16: -32768,
    gdal.GDT_UInt32: 4294967293,
    gdal.GDT_Int32: -2147483647,
    gdal.GDT_Float32: 3.402823466e38,
    gdal.GDT_Float64: 1.7976931348623158e308,
}


def apply_linear(img_path, out_path, coefficients, data_type=None,
                 descriptions=None):
    """Write ``slope * pixels + offset`` for each band, block by block.

    A pixel that is no-data in any input band is no-data in every output
    band. GDAL rounds and clips the results to the output data type.
    Each output band gets its description from `descriptions`, or else
    keeps the one of its input band.

    Parameters
    ----------
    img_path : str
        Image to correct.
    out_path : str
        Output GeoTIFF.
    coefficients : list of tuple
        One ``(input band index, slope, offset)`` per output band.
    data_type : str, optional
        Output type name, such as ``'Float32'``. None keeps the input
        type.
    descriptions : list of str or None, optional
        Description of each output band, in the order of
        `coefficients`. A missing or None entry keeps the input band's.
    """
    with gdal.Open(img_path) as src:
        bands = [src.GetRasterBand(index) for index, _, _ in coefficients]
        out_type = (gdal.GetDataTypeByName(data_type) if data_type
                    else bands[0].DataType)
        out_nodata = DEFAULT_NODATA.get(out_type)

        driver = gdal.GetDriverByName('GTiff')
        with driver.Create(out_path, src.RasterXSize, src.RasterYSize,
                           len(bands), out_type,
                           ['COMPRESS=DEFLATE', 'PREDICTOR=2']) as out:
            out.SetGeoTransform(src.GetGeoTransform())
            out.SetProjection(src.GetProjection())
            out_bands = [out.GetRasterBand(i + 1) for i in range(len(bands))]
            if out_nodata is not None:
                for band in out_bands:
                    band.SetNoDataValue(out_nodata)

            # Band descriptions (NIR, RED, ...), else the input band's
            descriptions = list(descriptions or [])
            descriptions += [None] * (len(bands) - len(descriptions))
            for out_band, band, description in zip(out_bands, bands,
                                                   descriptions):
                description = description or band.GetDescription()
                if description:
                    out_band.SetDescription(description)

            block_x, block_y = bands[0].GetBlockSize()
            for y in range(0, src.RasterYSize, block_y):
                height = min(block_y, src.RasterYSize - y)
                for x in range(0, src.RasterXSize, block_x):
                    width = min(block_x, src.RasterXSize - x)
                    pixels = [band.ReadAsArray(x, y, width, height)
                              for band in bands]
                    # No-data in any input band
                    empty = np.zeros((height, width), dtype=bool)
                    for band, values in zip(bands, pixels):
                        nodata = band.GetNoDataValue()
                        if nodata is not None:
                            empty |= values == nodata

                    for out_band, values, (_, slope, offset) in zip(
                            out_bands, pixels, coefficients):
                        result = values * slope + offset
                        if out_nodata is not None:
                            result[empty] = out_nodata
                        out_band.WriteArray(result, x, y)
