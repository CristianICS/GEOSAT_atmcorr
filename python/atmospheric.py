"""Atmospheric water, ozone and aerosol from Earth Engine."""

import warnings
from datetime import datetime

import ee

# Last image of NCEP_RE/surface_wv: NCEP discontinued the dataset in
# March 2026 (deprecated in the Earth Engine catalog).
WATER_VAPOUR_END = datetime(2026, 3, 18)


class Atmospheric:
    """Atmospheric water vapour, ozone and AOT from GEE.

    Based on atmospheric.py, Sam Murphy (2016-10-26).

    `get_inputs()` requests all of them, for several scenes, at once.

    Examples
    --------
    >>> H2O = Atmospheric.water(geom, date)
    >>> O3 = Atmospheric.ozone(geom, date)
    >>> AOT = Atmospheric.aerosol(geom, date)
    >>> ALT = Atmospheric.altitude(geom)
    """

    @staticmethod
    def round_date(date, xhour):
        """Round a date to the closest `xhour` hours.

        Parameters
        ----------
        date : ee.Date
            Date to round.
        xhour : int
            Interval, in hours.

        Returns
        -------
        ee.Date
            The rounded date.
        """
        y = date.get('year')
        m = date.get('month')
        d = date.get('day')
        hour = date.get('hour')
        rounded_hour = hour.divide(xhour).round().multiply(xhour)
        return date.fromYMD(y, m, d).advance(rounded_hour, 'hour')

    @staticmethod
    def round_month(date):
        """Round a date to the closest start of a month.

        Parameters
        ----------
        date : ee.Date
            Date to round.

        Returns
        -------
        ee.Date
            The closest start of month.
        """
        # start of THIS month
        m1 = date.fromYMD(date.get('year'), date.get('month'), ee.Number(1))

        # start of NEXT month
        m2 = m1.advance(1, 'month')

        # difference from date
        d1 = ee.Number(date.difference(m1, 'day')).abs()
        d2 = ee.Number(date.difference(m2, 'day')).abs()

        # return closest start of month
        return ee.Date(ee.Algorithms.If(d2.gt(d1), m1, m2))

    @staticmethod
    def water(geom, date):
        """Water vapour column above the target at image acquisition.

        Source: Kalnay et al., 1996, The NCEP/NCAR 40-Year Reanalysis
        Project. Bull. Amer. Meteor. Soc., 77, 437-471.

        Parameters
        ----------
        geom : ee.Geometry
            Target geometry; its centroid is used.
        date : ee.Date
            Acquisition date and time.

        Returns
        -------
        ee.Number
            Water vapour column, in g/cm^2 (Py6S units).
        """

        # Point geometry required
        centroid = geom.centroid()

        # H2O datetime is in 6 hour intervals
        h2o_date = Atmospheric.round_date(date, 6)

        # filtered water collection
        water_ic = ee.ImageCollection('NCEP_RE/surface_wv').filterDate(
            h2o_date, h2o_date.advance(1, 'month'))

        # water image
        water_img = ee.Image(water_ic.first())

        # water_vapour at target
        water = water_img.reduceRegion(
            reducer=ee.Reducer.mean(), geometry=centroid).get('pr_wtr')

        # convert to Py6S units (Google = kg/m^2, Py6S = g/cm^2)
        water_py6s_units = ee.Number(water).divide(10)

        return water_py6s_units

    @staticmethod
    def ozone(geom, date):
        """Ozone column above the target.

        It comes from the merged TOMS/MERGED_V4 dataset or, where that has no
        data, from a fill value (the mean value for that latlon and
        day-of-year).

        Parameters
        ----------
        geom : ee.Geometry
            Target geometry; its centroid is used.
        date : ee.Date
            Acquisition date and time.

        Returns
        -------
        ee.Number
            Ozone column, in atm-cm (Py6S units).
        """

        # Point geometry required
        centroid = geom.centroid()

        def ozone_measurement(centroid, o3_date):

            # filtered ozone collection
            ozone_ic = ee.ImageCollection('TOMS/MERGED_V4').filterDate(
                o3_date, o3_date.advance(1, 'month'))

            # ozone image
            ozone_img = ee.Image(ozone_ic.first())

            # ozone value IF TOMS/OMI image exists ELSE use fill value
            ozone = ee.Algorithms.If(
                ozone_img,
                ozone_img.reduceRegion(
                    reducer=ee.Reducer.mean(), geometry=centroid
                ).get('ozone'),
                ozone_fill(centroid, o3_date))

            return ozone

        def ozone_fill(centroid, o3_date):
            """Get the ozone fill value (mean for that doy and latlon).

            You can see it compared to LEDAPS:
            https://code.earthengine.google.com/8e62a5a66e4920e701813e43c0ecb83e
            or as a video:
            https://www.youtube.com/watch?v=rgqwvMRVguI&feature=youtu.be

            Parameters
            ----------
            centroid : ee.Geometry
                Target point.
            o3_date : ee.Date
                Date rounded to 24 hours.

            Returns
            -------
            ee.Number
                Scalar fill value, in Dobson units.
            """

            # ozone fills (i.e. one band per doy)
            ozone_fills = ee.ImageCollection(
                'users/samsammurphy/public/ozone_fill').toList(366)

            # day of year index
            # (NB. index is one less than doy, so no need to +1)
            jan01 = ee.Date.fromYMD(o3_date.get('year'), 1, 1)
            doy_index = o3_date.difference(jan01, 'day').toInt()

            # day of year image
            fill_image = ee.Image(ozone_fills.get(doy_index))

            # return scalar fill value
            return fill_image.reduceRegion(
                reducer=ee.Reducer.mean(), geometry=centroid).get('ozone')

        # O3 datetime in 24 hour intervals
        o3_date = Atmospheric.round_date(date, 24)

        # TOMS temporal gap
        toms_gap = ee.DateRange('1994-11-01', '1996-08-01')

        # avoid TOMS gap entirely
        ozone = ee.Algorithms.If(
            toms_gap.contains(o3_date),
            ozone_fill(centroid, o3_date),
            ozone_measurement(centroid, o3_date))

        # fix other data gaps (e.g. spatial, missing images, etc..)
        ozone = ee.Algorithms.If(ozone, ozone, ozone_fill(centroid, o3_date))

        # convert to Py6S units
        # (i.e. Dobson units are milli-atm-cm )
        ozone_py6s_units = ee.Number(ozone).divide(1000)

        return ozone_py6s_units

    @staticmethod
    def aerosol(geom, date):
        """Aerosol Optical Thickness (AOT) at 550 nm.

        It comes from the monthly MODIS Aerosol Product or, where that has
        no data, from a fill value.

        Parameters
        ----------
        geom : ee.Geometry
            Target geometry; its centroid is used.
        date : ee.Date
            Acquisition date and time.

        Returns
        -------
        ee.Number
            AOT at 550 nm.
        """

        def aerosol_fill(date):
            """Return the MODIS AOT fill value for this month (no gaps).

            Parameters
            ----------
            date : ee.Date
                Acquisition date.

            Returns
            -------
            ee.Image
                Image with the band ``AOT_550``.
            """
            return ee.Image('users/samsammurphy/public/AOT_stack') \
                .select([ee.String('AOT_').cat(date.format('M'))]) \
                .rename(['AOT_550'])

        def aerosol_this_month(date):
            """Return the original MODIS AOT product for this month.

            It may have data gaps.

            Parameters
            ----------
            date : ee.Date
                Acquisition date.

            Returns
            -------
            ee.Image
                Image with the band ``AOT_550``; the fill image if the
                month is missing.
            """
            # image for this month
            img = ee.Image(
                ee.ImageCollection('MODIS/061/MOD08_M3')
                .filterDate(Atmospheric.round_month(date))
                .first()
            )

            # fill missing month
            img = ee.Algorithms.If(
                img,
                # all good
                img
                .select(['Aerosol_Optical_Depth_Land_Mean_Mean_550'])
                .divide(1000)
                .rename(['AOT_550']),
                # missing month
                aerosol_fill(date))

            return img

        def get_aot(aot_band, geom):
            """Return the AOT scalar value for the target.

            Parameters
            ----------
            aot_band : ee.Image
                Image with the band ``AOT_550``.
            geom : ee.Geometry
                Target geometry; its centroid is used.

            Returns
            -------
            ee.Number
                Mean AOT at the centroid.
            """
            return ee.Image(aot_band).reduceRegion(
                reducer=ee.Reducer.mean(), geometry=geom.centroid()
            ).get('AOT_550')

        after_modis_start = date.difference(
            ee.Date('2000-03-01'), 'month').gt(0)

        aot_band = ee.Algorithms.If(
            after_modis_start, aerosol_this_month(date), aerosol_fill(date))

        aot = get_aot(aot_band, geom)

        # i.e. check reduce region worked (else force fill value)
        aot = ee.Algorithms.If(aot, aot, get_aot(aerosol_fill(date), geom))

        return aot

    @staticmethod
    def altitude(geom):
        """Return the mean SRTM elevation at the target.

        Parameters
        ----------
        geom : ee.Geometry
            Target geometry; its centroid is used.

        Returns
        -------
        ee.Number
            Elevation, in metres.
        """
        return ee.Image('CGIAR/SRTM90_V4').reduceRegion(
            reducer=ee.Reducer.mean(), geometry=geom.centroid()
        ).get('elevation')


def _scene_inputs(scene):
    """Build, without sending, the request for one scene's 6S inputs.

    Parameters
    ----------
    scene : dim.Scene
        Scene of the image, from its .dim file.

    Returns
    -------
    ee.Dictionary
        Keys ``h2o``, ``o3``, ``aot`` and ``alt``.
    """
    # Center point of the image footprint (EPSG:4326)
    geom = ee.Geometry.Rectangle(scene.bbox).centroid()
    # Acquisition time (UTC), with the hour: water vapour is 6-hourly
    date = ee.Date(scene.start_time.strftime('%Y-%m-%dT%H:%M:%S'))
    return ee.Dictionary({
        'h2o': Atmospheric.water(geom, date),
        'o3': Atmospheric.ozone(geom, date),
        'aot': Atmospheric.aerosol(geom, date),
        'alt': Atmospheric.altitude(geom),
    })


def get_inputs(scenes, gee_id):
    """Return the 6S inputs of each scene with a single Earth Engine request.

    Parameters
    ----------
    scenes : list of dim.Scene
        Scenes of the images, from their .dim files.
    gee_id : str
        Google Cloud project ID linked to the Earth Engine account.

    Returns
    -------
    list of dict
        One dict per scene, in the same order, with the keys ``'h2o'``
        (g/cm^2), ``'o3'`` (atm-cm), ``'aot'`` (at 550 nm) and ``'alt'``
        (metres).

    Raises
    ------
    ValueError
        If a scene was acquired after the last water vapour image
        (`WATER_VAPOUR_END`).
    """
    # Stop before any request: NCEP_RE/surface_wv has no data after this
    too_late = [scene.start_time for scene in scenes
                if scene.start_time.replace(tzinfo=None) > WATER_VAPOUR_END]
    if too_late:
        raise ValueError(
            'No water vapour data for images acquired after '
            f'{WATER_VAPOUR_END:%Y-%m-%d}: the NCEP_RE/surface_wv dataset '
            'was discontinued in March 2026. Acquisition time(s): '
            + ', '.join(f'{t:%Y-%m-%d %H:%M:%S}' for t in too_late))

    ee.Initialize(project=gee_id)
    with warnings.catch_warnings():
        # Hide the Earth Engine notice that NCEP_RE/surface_wv is deprecated
        warnings.filterwarnings(
            'ignore', message=r'(?s).*NCEP_RE/surface_wv',
            category=DeprecationWarning)
        return ee.List([_scene_inputs(scene) for scene in scenes]).getInfo()
