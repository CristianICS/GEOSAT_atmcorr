"""Atmospheric water, ozone and aerosol from Earth Engine."""

import ee  # type: ignore


class Atmospheric:
    """
    atmospheric.py, Sam Murphy (2016-10-26)

    Atmospheric water vapour, ozone and AOT from GEE

    Usage
    H2O = Atmospheric.water(geom,date)
    O3 = Atmospheric.ozone(geom,date)
    AOT = Atmospheric.aerosol(geom,date)
    ALT = Atmospheric.altitude(geom)

    get_inputs() requests all of them, for several scenes, at once.
    """

    @staticmethod
    def round_date(date, xhour):
        """
        rounds a date of to the closest 'x' hours
        """
        y = date.get('year')
        m = date.get('month')
        d = date.get('day')
        hour = date.get('hour')
        rounded_hour = hour.divide(xhour).round().multiply(xhour)
        return date.fromYMD(y, m, d).advance(rounded_hour, 'hour')

    @staticmethod
    def round_month(date):
        """
        round date to closest month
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
        """
        Water vapour column above target at time of image aquisition.

        (Kalnay et al., 1996, The NCEP/NCAR 40-Year Reanalysis Project. Bull.
        Amer. Meteor. Soc., 77, 437-471)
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
        """
        returns ozone measurement from merged TOMS/OMI dataset

        OR

        uses our fill value (which is mean value for that latlon and
        day-of-year)

        """

        # Point geometry required
        centroid = geom.centroid()

        def ozone_measurement(centroid, o3_date):

            # filtered ozone collection
            ozone_ic = ee.ImageCollection('TOMS/MERGED').filterDate(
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
            """
            Gets our ozone fill value (i.e. mean value for that doy and
            latlon)

            you can see it
            1) compared to LEDAPS:
               https://code.earthengine.google.com/8e62a5a66e4920e701813e43c0ecb83e
            2) as a video:
               https://www.youtube.com/watch?v=rgqwvMRVguI&feature=youtu.be

            """

            # ozone fills (i.e. one band per doy)
            ozone_fills = ee.ImageCollection(
                'users/samsammurphy/public/ozone_fill').toList(366)

            # day of year index
            # (NB. index is one less than doy, so no need to +1)
            jan01 = ee.Date.fromYMD(o3_date.get('year'), 1, 1)
            doy_index = date.difference(jan01, 'day').toInt()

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
        """
        Aerosol Optical Thickness.

        try:
            MODIS Aerosol Product (monthly)
        except:
            fill value
        """

        def aerosol_fill(date):
            """
            MODIS AOT fill value for this month (i.e. no data gaps)
            """
            return ee.Image('users/samsammurphy/public/AOT_stack') \
                .select([ee.String('AOT_').cat(date.format('M'))]) \
                .rename(['AOT_550'])

        def aerosol_this_month(date):
            """
            MODIS AOT original data product for this month (i.e. some data
            gaps)
            """
            # image for this month
            img = ee.Image(
                ee.ImageCollection('MODIS/061/MOD08_M3')
                .filterDate(Atmospheric.round_month(date))
                .first()
            )

            # fill missing month (?)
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
            """
            AOT scalar value for target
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
        """Mean SRTM elevation (metres) at the target."""
        return ee.Image('CGIAR/SRTM90_V4').reduceRegion(
            reducer=ee.Reducer.mean(), geometry=geom.centroid()
        ).get('elevation')


def _scene_inputs(scene):
    """Build, without sending, the request for one scene's 6S inputs."""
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

    :scenes: Scenes of the images, from their .dim files.
    :gee_id: Cloud project id from which GEE account is linked.
    :return: One dict per scene, in the same order, with the keys
        'h2o' (g/cm^2), 'o3' (atm-cm), 'aot' (at 550 nm) and 'alt' (metres).
    """
    ee.Initialize(project=gee_id)
    return ee.List([_scene_inputs(scene) for scene in scenes]).getInfo()
