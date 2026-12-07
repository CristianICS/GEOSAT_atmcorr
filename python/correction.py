"""Atmospheric correction formulas: ARC, DOS, COST and 6S.

Every correction is linear: ``output = slope * input + offset``. Each
function takes one band and its scene, and returns the slope, the offset
and the log lines of that band.

ARC turns digital numbers (DN) into radiance. DOS, COST and 6S turn
radiance into reflectance; `from_dn` joins them with ARC, so they can
be applied to the DN image directly, with no ARC file.
"""

import math

from dim import Band, Scene

# Share of the valid pixels darker than the dark object, in percent
DARK_PERCENTILE = 0.1


def from_dn(band: Band, slope, offset):
    """Join ARC with a radiance correction, to apply it to DN.

    ``slope * (gain * DN + bias) + offset
    = (slope * gain) * DN + (slope * bias + offset)``

    Parameters
    ----------
    band : Band
        Band whose gain and bias (ARC) are used.
    slope : float
        Slope of the correction, applied to radiance.
    offset : float
        Offset of the correction, applied to radiance.

    Returns
    -------
    tuple of float
        ``(slope, offset)`` to apply to DN.
    """
    return slope * band.gain, slope * band.bias + offset


def _dark_object(band: Band, scene: Scene, dark_dn, tau_z=1.0):
    """Return the values DOS and COST need, from the dark object.

    Lhaze = Lmin - L1%, where Lmin is the radiance of the dark object and
    L1% the radiance of a surface with 1% reflectance (Chavez, 1996)::

        L1% = 0.01 * ESUN * cos(zenith) * TAUz / (pi * d**2)

    Parameters
    ----------
    band : Band
        Band to correct.
    scene : Scene
        Scene of the image.
    dark_dn : dict of int to int
        DN of the dark object of each band (band index -> DN), from the
        original image.
    tau_z : float, optional
        Downward transmittance; 1 for DOS.

    Returns
    -------
    dict
        Keys ``zen_sol_ang``, ``cos_zen``, ``dark_dn``, ``lmin``,
        ``lhaze`` and ``lone``.

    Raises
    ------
    ValueError
        If the band has no ESUN in the .dim file.
    """
    if band.esun is None:
        raise ValueError(f'band {band.index} has no ESUN in the .dim file.')
    # Solar zenith angle; math.cos() needs radians
    zen_sol_ang = scene.solar_zenith
    cos_zen = math.cos(math.radians(zen_sol_ang))
    d = scene.earth_sun_distance
    # Dark object radiance (ARC of the dark object). Not abs(): a negative
    # radiance is a calibration problem and must stay visible.
    lmin = float(dark_dn[band.index]) * band.gain + band.bias
    # Radiance of a 1% reflectance surface
    lone = (0.01 * band.esun * cos_zen * tau_z) / (math.pi * d**2)
    # Path radiance (Lhaze)
    lhaze = lmin - lone

    return {
        'zen_sol_ang': zen_sol_ang,
        'cos_zen': cos_zen,
        'dark_dn': dark_dn[band.index],
        'lmin': lmin,
        'lhaze': lhaze,
        'lone': lone,
    }


def _dark_object_logs(dark):
    """Return the log lines shared by DOS and COST.

    Parameters
    ----------
    dark : dict
        Values returned by `_dark_object`.

    Returns
    -------
    list of str
        The log lines.
    """
    return [
        f"[Dark object DN, {DARK_PERCENTILE}% percentile] "
        f"{dark['dark_dn']}",
        f"[Lmin units=radiance] {dark['lmin']}",
        f"[L1% units=radiance] {dark['lone']}",
        f"[Lhaze units=radiance] {dark['lhaze']}",
    ]


def arc(band: Band, scene: Scene):
    """Absolute Radiometric Correction (ARC).

    Formula: ``L = DN * Gain + Bias``. Negative radiances are kept: they
    show pixels where the calibration does not hold.

    Parameters
    ----------
    band : Band
        Band to correct.
    scene : Scene
        Scene of the image (not used by ARC).

    Returns
    -------
    slope : float
        Gain.
    offset : float
        Bias.
    logs : list of str
        Log lines of this band.
    """
    logs = [
        f'<ARC band={band.index}>',
        f'[slope] {band.gain}',
        f'[offset] {band.bias}'
    ]
    return (band.gain, band.bias, logs)


def dos(band: Band, scene: Scene, dark_dn):
    """Compute the Dark Object Subtraction (DOS) method.

    Formula: ``REF(BOA) = pi * (L - Lhaze) * d**2 / (ESUN * cos(theta))``,
    with ``Lhaze = Lmin - L1%`` and
    ``L1% = 0.01 * ESUN * cos(theta) / (pi * d**2)``, already in radiance.

    Parameters
    ----------
    band : Band
        Band to correct.
    scene : Scene
        Scene of the image.
    dark_dn : dict of int to int
        DN of the dark object of each band (band index -> DN); it is
        transformed to radiance with ARC.

    Returns
    -------
    slope : float
        Slope to apply to radiance (L).
    offset : float
        Offset to apply to radiance (L).
    logs : list of str
        Log lines of this band.
    """
    dark = _dark_object(band, scene, dark_dn)
    d = scene.earth_sun_distance

    # REF = slope * (L - Lhaze)
    slope = (math.pi * d**2) / (band.esun * dark['cos_zen'])
    offset = -dark['lhaze'] * slope
    logs = [
        f'<DOS band={band.index}>',
        f'[slope] {slope}',
        f'[offset] {offset}',
        *_dark_object_logs(dark),
    ]
    return (slope, offset, logs)


def cost(band: Band, scene: Scene, dark_dn):
    """Compute the COST method.

    Formula: ``REF(BOA) = pi * (L - Lhaze) * d**2 / (ESUN * cos(theta) *
    TAUz)``, with ``Lhaze = Lmin - L1%`` and
    ``L1% = 0.01 * ESUN * cos(theta) * TAUz / (pi * d**2)``.

    TAUz is cos(theta), as in the COST method proposed by Chavez (1996).

    Parameters
    ----------
    band : Band
        Band to correct.
    scene : Scene
        Scene of the image.
    dark_dn : dict of int to int
        DN of the dark object of each band (band index -> DN).

    Returns
    -------
    slope : float
        Slope to apply to radiance (L).
    offset : float
        Offset to apply to radiance (L).
    logs : list of str
        Log lines of this band.
    """
    tau_z = math.cos(math.radians(scene.solar_zenith))

    dark = _dark_object(band, scene, dark_dn, tau_z)
    d = scene.earth_sun_distance

    # REF = slope * (L - Lhaze)
    slope = (math.pi * d**2) / (band.esun * dark['cos_zen'] * tau_z)
    offset = -dark['lhaze'] * slope
    logs = [
        f'<COST band={band.index}>',
        f'[slope] {slope}',
        f'[offset] {offset}',
        *_dark_object_logs(dark),
        f"[TAUz] {tau_z}"
    ]
    return (slope, offset, logs)


# Band edges in micrometers (GEOSAT-2-Imagery-User-Guide.pdf p. 4)
# https://earth.esa.int/eogateway/missions/geosat-2#instruments-section
PAN_WAVELENGTH = (0.560, 0.900)
MS_WAVELENGTHS = {
    # band index: (lowerBandEdge, upperBandEdge)
    1: (0.770, 0.892),
    2: (0.640, 0.697),
    3: (0.532, 0.599),
    4: (0.466, 0.525),
}


def six_s_inputs(scenes, gee_id: str):
    """Fetch the 6S atmospheric inputs of every scene in one request.

    Earth Engine is only loaded here, so the other methods don't need it.
    See `atmospheric.get_inputs`.

    Parameters
    ----------
    scenes : list of Scene
        Scenes of the images.
    gee_id : str
        Google Cloud project ID linked to the Earth Engine account.

    Returns
    -------
    list of dict
        One dict of 6S inputs per scene, in the same order.
    """
    from atmospheric import get_inputs

    return get_inputs(scenes, gee_id)


def six_s(band: Band, scene: Scene, atmos: dict, is_pan=False):
    """Compute the 6S atmospheric correction model.

    Formula: ``REF(BOA) = pi * (L - Lp) / (t * (Edir + Edif))``, where:

    - Lp: path radiance.
    - t: transmissivity (absorption transmissivity (TAUv?) * scattering
      transmissivity (TAUz?)).
    - Edir: direct solar irradiance (Eo?).
    - Edif: diffuse solar irradiance (Edown?).

    Terms marked ? are the closest equivalents in Chavez (1996) of the 6S
    terms used in Sam Murphy's repository.

    Py6S is only loaded here, so the other methods don't need it.

    Parameters
    ----------
    band : Band
        Band to correct.
    scene : Scene
        Scene of the image.
    atmos : dict
        This scene's atmospheric inputs, from `six_s_inputs`.
    is_pan : bool, optional
        When the image is panchromatic, set different wavelength limits.

    Returns
    -------
    slope : float
        Slope to apply to radiance (L).
    offset : float
        Offset to apply to radiance (L).
    logs : list of str
        Log lines of this band.
    """
    from Py6S import (  # type: ignore
        AeroProfile, AtmosProfile, Geometry, SixS, Wavelength)

    # Image footprint (EPSG:4326), for the log
    coords = scene.bbox

    # 6S object
    # Core class of Py6S. It defines the input parameters,
    # to run the radiative transfer code and to access the outputs which
    # are required to convert radiance to surface reflectance.
    s = SixS()

    # Geometric conditions
    s.geometry = Geometry.User()
    capture_date = scene.start_time  # UTC
    # Month and day (used for Earth-Sun distance)
    s.geometry.month = capture_date.month
    s.geometry.day = capture_date.day
    # Sensor zenith angle. The .dim VIEWING_ANGLE is taken as the view
    # zenith angle; nadir (0) only if the .dim does not give it.
    view_z = scene.viewing_angle if scene.viewing_angle is not None else 0
    s.geometry.view_z = view_z
    # Sensor azimuth angle
    s.geometry.view_a = scene.satellite_azimuth
    # Solar zenith and azimuth angles
    solar_z = scene.solar_zenith
    s.geometry.solar_z = solar_z
    s.geometry.solar_a = scene.sun_azimuth

    # Atmospheric constituents
    h2o = atmos['h2o']
    o3 = atmos['o3']
    aot = atmos['aot']

    s.atmos_profile = AtmosProfile.UserWaterAndOzone(h2o, o3)
    s.aero_profile = AeroProfile.Continental
    s.aot550 = aot

    # Altitudes. Allows the specification of target and sensor altitudes.
    # Target altitude - Shuttle Radar Topography mission
    km = atmos['alt'] / 1000  # Py6S uses kilometres
    s.altitudes.set_target_custom_altitude(km)
    # https://py6s.readthedocs.io/en/stable/params.html#altitudes
    s.altitudes.set_sensor_custom_altitude(99)  # 100km is the maximum

    # Wavelength spectral response, from the band edges
    # https://github.com/robintw/Py6S/blob/master/Py6S/Params/wavelength.py
    lower_wav, upper_wav = (PAN_WAVELENGTH if is_pan
                            else MS_WAVELENGTHS[band.index])
    s.wavelength = Wavelength(lower_wav, upper_wav)

    # run 6S for this waveband
    s.run()

    # extract 6S outputs
    e_dir = s.outputs.direct_solar_irradiance  # direct solar irradiance
    e_dif = s.outputs.diffuse_solar_irradiance  # diffuse solar irradiance
    lp = s.outputs.atmospheric_intrinsic_radiance  # path radiance
    # absorption transmissivity
    absorb = s.outputs.trans['global_gas'].upward
    # scattering transmissivity
    scatter = s.outputs.trans['total_scattering'].upward
    tau2 = absorb * scatter  # total transmissivity

    # REF = pi * (L - Lp) / (tau2 * (Edir + Edif)) = slope * L + offset,
    # applied to radiance (L)
    slope = math.pi / (tau2 * (e_dir + e_dif))
    offset = -lp * slope

    logs = [
        f'<6S band={band.index}>',
        f'[BBOX NWLONG,NWLAT,SELONG,SELAT]{coords}',
        "[6S inputs]", f"H2O: {h2o}", f"O3: {o3}", f"AOT: {aot}",
        f"Altitude: {km}", f"Solar zenith angle: {solar_z}",
        f"View zenith angle: {view_z}",
        "[6S outputs]", f"EDIR: {e_dir}", f"EDIF: {e_dif}",
        f"Lp: {lp}", f"Absorb: {absorb}", f"Scatter: {scatter}",
        f"Transmissivity (total): {tau2}",
        f'[slope] {slope}', f'[offset] {offset}']

    return (slope, offset, logs)
