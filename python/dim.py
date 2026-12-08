"""Read GEOSAT .dim metadata."""

from dataclasses import dataclass
from datetime import datetime
from xml.dom import minidom


@dataclass(frozen=True)
class Band:
    """Calibration of one band, from Spectral_Band_Info.

    Attributes
    ----------
    index : int
        Band index, starting at 1.
    gain : float
        Physical gain (radiance per DN).
    bias : float
        Physical bias (radiance).
    esun : float or None
        Mean exo-atmospheric solar irradiance of the band, if given.
    description : str or None
        Band description (e.g. ``NIR``, ``RED``, ``PAN``), if given.
    """

    index: int
    gain: float
    bias: float
    esun: float | None
    description: str | None = None

    @property
    def label(self):
        """str: Band description, or ``band <index>`` if there is none."""
        return self.description or f'band {self.index}'


@dataclass(frozen=True)
class Scene:
    """The .dim values the corrections use.

    Attributes
    ----------
    start_time : datetime.datetime
        Acquisition start time (UTC).
    sun_elevation : float
        Sun elevation angle, in degrees.
    sun_azimuth : float
        Sun azimuth angle, in degrees.
    earth_sun_distance : float or None
        Earth-Sun distance, in astronomical units.
    viewing_angle : float or None
        Sensor viewing angle, in degrees.
    satellite_azimuth : float or None
        Satellite azimuth angle, in degrees.
    bbox : list of float
        Footprint as ``[NWLONG, NWLAT, SELONG, SELAT]`` (WGS84).
    bands : dict of int to Band
        Calibration of each band, by band index.
    """

    start_time: datetime
    sun_elevation: float
    sun_azimuth: float
    earth_sun_distance: float | None
    viewing_angle: float | None
    satellite_azimuth: float | None
    bbox: list
    bands: dict

    @property
    def solar_zenith(self):
        """float: Solar zenith angle in degrees, rounded to 2 decimals."""
        return round(90 - self.sun_elevation, 2)


def _text(parent, tag):
    """Return the text of the first `tag` element inside `parent`.

    Parameters
    ----------
    parent : xml.dom.minidom.Node
        Element or document to search in.
    tag : str
        Tag name.

    Returns
    -------
    str or None
        The text, or None if there is no such element.
    """
    nodes = parent.getElementsByTagName(tag)
    return nodes[0].firstChild.data if nodes else None


def _number(parent, tag):
    """Return the value of the first `tag` element as a float.

    Parameters
    ----------
    parent : xml.dom.minidom.Node
        Element or document to search in.
    tag : str
        Tag name.

    Returns
    -------
    float or None
        The value, or None if there is no such element.
    """
    text = _text(parent, tag)
    return None if text is None else float(text)


def _satellite_azimuth(doc):
    """Return SATELLITE_AZIMUTH from the Quality_Parameter list.

    Parameters
    ----------
    doc : xml.dom.minidom.Document
        Parsed .dim document.

    Returns
    -------
    float or None
        The azimuth in degrees, or None if it is not given.
    """
    for param in doc.getElementsByTagName('Quality_Parameter'):
        if _text(param, 'QUALITY_PARAMETER_DESC') == 'SATELLITE_AZIMUTH':
            return _number(param, 'QUALITY_PARAMETER_VALUE')
    return None


def _bbox(doc):
    """Return the image BBOX as GEE expects it.

    The first 4 FRAME_LON and FRAME_LAT are the NW, NE, SE, SW corners in
    WGS84.

    Parameters
    ----------
    doc : xml.dom.minidom.Document
        Parsed .dim document.

    Returns
    -------
    list of float
        ``[NWLONG, NWLAT, SELONG, SELAT]``.
    """
    lons = doc.getElementsByTagName('FRAME_LON')
    lats = doc.getElementsByTagName('FRAME_LAT')
    return [float(lons[0].firstChild.data), float(lats[0].firstChild.data),
            float(lons[2].firstChild.data), float(lats[2].firstChild.data)]


def read_scene(dim_path):
    """Read the .dim file once and return its Scene.

    Parameters
    ----------
    dim_path : str
        Path to the .dim file.

    Returns
    -------
    Scene
        The values of the file that the corrections use.
    """
    doc = minidom.parse(dim_path)

    bands = {}
    for info in doc.getElementsByTagName('Spectral_Band_Info'):
        index = int(_text(info, 'BAND_INDEX'))
        bands[index] = Band(index=index,
                            gain=_number(info, 'PHYSICAL_GAIN'),
                            bias=_number(info, 'PHYSICAL_BIAS'),
                            esun=_number(info, 'ESUN'),
                            description=_text(info, 'BAND_DESCRIPTION'))

    return Scene(
        start_time=datetime.strptime(_text(doc, 'START_TIME'),
                                     '%Y-%m-%dT%H:%M:%S'),
        sun_elevation=_number(doc, 'SUN_ELEVATION'),
        sun_azimuth=_number(doc, 'SUN_AZIMUTH'),
        earth_sun_distance=_number(doc, 'EARTH_SUN_DISTANCE'),
        viewing_angle=_number(doc, 'VIEWING_ANGLE'),
        satellite_azimuth=_satellite_azimuth(doc),
        bbox=_bbox(doc),
        bands=bands,
    )
