"""Read GEOSAT .dim metadata."""

from dataclasses import dataclass
from datetime import datetime
from xml.dom import minidom


@dataclass(frozen=True)
class Band:
    """Calibration of one band, from Spectral_Band_Info."""

    index: int
    gain: float
    bias: float
    esun: float | None


@dataclass(frozen=True)
class Scene:
    """The .dim values the corrections use."""

    start_time: datetime            # UTC
    sun_elevation: float            # degrees
    sun_azimuth: float              # degrees
    earth_sun_distance: float | None  # AU
    viewing_angle: float | None     # degrees
    satellite_azimuth: float | None  # degrees
    bbox: list                      # [NWLONG, NWLAT, SELONG, SELAT], WGS84
    bands: dict                     # band index -> Band

    @property
    def solar_zenith(self):
        """Solar zenith angle in degrees, rounded to 2 decimals."""
        return round(90 - self.sun_elevation, 2)


def _text(parent, tag):
    """Text of the first ``tag`` element inside ``parent``, or None."""
    nodes = parent.getElementsByTagName(tag)
    return nodes[0].firstChild.data if nodes else None


def _number(parent, tag):
    """Value of the first ``tag`` element as a float, or None."""
    text = _text(parent, tag)
    return None if text is None else float(text)


def _satellite_azimuth(doc):
    """SATELLITE_AZIMUTH from the Quality_Parameter list, or None."""
    for param in doc.getElementsByTagName('Quality_Parameter'):
        if _text(param, 'QUALITY_PARAMETER_DESC') == 'SATELLITE_AZIMUTH':
            return _number(param, 'QUALITY_PARAMETER_VALUE')
    return None


def _bbox(doc):
    """Image BBOX as GEE expects it: [NWLONG, NWLAT, SELONG, SELAT].

    The first 4 FRAME_LON and FRAME_LAT are the NW, NE, SE, SW corners in
    WGS84.
    """
    lons = doc.getElementsByTagName('FRAME_LON')
    lats = doc.getElementsByTagName('FRAME_LAT')
    return [float(lons[0].firstChild.data), float(lats[0].firstChild.data),
            float(lons[2].firstChild.data), float(lats[2].firstChild.data)]


def read_scene(dim_path):
    """Read the .dim file once and return its Scene."""
    doc = minidom.parse(dim_path)

    bands = {}
    for info in doc.getElementsByTagName('Spectral_Band_Info'):
        index = int(_text(info, 'BAND_INDEX'))
        bands[index] = Band(index=index,
                            gain=_number(info, 'PHYSICAL_GAIN'),
                            bias=_number(info, 'PHYSICAL_BIAS'),
                            esun=_number(info, 'ESUN'))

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
