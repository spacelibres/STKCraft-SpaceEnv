"""Optional T96 external-field evaluator, separate from the Rust library."""
from dataclasses import dataclass
import math
import threading
from geopack.t96 import t96 as _t96

_lock = threading.RLock()

@dataclass(frozen=True)
class ExternalFieldInput:
    """Pressure nPa, Dst/IMF nT, and geodipole tilt in radians.

    These are explicit model inputs, not inferred observations. The policy
    follows CCMC's conservative IMF/Dst input bounds. No time is invented.
    """
    dynamic_pressure_npa: float
    dst_nt: float
    imf_by_nt: float
    imf_bz_nt: float
    dipole_tilt_rad: float

    def validate(self):
        values = (self.dynamic_pressure_npa, self.dst_nt, self.imf_by_nt,
                  self.imf_bz_nt, self.dipole_tilt_rad)
        if not all(math.isfinite(v) for v in values):
            raise ValueError("all driver values must be finite")
        if self.dynamic_pressure_npa <= 0:
            raise ValueError("dynamic pressure must be positive in nPa")
        if not -100 <= self.dst_nt <= 20:
            raise ValueError("supported Dst input range is [-100, 20] nT")
        if abs(self.imf_by_nt) > 10 or abs(self.imf_bz_nt) > 10:
            raise ValueError("supported IMF By/Bz range is [-10, 10] nT")
        if abs(self.dipole_tilt_rad) > math.pi / 2:
            raise ValueError("dipole tilt must be within +/- pi/2 radians")


def evaluate(drivers: ExternalFieldInput, position_gsm_re):
    """Return external Bx, By, Bz in GSM, nT; position uses Re=6371.2 km.

    Requires 1 < radius < 60 Re. These interface limits are not an accuracy
    guarantee for every solar-wind state. The internal field is NOT included.
    The caller must supply a compatible frame and epoch before adding IGRF.
    Calls serialize access to the upstream implementation's mutable work state.
    """
    drivers.validate()
    if len(position_gsm_re) != 3 or not all(math.isfinite(v) for v in position_gsm_re):
        raise ValueError("position must contain three finite GSM coordinates")
    if not 1 < math.hypot(*position_gsm_re) < 60:
        raise ValueError("supported radius is strictly between 1 and 60 Re")
    parameters = [drivers.dynamic_pressure_npa, drivers.dst_nt,
                  drivers.imf_by_nt, drivers.imf_bz_nt, 0, 0, 0, 0, 0, 0]
    with _lock:
        result = tuple(float(v) for v in _t96(parameters, drivers.dipole_tilt_rad, *position_gsm_re))
    if not all(math.isfinite(v) for v in result):
        raise ValueError("T96 returned a non-finite field at this input")
    return result
