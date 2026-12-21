"""Historical GEO flux through the pinned SpacePy/IRBEM mapping chain."""
import ctypes
import math
import numbers
import threading
from functools import lru_cache
import numpy as np
import spacepy
from spacepy import irbempy

_lock = threading.RLock()
_MODELS = {"ae8min": (1, "electrons", "minimum", "Jensen-Cain 1960", 1960),
           "ae8max": (2, "electrons", "maximum", "Jensen-Cain 1960", 1960),
           "ap8min": (3, "protons", "minimum", "Jensen-Cain 1960", 1960),
           "ap8max": (4, "protons", "maximum", "GSFC 12/66 updated to 1970", 1970)}


@lru_cache(maxsize=1)
def _check_native_abi():
    for name in ("get_irbem_ntime_max1_", "get_irbem_ntime_max1"):
        try:
            function = getattr(irbempy.irbemlib, name)
            break
        except AttributeError:
            continue
    else:
        raise ValueError("native IRBEM dimension query is unavailable")
    function.argtypes = [ctypes.POINTER(irbempy.int4)]
    function.restype = None
    nmax = irbempy.int4()
    function(ctypes.byref(nmax))
    if nmax.value != 100000:
        raise ValueError("unsupported native IRBEM array dimensions")
    return nmax.value


def evaluate_geo(model, energies_mev, positions_geo_re, *, flux_type='integral'):
    """Return [position][energy] omnidirectional integral or differential flux.

    Integral output is m^-2 s^-1; differential output is m^-2 s^-1 MeV^-1.
    The latter is the provider's fixed +/-0.001 MeV central difference,
    not a fitted derivative or a directional flux per steradian.

    GEO is Earth-fixed Cartesian; 1 Re = 6371.2 km. Historical magnetic
    coordinates are computed internally by fly_in_nasa_aeap1, not by modern
    IGRF or a dipole proxy. Missing/below-resolution values are None, not zero.
    This is a static solar-cycle map, not a current storm or measured event.
    """
    if model not in _MODELS:
        raise ValueError("model must be ae8min, ae8max, ap8min or ap8max")
    if flux_type not in ('integral','differential'):
        raise ValueError('flux_type must be integral or differential')
    if spacepy.__version__ != "0.8.0":
        raise ValueError("this ABI adapter requires SpacePy 0.8.0")
    which, species, activity, magnetic, reference_year = _MODELS[model]
    low, high = (0.05, 6.99984375) if species == "electrons" else (0.1, 300.0)
    if flux_type == 'differential':
        low, high = (0.051,6.99884375) if species=='electrons' else (0.101,299.999)
    if not 1 <= len(energies_mev) <= 25 or any(not isinstance(e, numbers.Real) or isinstance(e, (bool, np.bool_)) or not math.isfinite(e) or not low <= e <= high for e in energies_mev):
        raise ValueError(f"require 1..25 thresholds within [{low},{high}] MeV")
    raw_positions = np.asarray(positions_geo_re)
    if raw_positions.dtype.kind not in "iuf":
        raise ValueError("positions must contain real numbers, not booleans or strings")
    positions = np.asarray(raw_positions, dtype=np.float64)
    if positions.ndim != 2 or positions.shape[1] != 3 or not 1 <= len(positions) <= 4096:
        raise ValueError("require 1..4096 GEO Cartesian positions")
    radii = np.linalg.norm(positions, axis=1)
    if not np.isfinite(positions).all() or not np.all((radii >= 6378137.0/6371200.0) & (radii <= 12.0)):
        raise ValueError("positions must lie outside the conservative Earth sphere and within 12 Re")
    # Dimensions and ABI are pinned to the distributed IRBEM ntime_max.inc.
    nmax, emax, bad = _check_native_abi(), 25, -1e31
    i4, r8 = irbempy.int4, irbempy.real8
    years = np.full(nmax, reference_year, dtype=np.int32)
    days = np.ones(nmax, dtype=np.int32)
    seconds = np.zeros(nmax, dtype=np.float64)
    axes = [np.zeros(nmax, dtype=np.float64) for _ in range(3)]
    for i in range(3):
        axes[i][:len(positions)] = positions[:, i]
    energy = np.zeros((2, emax), dtype=np.float64, order="F")
    energy[0, :len(energies_mev)] = energies_mev
    flux = np.full((nmax, emax), bad, dtype=np.float64, order="F")
    with _lock:
        irbempy.irbemlib.fly_in_nasa_aeap1(
            i4(len(positions)), i4(1), i4(which), i4(3 if flux_type=='integral' else 1), i4(len(energies_mev)),
            energy.ctypes.data_as(ctypes.POINTER((r8 * 2) * emax)),
            years.ctypes.data_as(ctypes.POINTER(i4 * nmax)),
            days.ctypes.data_as(ctypes.POINTER(i4 * nmax)),
            seconds.ctypes.data_as(ctypes.POINTER(r8 * nmax)),
            *(axis.ctypes.data_as(ctypes.POINTER(r8 * nmax)) for axis in axes),
            flux.ctypes.data_as(ctypes.POINTER((r8 * nmax) * emax)))
    values = []
    unavailable = 0
    for row in flux[:len(positions), :len(energies_mev)]:
        out = []
        for value in row:
            if value == bad:
                out.append(None)
                unavailable += 1
            elif not math.isfinite(float(value)) or value < 0 or (flux_type=='integral' and value==0):
                raise ValueError("unexpected native flux result; refusing to invent a value")
            else:
                out.append(float(value) * 1e4)
        values.append(out)
    key='flux_m2_s' if flux_type=='integral' else 'flux_m2_s_mev'
    return {"model": model, "species": species, "solar_cycle": activity,
            "magnetic_model": magnetic, "mapping_reference_year": reference_year,
            "coordinate_system": "GEO Cartesian", "position_unit": "Re=6371.2 km",
            "flux_kind": "omnidirectional integral above threshold" if flux_type=='integral' else 'omnidirectional native central-difference differential',
            "flux_unit": "m^-2 s^-1" if flux_type=='integral' else 'm^-2 s^-1 MeV^-1',
            "energies_mev": list(energies_mev), key: values,
            "unavailable_values": unavailable, "state_kind": "historical empirical map, not observed"}
