"""Explicit UTC OMNI hourly drivers and GOES local particle observations.

Parsing performs no network access, gap filling, propagation or extrapolation.
"""
from datetime import datetime, timedelta, timezone
import hashlib
import json
import math
import re

UTC = timezone.utc


def utc(value):
    """Parse an ISO UTC timestamp; naive times and non-UTC offsets are rejected."""
    if not isinstance(value, str) or not value.endswith(("Z", "+00:00")):
        raise ValueError("require explicit UTC ISO timestamp")
    result = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if result.utcoffset() != timedelta(0):
        raise ValueError("require UTC")
    return result


def iso(value):
    return value.isoformat().replace("+00:00", "Z")


def parse_omni_hourly(text):
    """Parse documented OMNI2 annual 55/56/57-word records.

    Hours denote [start,end); the representative model time is the midpoint.
    The product is already time shifted. Dst is the published Kyoto index;
    its final/provisional/quick-look status must be checked for the source era.
    """
    rows, previous = [], None
    for number, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        w = line.split()
        if len(w) not in (55, 56, 57):
            raise ValueError(f"OMNI line {number}: require 55, 56 or 57 words")
        year, day, hour = map(int, w[:3])
        if not 1900 <= year <= 2100 or not 1 <= day <= 366 or not 0 <= hour < 24:
            raise ValueError(f"OMNI line {number}: invalid calendar fields")
        start = datetime(year, 1, 1, tzinfo=UTC) + timedelta(days=day-1, hours=hour)
        if start.year != year or previous is not None and start <= previous:
            raise ValueError(f"OMNI line {number}: invalid day or non-increasing time")
        previous = start
        drivers, missing = {}, []
        for key, index, fill in (("pressure_npa", 28, 99.99), ("dst_nt", 40, 99999),
                                 ("imf_by_nt", 15, 999.9), ("imf_bz_nt", 16, 999.9)):
            value = float(w[index])
            if not math.isfinite(value):
                raise ValueError(f"OMNI line {number}: non-finite {key}")
            drivers[key] = None if value == fill else value
            if value == fill:
                missing.append(key)
        reasons = ["missing:" + key for key in missing]
        p, dst, by, bz = (drivers[k] for k in ("pressure_npa", "dst_nt", "imf_by_nt", "imf_bz_nt"))
        if p is not None and p <= 0:
            reasons.append("nonpositive pressure")
        if dst is not None and not -100 <= dst <= 20:
            reasons.append("Dst outside T96 adapter range [-100,20] nT")
        if any(v is not None and abs(v) > 10 for v in (by, bz)):
            reasons.append("IMF outside T96 adapter range +/-10 nT")
        upstream = {}
        for key, index, fill in (("speed_km_s", 24, 9999), ("fast_mach", 54, 99.9)):
            value = float(w[index])
            if not math.isfinite(value):
                raise ValueError(f"OMNI line {number}: non-finite {key}")
            upstream[key] = None if value == fill else value
        rows.append({"start_utc": iso(start), "end_utc": iso(start+timedelta(hours=1)),
                     "representative_utc": iso(start+timedelta(minutes=30)),
                     "drivers": drivers, "upstream": upstream,
                     "t96_usable": not reasons, "reasons": reasons,
                     "imf_spacecraft_id": int(w[4]), "plasma_spacecraft_id": int(w[5]),
                     "imf_points": None if w[6] == "999" else int(w[6]),
                     "plasma_points": None if w[7] == "999" else int(w[7])})
    if not rows:
        raise ValueError("OMNI input has no records")
    return {"kind": "omni2-hourly-drivers", "rows": rows,
            "text_sha256": hashlib.sha256(text.encode()).hexdigest(),
            "imf_coordinate_system": "GSM", "pressure_unit": "nPa", "field_unit": "nT",
            "time_policy": "UTC hour intervals; already time shifted; no interpolation"}


def select_omni(product, timestamp, *, require_usable=True):
    """Select the containing hourly record, never nearest-neighbor a data gap."""
    t = utc(timestamp)
    for row in product["rows"]:
        if utc(row["start_utc"]) <= t < utc(row["end_utc"]):
            if require_usable and not row["t96_usable"]:
                raise ValueError("unusable OMNI hour: " + "; ".join(row["reasons"]))
            return row
    raise ValueError("no OMNI hour contains requested UTC")


def hourly_sequence(product, start_utc, end_utc):
    """Enumerate every native UTC hour in [start,end), retaining absent rows.

    Both endpoints must be exact UTC hour boundaries. Each item contains the
    original record or None, never a nearest record, interpolation or default
    quiet driver. Midpoints label independent static model evaluations.
    """
    start, end = utc(start_utc), utc(end_utc)
    if any(t.minute or t.second or t.microsecond for t in (start, end)) or end <= start:
        raise ValueError('require increasing UTC hour boundaries')
    rows = {}
    for row in product['rows']:
        t = utc(row['start_utc'])
        if t in rows or t.minute or t.second or t.microsecond or utc(row['end_utc']) != t+timedelta(hours=1):
            raise ValueError('invalid or duplicate native hourly interval')
        rows[t] = row
    items = []
    t = start
    while t < end:
        items.append(dict(start_utc=iso(t), end_utc=iso(t+timedelta(hours=1)),
                          representative_utc=iso(t+timedelta(minutes=30)), record=rows.get(t)))
        t += timedelta(hours=1)
    return dict(kind='native-omni-hourly-sequence', start_utc=iso(start), end_utc=iso(end),
                items=items, time_interpolation=False, missing_record_count=sum(i['record'] is None for i in items))


def earth_rotation(timestamp):
    """ITRS -> GCRS rotation at UTC, using ERFA IAU 2006/2000A and final EOP.

    This geocentric rotation includes UT1 Earth rotation and polar motion.
    It is not a heliocentric orbit or a replacement for a full state/velocity
    transformation. Matrix rows multiply column position/direction vectors.
    """
    import erfa
    import numpy as np
    import astropy.units as u
    from astropy.time import Time
    from astropy.utils import iers
    from pathlib import Path
    dt = utc(timestamp)
    table = iers.IERS_B.open(iers.IERS_B_FILE)
    t = Time(dt, scale='utc')
    with iers.earth_orientation_table.set(table):
        _, status = t.get_delta_ut1_utc(return_status=True)
        xp, yp, pm_status = table.pm_xy(t, return_status=True)
        if int(status) < 0 or int(pm_status) < 0:
            raise ValueError('UTC outside bundled final IERS B coverage')
        matrix = erfa.c2t06a(t.tt.jd1,t.tt.jd2,t.ut1.jd1,t.ut1.jd2,
                            xp.to_value(u.rad),yp.to_value(u.rad)).T
    if np.max(np.abs(matrix @ matrix.T-np.eye(3))) > 1e-12 or abs(np.linalg.det(matrix)-1) > 1e-12:
        raise ValueError('invalid Earth orientation rotation')
    return dict(utc=iso(dt), source_frame='ITRS', target_frame='GCRS',
                matrix_itrs_to_gcrs=matrix.tolist(),
                source='ERFA c2t06a IAU 2006/2000A; UT1 and polar motion from bundled final IERS B',
                erfa_version=erfa.__version__, iers_b_sha256=hashlib.sha256(Path(iers.IERS_B_FILE).read_bytes()).hexdigest())


def parse_goes_integral(text, species):
    """Read SWPC 5-minute primary/secondary integral JSON, preserving satellite ID.

    Native flux is cm^-2 s^-1 sr^-1; SI conversion retains sr^-1. Negative
    provider sentinels are missing, not zero. JSON has no per-sample quality
    flags or spacecraft ephemeris, so quality and position remain unknown.
    """
    if species not in ("electrons", "protons"):
        raise ValueError("species must be electrons or protons")
    source = json.loads(text)
    if not isinstance(source, list) or not source:
        raise ValueError("GOES input must be a nonempty array")
    rows, seen = [], set()
    for item in source:
        dt = utc(item["time_tag"])
        if dt.minute % 5 or dt.second or dt.microsecond:
            raise ValueError("require a timestamp on the SWPC 5-minute UTC grid")
        time = iso(dt)
        sat = item["satellite"]
        if isinstance(sat, bool) or not isinstance(sat, int) or sat <= 0:
            raise ValueError("invalid GOES satellite ID")
        match = re.fullmatch(r">=([0-9]+(?:\.[0-9]+)?) MeV", item["energy"])
        if not match or float(match[1]) <= 0:
            raise ValueError("unsupported integral energy label")
        energy = float(match[1])
        key = (time, sat, energy)
        if key in seen:
            raise ValueError("duplicate GOES time/satellite/energy")
        seen.add(key)
        value = item["flux"]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError("GOES flux must be finite numeric")
        rows.append({"time_utc": time, "satellite": sat, "threshold_mev": energy,
                     "flux_m2_s_sr": None if value < 0 else value * 1e4,
                     "status": "provider missing" if value < 0 else "quality flags unavailable"})
    rows.sort(key=lambda r: (r["time_utc"], r["satellite"], r["threshold_mev"]))
    return {"kind": "goes-local-integral-observations", "species": species,
            "flux_unit": "m^-2 s^-1 sr^-1", "cadence_seconds": 300,
            "text_sha256": hashlib.sha256(text.encode()).hexdigest(), "rows": rows,
            "position": None, "quality_flags": "not supplied by this JSON product",
            "electron_caveat": "energetic proton contamination possible; not automatically screened",
            "spatial_scope": "local spacecraft observation, not a global distribution"}


def solar_state(timestamp):
    """UTC -> geocentric Sun unit vector in ITRS via Astropy/ERFA and IERS B.

    No downloads or extrapolation: fail if bundled final Earth-orientation
    data do not cover the requested UTC. The EOP data hash is returned.
    """
    import astropy
    from astropy.coordinates import get_sun, ITRS
    from astropy.time import Time
    from astropy.utils import iers
    from pathlib import Path
    dt = utc(timestamp)
    table = iers.IERS_B.open(iers.IERS_B_FILE)
    t = Time(dt, scale="utc")
    with iers.earth_orientation_table.set(table):
        _, status = t.get_delta_ut1_utc(return_status=True)
        _, _, pm_status = table.pm_xy(t, return_status=True)
        if int(status) < 0 or int(pm_status) < 0:
            raise ValueError("UTC outside bundled final IERS B coverage")
        xyz = get_sun(t).transform_to(ITRS(obstime=t)).cartesian.xyz.value
    norm = math.sqrt(sum(float(x)**2 for x in xyz))
    year0, year1 = datetime(dt.year, 1, 1, tzinfo=UTC), datetime(dt.year+1, 1, 1, tzinfo=UTC)
    return {"utc": iso(dt), "decimal_year": dt.year+(dt-year0)/(year1-year0),
            "sun_ecef": [float(x)/norm for x in xyz], "coordinate_system": "ITRS",
            "source": "Astropy get_sun (ERFA) -> ITRS; bundled final IERS B",
            "astropy_version": astropy.__version__,
            "iers_b_sha256": hashlib.sha256(Path(iers.IERS_B_FILE).read_bytes()).hexdigest()}
