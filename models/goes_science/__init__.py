"""NOAA GOES-R scientific NetCDF records with explicit units and quality.

No network access, gap interpolation, global reconstruction or 4-pi conversion.
"""
from datetime import datetime, timedelta, timezone
import hashlib
import math
from pathlib import Path
import netCDF4
import numpy as np

_BASE = datetime(2000, 1, 1, 12, tzinfo=timezone.utc)
_TIME_UNITS = ("seconds since 2000-01-01 12:00:00 UTC", "seconds since 2000-01-01 12:00:00")


def _iso(t):
    return t.isoformat().replace("+00:00", "Z")


def _value(a):
    if np.ma.is_masked(a):
        return None
    v = float(a)
    if not math.isfinite(v):
        raise ValueError("non-finite unmasked scientific value")
    return v


def _integer(a):
    v = _value(a)
    if v is None:
        return None
    if v < 0 or v != int(v):
        raise ValueError("invalid count or quality code")
    return int(v)


def _times(f, cadence):
    if f['time'].units not in _TIME_UNITS:
        raise ValueError("unsupported UTC epoch units")
    result = []
    for raw in f['time'][:]:
        v = _value(raw)
        if v is None or v % cadence:
            raise ValueError("missing or off-grid timestamp")
        t = _BASE + timedelta(seconds=v)
        if result and t <= result[-1]:
            raise ValueError("duplicate or non-increasing timestamps")
        result.append(t)
    if not result:
        raise ValueError("empty scientific product")
    if hasattr(f,'time_coverage_start') and hasattr(f,'time_coverage_end'):
        start=datetime.fromisoformat(f.time_coverage_start.replace('Z','+00:00'))
        end=datetime.fromisoformat(f.time_coverage_end.replace('Z','+00:00'))
        if result[0]<start or result[-1]>=end:
            raise ValueError("UTC epoch conflicts with declared time coverage")
    return result


def _platform(f):
    if f.platform not in ('g16', 'g17', 'g18', 'g19'):
        raise ValueError("unsupported GOES-R platform")
    return int(f.platform[1:])


def _require(f, name, dimensions, units=None):
    v = f[name]
    if tuple(v.dimensions) != tuple(dimensions):
        raise ValueError("unexpected dimensions: " + name)
    if units is not None and v.units != units:
        raise ValueError("unreviewed units: " + name)
    return v[:]


def read_ephemeris(path):
    """Read ephe-l2-orb1m; positions are mid-minute ECEF, returned in metres.

    Time labels start each minute. Flagged/interpolated positions are retained
    with their status, but are not approved as unflagged reference positions.
    """
    with netCDF4.Dataset(path) as f:
        times, satellite = _times(f, 60), _platform(f)
        positions = _require(f, 'ecef_xyz', ('time', 'coordinate'), 'km')
        flags = _require(f, 'flags', ('time',))
        if positions.shape != (len(times), 3):
            raise ValueError("require three ECEF components")
        if str(f['flags'].flag_meanings) != 'good missing interpolated':
            raise ValueError("unreviewed ephemeris flags")
        rows = []
        for i, t in enumerate(times):
            p = [_value(v) for v in positions[i]]
            p = None if None in p else [v*1000 for v in p]
            flag = _integer(flags[i])
            if p is not None and math.hypot(*p) <= 6378137:
                raise ValueError("ephemeris inside conservative Earth sphere")
            rows.append({'start_utc':_iso(t), 'end_utc':_iso(t+timedelta(minutes=1)),
                         'position_utc':_iso(t+timedelta(seconds=30)), 'position_ecef_m':p,
                         'flags':flag, 'unflagged':flag == 0 and p is not None})
    return {'kind':'goes-precise-ephemeris', 'satellite':satellite, 'rows':rows,
            'position_unit':'m', 'coordinate_system':'ECEF', 'sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest()}


def read_mpsh_integral(path):
    """Read all five E11 telescopes, effective threshold and quality counters.

    Time labels start five-minute averages. Full acceptance angle is nominally
    30 degrees per telescope. Counts are not independent quality probabilities.
    Any nonzero quality counter excludes a sample from this adapter's strict
    reference subset; this conservative rule does not relabel NOAA validity.
    """
    with netCDF4.Dataset(path) as f:
        if '5-minute Flux Averages' not in f.title:raise ValueError("require reviewed five-minute MPS-HI product")
        times, satellite = _times(f, 300), _platform(f)
        dims = ('time','telescopes')
        flux = _require(f,'AvgIntElectronFlux',dims,'electrons/(cm^2 sr s)')
        uncert = _require(f,'AvgIntElectronFluxUncert',dims,'electrons/(cm^2 sr s)')
        energy = _require(f,'IntElectronEffectiveEnergy',('telescopes',),'keV')
        valid = _require(f,'IntValidL1bSamplesInAvg',dims)
        counters = {k:_require(f,'IntDQF'+k+'Sum',dims) for k in ('dtc','oob','err')}
        records = _require(f,'L1bRecordsInAvg',('time',))
        yaw = _require(f,'yaw_flip_flag',('time',))
        eclipse = _require(f,'EclipseFlag',('time',))
        lut = _integer(f['ExpectedLUTNotFound'][...])
        if flux.shape != (len(times),5) or len(energy) != 5:
            raise ValueError("require five telescope channels")
        # Despite its name, this variable's long_name defines 1 as matching LUTs.
        if '1 if all input' not in f['ExpectedLUTNotFound'].long_name:
            raise ValueError("unreviewed LUT-status convention")
        last_preprovisional = {16:'2017-12-15',17:'2018-10-15',18:'2022-09-01',19:'2024-11-27'}
        rows=[]
        for i,t in enumerate(times):
            nrecords, y, e = _integer(records[i]), _integer(yaw[i]), _integer(eclipse[i])
            if y is not None and y not in (0,1,2):raise ValueError("unreviewed yaw code")
            for telescope in range(5):
                v, u, threshold = _value(flux[i,telescope]), _value(uncert[i,telescope]), _value(energy[telescope])
                count = _integer(valid[i,telescope])
                q = {k:_integer(a[i,telescope]) for k,a in counters.items()}
                if count is not None and nrecords is not None and count > nrecords:raise ValueError("valid count exceeds total")
                if any(v is not None and count is not None and v > count for v in q.values()):raise ValueError("quality count exceeds valid count")
                reasons=[]
                if v is None or v < 0:reasons.append('missing or negative flux')
                if u is None or u < 0:reasons.append('missing uncertainty')
                if threshold is None or threshold <= 0:reasons.append('missing effective threshold')
                if not count:reasons.append('no valid contributing samples')
                if not nrecords:reasons.append('total input-record count unavailable')
                if any(v is None or v > 0 for v in q.values()):reasons.append('quality counters nonzero or unknown')
                if t.date().isoformat() <= last_preprovisional[satellite]:reasons.append('pre-provisional DQFs unreliable')
                if lut != 1:reasons.append('LUT match not confirmed')
                if y not in (0,2):reasons.append('yaw orientation unavailable')
                if e is None or e != 0:reasons.append('eclipse flagged or unknown')
                rows.append({'start_utc':_iso(t),'end_utc':_iso(t+timedelta(minutes=5)),
                             'representative_utc':_iso(t+timedelta(seconds=150)), 'telescope':telescope+1,
                             'effective_threshold_mev':None if threshold is None else threshold/1000,
                             'flux_m2_s_sr':None if v is None else v*1e4,
                             'uncertainty_m2_s_sr':None if u is None else u*1e4,
                             'valid_samples':count,'total_records':nrecords,'quality_counts':q,
                             'yaw_flip_flag':y,'eclipse_flag':e,'strict_reference_usable':not reasons,'reasons':reasons})
    return {'kind':'goes-mpsh-integral-electrons','satellite':satellite,'rows':rows,
            'flux_unit':'m^-2 s^-1 sr^-1','nominal_channel':'E11 >2 MeV; effective threshold retained per telescope',
            'nominal_full_cone_angle_deg':30,'lut_matched':lut==1,
            'quality_policy':'strict zero counters, not a provider validity definition',
            'sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest()}


def read_magnetometer(path):
    """Read MAG magnitude and associated record orbit, preserving quality bits.

    Diagnostic models can be evaluated at the published timestamp and orbit.
    A point evaluation is not an exact reproduction of a one-minute average.
    """
    with netCDF4.Dataset(path) as f:
        times,satellite=_times(f,60),_platform(f)
        if satellite != 16 or '1-minute Averages' not in f.title:raise ValueError("require reviewed GOES-16 one-minute MAG product")
        magnitude=_require(f,'b_total',('time',),'nT')
        orbit=_require(f,'orbit_llr_geo',('time','coordinate'),'degrees, degrees, meters')
        quality=_require(f,'b_quality',('time',));dqf=_require(f,'DQF',('time',));counts=_require(f,'num_points',('time',))
        meanings=f['DQF'].flag_meanings.split();index=meanings.index('good_quality_qf')
        mask=int(f['DQF'].flag_masks[index]);expected=int(f['DQF'].flag_values[index])
        rows=[]
        for i,t in enumerate(times):
            b,q,bits,n=_value(magnitude[i]),_integer(quality[i]),_integer(dqf[i]),_integer(counts[i])
            llr=[_value(v) for v in orbit[i]];position=None
            if None not in llr:
                lat,lon,r=llr
                if abs(lat)>90 or abs(lon)>180 or r<=6378137:raise ValueError("invalid MAG record orbit")
                a,c=math.radians(lat),math.radians(lon)
                position=[r*math.cos(a)*math.cos(c),r*math.cos(a)*math.sin(c),r*math.sin(a)]
            reasons=[]
            if b is None or b<0:reasons.append('missing or negative magnitude')
            if position is None:reasons.append('missing orbit')
            if q!=0 or bits is None or bits&mask!=expected:reasons.append('quality not good')
            if not n:reasons.append('no contributing points')
            if t.date().isoformat() < '2018-08-29':reasons.append('beta release predates provisional validation')
            rows.append({'utc':_iso(t),'magnitude_nt':b,'position_ecef_m':position,
                         'b_quality':q,'dqf':bits,'num_points':n,'reference_usable':not reasons,'reasons':reasons})
    return {'kind':'goes-magnetic-magnitude','satellite':satellite,'rows':rows,'field_unit':'nT',
            'good_quality_mask':mask,'good_quality_value':expected,
            'time_support':'published timestamp; one-minute average, exact bounds not provided here',
            'sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest()}
