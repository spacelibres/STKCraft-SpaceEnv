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


def read_magnetic_body_vectors(path):
    """Read native one-minute BRF averages without an attitude conversion.

    The norm of an averaged vector need not equal the averaged magnitude.
    Native flags and time labels are retained; no instantaneous field or
    exact averaging bounds are inferred.
    """
    digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    mag = read_magnetometer(path)
    with netCDF4.Dataset(path) as f:
        coordinates = _require(f, 'coordinate', ('coordinate',))
        if [_value(v) for v in coordinates] != [0., 1., 2.]:
            raise ValueError('unreviewed magnetic component ordering')
        vectors = _require(f, 'b_brf', ('time', 'coordinate'), 'nT')
        if f['b_brf'].long_name != 'magnetic_field_body_reference_frame':
            raise ValueError('unreviewed magnetic vector frame')
        if vectors.shape != (len(mag['rows']), 3):
            raise ValueError('require three body-frame magnetic components')
        rows = []
        for row, raw in zip(mag['rows'], vectors):
            vector = [_value(v) for v in raw]
            reasons = list(row['reasons'])
            norm = None if None in vector else math.hypot(*vector)
            if norm is not None and not math.isfinite(norm):
                raise ValueError('non-finite magnetic vector norm')
            if norm is None or norm == 0:
                reasons.append('missing or zero magnetic body vector')
            rows.append(dict(row, body_vector_nt=vector, vector_norm_nt=norm,
                             vector_reference_usable=not reasons, vector_reasons=reasons))
    if digest != mag['sha256'] or digest != hashlib.sha256(Path(path).read_bytes()).hexdigest():
        raise ValueError('magnetic product changed during reading')
    return dict(kind='goes-magnetic-body-vectors', satellite=mag['satellite'], rows=rows,
                coordinate_frame='spacecraft body reference frame (BRF)', field_unit='nT',
                time_support=mag['time_support'], sha256=digest)


def nominal_mpsh_pitch_angles(body_vector_nt):
    """Nominal cones against a nonzero BRF vector, not response inversion.

    NOAA Data Book Fig. 5-7 fixes telescope numbering and the Y sign. The
    2016 validation workshop p.31 specifies 35-degree centre separation and
    15-degree cone half-angle. Look axes point outwards; arriving velocities
    have the opposite sign. Cone bounds are geometric, not probabilities.
    """
    if len(body_vector_nt) != 3 or any(v is None or not math.isfinite(v) for v in body_vector_nt):
        raise ValueError('require a finite three-component BRF vector')
    norm = math.hypot(*body_vector_nt)
    if norm == 0 or not math.isfinite(norm):
        raise ValueError('require a finite nonzero magnetic norm')
    result = {}
    for species, angles in [('electrons', (-35, 35, -70, 0, 70)),
                            ('protons', (-70, 0, 70, -35, 35))]:
        rows = []
        for telescope, angle in enumerate(angles, 1):
            a = math.radians(angle)
            look = [0., math.sin(a), -math.cos(a)]
            cosine = sum(x * y for x, y in zip(look, body_vector_nt)) / norm
            look_angle = math.degrees(math.acos(max(-1., min(1., cosine))))
            pitch = 180. - look_angle
            rows.append(dict(telescope=telescope, look_axis_brf=look,
                             arrival_velocity_axis_brf=[-x for x in look],
                             look_field_angle_deg=look_angle, arrival_pitch_angle_deg=pitch,
                             nominal_arrival_pitch_bounds_deg=[max(0., pitch-15.), min(180., pitch+15.)]))
        result[species] = rows
    return dict(species=result, cone_half_angle_deg=15.,
                angular_response=None, equatorial_pitch_angle=None,
                convention='arrival velocity is opposite to outward look axis; angles against native averaged BRF B')


def read_mpsh_differential(path):
    """Read calibrated five-minute E1-E10/P1-P11 directional spectra.

    Spectra remain five separate telescope responses. Effective centres are
    not interchangeable with response edges. Only protons have published
    lower/upper energies in this reviewed product; electron edges remain None.
    No angular integration, spectral interpolation or band integration occurs.
    """
    with netCDF4.Dataset(path) as f:
        if '5-minute Flux Averages' not in f.title:raise ValueError('require reviewed five-minute MPS-HI product')
        times,satellite=_times(f,300),_platform(f)
        records=_require(f,'L1bRecordsInAvg',('time',));yaw=_require(f,'yaw_flip_flag',('time',))
        eclipse=_require(f,'EclipseFlag',('time',));lut=_integer(f['ExpectedLUTNotFound'][...])
        if '1 if all input' not in f['ExpectedLUTNotFound'].long_name:raise ValueError('unreviewed LUT convention')
        last_preprovisional={16:'2017-12-15',17:'2018-10-15',18:'2022-09-01',19:'2024-11-27'}
        species_data={}
        for species,nchannels,unit in [('Electron',10,'electrons'),('Proton',11,'protons')]:
            axis=species.lower()+'_diff_chans';dims=('time','telescopes',axis);edims=('telescopes',axis)
            native_unit=unit+'/(cm^2 sr keV s)'
            flux=_require(f,'AvgDiff'+species+'Flux',dims,native_unit)
            uncertainty=_require(f,'AvgDiff'+species+'FluxUncert',dims,native_unit)
            energy=_require(f,'Diff'+species+'EffectiveEnergy',edims,'keV')
            valid=_require(f,'Diff'+species+'ValidL1bSamplesInAvg',dims)
            counters={k:_require(f,'Diff'+species+'DQF'+k+'Sum',dims) for k in ('dtc','oob','err')}
            for k in counters:
                if 'threshold exceeded' not in f['Diff'+species+'DQF'+k+'Sum'].long_name:
                    raise ValueError('unreviewed differential quality-counter convention')
            if flux.shape!=(len(times),5,nchannels) or energy.shape!=(5,nchannels):raise ValueError('unexpected differential channel count')
            lower=upper=None
            if species=='Proton':
                lower=_require(f,'DiffProtonLowerEnergy',edims,'keV');upper=_require(f,'DiffProtonUpperEnergy',edims,'keV')
            species_data[species.lower()]=dict(flux=flux,uncertainty=uncertainty,energy=energy,valid=valid,counters=counters,lower=lower,upper=upper,nchannels=nchannels)
        frames=[]
        for i,t in enumerate(times):
            total,y,e=_integer(records[i]),_integer(yaw[i]),_integer(eclipse[i])
            if y is not None and y not in (0,1,2):raise ValueError('unreviewed yaw code')
            common=[]
            if not total:common.append('total input-record count unavailable')
            if t.date().isoformat()<=last_preprovisional[satellite]:common.append('pre-provisional DQFs unreliable')
            if lut!=1:common.append('LUT match not confirmed')
            if y not in (0,2):common.append('yaw orientation unavailable')
            if e is None or e!=0:common.append('eclipse flagged or unknown')
            telescopes=[]
            for telescope in range(5):
                item={'telescope':telescope+1}
                for species,d in species_data.items():
                    channels=[]
                    for k in range(d['nchannels']):
                        v,u,energy=(_value(d['flux'][i,telescope,k]),_value(d['uncertainty'][i,telescope,k]),_value(d['energy'][telescope,k]))
                        count=_integer(d['valid'][i,telescope,k]);q={name:_integer(a[i,telescope,k]) for name,a in d['counters'].items()}
                        if count is not None and total is not None and count>total:raise ValueError('valid count exceeds total')
                        if any(x is not None and total is not None and x>total for x in q.values()):raise ValueError('quality count exceeds total input records')
                        counter_support_unresolved=any(x is not None and count is not None and x>count for x in q.values())
                        lo=_value(d['lower'][telescope,k]) if d['lower'] is not None else None
                        hi=_value(d['upper'][telescope,k]) if d['upper'] is not None else None
                        if lo is not None and hi is not None and (lo<=0 or hi<=lo):raise ValueError('invalid published energy edges')
                        if energy is not None and energy<=0:raise ValueError('nonpositive effective energy')
                        reasons=list(common)
                        if v is None or v<0:reasons.append('missing or negative flux')
                        if u is None or u<0:reasons.append('missing uncertainty')
                        if energy is None:reasons.append('missing effective energy')
                        if species=='proton' and (lo is None or hi is None):reasons.append('missing published proton energy edges')
                        if not count:reasons.append('no valid contributing samples')
                        if any(x is None or x>0 for x in q.values()):reasons.append('quality counters nonzero or unknown')
                        if counter_support_unresolved:reasons.append('quality counter exceeds valid flux sample count; aggregation support unresolved')
                        channels.append(dict(channel=k+1,effective_energy_mev=None if energy is None else energy/1000,
                                             lower_energy_mev=None if lo is None else lo/1000,upper_energy_mev=None if hi is None else hi/1000,
                                             flux_m2_s_sr_mev=None if v is None else v*1e7,
                                             uncertainty_m2_s_sr_mev=None if u is None else u*1e7,
                                             valid_samples=count,quality_counts=q,quality_counts_exceed_valid_samples=counter_support_unresolved,strict_reference_usable=not reasons,reasons=reasons))
                    item[species+'s']=channels
                telescopes.append(item)
            frames.append(dict(start_utc=_iso(t),end_utc=_iso(t+timedelta(minutes=5)),representative_utc=_iso(t+timedelta(seconds=150)),
                               total_records=total,yaw_flip_flag=y,eclipse_flag=e,telescopes=telescopes))
    return dict(kind='goes-mpsh-differential-spectra',satellite=satellite,frames=frames,
                flux_unit='m^-2 s^-1 sr^-1 MeV^-1',energy_unit='MeV',nominal_full_cone_angle_deg=30,lut_matched=lut==1,
                electron_edges='not provided by this reviewed product; not inferred from effective centres',
                proton_edges='published telescope-dependent lower/upper response-band energies, not an ideal top-hat response',
                quality_policy='strict zero counters, not a provider validity definition',
                angular_integration=None,energy_integration=None,sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest())
