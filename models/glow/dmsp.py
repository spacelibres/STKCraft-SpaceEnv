"""Retain a caller-selected window of native DMSP SSJ CDF electron records.

No pitch-angle integration, footpoint mapping, global reconstruction or
optical measurement is inferred. The optional CDF reader is imported on use.
"""
from datetime import datetime
import hashlib
import math
from pathlib import Path


def read_ssj(path, start_utc, end_utc):
    """Read [start,end) native records with separate geocentric coordinates."""
    import cdflib
    import numpy as np
    def time(value):
        if not isinstance(value, str) or not value.endswith('Z'):
            raise ValueError('explicit UTC Z timestamps required')
        return datetime.fromisoformat(value.replace('Z','+00:00'))
    start, end = time(start_utc), time(end_utc)
    if start >= end:
        raise ValueError('empty or reversed observation window')
    path = Path(path)
    cdf = cdflib.CDF(path)
    if cdf.varinq('Epoch').Data_Type_Description != 'CDF_EPOCH':
        raise ValueError('this reader requires native CDF_EPOCH timestamps')
    units = {'CHANNEL_ENERGIES':'eV', 'SC_GEOCENTRIC_LAT':'deg',
             'SC_GEOCENTRIC_LON':'deg', 'SC_GEOCENTRIC_R':'km',
             'ELE_DIFF_ENERGY_FLUX':'eV/cm2/delta-eV/ster/s',
             'ELE_DIFF_ENERGY_FLUX_STD':'fractional',
             'ELE_TOTAL_ENERGY_FLUX':'eV/cm2/ster/s',
             'ELE_TOTAL_ENERGY_FLUX_STD':'fractional',
             'ELE_AVG_ENERGY':'eV', 'ELE_AVG_ENERGY_STD':'fractional'}
    for name, expected in units.items():
        if cdf.varattsget(name).get('UNITS') != expected:
            raise ValueError('unsupported native unit: '+name)
    energies = np.asarray(cdf.varget('CHANNEL_ENERGIES'), dtype=float).reshape(-1)
    if len(energies) != 19 or not np.all(np.isfinite(energies)) or np.any(energies <= 0) or not np.all(np.diff(energies)<0):
        raise ValueError('expected 19 descending native energy centres')
    dates = cdflib.cdfepoch.to_datetime(cdf.varget('Epoch'))
    if np.any(dates[1:] <= dates[:-1]) or np.any(np.isnat(dates)):
        raise ValueError('invalid or non-increasing source timestamps')
    selected = np.where((dates >= np.datetime64(start_utc[:-1])) & (dates < np.datetime64(end_utc[:-1])))[0]
    if not len(selected):
        raise ValueError('no source records in requested window')
    lo, hi = int(selected[0]), int(selected[-1])
    values = {name: np.asarray(cdf.varget(name,startrec=lo,endrec=hi)) for name in units if name != 'CHANNEL_ENERGIES'}
    count = hi-lo+1
    for name, data in values.items():
        expected = (count,19) if name in ('ELE_DIFF_ENERGY_FLUX','ELE_DIFF_ENERGY_FLUX_STD') else (count,)
        if data.shape != expected:
            raise ValueError('unexpected record shape: '+name)
    def value(v):
        v = float(v)
        if math.isnan(v):
            return None
        if not math.isfinite(v):
            raise ValueError('infinite source value')
        return v
    rows = []
    for absolute in selected:
        i = int(absolute)-lo
        flux = [value(v) for v in values['ELE_DIFF_ENERGY_FLUX'][i]]
        rows.append({'source_index':int(absolute),'utc':np.datetime_as_string(dates[absolute],unit='ms')+'Z',
                     'geocentric_latitude_deg':value(values['SC_GEOCENTRIC_LAT'][i]),
                     'longitude_deg_east':value(values['SC_GEOCENTRIC_LON'][i]),
                     'geocentric_radius_m':None if value(values['SC_GEOCENTRIC_R'][i]) is None else float(values['SC_GEOCENTRIC_R'][i])*1000,
                     'directional_energy_flux_w_m2_sr_ev':[None if v is None else v*1.602176634e-19*1e4 for v in flux],
                     'relative_spectral_uncertainty':[value(v) for v in values['ELE_DIFF_ENERGY_FLUX_STD'][i]],
                     'native_total_energy_flux_ev_cm2_sr_s':value(values['ELE_TOTAL_ENERGY_FLUX'][i]),
                     'relative_total_uncertainty':value(values['ELE_TOTAL_ENERGY_FLUX_STD'][i]),
                     'mean_energy_ev':value(values['ELE_AVG_ENERGY'][i]),
                     'relative_mean_energy_uncertainty':value(values['ELE_AVG_ENERGY_STD'][i]),
                     'quality_flag':None})
    attrs = cdf.globalattsget()
    return {'kind':'dmsp-ssj-local-electron-spectra','rows':rows,'energy_ev':energies.tolist(),
            'energy_order':'native descending centres; no channel widths supplied',
            'flux_unit':'W m^-2 sr^-1 eV^-1', 'angular_integration':None,
            'optical_observation':False,'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'source_identity':attrs.get('Logical_source'), 'source_version':attrs.get('VERSION'),
            'source_status':attrs.get('MODS'), 'source_dwell_time':attrs.get('DWELL_TIME'),
            'position_description':cdf.varattsget('SC_ECI').get('CATDESC'),
            'epoch_support':'nominal one-second spectra; exact per-channel UTC offsets not supplied',
            'quality_policy':'no quality flag provided; retain uncertainty and missing values'}
