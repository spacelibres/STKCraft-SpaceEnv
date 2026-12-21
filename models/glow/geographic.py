"""Explicit AACGM-v2 placement of conditional, fixed-geodetic columns."""
from datetime import datetime
import hashlib
import math
import os
from pathlib import Path

REFERENCE_HEIGHT_KM=110.


def _context(utc):
    import aacgmv2
    if aacgmv2.__version__!='2.7.1':raise ValueError('verified AACGM-v2 2.7.1 required')
    if not isinstance(utc,str) or not utc.endswith('Z'):raise ValueError('explicit UTC Z required')
    date=datetime.fromisoformat(utc.replace('Z','+00:00')).replace(tzinfo=None)
    for key,expected in [('IGRF_COEFFS',aacgmv2.IGRF_COEFFS),('AACGM_V2_DAT_PREFIX',aacgmv2.AACGM_v2_DAT_PREFIX)]:
        if Path(os.environ.get(key,expected)).resolve()!=Path(expected).resolve():raise ValueError('external coefficient override requires a separately verified configuration')
    files=sorted(Path(aacgmv2.AACGM_v2_DAT_PREFIX).parent.glob('*.asc'))
    files.append(Path(aacgmv2.IGRF_COEFFS))
    if not files or any(not p.is_file() for p in files):raise ValueError('missing external coordinate coefficients')
    identity={'version':aacgmv2.__version__,'reference_height_km':REFERENCE_HEIGHT_KM,
              'method':'AACGM-v2 coefficient A2G/G2A; geodetic WGS84; fixed column above reference position',
              'files_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}}
    return aacgmv2,date,identity


def place(utc, magnetic_latitude_deg, magnetic_local_time_hours):
    """Place paired MLAT/MLT nodes at 110 km; return measured fit roundtrip.

    The column above that point is geodetically vertical, not a traced magnetic
    tube. Coordinate fits are approximate and are not a coupled GLOW field.
    """
    import numpy as np
    aacgm,date,identity=_context(utc)
    lat=np.asarray(magnetic_latitude_deg,dtype=float);mlt=np.asarray(magnetic_local_time_hours,dtype=float)
    if lat.ndim!=1 or lat.shape!=mlt.shape or not lat.size or not np.all(np.isfinite(lat)) or not np.all(np.isfinite(mlt)):
        raise ValueError('finite paired one-dimensional coordinates required')
    if np.any(np.abs(lat)>90) or np.any((mlt<0)|(mlt>=24)):raise ValueError('invalid magnetic coordinates')
    lon=aacgm.convert_mlt(mlt,date,m2a=True)
    glat,glon,_=aacgm.convert_latlon_arr(lat,lon,REFERENCE_HEIGHT_KM,date,method_code='A2G')
    valid=np.isfinite(glat)&np.isfinite(glon)
    back_lat=np.full_like(lat,np.nan);back_lon=np.full_like(lat,np.nan)
    if np.any(valid):back_lat[valid],back_lon[valid],_=aacgm.convert_latlon_arr(glat[valid],glon[valid],REFERENCE_HEIGHT_KM,date,method_code='G2A')
    valid&=np.isfinite(back_lat)&np.isfinite(back_lon)
    delta=np.radians(back_lon-lon);x=np.radians(lat);y=np.radians(back_lat)
    hav=np.sin((x-y)/2)**2+np.cos(x)*np.cos(y)*np.sin(delta/2)**2
    error=np.degrees(2*np.arcsin(np.sqrt(np.clip(hav,0,1))))
    return {'utc':utc,'identity':identity,'nodes':[dict(latitude_deg=float(a),longitude_deg=float((b+180)%360-180),
             roundtrip_magnetic_angle_deg=float(c)) if ok else None for a,b,c,ok in zip(glat,glon,error,valid)]}


def query(utc, latitude_deg, longitude_deg):
    """Geodetic paired points -> MLAT/MLT at the same explicit 110 km level."""
    import numpy as np
    aacgm,date,identity=_context(utc)
    lat=np.asarray(latitude_deg,dtype=float);lon=np.asarray(longitude_deg,dtype=float)
    if lat.ndim!=1 or lat.shape!=lon.shape or not lat.size or not np.all(np.isfinite(lat)) or not np.all(np.isfinite(lon)):
        raise ValueError('finite paired one-dimensional positions required')
    if np.any(np.abs(lat)>90) or np.any(np.abs(lon)>180):raise ValueError('invalid geodetic coordinates')
    mlat,mlon,_=aacgm.convert_latlon_arr(lat,lon,REFERENCE_HEIGHT_KM,date,method_code='G2A')
    mlt=np.full_like(mlat,np.nan);valid=np.isfinite(mlat)&np.isfinite(mlon)
    if np.any(valid):mlt[valid]=aacgm.convert_mlt(mlon[valid],date)
    return {'utc':utc,'identity':identity,'nodes':[dict(magnetic_latitude_deg=float(a),magnetic_local_time_hours=float(b%24))
             if math.isfinite(a) and math.isfinite(b) else None for a,b in zip(mlat,mlt)]}
