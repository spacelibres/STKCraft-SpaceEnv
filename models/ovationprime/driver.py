"""Explicit Newell input from source-labelled high-resolution OMNI records."""
from datetime import datetime
import hashlib
import math
from pathlib import Path


def newell_coupling(by_nt, bz_nt, speed_km_s):
    """Native OP2010 numerical convention, not a dimensionally converted SI rate.

    Preserve the port's decimal exponents and 0.001 nT zero-Bz regularization;
    caller records are not mutated. By/Bz are GSM; speed is km/s.
    """
    values=(by_nt,bz_nt,speed_km_s)
    if any(isinstance(v,bool) or not math.isfinite(v) for v in values) or speed_km_s<=0:
        raise ValueError('finite GSM field and positive speed required')
    bt=math.hypot(by_nt,bz_nt)
    angle=math.atan2(by_nt,.001 if bz_nt==0 else bz_nt)
    result=speed_km_s**1.33333*abs(math.sin(angle/2))**2.66667*bt**.66667
    if not math.isfinite(result):raise ValueError('non-finite Newell coupling')
    return result


def read_omni_driver(path, utc):
    """Four relative hourly windows (t-4h,t], retaining native minute labels.

    Require at least 45 jointly valid minutes in each hour. Missing records
    are not zero filled. This is a local coverage policy, not a NASA flag.
    """
    import cdflib
    import numpy as np
    if not isinstance(utc,str) or not utc.endswith('Z'):raise ValueError('explicit UTC Z required')
    datetime.fromisoformat(utc.replace('Z','+00:00'))
    p=Path(path);c=cdflib.CDF(p)
    if c.varinq('Epoch').Data_Type_Description!='CDF_EPOCH':raise ValueError('native CDF_EPOCH required')
    times=cdflib.cdfepoch.to_datetime(c.varget('Epoch'));target=np.datetime64(utc[:-1])
    if np.any(np.isnat(times)) or np.any(times[1:]<=times[:-1]):raise ValueError('invalid OMNI time axis')
    age=(target-times)/np.timedelta64(1,'h');indices=np.flatnonzero((age>=0)&(age<4))
    if len(indices)!=240:raise ValueError('four-hour minute label coverage must contain 240 records')
    selected=times[indices]
    if np.any(np.diff(selected)!=np.timedelta64(60,'s')):raise ValueError('nonuniform minute labels')
    fields={}
    for name,unit in [('BY_GSM','nT'),('BZ_GSM','nT'),('flow_speed','km/s')]:
        attrs=c.varattsget(name)
        if attrs.get('UNITS')!=unit:raise ValueError('unexpected OMNI unit: '+name)
        values=np.asarray(c.varget(name)[indices],dtype=float)
        fill=float(attrs['FILLVAL']);values[values==fill]=np.nan
        if np.any(np.isinf(values)):raise ValueError('infinite OMNI source value')
        fields[name]=values
    coupled=[];rows=[]
    for i,(by,bz,v) in enumerate(zip(fields['BY_GSM'],fields['BZ_GSM'],fields['flow_speed'])):
        valid=all(math.isfinite(x) for x in (by,bz,v)) and v>0
        ec=newell_coupling(float(by),float(bz),float(v)) if valid else None
        coupled.append(ec)
        rows.append({'utc':np.datetime_as_string(selected[i],unit='ms')+'Z',
                     'by_gsm_nt':float(by) if math.isfinite(by) else None,
                     'bz_gsm_nt':float(bz) if math.isfinite(bz) else None,
                     'speed_km_s':float(v) if math.isfinite(v) else None,'coupling':ec})
    bins=[]
    for hour in [3,2,1,0]:
        vals=[v for i,v in enumerate(coupled) if v is not None and hour<=float(age[indices[i]])<hour+1]
        if len(vals)<45:raise ValueError('insufficient joint minute coverage in relative hour '+str(hour))
        bins.append({'hours_before':hour,'valid_minutes':len(vals),'expected_minutes':60,
                     'coupling_mean':sum(vals)/len(vals),'weight':.65**hour})
    ec=sum(b['coupling_mean']*b['weight'] for b in bins)/sum(b['weight'] for b in bins)
    return {'utc':utc,'coupling':ec,'coupling_unit':'native OP2010 proxy, km/s and nT convention',
            'hour_bins_oldest_first':bins,'minute_records':rows,'source_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),
            'time_policy':'source-native minute labels in (t-4h,t]; already shifted; no extra lag or interpolation',
            'coverage_policy':'at least 45 of 60 jointly valid minutes per hour; not a NASA quality flag',
            'prediction_kind':'retrospective statistical model state, not an operational forecast'}


def seasonal_day(day_of_year, hemisphere):
    """NOAA's 365-day seasonal convention, including its leap-day behavior."""
    if isinstance(day_of_year,bool) or not isinstance(day_of_year,int) or not 1<=day_of_year<=366:
        raise ValueError('integer calendar day 1..366 required')
    if hemisphere not in ('N','S'):raise ValueError('hemisphere must be N or S')
    day=day_of_year+(182 if hemisphere=='S' else 0)
    return day-365 if day>365 and hemisphere=='S' else day
