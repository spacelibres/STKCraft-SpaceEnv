"""NOAA SWPC OVATION geographic forecast-grid adapter, not an emission solver."""
from datetime import datetime, timezone
import hashlib
import json
import math


def _utc(value):
    if not isinstance(value,str) or not value.endswith('Z'):
        raise ValueError('require an explicit UTC Z timestamp')
    dt=datetime.fromisoformat(value[:-1]+'+00:00')
    if dt.tzinfo!=timezone.utc:raise ValueError('require UTC')
    return dt


def read_ovation(text):
    """Validate a complete 1-degree geographic point grid and retain values.

    Output is latitude-major, south to north, longitude 0..359 east-positive.
    Explicit null remains missing; zero remains a valid zero. No interpolation,
    smoothing, percent rescaling, AACGM conversion or viewing correction occurs.
    """
    data=json.loads(text)
    if data.get('type')!='MultiPoint' or data.get('Data Format')!='[Longitude, Latitude, Aurora]':
        raise ValueError('unsupported OVATION wire format')
    observed,forecast=_utc(data['Observation Time']),_utc(data['Forecast Time'])
    if forecast<observed:raise ValueError('forecast time precedes observation time')
    values=[None]*(360*181);seen=set()
    for row in data['coordinates']:
        if not isinstance(row,list) or len(row)!=3:raise ValueError('require longitude, latitude, value')
        lon,lat,value=row
        if any(isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) or v!=int(v) for v in (lon,lat)):
            raise ValueError('require integer-degree geographic coordinates')
        if not -180<=lon<360 or not -90<=lat<=90:raise ValueError('grid coordinate out of range')
        x,y=int(lon)%360,int(lat)+90;index=y*360+x
        if index in seen:raise ValueError('duplicate geographic grid coordinate')
        seen.add(index)
        if value is not None and (isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or not 0<=value<=100):
            raise ValueError('OVATION forecast values must be 0..100 or explicit null')
        values[index]=value
    if len(seen)!=len(values):raise ValueError('incomplete OVATION geographic point grid')
    poles={}
    for name,start in [('south',0),('north',180*360)]:
        row=values[start:start+360]
        poles[name]={'consistent':all(v==row[0] for v in row),'value_percent':row[0] if all(v==row[0] for v in row) else None}
    return {'kind':'ovation-geographic-forecast','model':'NOAA SWPC OVATION',
            'observation_utc':data['Observation Time'],'forecast_utc':data['Forecast Time'],
            'lead_seconds':(forecast-observed).total_seconds(),'coordinate_system':'geographic east-positive longitude, latitude',
            'value_unit':'percent','quantity':'provider aurora probability estimate, not measured radiance or weather-adjusted visibility',
            'width':360,'height':181,'layout':'latitude-major; lat=-90..90, lon=0..359',
            'values_percent':values,'missing_cells':sum(v is None for v in values),'poles':poles,
            'text_sha256':hashlib.sha256(text.encode()).hexdigest(),
            'emission_altitude_m':None,'particle_trajectories':None}


def nearest(grid,latitude_deg,longitude_deg):
    """Nearest source node, half-degree ties north/east. No spatial smoothing.

    Longitude wraps at 360 degrees. A polar node with longitude-dependent values
    is not a unique physical point; report ambiguity instead of choosing a bin.
    """
    if any(isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) for v in (latitude_deg,longitude_deg)) or not -90<=latitude_deg<=90:
        raise ValueError('require finite geographic latitude and longitude')
    x=int(math.floor(longitude_deg%360+.5))%360
    y=min(180,int(math.floor(latitude_deg+90+.5)))
    if y in (0,180) and not grid['poles']['south' if y==0 else 'north']['consistent']:
        return {'latitude_deg':y-90,'longitude_deg':None,'value_percent':None,'status':'ambiguous pole'}
    value=grid['values_percent'][y*360+x]
    return {'latitude_deg':y-90,'longitude_deg':x,'value_percent':value,'status':'missing' if value is None else 'available'}
