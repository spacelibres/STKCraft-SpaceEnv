"""Isolated numerical worker: supplied driver, pinned external model, no network."""
import contextlib
from datetime import datetime
import io
import json
from pathlib import Path
import socket
import sys
from driver import seasonal_day


def main():
    payload=json.load(sys.stdin)
    def no_network(*args,**kwargs):raise RuntimeError('network disabled in explicit-input model worker')
    socket.socket.connect=no_network
    socket.create_connection=no_network
    sys.path[:0]=payload['python_paths']
    import numpy as np
    captured=io.StringIO()
    with contextlib.redirect_stdout(captured):
        from ovationpyme.ovation_prime import FluxEstimator
    utc=datetime.fromisoformat(payload['utc'].replace('Z','+00:00'))
    coupling=payload['coupling'];components={};summaries=[]
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        for kind in ['diff','mono','wave']:
            entry={}
            for quantity in ['energy','number']:
                estimator=FluxEstimator(kind,quantity)
                for hemisphere in ['N','S']:
                    weights=estimator.season_weights(seasonal_day(utc.timetuple().tm_yday,hemisphere))
                    lat,mlt,north,south=estimator.get_season_fluxes(coupling,weights)
                    grid=np.zeros_like(lat)
                    for season,weight in weights.items():
                        if weight==0:continue
                        grid+=weight*(north[season]+south[season])/2.
                        native=estimator.seasonal_flux_estimators[season]
                        b1,b2=native.b1a,native.b2a
                        clipped=0
                        for i in range(96):
                            for j in range(160):
                                p=native.prob_estimate(coupling,i,j)
                                raw=(b1[i,j]+b2[i,j]*coupling)*p
                                if native.correct_flux(raw)!=raw:clipped+=1
                        summaries.append({'component':kind,'quantity':quantity,'hemisphere_season_application':hemisphere,
                                          'season':season,'weight':weight,'corrected_bins':clipped,
                                          'native_northern_wedge_interpolation':True})
                    entry[quantity+'_'+hemisphere]=grid
            components[kind]={key:np.where(np.isfinite(value),value,np.nan).tolist() for key,value in entry.items()}
    def clean(value):
        if isinstance(value,float) and not __import__('math').isfinite(value):return None
        if isinstance(value,list):return [clean(x) for x in value]
        if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
        return value
    output={'components':clean(components),'corrections':summaries,
            'native_latitude_axis':lat[:,0].tolist(),'native_mlt_axis':mlt[0,:].tolist(),
            'import_log':captured.getvalue(),'numerical_source':str(Path(sys.modules['ovationpyme.ovation_prime'].__file__).resolve())}
    json.dump(output,sys.stdout,allow_nan=False,separators=(',',':'))


if __name__=='__main__':main()
