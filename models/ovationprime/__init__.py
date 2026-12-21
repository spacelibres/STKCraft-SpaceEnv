"""Explicit-input OP2010 electron precipitation; original MIT interface only."""
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

_HERE=Path(__file__).resolve().parent


def evaluate(upstream, reader_upstream, *, utc, coupling, python_executable=sys.executable, extra_python_paths=()):
    """Evaluate pinned external coefficients without invoking its OMNI fetcher.

    The external OvationPyme numerical library is LGPL-3.0. No numerical
    source, coefficient table or observation file is bundled here.
    """
    if not isinstance(utc,str) or not utc.endswith('Z'):raise ValueError('explicit UTC Z required')
    time=datetime.fromisoformat(utc.replace('Z','+00:00'))
    if not 1901<=time.year<=2099:raise ValueError('UTC outside explicit calendar contract')
    if isinstance(coupling,bool) or not math.isfinite(coupling) or coupling<0:raise ValueError('nonnegative finite coupling required')
    provenance=json.loads((_HERE/'PROVENANCE.json').read_text(encoding='utf-8'))
    roots={'model':Path(upstream).resolve(),'reader':Path(reader_upstream).resolve()}
    for group,items in provenance['files_sha256'].items():
        for name,digest in items.items():
            f=roots[group]/name
            if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest()!=digest:raise ValueError('unverified external model file: '+name)
    payload={'python_paths':[*map(str,extra_python_paths),str(roots['model']),str(roots['reader'])],
             'utc':utc,'coupling':float(coupling)}
    run=subprocess.run([str(python_executable),str(_HERE/'worker.py')],input=json.dumps(payload),
                       text=True,capture_output=True,check=True,timeout=180)
    result=json.loads(run.stdout)
    expected=(roots['model']/'ovationpyme/ovation_prime.py').resolve()
    if Path(result.pop('numerical_source')).resolve()!=expected:raise ValueError('unexpected numerical module imported')
    # Placement uses coefficient-bin centres, not the port's endpoint-inclusive
    # coordinate arrays. NOAA bin functions define 80 half-degree bins per
    # hemisphere and 96 quarter-hour bins, with no duplicated midnight node.
    latitude=[50.25+.5*j for j in range(80)];mlt=[.125+.25*i for i in range(96)]
    for component in result['components'].values():
        for key,grid in component.items():
            if len(grid)!=80 or any(len(row)!=96 for row in grid):raise ValueError('unexpected native coefficient grid')
            factor=1e-3 if key.startswith('energy_') else 1e4
            component[key]=[[None if v is None else v*factor for v in row] for row in grid]
    result.update(kind='op2010-electron-precipitation-grid',utc=utc,coupling=float(coupling),
                  latitude_abs_centres_deg=latitude,mlt_centres_hours=mlt,
                  energy_flux_unit='W m^-2',number_flux_unit='m^-2 s^-1',
                  hemisphere_combination='native mean of north and south regressions; southern season uses NOAA DOY+182, subtract 365 if greater than 365',
                  coordinate_policy='coefficient-bin centres; port endpoint coordinates retained separately',
                  model_identity={'commit':provenance['model_commit'],'reader_commit':provenance['reader_commit'],
                                  'model':'OP2010 via OvationPyme; electron components only',
                                  'provenance_sha256':hashlib.sha256((_HERE/'PROVENANCE.json').read_bytes()).hexdigest()},
                  observation=False,operational_swpc_product=False,
                  probability_bin_tail=coupling>(4421./8.)*11)
    return result
