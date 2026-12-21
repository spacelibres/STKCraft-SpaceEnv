"""Explicit-input interface to a separately obtained, pinned GLOW model.

Original adapter code is MIT. External GLOW use remains governed by its
academic research license; no external numerical source or data is bundled.
"""
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import subprocess
import shutil

_HERE = Path(__file__).resolve().parent
_EV_J = 1.602176634e-19
WAVELENGTHS_NM = (337.1, 427.8, 520., 557.7, 630., 732., 1040., 346.6,
                  777.4, 844.6, 372.6, None, 135.6, 149.3, 130.4)
_SOURCES = ('cglow.f90 glow.f90 bands.f90 egrid.f90 ephoto.f90 etrans.f90 '
            'exsect.f fieldm.f gchem.f90 geomag.f90 mzgrid.f90 qback.f90 '
            'rcolum.f90 rout.f90 snoem.f90 snoemint.f90 solzen.f90 '
            'ssflux.f90 iri90.f nrlmsise00.f').split()


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f'{name} must be finite numeric input')
    return float(value)


def rebin_energy_flux(knots_ev, energy_flux_w_m2_ev, centres_ev, widths_ev):
    """Piecewise-linear hemispheric energy flux; no extension beyond knots.

    Returns native GLOW downward number flux (cm^-2 s^-1 eV^-1) preserving
    the integrated energy flux in the covered native bins. Outside the
    specified band the incident flux is assumed zero, not observed zero.
    """
    energy = [_finite(v, 'energy') for v in knots_ev]
    flux = [_finite(v, 'energy flux') for v in energy_flux_w_m2_ev]
    centres = [_finite(v, 'native energy') for v in centres_ev]
    widths = [_finite(v, 'native width') for v in widths_ev]
    if len(energy) < 2 or len(flux) != len(energy) or not centres or len(centres) != len(widths):
        raise ValueError('inconsistent spectrum or native grid sizes')
    if energy[0] <= 0 or any(a >= b for a, b in zip(energy, energy[1:])) or min(flux) < 0:
        raise ValueError('spectrum needs positive increasing energies and nonnegative flux')
    bins = [(c-w/2, c+w/2) for c, w in zip(centres, widths)]
    if any(c <= 0 or w <= 0 or a < 0 for c, w, (a, _) in zip(centres, widths, bins)):
        raise ValueError('invalid native bin')
    # Native default-real EGRID has small edge roundoff; reject real gaps or overlaps.
    for (_, left), (right, _) in zip(bins, bins[1:]):
        if abs(left-right) > 2e-6*max(1., abs(left)):
            raise ValueError('native grid is not contiguous and increasing')
    if energy[0] < bins[0][0] or energy[-1] > bins[-1][1]:
        raise ValueError('spectrum extends outside native model energy support')
    result = []
    for c, w, (lo, hi) in zip(centres, widths, bins):
        power = 0.
        for a, b, f0, f1 in zip(energy, energy[1:], flux, flux[1:]):
            l, h = max(a, lo), min(b, hi)
            if h <= l:
                continue
            slope = (f1-f0)/(b-a)
            fl, fh = f0+slope*(l-a), f0+slope*(h-a)
            power += (fl+fh)*(h-l)/2
        result.append(power/(c*w*_EV_J*1e4))
    source_power = sum((a+b)*(hi-lo)/2 for lo, hi, a, b in zip(energy, energy[1:], flux, flux[1:]))
    represented = sum(p*c*w*_EV_J*1e4 for p,c,w in zip(result,centres,widths))
    if abs(represented-source_power) > max(1e-25, source_power*3e-6):
        raise ValueError('native energy coverage failed conservation check')
    return {'native_number_flux_cm2_s_ev': result, 'source_power_w_m2': source_power,
            'native_power_w_m2': represented,
            'relative_rebin_residual': (represented-source_power)/source_power if source_power else 0.,
            'band_ev': [energy[0], energy[-1]], 'outside_band': 'assumed zero precipitation'}


class GlowRunner:
    """One external process per profile isolates legacy shared state."""
    def __init__(self, executable, upstream, identity):
        self.executable = Path(executable).resolve()
        self.upstream = Path(upstream).resolve()
        self.identity = identity
        self._executable_sha = hashlib.sha256(self.executable.read_bytes()).hexdigest()
        rows = self._run('grid', '').splitlines()
        if len(rows) != 191 or rows[0] != 'GRID 190':
            raise ValueError('unexpected native GLOW energy grid protocol')
        self.grid = [list(map(float,r.split())) for r in rows[1:]]
        if any(len(row) != 2 for row in self.grid):
            raise ValueError('malformed native energy grid')

    def _run(self, mode, stdin):
        if hashlib.sha256(self.executable.read_bytes()).hexdigest() != self._executable_sha:
            raise ValueError('compiled external runner changed')
        manifest = json.loads((_HERE/'PROVENANCE.json').read_text(encoding='utf-8'))
        for name, expected in manifest['external_files_sha256'].items():
            if name.startswith('data/'):
                local = self.executable.parent/name
                if not local.is_file() or hashlib.sha256(local.read_bytes()).hexdigest() != expected:
                    raise ValueError('external runtime table changed: '+name)
        result = subprocess.run([str(self.executable), mode], input=stdin, text=True,
                                capture_output=True, cwd=self.executable.parent, timeout=60, check=True)
        # Underflow/denormal status can be printed at shutdown by unmodified GLOW.
        if result.stderr and any(token in result.stderr.lower() for token in ('invalid', 'overflow', 'error', 'divide')):
            raise ValueError('external model reported a numerical error: '+result.stderr)
        return result.stdout.strip()

    def evaluate(self, *, utc, latitude_deg, longitude_deg, f107_observed_sfu,
                 f107_previous_observed_sfu, f107_center81_observed_sfu, ap_daily,
                 energy_ev=None, hemispheric_energy_flux_w_m2_ev=None, native_spectrum=None):
        """Run one static column with all activity and precipitation explicit."""
        if not isinstance(utc, str) or not utc.endswith('Z'):
            raise ValueError('UTC requires explicit Z suffix')
        time = datetime.fromisoformat(utc.replace('Z','+00:00'))
        if time.utcoffset().total_seconds() != 0 or not 1900 <= time.year <= 2099:
            raise ValueError('UTC outside bridge calendar contract')
        lat, lon, f, fp, fa, ap = [_finite(v, 'environment input') for v in
            (latitude_deg, longitude_deg, f107_observed_sfu, f107_previous_observed_sfu,
             f107_center81_observed_sfu, ap_daily)]
        if not -90 <= lat <= 90 or not -180 <= lon <= 180 or min(f,fp,fa) <= 0 or not 0 <= ap <= 400:
            raise ValueError('invalid explicit environment inputs')
        centres, widths = zip(*self.grid)
        if native_spectrum is not None:
            if energy_ev is not None or hemispheric_energy_flux_w_m2_ev is not None:
                raise ValueError('choose knots or an explicit native spectrum')
            spectrum=dict(native_spectrum)
            if spectrum.get('native_centres_ev')!=list(centres) or spectrum.get('native_widths_ev')!=list(widths):
                raise ValueError('native spectrum grid does not match this external model')
            vector=[_finite(v,'native flux') for v in spectrum['native_number_flux_cm2_s_ev']]
            if len(vector)!=len(centres) or min(vector)<0:raise ValueError('invalid native incident spectrum')
            spectrum['native_number_flux_cm2_s_ev']=vector
            power=sum(p*c*w*_EV_J*1e4 for p,c,w in zip(vector,centres,widths))
            if not math.isclose(power,_finite(spectrum['source_power_w_m2'],'incident power'),rel_tol=3e-6,abs_tol=0.):raise ValueError('inconsistent supplied native power')
            spectrum['native_power_w_m2']=power
        else:
            spectrum = rebin_energy_flux(energy_ev, hemispheric_energy_flux_w_m2_ev, centres, widths)
        day = time.timetuple().tm_yday
        sec = time.hour*3600+time.minute*60+time.second+time.microsecond/1e6
        # IRI-90 uses a 50-character filename buffer. Keep paths relative to
        # the isolated runtime directory; never truncate an absolute path.
        text = 'data/\n'
        text += f'{time.year*1000+day} {sec} {lat} {lon} {fa} {f} {fp} {ap}\n'
        text += ' '.join(format(v,'.16e') for v in spectrum['native_number_flux_cm2_s_ev'])+'\n'
        rows = self._run('profile', text).splitlines()
        if len(rows) != 107 or rows[0] != 'SPACEENV_GLOW_1' or rows[3] != 'PROFILE 102' or rows[-1] != 'END_SPACEENV_GLOW_1':
            raise ValueError('unexpected external profile output; no warnings may be hidden')
        status = rows[1].split()
        if status[0] != 'STATUS' or len(status) != 6 or int(status[1]) != 0:
            raise ValueError('external transport error')
        residual, sza, dip, native_input = map(float,status[2:])
        native_power = native_input*_EV_J*1e4
        if not math.isclose(native_power, spectrum['native_power_w_m2'], rel_tol=3e-6, abs_tol=0.):
            raise ValueError('native default-real input lost energy-flux precision')
        profiles = [list(map(float,r.split())) for r in rows[4:-1]]
        columns = list(map(float,rows[2].split()[1:]))
        if rows[2].split()[0] != 'COLUMN' or len(columns) != 15 or any(len(r) != 24 for r in profiles):
            raise ValueError('invalid native emission shape')
        numbers = [residual,sza,dip,native_input,*columns,*[v for row in profiles for v in row]]
        if not all(math.isfinite(v) for v in numbers) or any(v < 0 for v in columns) or any(v < 0 for row in profiles for v in row[1:]):
            raise ValueError('invalid external emission values')
        # GLOW 0.981 documentation recommends about 10% for aurora and 3%
        # for photoelectrons. Do not silently relax these in twilight.
        residual_limit = .1 if spectrum['source_power_w_m2'] > 0 else .03
        if abs(residual) >= residual_limit:
            raise ValueError('external transport energy residual exceeds documented admission policy')
        heights = [r[0]*1000 for r in profiles]
        if any(a >= b for a,b in zip(heights, heights[1:])):
            raise ValueError('non-increasing emission altitude')
        return {'kind':'glow-static-volume-emission-column','utc':utc,'latitude_deg':lat,'longitude_deg':lon,
                'height_m':heights,'height_coordinate':'native geometric altitude at fixed geodetic lat/lon',
                'wavelength_nm':list(WAVELENGTHS_NM),'lbh_index':11,
                'volume_emission_photons_m3_s':[[r[i+1]*1e6 for r in profiles] for i in range(15)],
                'native_vertical_brightness_rayleigh':columns,
                'transport_energy_residual':residual,'transport_residual_limit':residual_limit,
                'solar_zenith_rad':sza,'native_abs_dip_rad':dip,
                'native_input_power_w_m2':native_power,'precipitation':spectrum,
                'f107_observed_sfu':f,'f107_previous_observed_sfu':fp,'f107_center81_observed_sfu':fa,'ap_daily':ap,
                'background':{'O_m3':[r[16]*1e6 for r in profiles],'O2_m3':[r[17]*1e6 for r in profiles],
                              'N2_m3':[r[18]*1e6 for r in profiles],'electron_m3':[r[19]*1e6 for r in profiles]},
                'model_identity':self.identity,'executable_sha256':self._executable_sha,
                'optical_observation':False}


def build_runner(upstream, work_directory, *, compiler='gfortran', extra_flags=()):
    """Build original bridge against verified external files, without downloads.

    GLOW's own license and notices remain applicable. Numerical source and
    data are not modified. A working gfortran installation is caller supplied.
    """
    upstream, work = Path(upstream).resolve(), Path(work_directory).resolve()
    if upstream == work or upstream in work.parents:
        raise ValueError('build outside the unmodified upstream source tree')
    provenance = json.loads((_HERE/'PROVENANCE.json').read_text(encoding='utf-8'))
    for name, expected in provenance['external_files_sha256'].items():
        file = upstream/name
        if not file.is_file() or hashlib.sha256(file.read_bytes()).hexdigest() != expected:
            raise ValueError('unverified external GLOW file: '+name)
    work.mkdir(parents=True,exist_ok=True)
    for name in provenance['external_files_sha256']:
        if name.startswith('data/'):
            destination = work/name
            destination.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(upstream/name, destination)
    executable = work/('spaceenv-glow.exe' if __import__('os').name == 'nt' else 'spaceenv-glow')
    flags = ['-O1','-std=legacy','-ffree-line-length-none','-fallow-argument-mismatch',*extra_flags]
    command = [str(compiler),*flags,'-o',str(executable),str(upstream/'cglow.f90'),
               str(_HERE/'bridge.f90'),*[str(upstream/s) for s in _SOURCES[1:]]]
    version = subprocess.check_output([str(compiler),'--version'],text=True).splitlines()[0]
    result = subprocess.run(command,cwd=work,text=True,capture_output=True,timeout=180,check=True)
    (work/'compile.log').write_text(result.stdout+result.stderr,encoding='utf-8')
    identity = {'upstream_commit':provenance['upstream_commit'],'upstream':'NCAR/GLOW 0.981',
                'background_models':['NRLMSISE-00','IRI-90','NOEM'],
                'native_transport_field':'POGO 68/10 coefficients for 1973; not current IGRF',
                'compiler':version,'flags':flags,'bridge_sha256':hashlib.sha256((_HERE/'bridge.f90').read_bytes()).hexdigest(),
                'provenance_sha256':hashlib.sha256((_HERE/'PROVENANCE.json').read_bytes()).hexdigest()}
    return GlowRunner(executable, upstream, identity)
