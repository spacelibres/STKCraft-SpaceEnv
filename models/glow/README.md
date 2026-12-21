# Conditional volume-emission columns

This optional component builds an original interface against **separately
obtained, unmodified NCAR GLOW 0.981** and reads compatible native DMSP SSJ
electron CDF records. It does not alter the Rust library dependency graph.
It provides static columns, not a global auroral forecast or an optical
observation. NOAA OVATION probability is a separate quantity.

## Licensing and external files

The original interface code is MIT licensed. **External GLOW is not MIT**:
its [academic research license](Glowlicense.txt) permits research, academic
and nonprofit use and contains additional terms. This interface does not
extend those rights. No GLOW numerical source, model tables, executable,
downloaded CDF or generated emission profiles are redistributed.

This software is part of the GLOW model. Use is governed by the Open Source
Academic Research License Agreement contained in the file Glowlicense.txt.

Obtain [NCAR/GLOW](https://github.com/NCAR/GLOW) commit
`6cb880d0e112810dbe9a79203f0183f9b07e3473` separately and review its terms.
[PROVENANCE.json](PROVENANCE.json) pins 59 external source, documentation and
data files. `build_runner` verifies them before compilation and verifies
runtime tables and the executable before use. It performs no network access.

## Explicit inputs

Use gfortran 10 or later; native compilation was checked with gfortran 16.2.0.
A complete compiler and its runtime libraries must be on the caller's path.
Build outside the external source tree. Verified copies of the external
tables use a relative `data/` directory because IRI-90 has a short filename
buffer. The original numerical files are not patched.

```python
from models.glow import build_runner

runner = build_runner("external/GLOW", "build/glow", compiler="gfortran")
column = runner.evaluate(
    utc="2014-12-21T05:10:00Z", latitude_deg=70.6, longitude_deg=-168.2,
    f107_observed_sfu=205.8, f107_previous_observed_sfu=203.2,
    f107_center81_observed_sfu=154.2, ap_daily=12,
    energy_ev=[30.0, 1000.0, 3000.0, 10000.0, 30000.0],
    hemispheric_energy_flux_w_m2_ev=[0.0, 2e-8, 3e-7, 1e-9, 0.0],
)
```

This example specifies a spectrum; it is not a measured aurora. Coordinates
are geodetic degrees, longitude in [-180,180], and heights are the native
80–640 km geometric grid. Activity inputs must be supplied explicitly:
observed daily and previous-day F10.7, observed centered 81-day F10.7 and
daily Ap. The bridge's 1900–2099 calendar contract is not a model-accuracy
domain. Each evaluation runs in a new process to isolate legacy shared state.

`rebin_energy_flux` linearly interpolates supplied energy-flux knots, integrates
over each native bin, then converts to GLOW number flux in cm^-2 s^-1 eV^-1.
It preserves energy under the model's centre-bin convention, admits only
bands within the native grid and checks native default-real input precision.
Incident precipitation outside the supplied band is **assumed absent**;
it is not a measured zero or a reconstructed tail. A material grid gap or
overlap is rejected; tiny native default-real edge rounding is retained.

## Directional observations are separate

`dmsp.read_ssj(path,start_utc,end_utc)` additionally needs
`python -m pip install -r models/glow/requirements.txt`.
It reads a half-open UTC window of native CDF_EPOCH records and preserves
19 descending channel centres, geocentric latitude/radius, east longitude,
relative uncertainties and source version/status. Directional energy flux
is converted from eV cm^-2 s^-1 sr^-1 eV^-1 to W m^-2 sr^-1 eV^-1 using
the exact SI elementary charge. It **does not integrate solid angle**.

An explicit isotropic downward-hemisphere assumption permits a conversion
of directional energy flux by pi, as described in
[Solomon (2017), section 2.1.2](https://doi.org/10.1002/2017JA024314).
That is a model hypothesis, not a measured pitch-angle distribution. The
native transport subsequently uses its magnetic dip and mean direction
cosine. Never replace this with an automatic 4-pi conversion.

The CDF supplies energy centres, not channel edges. Truncation to the
30–30000 eV centres and linear spectral interpolation must remain explicit;
the integrated reconstructed band need not equal the product-native total.
Do not renormalize silently. Source zero flux is retained even when its
relative uncertainty is undefined. NaN missing values remain `None`;
negative flux is not silently clipped. No quality flag is invented.
Native locations and nominal one-second spectra are not magnetic footpoints
or exactly simultaneous channel observations; retain source ephemeris and
dwell-time descriptions. A sequential satellite pass is not a global snapshot.

## Outputs, checks and model limitations

The result contains 15 native emission channels in photons m^-3 s^-1,
native column brightness in Rayleigh, background densities in m^-3, source
identity and transport diagnostics. The LBH aggregate has no single wavelength.
Native column quadrature includes full endpoint cells; it is not identical
to trapezoidal quadrature. For a matched native column, integrate SI photon
production over those cell widths and divide by 1e10 for Rayleigh.

IERR must be zero. Following the author's GLOW documentation, the interface
requires absolute energy residual below 0.1 with precipitation or 0.03 for
the zero-precipitation background. It does not relax the check in twilight.
These are numerical admission checks, not emission-accuracy guarantees.

Channel 8 is identified as the N(2P) 346.6 nm line by the master routine
and GCHEM transition description. The standalone example's 364.4 nm header
is inconsistent with those definitions and is not used as the wavelength
identity. Some ultraviolet channels require additional radiative transfer;
native production and column quadrature do not establish escaped radiance.

This pinned native setup uses **NRLMSISE-00, IRI-90 and NOEM**, including the
historical POGO 68/10 field coefficients for 1973 used for transport dip.
It is not a current IGRF/T96 background. Background floors, chemistry and
the lack of high-altitude plasma transport remain native model assumptions.
Outputs include background airglow; they are not an isolated auroral increment.
This setup includes electron precipitation, not a proton aurora solver.
It does not supply magnetic-footpoint mapping, focusing/loss-cone corrections,
optical line-of-sight transfer, camera response or ground visibility.

The local verification compared all 1530 rounded emission values from the
original standalone example, checked SI/native column quadrature and analytic
rebinning, and exercised real CDF field identity and missing-value handling.
That confirms interface/numerical correspondence, not independent optical
validation. The native model, external inputs and conservative input-quality
policies must be distinguished when interpreting a result.

## Conditional spectra from precipitation moments

`moments.reconstruct(centres_ev, widths_ev, components, band_ev=(30,30000))`
accepts explicit hemispheric energy flux (W m^-2) and number flux (m^-2 s^-1).
Every component specifies `shape`: `maxwellian` or `monoenergetic`. It uses
complete native bins inside the chosen band and assumes zero outside it.
A positive Maxwellian scale is fitted on that finite grid; a monoenergetic
component splits between adjacent centres. Both energy and number moments are
conserved, without silently clamping a mean energy or dropping a component.
Incompatible moments or an unattainable finite-band shape are rejected.

Pass the result as `native_spectrum=` to `GlowRunner.evaluate`, instead of
energy knots. Exact grid identity, nonnegative flux and incident power are
checked again before execution. This is a conditional spectral assumption,
not a unique inference from two moments. In particular, a wave component is
not known to be Maxwellian merely because that shape can match its moments.
No global coordinate mapping or optical volume is supplied automatically.

## Same-UTC geographic placement

Optional `geographic.place(utc, magnetic_latitude_deg, magnetic_local_time_hours)`
places paired nodes at **110 km** using separately installed AACGM-v2 2.7.1.
`geographic.query(utc, latitude_deg, longitude_deg)` supplies the inverse display
queries at the same reference level. Install [requirements-global.txt](requirements-global.txt)
only when these helpers are needed. No coordinate coefficients are bundled.
Nondefault coefficient-path overrides are rejected; the effective package
coefficient hashes and method are returned. Invalid coordinate results remain
`None`, and fit roundtrip angular errors are retained, not hidden as exactness.

These are **fixed geodetic columns above the reference positions**, not magnetic
flux tubes, loss-cone/focusing corrections or a modern GLOW magnetic background.
The library's coefficient conversion is an approximation. A local 2014 sample
had a maximum magnetic-coordinate roundtrip error of about 0.0973 degrees;
that is a measured fit diagnostic, not a general error bound.

A local same-UTC conditional calculation exercised 1,920 sampled columns and
retained 1,174 admitted outputs and 746 explicit gaps under the documented
spectral/transport policies. Total profiles and separately computed zero-
precipitation backgrounds were retained. Their signed differences are not
probabilities or observations. Independent global optical accuracy, radiative
transfer, modern background coupling and temporal auroral dynamics are not
established by that calculation. Generated volumes and the local viewer are
excluded from this source distribution.

Coordinate reference: [AACGM-v2 API](https://aacgmv2.readthedocs.io/en/latest/reference/aacgmv2.html).
The optional package is MIT-licensed and obtained separately; original
coordinate tables and notices remain in its external distribution.
