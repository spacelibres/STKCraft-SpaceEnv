# Model coverage and numerical conventions

This document describes the runtime modules in version 0.1.65. Public
Rust types and error variants are the authoritative interface. This document lists implemented
interfaces and their boundaries.

## Statistical magnetospheric boundaries

`magnetic::Shue1998` evaluates dimensionless nose distance, tail flaring and
radial surface distance from pressure (nPa), upstream GSM Bz (nT) and polar
angle (radians). It follows Shue et al. (1998),
[DOI 10.1029/98JA01103](https://doi.org/10.1029/98JA01103).
The library adopts the conservative driver admission recommendation in
[Staples et al. (2020)](https://doi.org/10.1029/2019JA027289):
**0.5 < pressure < 8 nPa, -15 < Bz < 10 nT**. This deliberately rejects
extreme-storm extrapolation rather than asserting reliable storm accuracy.
The exact antisolar direction has no finite radial intersection and returns
`BoundaryError`; a finite far-tail radius is still a formula extension.

`magnetic::Jelinek2012BowShock` implements the pressure-only paraboloid of
[Jelinek et al. (2012)](https://doi.org/10.1029/2011JA017252), equations 14-16:
`nose = 15.02 * pressure^(-1/6.55)`, with flaring parameter 1.17.
It admits **0.6 <= pressure <= 11 nPa**, the authors' recommended range.
The library additionally requires an explicit **fast magnetosonic Mach > 4**,
motivated by their paragraph 25; Mach is not a fitted parameter in the
pressure-only equation. Only the dayside axial interval [0, nose] is exposed.
Observational support is primarily dayside low latitude; revolving the
profile over all azimuths is the model's symmetry assumption, not high-latitude
validation. Missing speed/Mach must not be replaced with invented upstream data.

Both return dimensionless Earth radii and require the caller to supply the
appropriate aberrated sunward axis and physical radius convention. They
provide no implicit UTC, ephemeris, frame rotation or mesh. An unaberrated
GSM X axis is not the aberrated upstream axis. A documented nominal orbital
aberration is possible using 30 km/s and solar-wind speed; it neglects
transverse wind. Each caller must identify this approximation explicitly.
See [NOAA MAG10 ATBD, section 3.4.2.4](https://www.ngdc.noaa.gov/stp/space-weather/online-publications/stp_sii/spades/algorithm-theoretic-basis-documents/atbds_mag/atbd_mag10_magnetopause-crossing_v1-0.pdf).

These statistical geometries are independent of the T96 field provider.
They neither replace its own boundary treatment nor establish open/closed
field topology, reconnection, magnetosheath plasma, or boundary-crossing
accuracy. Numerical equation checks and driver rejection checks are distinct
from spacecraft validation. All invalid inputs are rejected without clamping.

## Neutral atmosphere

`atmosphere::us1976` accepts finite geometric altitude in metres from 0 to
70,000 inclusive and returns temperature, pressure and density. It is a
restricted standard-atmosphere implementation, not a complete upper atmosphere.

`atmosphere::nrlmsise00` accepts `Nrlmsise00Input`: day of year, UTC seconds,
geodetic altitude in metres, latitude/longitude in radians, independently
supplied local apparent solar time, and `Nrlmsise00Activity`. The wrapper accepts
0–1000 km. It enables the standard physical switches; `Nrlmsise00Ap` selects
daily Ap or the documented seven-slot history. It does not infer local solar
time or replace activity with fallback values.

The outputs distinguish GTD7 mass density from GTD7D effective density including
anomalous oxygen. Species number densities are m^-3 and temperatures are K.
Pressure, winds, drag coefficients and orbit evolution are not supplied by
this model.

## Activity and time

`flux` parses CelesTrak and SOLMAG products while retaining measurement and
quality distinctions. `F107Policy` explicitly selects measurement, mean,
interpolation, applicability anchor, clock and lag. Time lags and UTC-day
interpolation policies are separate. Missing data are errors, not invented
measurements. `Nrlmsise00HistoryInputs` assembles the documented history input.

`time::decimal_year_utc` provides the calendar adapter used by main-field
models. Its documented treatment of leap seconds must not be confused with a
general elapsed-time conversion.

## Magnetic field

`magnetic::MagneticModel::parse` reads supplied IGRF multi-epoch or WMM
single-epoch COF coefficients. `Geodetic` uses WGS84 latitude/longitude in
degrees and height in kilometres. Main-field components are north, east and
down in tesla; spherical-harmonic reference radius is 6371.2 km. Evaluation
uses the supported coefficient epochs and secular-variation interval and
rejects unsupported dates rather than extrapolating indefinitely.

`MagneticModel::internal_field_ecef` evaluates the complete internal harmonic
field at an Earth-fixed Cartesian position in metres, returning tesla in the
same axes. It explicitly continues the internal-source expansion for radius
at least 6378.137 km, independently of the geodetic COF height envelope.
Coefficient time limits still apply. This mathematical continuation does not
establish high-altitude accuracy or include magnetospheric currents. The
existing geodetic evaluator retains its own height policy.

`trace_field_line` integrates dr/ds = +/- B/|B| for an explicit fixed-state
Cartesian field callback. Lengths are metres and stored fields are tesla.
RK4 step doubling controls local absolute error, not guaranteed global error.
The caller supplies spherical stopping radii, all step sizes, tolerance,
arc-length and attempted-step limits. Stops distinguish both radial surfaces,
arc limit, work limit and step underflow. Invalid configurations, seed/domain
errors, invalid fields and evaluator failures are explicit. Radial endpoints
lie within the tolerance band; no out-of-domain surface extrapolation is used.
A partial line is not automatically closed, nor is it a particle trajectory
or an evaluation of general magnetic invariants.

`GsmFrame::new` constructs a right-handed GSM basis from caller-supplied
Earth-fixed Sun and northern dipole directions for one state. X points to
the Sun; Z is the perpendicular northern dipole projection; Y completes the
basis. Collinear directions are rejected. The computed tilt is positive
toward the Sun. This is not the aberrated GSW frame and supplies no ephemeris.
`MagneticModel::with_external_field_ecef` evaluates the internal field and an
external-only callback in this basis. The callback takes GSM Re=6371.2 km
positions and returns GSM nT. The result retains separate internal, external
and total ECEF vectors in tesla. State consistency remains the caller's duty.

`CenteredDipole` is a separate degree-one representation with ECEF position in
metres and field in tesla. Its coordinates are not an automatic adapter to
the historical magnetic coordinates used by AE-8/AP-8. Neither interface
implements solar-wind compression, magnetotail physics or a general external
magnetosphere.

## Native T96 external field

`magnetic::T96` evaluates external GSM vectors in nT with explicit instantaneous
pressure, Dst, IMF By/Bz and dipole tilt. Positions use Re=6371.2 km. Work
state is call-local; it has no interpreter or external model dependency.
Use the explicit composition API to combine with IGRF, retaining source
components and the historical exterior reference-dipole limitation.
See [T96 contracts, provenance and numerical comparison](T96.md).

## Visibility and irradiance

`eclipse::visibility` evaluates explicit observer, source and occluder spheres
under the selected shadow geometry. `irradiance` supplies inverse-square direct
solar irradiance, receiving-plane projection and uniform-sphere infrared/albedo
models. Planetary albedo requires explicit quadrature tolerances and budget.
These are environmental quantities, not spacecraft force or thermal solvers.

## Historical trapped-particle radiation

`radiation::Ae8Ap8Map::parse_ascii` consumes a caller-supplied model map.
`integral_flux` accepts native historical `L`, `B/B0` and energy in MeV and
returns omnidirectional integral flux in m^-2 s^-1 when available. A native
zero/unavailable/below-resolution state is retained distinctly from an input
or numerical error.

The wrapper's L ranges are 1.2–12 for electrons and 1–11 for protons, with
B/B0 in 1–1000. Energy limits follow the actual quantized map, not a rounded
nominal endpoint. Known original AE8MIN record ordering is preserved in its
specific context; arbitrary malformed maps are not silently sorted. No
geographic adapter, dose or device response is provided. Differential spectra use the documented fixed energy stencil.

This implementation is LGPL-3.0-or-later; see THIRD_PARTY.md.

## Parameterized ionosphere

`ionosphere::ChapmanAlpha` takes explicit peak number density, peak height and
scale height. It returns density and a finite-bound vertical integral. TEC is
in m^-2, not automatically TECU. This is not IRI, a global map, a slant-path
ray tracer or a communication-link model.

## Debris and meteoroids

`MasterPopulation` reads the supported MASTER PRB container, its 70 size
thresholds, probability tables and allocated spatial-density layers. Effective
height and declination grids come from each file's header; allocated padding
must not be read as additional physical cells. Density contributions are
km^-3 per native size bin. Probability weights and discrete input sample
counts are not global physical object counts.

`CpmBackground` queries the verified CPM background layout from explicit
geocentric radius and equatorial direction, with caller-supplied solar model
phase. Its supported consumer prefix contains 72 x 36 direction groups per
cell/class; unknown tail groups are retained without assigning new physical
meaning. Returned group scales are not a complete corrected orbital flux
spectrum. `GruenBackground` supplies its documented spherical-target integral
flux convention. `StreamTable`, spectrum and CPE readers remain separate.

Track helpers operate on caller-supplied sample tables. They do not propagate
an orbit. The three-LCG/97-slot `MasterUniformRng` is a bounded uniform-core
helper, not a complete implementation of MASTER's distribution API or call
scheduling. The older `Ranmar` name remains a deprecated compatibility alias.

Complete arbitrary-orbit integration, all MASTER/MIDAS processing modes,
collision probability, impact damage and compliance verification are outside
the implemented public environment interface.

## Verification scope

Supported input domains and error states are part of each public interface.
File-format validation, numerical comparison and observational accuracy are
different properties. A successful parse or build is not evidence of complete
coverage of an original model family. The limitations above remain applicable
when modules are combined.

## Native implementation boundary

Only the Rust interfaces described above are included. Historical geographic AE-8/AP-8 mapping,
OMNI/GOES scientific readers, OP2010 precipitation and GLOW emission columns
are not implemented in the Rust crate. Prior source releases included separate
reference prototypes; those did not provide these capabilities to Rust callers.
The general external-field callback remains an extension point; native T96 is now available separately.
See [Rust integration and backlog](RUST-INTEGRATION.md).

Native differential spectra are now supported at explicit historical L and B/B0.
Use `Ae8Ap8Map::differential_flux`, or `spaceenv_radiation_spectrum` with
`differential: true`. The fixed +/-0.001 MeV stencil returns m^-2 s^-1 MeV^-1;
both endpoints must lie inside the actual quantized map and be available.
Missing endpoints remain missing, and negative/nonfinite differences are errors.
The default MCP request remains integral. Geographic mapping is still pending.
