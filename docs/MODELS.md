# Model coverage and numerical conventions

This document describes the runtime modules in version 0.1.61. Public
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
geographic adapter, differential spectrum, dose or device response is provided.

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


## Optional external magnetic field

The Python component [models/t96](../models/t96/README.md) evaluates T96 external
GSM field vectors with explicit dynamic pressure, Dst, IMF By/Bz and dipole
tilt. It is separate from the Rust internal-field API. It does not automatically
combine frames, infer observations or alter the current viewer. The component
pins its numerical dependency and exposes unit and input-domain conventions.


## Optional historical geographic radiation

[models/ae8ap8](../models/ae8ap8/README.md) provides the pinned native IRBEM
geographic mapping chain for AE8/AP8. GEO Cartesian input uses Re=6371.2 km;
default output is omnidirectional integral flux above explicit MeV thresholds,
in m^-2 s^-1. Explicit differential mode returns the native +/-0.001 MeV
central difference in m^-2 s^-1 MeV^-1, with complete energy support and a
separate output key. Missing/below-resolution results remain nullable. Historical
Jensen-Cain or GSFC mapping is selected by the map identity, independently
of modern IGRF/T96. No event-time response, dose or particle path is implied.
The Rust native-coordinate evaluator remains unchanged.


## Optional UTC space-weather records

[models/spaceweather](../models/spaceweather/README.md) reads NASA OMNI2 hourly
GSM drivers and NOAA GOES local integral observations. UTC intervals, missing
values, T96 input policy, satellite identity and angular units are explicit.
Optional Astropy/ERFA conversion provides an offline ITRS Sun vector at UTC
with final Earth-orientation coverage checks. This component does not supply
a time-dependent transport solver, observation-model residuals or global
fields inferred from a satellite time series.

The component also supplies complete native-hour plans, retaining `None` for
absent records, and a same-UTC final-EOP ITRS/GCRS rotation. It does not
interpolate or create a time-dependent field solver. Consumers must rotate
Earth-fixed geometries and the solar direction together and retain separately
dated observations and radiation/auroral products on their own time support.


## Optional GOES scientific records

[models/goes_science](../models/goes_science/README.md) reads precise ECEF
positions, five separate MPS-HI integral electron telescopes, and GOES-16 MAG
magnitudes with quality masks. A valid correction flag is not a bad-data flag.
Effective thresholds, uncertainty and quality counters remain explicit.
Point-model/one-minute-magnitude comparisons are local diagnostics, not global
or vector accuracy validation. Flagged local telescope fluxes do not establish
an omnidirectional AE8/AP8 validation reference.


## Optional aurora forecast records

[models/aurora](../models/aurora/README.md) reads the published NOAA SWPC
OVATION geographic probability estimate. It retains both UTC times, the full
source grid and a fixed 0..100 percent scale. Nearest-node queries wrap
longitude and explicitly report ambiguous polar rows. This adapter does not
run OVATION or compute precipitation, optical emissions, curtains, viewing
conditions or particle dynamics. It uses only the Python standard library.

## Optional conditional emission columns

[models/glow](../models/glow/README.md) interfaces to separately obtained
NCAR GLOW 0.981 using explicit UTC, geodetic position, activity and incident
hemispheric electron spectra. It returns native altitude profiles, 15 emission
channels in photons m^-3 s^-1, Rayleigh columns and transport diagnostics.
The original interface is MIT; the external model has a separate academic
research license and is not bundled. Native backgrounds are historical,
including IRI-90 and a 1973 POGO transport dip, not modern IGRF/T96.
The optional SSJ CDF reader retains directional flux, uncertainty and source
support; no angular integration or global/optical reconstruction is automatic.
OVATION probability does not provide the height or brightness of these columns.


## Separate downstream particle application

[applications/particle_motion](../applications/particle_motion/README.md)
consumes a caller-supplied static magnetic field in one inertial Cartesian
frame. It performs magnetic-only relativistic stepping with explicit SI
states and E=0. It is outside the Rust environment library: callers retain
initial conditions, scheduling, boundary events and interpretation. Computed
test-particle paths are distinct from field-line direction cues, measured
particle observations, flux distributions and auroral emission models.

## Optional electron precipitation moments

[models/ovationprime](../models/ovationprime/README.md) calls a separately
obtained pinned OP2010 electron model with explicit coupling and UTC. It
returns three components in both hemispheres with SI energy and number flux,
coefficient-bin coordinates, visible native corrections and a documented
NOAA seasonal-phase correction. It is distinct from the probability reader
and does not supply optical brightness or geodetic altitude mapping.
The GLOW adapter additionally supports explicitly assumed, moment-conserving
finite-bin spectra; incompatible moments are rejected.

The optional GLOW geographic helpers use explicit same-UTC AACGM-v2 placement
at 110 km with returned coefficient identity and fit roundtrip errors. They
assign fixed geodetic columns, without claiming modern transport-field
coupling or an optical-observation reconstruction.

The GOES scientific reader also retains calibrated differential E1-E10/P1-P11
spectra, separate telescope responses and per-channel quality. Differential
and integral energy support and angular units remain distinct; no automatic
omnidirectional or global reconstruction is performed.

The separate native BRF magnetic-vector reader and nominal MPS-HI cone helper
relate telescope look axes to observed magnetic averages. Arrival-velocity
pitch angles use the opposite direction to outward look axes. Numbering,
nominal 35-degree separation and 15-degree half-cones are source-labelled;
this geometry does not supply calibrated angular responses, a particle pitch
distribution, equatorial mapping or particle-model residuals.
