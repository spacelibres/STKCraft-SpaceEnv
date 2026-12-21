# UTC space-weather inputs

This optional Python component supplies explicit input records to downstream
magnetosphere calculations and preserves GOES observations as local time
series. It does not change the Rust library's dependency graph.

`parse_omni_hourly(text)` and `parse_goes_integral(text, species)` use the Python
standard library. `hourly_sequence` also uses only the standard library.
`solar_state(utc)` and `earth_rotation(utc)` additionally need
`python -m pip install -r models/spaceweather/requirements.txt`.

```python
from models.spaceweather import parse_omni_hourly, select_omni, solar_state

product = parse_omni_hourly(open("omni2_2024.dat", encoding="ascii").read())
hour = select_omni(product, "2024-05-10T04:00:00Z")
solar = solar_state(hour["representative_utc"])
```

## OMNI2 hourly conventions

Input is the NASA SPDF annual, whitespace-separated OMNI2 ASCII product with
55, 56 or 57 words. Optional trailing Lyman-alpha and proton quasi-invariant
columns are accepted but unused; they do not shift earlier fields. The adapter reads words
16/17 (IMF By/Bz GSM, nT), 29 (flow pressure, nPa) and 41 (Kyoto Dst, nT).
The separate `upstream` record retains word 25 (`speed_km_s`, fill 9999)
and word 55 (`fast_mach`, fill 99.9). The latter is OMNI's magnetosonic
Mach number, not its Alfven Mach number. Missing boundary inputs do not
invalidate an otherwise usable T96 driver record; each consumer must apply
its own model requirements. No nominal values are silently substituted.
It preserves source spacecraft IDs and contributing-point counts. Published
fill values map to `None`. Malformed records, duplicate/non-increasing UTC
hours and invalid calendar days are rejected.

Word 3 labels the interval **[hour, next hour)**. The representative UTC for
the static model calculation is its midpoint; the yearly IGRF interpolation,
solar direction and dipole tilt must use that same time. OMNI already applies
propagation time shifts to upstream measurements; the adapter adds none.
Dst final/provisional/quick-look status depends on the product era and is not
inferred from a number alone. Records are averages, not instantaneous inputs.

`select_omni` only selects a containing interval. It never bridges gaps or
extrapolates. Default selection rejects missing inputs or values outside the
existing T96 adapter policy (positive pressure, Dst -100..20 nT, IMF By/Bz
within +/-10 nT). `require_usable=False` permits inspection of such records
without approving a model calculation. Inputs are never clipped to make a
storm fit the model. A sequence of static calculations does not solve
time-dependent induction, magnetic reconnection or particle transport.

## Complete native-hour plans

`hourly_sequence(product, start_utc, end_utc)` enumerates every UTC hour in
**[start, end)**, including missing hours. Both endpoints must be exact hour
boundaries, in increasing order. Each `items` entry contains interval bounds,
a midpoint representative UTC and the original `record` or **`None`**.
An absent record is distinct from a present but model-ineligible record.
The helper never substitutes a neighbouring hour or quiet driver. It returns
`missing_record_count` and `time_interpolation=False`; it does not run a
magnetic solver. A caller must retain missing and rejected intervals in its
time plan rather than select only successful events.

## Solar direction

`solar_state` uses Astropy/ERFA `get_sun`, transforms the geocentric vector to
ITRS using bundled final IERS B Earth orientation, and returns a unit vector,
UTC decimal year, dependency version and EOP file SHA256. It performs no
downloads and rejects UTC outside the final EOP coverage. ITRS is the
Earth-fixed geographic basis for subsequent IGRF/GSM construction; geographic
and geomagnetic axes are not interchangeable. The actual T96 dipole tilt must
be derived with the same epoch's magnetic dipole axis, not solar declination.

## Same-UTC geocentric orientation

`earth_rotation(utc)` returns a row-major **`matrix_itrs_to_gcrs`** that
multiplies column position/direction vectors: `v_gcrs = M @ v_itrs`.
ERFA `c2t06a` (IAU 2006/2000A) combines TT/UT1, precession-nutation and
polar motion using the same bundled **final IERS B** coverage policy as the
solar helper. UTC, source/target frames, ERFA version and EOP SHA256 are
explicit. It performs no download or EOP extrapolation.
Precession-nutation uses the IAU model; observed celestial-pole offsets
`dX/dY` are not applied. Numerical agreement with another implementation of
that convention is not an absolute Earth-orientation accuracy estimate.

This is a geocentric coordinate rotation, not a heliocentric orbit or a full
position/velocity state transformation. It does not add a further 23.44-degree
tilt or an arbitrary display spin. When a consumer uses celestial axes, it
must transform the Earth, geographic field geometry, boundary geometry and
solar direction consistently at the same UTC. Independent observations with
different averaging/midpoint times must not be presented as exact simultaneous
celestial positions. The original model inputs and field magnitudes remain
unchanged by this proper rotation.

Local review uses complete independent hourly solutions and a discrete UTC
presentation clock. It does not interpolate field lines or solve reconnection,
induction or MHD. Historical AE8/AP8 maps and separately dated auroral products
do not acquire time-dependent responses merely because another view advances.

## GOES integral observations

Use the explicit species `electrons` or `protons` with SWPC integral JSON.
Each record retains UTC, satellite ID and the published >= MeV threshold.
Conversion from cm^-2 s^-1 sr^-1 to m^-2 s^-1 sr^-1 multiplies by 10000 and
**retains steradians**. This is not AE8/AP8 omnidirectional flux; the adapter
does not multiply by 4 pi, infer isotropy, merge spacecraft, infer ephemerides
or map observations into a global field. Negative provider sentinels remain
missing; zero remains zero. Missing per-sample quality flags remain unknown.
Electron measurements may be contaminated during proton events; no automatic
contamination screening is claimed. The caller must explicitly assess time,
position, energy, angular support, particle population and quality before
comparing any model and observation. No such comparison is supplied here.

## Source and verification limits

- [OMNI documentation and column definitions](https://omniweb.gsfc.nasa.gov/html/ow_data.html)
- [NASA SPDF annual products](https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/)
- [NOAA GOES proton product](https://www.swpc.noaa.gov/products/goes-proton-flux)
- [NOAA GOES electron product](https://www.swpc.noaa.gov/products/goes-electron-flux)
- [Astropy solar ephemeris](https://docs.astropy.org/en/stable/api/astropy.coordinates.get_sun.html)

Local checks cover UTC interval boundaries, leap-year rollover, gaps,
sentinels, model-range rejection, satellite identity, SI conversion and solar
day/night geometry. These validate adapter behavior; they do not establish
independent global magnetosphere or radiation accuracy. No downloaded data,
Earth-orientation tables or scientific dependencies are redistributed here.

The complete-day local check retains 24 native hours, 14 eligible magnetic
solutions and 10 excluded hours. Five previously reviewed states (three with
traces and two excluded) retain exact geometry/status. The rotation is cross-checked against Astropy's direct
ITRS/GCRS coordinate path; such consistency is not an independent physical
validation of a global time-evolving magnetosphere. Presentation tools, model
outputs, tests and local figures remain outside the public distribution.
