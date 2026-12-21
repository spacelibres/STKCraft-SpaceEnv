# UTC space-weather inputs

This optional Python component supplies explicit input records to downstream
magnetosphere calculations and preserves GOES observations as local time
series. It does not change the Rust library's dependency graph.

`parse_omni_hourly(text)` and `parse_goes_integral(text, species)` use the Python
standard library. `solar_state(utc)` additionally needs
`python -m pip install -r models/spaceweather/requirements.txt`.

```python
from models.spaceweather import parse_omni_hourly, select_omni, solar_state

product = parse_omni_hourly(open("omni2_2024.dat", encoding="ascii").read())
hour = select_omni(product, "2024-05-10T04:00:00Z")
solar = solar_state(hour["representative_utc"])
```

## OMNI2 hourly conventions

Input is the NASA SPDF annual, whitespace-separated OMNI2 ASCII product with
55 words; a trailing word 56 is accepted but unused. The adapter reads words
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

## Solar direction

`solar_state` uses Astropy/ERFA `get_sun`, transforms the geocentric vector to
ITRS using bundled final IERS B Earth orientation, and returns a unit vector,
UTC decimal year, dependency version and EOP file SHA256. It performs no
downloads and rejects UTC outside the final EOP coverage. ITRS is the
Earth-fixed geographic basis for subsequent IGRF/GSM construction; geographic
and geomagnetic axes are not interchangeable. The actual T96 dipole tilt must
be derived with the same epoch's magnetic dipole axis, not solar declination.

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
