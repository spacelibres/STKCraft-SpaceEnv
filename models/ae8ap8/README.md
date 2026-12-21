# Optional historical geographic radiation flux

This Python component uses the pinned SpacePy 0.8.0 / IRBEM native mapping
chain for AE8MIN, AE8MAX, AP8MIN and AP8MAX. It returns **omnidirectional
integral flux above each energy threshold**, in m^-2 s^-1. It is separate
from the Rust API that evaluates caller-supplied native L and B/B0 coordinates.

## Run

Use Python 3.11 or later and an official SpacePy distribution with IRBEM:

```sh
python -m pip install -r models/ae8ap8/requirements.txt
python -m models.ae8ap8 < request.json
```

```json
{
  "model": "ae8min",
  "energies_mev": [1.0, 0.5],
  "positions_geo_re": [[3.0, 0.0, 0.0], [4.0, 0.0, 0.0]]
}
```

Positions are Earth-fixed GEO Cartesian vectors, with **Re = 6371.2 km**.
Outputs preserve `[position][energy threshold]` order. Energy thresholds need
not be sorted. No timestamp or storm driver is synthesized: these historical
maps distinguish solar-cycle minimum and maximum, not an evolving event.

The native geographic path selects Jensen-Cain 1960 for AE8MIN, AE8MAX and
AP8MIN; AP8MAX uses GSFC 12/66 updated to 1970. The native implementation
normalizes B0 as 31165.3/L^3 nT. This is the documented IRBEM mapping policy;
it must not be replaced by modern IGRF/T96 coordinates or B/Bmin. The static
mapping reference year is an implementation coordinate convention, not an
observation date for the flux map. GEO inputs do not require an inferred
solar ephemeris.

## Domain and missing values

- Exactly one named map, 1..25 energy thresholds and 1..4096 positions per call.
- Electron thresholds: 0.05..6.99984375 MeV; proton thresholds: 0.1..300 MeV.
  These geographic-provider limits differ from the raw Rust map evaluator.
- Positions must lie outside the conservative sphere r = 6378137 m and within
  12 Re. This is an adapter domain, not a universal model-accuracy claim.
- NaN, infinity, out-of-domain inputs and native ABI mismatches are errors.
- Native missing/below-resolution cells remain `null`/`None`. They do not
  become physical zero flux. Unexpected native results fail explicitly.

The native maximum array length is queried before field evaluation; this
adapter supports the pinned 100000-element IRBEM ABI. Energy and flux arrays
are Fortran contiguous. Calls through this wrapper serialize the native
shared state; direct calls to the same IRBEM library are outside that lock.
No fallback field, energy clamp, arbitrary shell geometry, dose, particle
trajectory or directional flux is supplied.

## Provenance and validation limits

See `PROVENANCE.json` for versions and source identity. Upstream numerical
source, native libraries and embedded model maps are obtained as dependencies,
not redistributed here. SpacePy uses the included [Triad agreement](SPACEPY-LICENSE.md); its IRBEM component retains LGPL terms. No SpacePy/IRBEM numerical source is modified here. The adapter adds validation, native dimension checking, batching and SI conversion.
This wrapper's original code follows the root project MIT license.

Batch ordering and SI conversion are compared against the provider's scalar
API for all four maps. Native missing cells and rejected inputs are checked.
The four embedded map integer arrays match the pinned NASA ASCII products.
These checks establish adapter behavior and input identity; they do not
establish modern environmental accuracy or independent validation of all
geographic magnetic invariants.

[IRBEM radiation model conventions](https://prbem.github.io/IRBEM/api/radiation_models.html),
[SpacePy provider source](https://spacepy.github.io/_modules/spacepy/irbempy.html#get_AEP8),
[NASA map definition](https://ccmc.gsfc.nasa.gov/models/AE-8_AP-8_RADBELT~1.0/).
