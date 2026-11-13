# Data responsibilities

No external environment dataset is bundled in this public snapshot.
The repository is usable without data for the self-contained model paths
shown in the README; data-dependent paths require explicit caller inputs.

| Model/interface | Input source | Distributed here? |
| --- | --- | --- |
| US1976 subset | Constants in `src/atmosphere/mod.rs` | Yes, production source |
| NRLMSISE-00 | Numerical coefficient arrays and implementation in `src/atmosphere/nrlmsise00/` | Yes, upstream MIT notice retained |
| IGRF/WMM | Authoritative COF coefficient files | No; obtain from NOAA/NCEI and verify the intended model/epoch |
| CelesTrak/SOLMAG | Activity product text files | No; retain product dates, qualifiers, units and source identity |
| AE-8/AP-8 | Original model-specific ASCII maps | No; map redistribution permissions are separate from the interpolation code license |
| MASTER/DRAMA products | Licensed PRB, CPM, PRM, STR, CPE and supported derived spectra | No; use an authorized ESA installation/data source |
| Chapman-alpha | Explicit layer parameters | No external file needed |
| Eclipse/irradiance | Explicit geometry, reference flux and model parameters | No external file needed |

Start with the publishers' own documentation:

- [NOAA/NCEI geomagnetic models](https://www.ncei.noaa.gov/products/geomagnetic-models)
- [CelesTrak space-weather products](https://celestrak.org/SpaceData/)
- [ESA space debris user portal](https://sdup.esoc.esa.int/)
- [NASA CCMC AE-8/AP-8 model information](https://ccmc.gsfc.nasa.gov/models/AE-8_AP-8_RADBELT~1.0/)

These links identify sources, not an automatic download or a grant to
redistribute third-party files. Keep a local manifest containing the exact
product/model version, epoch, checksum and license for every supplied dataset.

## Unit and coordinate checks

- Read each public type's field documentation. The library is not uniformly
  SI at every raw or historical interface.
- Distinguish observed/adjusted and observed/predicted activity values, daily
  measurements and 81-day means, and physical elapsed lags versus civil-day
  interpolation.
- Preserve the reference ellipsoid, coordinate frame and time argument
  required by each model.
- Do not substitute modern dipole coordinates for native AE-8/AP-8 coordinates.
- Distinguish per-bin density, cumulative flux, statistical weight and physical
  number. A decoded file is not automatically a complete environment evaluation.
- Do not silently combine population epochs, backgrounds and stream correction
  conventions.

Unknown or unsupported layouts must remain explicit. The library does not
manufacture coefficients, map values, forecasts or missing history.
