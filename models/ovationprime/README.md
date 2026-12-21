# Optional explicit-input OP2010 electron precipitation

This original MIT interface calls a **separately obtained**, pinned OvationPyme
implementation of OVATION Prime 2010. It is a statistical electron precipitation
model, not an optical observation, NOAA operational forecast or particle orbit.
It is separate from `models/aurora`, which only reads distributed probabilities.

## Inputs and outputs

`evaluate(model_root, reader_root, utc="2014-12-21T05:10:00Z", coupling=value,
extra_python_paths=[compatibility_root])` verifies every external file listed in
[PROVENANCE.json](PROVENANCE.json), then runs an isolated Python process.
`python_executable` defaults to the current interpreter and can be explicit.
No external checkout or dependency is downloaded automatically. The worker
blocks ordinary socket connections; this prevents incidental fetches, but is
not a sandbox for untrusted code. Only verified upstream code should be used.

Supply the native Newell coupling proxy, with speed in km/s and GSM By/Bz in nT.
`driver.read_omni_driver(cdf_path, utc)` optionally reads four relative hourly
windows from a caller-supplied NASA OMNI one-minute CDF. It averages the **minute
couplings**, then weights oldest to newest by 0.65^3, 0.65^2, 0.65, 1. There
must be 240 consecutive source labels in `(t-4h,t]`, with at least 45 jointly
valid records per hour. This coverage rule is a local admission policy, not a
NASA quality flag. Fill values remain missing; no interpolation, zero filling
or additional propagation lag is applied. This is retrospective analysis.

The proxy retains upstream decimal exponents 1.33333, 2.66667, 0.66667 and its
0.001 nT zero-Bz convention. It is not a newly dimensioned SI reconnection rate.
Driver records, joint valid counts and source SHA-256 are returned explicitly.

The model returns separate diffuse (`diff`), monoenergetic (`mono`) and wave
(`wave`) electron components for each hemisphere: **W m^-2** energy flux and
**m^-2 s^-1** number flux. Each matrix is `[80 latitude][96 MLT]`. Coordinate
centres are abs(MLAT)=50.25+0.5*j degrees and MLT=0.125+0.25*i hours, with no
duplicate midnight column or polar node. Native port endpoint coordinate arrays
are retained separately and must not be used as cell centres. These are magnetic
latitude/local-time coordinates, not geodetic coordinates or a height mapping.

## Explicit differences and retained behavior

- Seasonal regressions retain the port's north/south mean and northern
  post-midnight wedge interpolation. No extra smoothing is added.
- Southern season uses NOAA's **DOY+182; subtract 365 if greater than 365**,
  replacing the port's `365-DOY`, which does not reverse winter/summer.
  The original 365-day convention, including its leap-day behavior, is explicit.
- Native flux corrections are preserved and counted, including the actual
  electron-number cap behavior. This interface does not silently repair
  unreachable upstream correction branches.
- Probability lookups retain the last native bin above its range; the
  `probability_bin_tail` flag makes that saturation visible. This is not an
  accuracy guarantee or a demonstrated physical calibration bound.
- Ions are excluded. Components do not uniquely determine a spectrum, optical
  brightness, altitude profile or angular distribution. Invalid results remain
  missing and must not become illuminated zero-filled cells.

The bin and southern-season conventions were checked against the archived
[NOAA reference](https://github.com/NOAA-SWPC/OVATION-legacy) at commit
`e3e90c718143c848709c04e0b68d00982846f857`. The wrapper does not claim numerical
identity with the current NOAA operational system, OP2013, or independent
geophysical validation. Model context: [NASA CCMC OP2010](https://ccmc.gsfc.nasa.gov/models/Ovation-Prime~1.0/).

## External software and licensing

Obtain [OvationPyme](https://github.com/lkilcommons/OvationPyme) commit
`dd774c317d628e5cc9f72d58612282c118681735` and
[nasaomnireader](https://github.com/lkilcommons/nasaomnireader) commit
`70f03a9bedc93387c5ba00823d199ff8b2da4c84` separately. Their source and model
coefficient tables are **not** included. OvationPyme is LGPL-3.0; the preserved
[external license](EXTERNAL-LGPL-3.0) does not relicense this original interface.
The external reader is MIT; its automatic fetcher is not invoked.

Use a dedicated environment with the versions in [requirements.txt](requirements.txt).
The historical reader additionally needs an **isolated** setuptools 65.5.0 target
on `extra_python_paths` for `pkg_resources.appdirs` compatibility. Do not
downgrade a shared environment. Example:

```sh
python -m pip install --target /chosen/compatibility/path setuptools==65.5.0
```

The numerical prototype was exercised under Python 3.11 on Windows. Python or
dependency changes require renewed checks; external numerical execution is not
part of the default Rust build. Public CI checks the original API only, without
fetching coefficient tables, raw CDFs or licensed models.
