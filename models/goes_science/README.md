# GOES scientific local records

Optional NetCDF readers for reviewed NOAA GOES-R products. Install
`python -m pip install -r models/goes_science/requirements.txt`. Input files are
supplied explicitly; no network requests or raw datasets are included.

## Products and units

- `read_ephemeris(path)`: `ephe-l2-orb1m`, precise ECEF position from km to m.
  Minute labels start an interval; position represents its midpoint. Missing
  and provider-interpolated positions retain flags and are excluded from the
  adapter's unflagged reference subset. It performs no interpolation itself.
- `read_mpsh_integral(path)`: MPS-HI five-minute E11 integral electron flux,
  with five separate telescope channels. Flux and uncertainty convert from
  cm^-2 s^-1 sr^-1 to m^-2 s^-1 sr^-1 by a factor of 10000. Effective lower
  energies from each telescope's calibration convert from keV to MeV. The
  nominal channel label >2 MeV does not replace these effective thresholds.
- `read_magnetometer(path)`: reviewed GOES-16 one-minute MAG magnitude in nT,
  with the associated geocentric spherical orbit converted to ECEF metres.
  Other platforms are not yet approved by this MAG reader. This avoids
  substituting a nominal geostationary longitude or guessing a vector frame.

The civil time epoch is 2000-01-01 **12:00 UTC**, not J2000 TT. No accumulated
leap seconds are added to the supplied civil elapsed seconds. Unsupported
units, dimensions, platforms, timestamp ordering and cadences are rejected.

## Quality conventions

Ephemeris flag 0 is unflagged. Interpolated or missing positions remain
distinguishable. The adapter does not silently approve interpolated positions
as precise observed reference points.

MPS-HI preserves the number of valid contributing one-second samples, total
records and the dead-time, out-of-band contamination and dynamic-error flag
counts. These counts can overlap: their sum is not a count of distinct bad
samples or an error probability. Uncertainty remains the provider's quadrature
combination of random and systematic errors; it is not relabeled as a
confidence interval. Flux remains available even when excluded from the
adapter's strict reference subset. The conservative subset requires positive
sample count, available flux/uncertainty/threshold, zero counters, confirmed
lookup-table match, known yaw orientation and no eclipse indication. This is
an adapter policy, not a replacement for NOAA's validity definition.
Pre-provisional MPS-HI periods identified in NOAA's readme have unreliable
DQFs and cannot qualify merely because their counters are zero.

The MPS-HI variable named `ExpectedLUTNotFound` has a counterintuitive
`long_name`: 1 means all specified lookup tables matched. Its actual metadata
is checked and preserved instead of inferring meaning from the name.

MAG good quality uses `b_quality == 0` and the product's `good_quality_qf`
mask/value. In the reviewed file, bit 33554432 is **valid arcjet correction**;
it does not by itself make a record bad. Lower masked degradation bits still
exclude the record. All raw codes and contributing counts remain available.
GOES-16 data before 2018-08-29 are excluded from the reference subset because
the one-minute product readme classifies them as beta, not provisional.

## Comparison limits

The MPS-HI telescopes have nominal 30-degree full-cone fields of view. Finite
angular response, differing effective energies, particle populations and
quality must be addressed before an AE8/AP8 omnidirectional comparison. No
isotropy assumption, 4-pi conversion, telescope averaging, global gridding or
particle-model residual is supplied.

A magnetic magnitude diagnostic can evaluate a model at each published MAG
timestamp and associated position, retaining all rejected samples and a fixed
sampling plan. It compares a model point with a one-minute observed average;
the exact averaging bounds are not supplied by this adapter. This temporal
support difference and product/calibration uncertainties limit interpretation.
Such residuals are not a global, vector, extreme-storm or pass/fail accuracy
claim. No empirical fit or data-based adjustment of the model is performed.

## Official references

- [NOAA SEISS instruments and scientific data](https://www.ncei.noaa.gov/products/goes-r-space-environment-in-situ)
- [NOAA magnetometer products](https://www.ncei.noaa.gov/products/goes-r-magnetometer)
- [MPS-HI L2 readme](https://archive.data.noaa.gov/satellite-spaceweather/GOES-R/docs/SEISS/GOES-R_SEISS_L2_MPS-HI.ReadMe.pdf)
- [Ephemeris readme](https://archive.data.noaa.gov/satellite-spaceweather/GOES-R/docs/auxiliary/GOES-R_Ephemeris_L2_Data_ReadMe.pdf)
- [GOES-16 MAG one-minute readme](https://archive.data.noaa.gov/satellite-spaceweather/GOES-R/docs/MAG/GOES-16_MAG_L2_1min_Averages_ReadMe.pdf)

Local checks exercise civil UTC timing, midpoint support, km/m conversion,
effective thresholds, SI angular flux units, quality-counter exclusion and
valid correction bits. Real-product diagnostics retain input SHA256 identities.
These checks do not prove complete observational validation of all models.
