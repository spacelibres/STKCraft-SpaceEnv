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

## Differential electron and proton spectra

`read_mpsh_differential(path)` reads the reviewed five-minute product's
E1-E10 electron and P1-P11 proton channels, separately for all five telescopes.
It returns native averaging windows and midpoint representative times in
`frames`, with calibrated centres in **MeV**, flux and provider quadrature
uncertainty in **m^-2 s^-1 sr^-1 MeV^-1**. The native cm^-2 keV^-1 density
converts by **10^7**, unlike the integral channel's 10^4 conversion.

Electron effective energies are telescope-specific calibration values, not
invented energy edges. The reviewed product does not provide calibrated
per-telescope electron edges; both edge fields remain `None`. Proton edges
are preserved from the product, but their response-band bounds do not imply
an ideal rectangular response. No energy integration or interpolation is
performed. The reader does not infer pitch angles, angular distributions,
omnidirectional flux, particle orbits or a global radiation map.

Every channel retains flux, uncertainty, valid sample count, all three quality
counters and its own strict-subset decision. A flagged channel does not erase
another valid channel or the day. A zero flux remains zero; masked values
remain `None`. Nonzero/unknown counters, unavailable calibration/uncertainty,
pre-provisional periods and unconfirmed global status remain excluded.
The subset is a conservative interface policy, not NOAA's validity definition.

Some 2024-05-08 differential records have 300 quality-trigger counts but only
293 valid flux samples, despite the counter description referring to valid
contributing samples. Such records retain both native counts and an explicit
`quality_counts_exceed_valid_samples` diagnostic; their aggregation support
is unresolved and they are excluded from the strict subset. Counts are not
clamped or converted to a bad-sample fraction. Counts above total input records
remain a rejected input contract. Quality flags are not independent events.

Local verification covered a fixed five-day interval, 2024-05-08 through
2024-05-12: **151,200 differential channel records** checked directly against
native NetCDF arrays, including units, calibrated energies and masks. On
2024-05-10, 3,566 electron and 2,476 proton channel records met the strict
subset, while none of the 1,440 E11 integral records did. This does not make
the accepted lower-energy spectra an AE8/AP8 omnidirectional validation.
Instrument response, energy support and particle populations still matter.
Raw products, tests and local review figures are not bundled.

## Native magnetic vectors and nominal viewing geometry

`read_magnetic_body_vectors(path)` reads the reviewed GOES-16 MAG product's
`b_brf` in **nT**, explicitly in spacecraft body reference frame (BRF).
The reviewed native coordinate codes `[0, 1, 2]` mean `(x, y, z)`;
changed component ordering is rejected rather than silently projected.
It retains the original minute label, magnitude, orbit, flags and sample count.
`vector_norm_nt` is the norm of the averaged vector; it does **not** replace
the independently published averaged `magnitude_nt`. Missing components and
zero vectors cannot define an angle. Bad records retain values and reasons.
No attitude transformation or instantaneous magnetic field is inferred.

`nominal_mpsh_pitch_angles(body_vector_nt)` supplies a separate geometric
calculation. Its input must be a finite nonzero BRF vector. The outward look
axes lie in the BRF YZ plane, centred on -Z, with 35-degree separation:

| Species | Telescope 1 | Telescope 2 | Telescope 3 | Telescope 4 | Telescope 5 |
| --- | --- | --- | --- | --- | --- |
| Electron angle from -Z toward +Y | -35° | +35° | -70° | 0° | +70° |
| Proton angle from -Z toward +Y | -70° | 0° | +70° | -35° | +35° |

For angle theta the look axis is `(0, sin(theta), -cos(theta))`. The
**arriving velocity** points opposite the outward look axis. The returned
`arrival_pitch_angle_deg` is its angle to B; `look_field_angle_deg` is the
supplementary angle. `nominal_arrival_pitch_bounds_deg` clips centre ±15°
to [0°, 180°]. These are nominal geometric cones, not calibrated response
weights, probability intervals, pointing uncertainties, measured particle
directions or equatorial pitch angles. The same telescope number has
different electron/proton orientations.

The local review joins the five native MAG minute labels within each selected
MPS-HI five-minute window, retaining every quality decision. It does not
interpolate, average the angles, presume exact MAG averaging bounds or claim
continuous extrema between samples. Unknown particle yaw status or incomplete
magnetic support makes the window ineligible. Both supported yaw states use
the fixed **body** axes and native **body** field; no geographic north/south
orientation or guessed yaw rotation is needed. Channel flux quality remains
separate from geometric support. This is a nominal viewing diagnostic, not
an angular-distribution inversion or an omnidirectional-model residual.

Sources: [NOAA Data Book, Figure 5-7, page 5-9](https://ospo.noaa.gov/resources/documents/GOES-RSeriesDataBook.pdf#page=83)
for numbering and Y-axis sign; [NOAA 2016 validation workshop, page 31](https://www.ngdc.noaa.gov/stp/space-weather/online-publications/stp_sii/goes-r/SWxValidationWorkshop_Final_02may16.pdf#page=31)
for centre separation and cone half-angle. Nominal dimensions do not replace
an energy-dependent detector response or an on-orbit alignment calibration.
