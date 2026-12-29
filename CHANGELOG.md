# Changelog

## 0.1.66

- Require shared Cargo output, disabled incremental/dev-test debug artifacts and cleanup before completion.
- Retain only the latest verified deliverable while protecting live executable references, scientific data and verification records.


## 0.1.65

- Add native fixed-stencil AE8/AP8 differential spectra and optional MCP differential requests.
- Verify 400 independent original Fortran stencils, including missing values and endpoint rejection.
- Geographic mapping remains unimplemented; native historical magnetic coordinates are required.


## 0.1.64 — 2026-12-22

- Implement the complete native T96 external-field kernel with explicit validated GSM inputs, no shared global work state and no interpreter dependency.
- Verify 4,744 states against two independent implementations, all 31 component routines and the major current/boundary branches; distinguish numerical equivalence from observational accuracy.
- Add direct coefficient-derived northern dipole direction and standard GSM/combined-field error chains.
- Add native T96 and combined IGRF/T96 MCP tools, plus optional explicit T96 coupling in field-line traces; update the skill and retain existing internal-only requests.
- Replace the local magnetic report probe with native Rust T96; keep historical prototype code and validation outputs outside the public tree.


## 0.1.63 — 2026-12-22

- Add a separate native Rust stdio MCP server using the pinned official SDK; keep the library dependency graph unchanged.
- Expose nine read-only tools, explicit startup input registration, exact source hashes, native units, bounded workloads and preserved missing/error states.
- Add the English spacelibre-spaceenv skill and connection guide, embedded verbatim in the workflow tool.
- Verify SDK protocol interoperability and adapter/native numerical equivalence; no new environment algorithm or unsupported model implementation is claimed.


## 0.1.62 — 2026-12-21

- Correct the distribution to a Rust-only environment library; remove separate Python reference packages from the public source tree.
- Distinguish callable Rust APIs from unported T96, geographic radiation, scientific-reader and auroral prototypes. Earlier entries describing those components refer to separate prototypes, not native Rust APIs.
- Implement standard Display/Error traits for statistical-boundary errors so downstream Rust applications can propagate them with `?`.
- Preserve existing Rust APIs and numerical algorithms; no Python model has been replaced by a stub or process wrapper.
- Compile and run the documented integration program as an independent Rust consumer; reject non-Rust runtime files in the publication audit.


## 0.1.61 — 2026-12-21

- Add complete native OMNI hourly plans with explicit missing records and unchanged model eligibility.
- Add final-EOP ITRS-to-GCRS rotation with explicit UTC, matrix convention and source identity.
- Verify full-day local magnetic/boundary/solar alignment and discrete playback without temporal field interpolation.
- Keep observations, historical radiation and independently dated auroral calculations on separate clocks.

## 0.1.60 — 2026-12-21

- Add explicitly selected native AE8/AP8 differential GEO spectra alongside the unchanged integral default.
- Keep per-MeV units, native finite-difference support, missing values and historical mapping conventions explicit.
- Run all four solar-cycle maps at explicit LEO heights and nominal geostationary locations; verify local differential/integral plots against native scalar calls and integral stencils.

## 0.1.59 — 2026-12-21

- Add native GOES-16 BRF magnetic vectors with explicit quality and averaging support.
- Add source-labelled nominal MPS-HI look/arrival geometry with species-specific telescope numbering and finite cones.
- Preserve local minute samples and gaps without response inversion, equatorial mapping or omnidirectional reconstruction.

## 0.1.58 — 2026-12-21

- Add calibrated five-telescope differential electron/proton readers with explicit per-MeV SI density units.
- Preserve native averaging support, energy calibration, uncertainty and channel-level quality without angular or energy integration.
- Retain counter-support discrepancies as explicit, excluded records instead of discarding an otherwise usable day.
- Verify a fixed five-day native-array audit and correct shared display-radius conversion in local scientific review layers.

## 0.1.57 — 2026-12-21

- Add explicit same-UTC AACGM-v2 helpers for conditional fixed-geodetic column placement and inverse queries.
- Return coordinate coefficient identity, missing-value support and measured fit roundtrip diagnostics.
- Document native historical backgrounds, separate zero-precipitation profiles and signed optical increments.
- Record local full-column/checkpoint and display verification without claiming independent global optical validation.

## 0.1.56 — 2026-12-21

- Add explicit-input OP2010 electron energy/number grids via separately obtained pinned coefficients.
- Preserve native correction diagnostics and document coefficient-bin centres and NOAA southern seasonal phase.
- Add source-labelled OMNI minute coupling averages with visible joint coverage and missing values.
- Add conditional finite-bin spectral reconstruction conserving both moments and a verified native-spectrum GLOW input.
- Keep incompatible spectra rejected; do not imply a completed global optical reconstruction or independent optical validation.

## 0.1.55 — 2026-12-21

- Add explicit-input, isolated-process volume-emission columns through a separately obtained pinned GLOW model.
- Preserve native altitude, SI photon rates, Rayleigh quadrature, transport diagnostics and historical-background identity.
- Add an optional DMSP SSJ CDF electron reader retaining directional energy flux, source uncertainty and geocentric support.
- Document spectral truncation, conditional angular assumptions and the external model's separate academic research license.

## 0.1.54 — 2026-12-21

- Use an opaque pure-black scientific canvas and matching page and panel backgrounds.
- Keep concise controls, UTC, quantities and legends in the main view; move explanatory prose into collapsed source details.
- Preserve scientific colors, spatial scales, data and model behavior.

## 0.1.53 — 2026-12-21

- Add explicit-input Shue 1998 magnetopause and Jelinek 2012 dayside bow-shock geometry.
- Reject out-of-policy drivers, undefined antisolar intersections and unsupported bow-shock axial locations.
- Retain OMNI upstream speed and magnetosonic Mach separately from T96 driver validity.
- Document aberrated-axis responsibility, statistical support and independent field-model boundaries.

## 0.1.52 — 2026-12-21

- Add a separate magnetic-only relativistic test-particle application consuming caller-supplied static fields.
- Keep synchronized SI states, charge-signed gyromotion and explicit step-resolution rejection.
- Document analytic-helix, step-refinement and selected-interval independent-solver evidence without claiming observed particle tracks.

## 0.1.51 — 2026-12-21

- Read complete NOAA OVATION geographic probability grids with separate observation and forecast UTC.
- Preserve source coordinate identity, missing/zero distinction and fixed percent scale.
- Report inconsistent polar endpoint rows as ambiguous, without inventing values or emission heights.

## 0.1.50 — 2026-12-21

- Read scientific GOES ephemeris, five-telescope integral electrons and magnetic magnitudes with native quality conventions.
- Retain effective thresholds, uncertainty, contributing counts and flagged measurements without inventing omnidirectional flux.
- Add local co-located magnetic magnitude diagnostics with explicit sampling and temporal-support limitations.

## 0.1.49 — 2026-12-21

- Add explicit UTC OMNI hourly driver parsing with missing-value and model-domain rejection.
- Preserve GOES integral observations as local directional-flux time series with satellite identity.
- Add optional offline solar/ITRS state conversion with final Earth-orientation coverage checks.

## 0.1.48 — 2026-12-21

- Add an optional geographic AE8/AP8 integral-flux provider with historical
  magnetic-coordinate mapping, explicit energy domains and nullable results.
- Validate native array dimensions and preserve batch energy/position ordering.
- Replace synthetic radiation rings in the local viewer with sampled flux data.

## 0.1.47 — 2026-12-21

- Add explicit fixed-state GSM rotations and internal/external field composition
  with separate source vectors and unit conversion.
- Add a serial external-field worker interface for coupled evaluation.

## 0.1.46 — 2026-12-21

- Add an optional explicit-input Python T96 external-field component, with
  pinned numerical dependencies, GSM units and serialized evaluation.
- Document reference-version differences and numerical validation limits.

## 0.1.45 — 2026-12-21

- Add configurable Cartesian field-line integration with RK4 local error
  control, spherical stopping bands and explicit termination states.
- Document the difference between field geometry and particle trajectories.

## 0.1.44 — 2026-12-21

- Add full internal spherical-harmonic ECEF field evaluation with explicit
  exterior-domain, unit and time-validity conventions.
- Preserve geodetic evaluation boundaries and distinguish internal-source
  continuation from a full magnetosphere model.

## 0.1.43 — 2026-12-18

- Require verified milestones to be committed and pushed, with remote verification.
- Document quantitative debris-density interpretation and scientific color scales.

## 0.1.42 — 2026-12-18

- Add the shared spacelibre interface stylesheet for the local viewer.
- Standardize interface hierarchy, contrast and responsive controls.
- Preserve runtime algorithms and dataset distribution boundaries.

## 0.1.41 — 2026-11-13

- Refine public documentation to describe library interfaces and distribution
  contents directly.
- Clarify API comments while preserving runtime algorithms and all license
  notices.
- Keep version, dependency lockfile and source inventory consistent.

## 0.1.40 — 2026-11-13

Initial source release of explicit-input atmosphere, activity, magnetic-field,
visibility, irradiance, historical radiation, parameterized ionosphere and
particle-data modules. Includes English usage guides, the Albatross logo,
component attribution and a file inventory. External environment datasets
are supplied separately.
